"""Conforming MDPA refinement for line, triangle, quad, tetrahedron and hexahedron meshes.

Geometry is refined inside the original isoparametric mesh, without CAD projection.
Submodel-part entities and nodal fields are transferred; concentrated loads stay on
their original nodes. This utility does not assemble or solve an FE system.
"""
import argparse
from collections import Counter
import json
from pathlib import Path
import re

SECTION = r"(^[ \t]*Begin {name}[^\n]*\n)(.*?)(^[ \t]*End {name}[^\n]*)"


def blocks(text, name):
    return list(re.finditer(SECTION.format(name=name), text, re.M | re.S))


def data_rows(body):
    return [line.split('//')[0].split() for line in body.splitlines() if line.split('//')[0].strip()]


def totals(text):
    return {key.lower(): sum(len(data_rows(m[2])) for m in blocks(text, key)) for key in ["Nodes", "Elements", "Conditions"]}


def refine(text, geometry):
    nodes = {int(r[0]): tuple(map(float, r[1:4])) for m in blocks(text,"Nodes") for r in data_rows(m[2])}
    next_node = max(nodes) + 1
    interpolation = {}
    new_nodes = {}

    def average(ids):
        nonlocal next_node
        ids = tuple(sorted(ids))
        if len(ids) == 1:
            return ids[0]
        if ids not in new_nodes:
            ident = next_node
            next_node += 1
            nodes[ident] = tuple(sum(nodes[n][d] for n in ids)/len(ids) for d in range(3))
            new_nodes[ids] = ident
            interpolation[ident] = ids
        return new_nodes[ids]

    def kind(ids):
        size = len(ids)
        if size == 2:
            return "line"
        if size == 3:
            return "triangle"
        if size == 4:
            return "tetrahedron" if geometry == "volume_tet" else "quadrilateral"
        if size == 8 and geometry == "volume_hex":
            return "hexahedron"
        raise ValueError(f"Unsupported {geometry} geometry with {size} nodes")

    def facets(ids, cell_kind):
        if cell_kind == "line":
            return [(ids[0],),(ids[1],)]
        if cell_kind in ["triangle","quadrilateral"]:
            return [(ids[i],ids[(i+1)%len(ids)]) for i in range(len(ids))]
        if cell_kind == "tetrahedron":
            a,b,c,d=ids
            return [(a,b,c),(a,b,d),(a,c,d),(b,c,d)]
        return [tuple(ids[i] for i in f) for f in [(0,1,2,3),(4,5,6,7),(0,1,5,4),(1,2,6,5),(2,3,7,6),(3,0,4,7)]]

    facet_counts = Counter()
    for m in blocks(text,"Elements"):
        for row in data_rows(m[2]):
            ids = list(map(int,row[2:]))
            facet_counts.update(tuple(sorted(f)) for f in facets(ids,kind(ids)))
    boundary_supports = set()
    for face,count in facet_counts.items():
        if count == 1:
            # All supports used by the refinement of a boundary edge/face.
            boundary_supports.add(face)
            if len(face) > 2:
                from itertools import combinations
                boundary_supports.update(tuple(sorted(pair)) for pair in combinations(face,2))

    def orient(tet):
        a,b,c,d = [nodes[n] for n in tet]
        det = ((b[0]-a[0])*((c[1]-a[1])*(d[2]-a[2])-(c[2]-a[2])*(d[1]-a[1]))
             -(b[1]-a[1])*((c[0]-a[0])*(d[2]-a[2])-(c[2]-a[2])*(d[0]-a[0]))
             +(b[2]-a[2])*((c[0]-a[0])*(d[1]-a[1])-(c[1]-a[1])*(d[0]-a[0])))
        if abs(det) < 1e-25:
            raise ValueError("Degenerate tetrahedron")
        return tet if det > 0 else (tet[1],tet[0],tet[2],tet[3])

    def split(ids, cell_kind):
        if len(ids) == 1:
            return [tuple(ids)]
        if cell_kind == "line":
            a,b=ids;ab=average((a,b))
            return [(a,ab),(ab,b)]
        if cell_kind == "triangle":
            a,b,c=ids;ab,bc,ca=average((a,b)),average((b,c)),average((c,a))
            return [(a,ab,ca),(ab,b,bc),(ca,bc,c),(ab,bc,ca)]
        if cell_kind == "quadrilateral":
            a,b,c,d=ids;ab,bc,cd,da=average((a,b)),average((b,c)),average((c,d)),average((d,a));o=average(ids)
            return [(a,ab,o,da),(ab,b,bc,o),(o,bc,c,cd),(da,o,cd,d)]
        if cell_kind == "tetrahedron":
            a,b,c,d=ids
            ab,ac,ad,bc,bd,cd=[average(e) for e in [(a,b),(a,c),(a,d),(b,c),(b,d),(c,d)]]
            return [orient(t) for t in [(a,ab,ac,ad),(b,ab,bc,bd),(c,ac,bc,cd),(d,ad,bd,cd),
                                        (ab,ac,ad,cd),(ab,ac,bc,cd),(ab,bc,bd,cd),(ab,ad,bd,cd)]]
        corners=[(0,0,0),(2,0,0),(2,2,0),(0,2,0),(0,0,2),(2,0,2),(2,2,2),(0,2,2)]
        grid={}
        for x in range(3):
            for y in range(3):
                for z in range(3):
                    support=[ids[i] for i,p in enumerate(corners) if all(v==1 or v==p[d] for d,v in enumerate((x,y,z)))]
                    grid[x,y,z]=average(support)
        return [tuple(grid[x+dx,y+dy,z+dz] for dx,dy,dz in [(0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1)])
                for x in range(2) for y in range(2) for z in range(2)]

    maps={"Elements":{},"Conditions":{}}
    child_nodes={"Elements":{},"Conditions":{}}
    replacements={}
    for section in ["Elements","Conditions"]:
        counter=0
        for m in blocks(text,section):
            output=[]
            for row in data_rows(m[2]):
                old,prop=int(row[0]),row[1];ids=list(map(int,row[2:]))
                k=kind(ids) if section=="Elements" else {1:"point",2:"line",3:"triangle",4:"quadrilateral"}[len(ids)]
                children=[];entity_nodes=set()
                for child in split(ids,k):
                    counter+=1;children.append(counter)
                    entity_nodes.update(child)
                    output.append(f"{counter} {prop} "+' '.join(map(str,child))+'\n')
                maps[section][old]=children
                child_nodes[section][old]=entity_nodes
            replacements[m.start()]=(m.end(),m[1]+''.join(output)+m[3])

    for m in blocks(text,"Nodes"):
        replacements[m.start()]=(m.end(),m[1]+''.join(f"{i} {p[0]:.16g} {p[1]:.16g} {p[2]:.16g}\n" for i,p in nodes.items())+m[3])

    # Process each submodel part as a unit, using entity membership for body parts
    # and topological boundary supports for node-only boundary groups.
    for m in re.finditer(r"(^[ \t]*Begin SubModelPart [^\n]*\n)(.*?)(^[ \t]*End SubModelPart[ \t]*$)",text,re.M|re.S):
        body=m[2]
        node_blocks=blocks(body,"SubModelPartNodes")
        ids={int(r[0]) for b in node_blocks for r in data_rows(b[2])}
        for label,entity in [("SubModelPartElements","Elements"),("SubModelPartConditions","Conditions")]:
            entity_ids={int(r[0]) for b in blocks(body,label) for r in data_rows(b[2])}
            if entity_ids:
                ids.update(n for old in entity_ids for n in child_nodes[entity][old])
            body=re.sub(SECTION.format(name=label),lambda b:b[1]+''.join(f"{child}\n" for row in data_rows(b[2]) for child in maps[entity][int(row[0])])+b[3],body,flags=re.M|re.S)
        ids.update(new for key,new in new_nodes.items() if key in boundary_supports and set(key)<=ids)
        body=re.sub(SECTION.format(name="SubModelPartNodes"),lambda b:b[1]+''.join(f"{i}\n" for i in sorted(ids))+b[3],body,flags=re.M|re.S)
        replacements[m.start()]=(m.end(),m[1]+body+m[3])

    for name in ["ElementalData","ConditionalData"]:
        entity="Elements" if name=="ElementalData" else "Conditions"
        for m in blocks(text,name):
            body=''.join(f"{child} "+' '.join(row[1:])+'\n' for row in data_rows(m[2]) for child in maps[entity][int(row[0])])
            replacements[m.start()]=(m.end(),m[1]+body+m[3])
    for m in blocks(text,"NodalData"):
        variable=m[1].split('Begin NodalData',1)[1].split('//')[0].strip()
        body=m[2]
        if not variable.startswith(("POINT_LOAD","POINT_MOMENT")):
            entries={int(row[0]):row[1:] for row in data_rows(body)}
            for ident,support in interpolation.items():
                if all(n in entries for n in support):
                    source=[entries[n] for n in support]
                    # Scalar nodal fields and component DOFs used by these inputs.
                    if all(len(v)==2 for v in source):
                        fixed=int(all(int(v[0]) for v in source) and tuple(support) in boundary_supports)
                        value=sum(float(v[1]) for v in source)/len(source)
                        body+=f"{ident} {fixed} {value:.16g}\n"
                    else:
                        raise ValueError(f"Vector nodal field {variable} requires an explicit transfer rule")
        replacements[m.start()]=(m.end(),m[1]+body+m[3])
    for start,(end,content) in sorted(replacements.items(),reverse=True):
        text=text[:start]+content+text[end:]
    return text


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("input",type=Path);parser.add_argument("output",type=Path)
    parser.add_argument("--geometry",choices=["surface","plane","line","volume_tet","volume_hex"],required=True)
    parser.add_argument("--levels",type=int,required=True)
    args=parser.parse_args();text=args.input.read_text()
    for _ in range(args.levels):
        text=refine(text,args.geometry)
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(text)
    print(json.dumps({"output":str(args.output),"levels":args.levels,**totals(text)}))
