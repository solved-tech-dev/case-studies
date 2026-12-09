#!/usr/bin/env python3
"""Validate complete paired runs, original-system residuals and final fields."""
import argparse
import json
import math
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('runs',type=Path,help='Contains <case>/<route>/status.json')
parser.add_argument('--mesh-mode',choices=['coarse','refined'],default='refined')
parser.add_argument('--field-tolerance',type=float,default=2e-6)
args = parser.parse_args()
def read(path):return json.loads(path.read_text())
summary = []
for folder in sorted((ROOT/'examples').iterdir()):
    if not (folder/'case.json').is_file():continue
    case = read(folder/'case.json');states=[];requests=[];fields=[]
    for route in ['cpu_gmres_amg','a100_linglong_gmres_amg']:
        path = args.runs/case['id']/route
        state=read(path/'status.json');records=read(path/'solves.json');steps=read(path/'steps.json')
        if state['status']!='PASS' or len(steps)!=case['steps'] or not records:
            raise RuntimeError(f'Incomplete trajectory: {case["id"]}/{route}')
        if state['mesh_mode']!=args.mesh_mode:
            raise RuntimeError(f'Unexpected mesh mode: {path}')
        for request in records:
            residual=request.get('true_relative_residual')
            if request['status']!='PASS' or residual is None or not math.isfinite(residual) or residual>1e-8:
                raise RuntimeError(f'Original-system residual failed: {path}, request {request["request"]}')
        for key in ['setup_s','solve_s','full_s']:
            if not math.isclose(sum(r[key] for r in records),state[key],abs_tol=1e-12,rel_tol=1e-12):
                raise RuntimeError(f'Cumulative timer mismatch: {path}/{key}')
        if not math.isclose(state['full_s'],state['setup_s']+state['solve_s'],abs_tol=1e-12):
            raise RuntimeError(f'Full is not Setup+Solve: {path}')
        if args.mesh_mode=='refined':
            expected=read(ROOT/'examples/common/mesh-manifest.json')[case['mesh']]['nodes']
            if max(r['rows'] for r in records)!=expected:
                raise RuntimeError(f'Unexpected assembled matrix size: {path}')
        field=np.load(path/'final_fields'/(case['model_part']+'.npz'))
        if not np.isfinite(field['TEMPERATURE']).all():raise RuntimeError(f'Nonfinite temperature: {path}')
        states.append(state);requests.append(records);fields.append(field)
    if states[0]['mesh_sha256']!=states[1]['mesh_sha256'] or states[0]['input_sha256']!=states[1]['input_sha256']:
        raise RuntimeError(f'Paired inputs differ: {case["id"]}')
    if not np.array_equal(fields[0]['node_ids'],fields[1]['node_ids']):
        raise RuntimeError(f'Node IDs differ: {case["id"]}')
    a,b=fields[0]['TEMPERATURE'],fields[1]['TEMPERATURE'];scale=np.linalg.norm(a)
    difference=float(np.linalg.norm(a-b)/(scale if scale else 1.))
    if difference>args.field_tolerance:raise RuntimeError(f'Final temperature differs: {case["id"]}: {difference}')
    summary.append({'case':case['id'],'status':'PASS','steps':case['steps'],
        'requests':[len(r) for r in requests],
        'max_true_relative_residual':[max(r['true_relative_residual'] for r in records) for records in requests],
        'temperature_relative_l2_difference':difference})
result={'status':'PASS','mesh_mode':args.mesh_mode,'field_tolerance':args.field_tolerance,'cases':summary}
(args.runs/'verification.json').write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n')
print(json.dumps(result,ensure_ascii=False,indent=2))
