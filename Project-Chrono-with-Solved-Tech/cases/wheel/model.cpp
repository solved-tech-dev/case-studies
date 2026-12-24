// =============================================================================
// PROJECT CHRONO - http://projectchrono.org
//
// Copyright (c) 2014 projectchrono.org
// All rights reserved.
//
// Use of this source code is governed by a BSD-style license that can be found
// in the LICENSE file at the top level of the distribution and at
// http://projectchrono.org/license-chrono.txt.
//
// =============================================================================
// Authors: Alessandro Tasora
// =============================================================================
//
// FEA advanced demo:
//     - loading an Abaqus tetrahedron mesh
//     - using it as a wheel with contacts to ground
//
// =============================================================================

#include "simulation.h"
#include "chrono/physics/ChSystemSMC.h"
#include "chrono/physics/ChBodyEasy.h"
#include "chrono/physics/ChLoaderUV.h"
#include "chrono/physics/ChLoadContainer.h"

#include "chrono/core/ChRandom.h"

#include "chrono/fea/ChMesh.h"
#include "chrono/fea/ChMeshFileLoader.h"
#include "chrono/fea/ChContactSurfaceMesh.h"
#include "chrono/fea/ChContactSurfaceNodeCloud.h"
#include "chrono/fea/ChLinkNodeFrame.h"
#include "chrono/fea/ChTetrahedronFace.h"

using namespace chrono;
using namespace chrono::fea;

void wheel(const Run& run) {
    ChRandom::SetSeed(725);
    double tire_rad = 0.8;
    double tire_vel_z0 = -3;
    ChVector3d tire_center(0, 0.02 + tire_rad, 0.5);
    ChMatrix33<> tire_alignment(QuatFromAngleY(CH_PI));  // create rotated 180 deg on y

    double tire_w0 = tire_vel_z0 / tire_rad;

    // Create a Chrono physical system and set the associated collision system
    ChSystemSMC sys;
    sys.SetNumThreads(std::min(4, ChOMP::GetNumProcs()), 0, 1);
    sys.SetGravityY();
    sys.SetCollisionSystemType(ChCollisionSystem::Type::BULLET);

    // Create the surface material
    auto mysurfmaterial = chrono_types::make_shared<ChContactMaterialSMC>();
    // Preserve the reference run: the blocks use Chrono's default contact material.
    auto mysurfmaterial2 = chrono_types::make_shared<ChContactMaterialSMC>();
    mysurfmaterial->SetYoungModulus(30e4);
    mysurfmaterial->SetFriction(0.3f);
    mysurfmaterial->SetRestitution(0.2f);
    mysurfmaterial->SetAdhesion(0);

    // RIGID BODIES
    // Create some rigid bodies, for instance a floor:
    auto mfloor = chrono_types::make_shared<ChBodyEasyBox>(2, 0.2, 6, 2700, true, true, mysurfmaterial);
    mfloor->SetFixed(true);
    sys.Add(mfloor);
    for (int i = 0; i < 150; ++i) {
        auto mcube = chrono_types::make_shared<ChBodyEasyBox>(0.18, 0.04, 0.18, 2700, true, true, mysurfmaterial2);
        ChQuaternion<> vrot;
        vrot.SetFromAngleY(ChRandom::Get() * CH_2PI);
        mcube->Move(ChCoordsys<>(VNULL, vrot));
        mcube->SetPos(ChVector3d((ChRandom::Get() - 0.5) * 1.4, ChRandom::Get() * 0.2 + 0.05, -ChRandom::Get() * 2.6 + 0.2));
        sys.Add(mcube);
    }

    // FINITE ELEMENT MESH
    // Create a mesh, that is a container for groups
    // of FEA elements and their referenced nodes.
    auto my_mesh = chrono_types::make_shared<ChMesh>();

    // Create a material, that must be assigned to each solid element in the mesh,
    // and set its parameters
    auto mmaterial = chrono_types::make_shared<ChContinuumElastic>();
    mmaterial->SetYoungModulus(0.016e9);  // rubber 0.01e9, steel 200e9
    mmaterial->SetPoissonRatio(0.4);
    mmaterial->SetRayleighDampingBeta(0.004);
    mmaterial->SetDensity(1000);

    // Load an ABAQUS .INP tetrahedron mesh file from disk, defining a tetrahedron mesh.
    // Note that not all features of INP files are supported. Also, quadratic tetrahedrons are promoted to linear.
    // This is much easier than creating all nodes and elements via C++ programming.
    // Ex. you can generate these .INP files using Abaqus or exporting from the SolidWorks simulation tool.

    std::map<std::string, std::vector<std::shared_ptr<ChNodeFEAbase>>> node_sets;

    ChMeshFileLoader::FromAbaqusFile(my_mesh, "build/mesh/wheel2.INP", mmaterial, node_sets, tire_center, tire_alignment);

    // Create the contact surface(s).
    // In this case it is a ChContactSurfaceNodeCloud, so just pass
    // all nodes to it.
    auto mcontactsurf = chrono_types::make_shared<ChContactSurfaceNodeCloud>(mysurfmaterial);
    // Bullet ignores point-point contacts. Filter those pairs in the broad phase
    // while retaining every tire node for point-box contact with the floor and blocks.
    mcontactsurf->DisableSelfCollisions(1);
    mcontactsurf->AddAllNodes(*my_mesh);
    my_mesh->AddContactSurface(mcontactsurf);

    // Apply initial speed and angular speed
    for (unsigned int i = 0; i < my_mesh->GetNumNodes(); ++i) {
        ChVector3d node_pos = std::dynamic_pointer_cast<ChNodeFEAxyz>(my_mesh->GetNode(i))->GetPos();
        ChVector3d tang_vel = Vcross(ChVector3d(tire_w0, 0, 0), node_pos - tire_center);
        std::dynamic_pointer_cast<ChNodeFEAxyz>(my_mesh->GetNode(i))->SetPosDt(ChVector3d(0, 0, tire_vel_z0) + tang_vel);
    }

    // Remember to add the mesh to the system!
    sys.Add(my_mesh);

    // Add a rim
    auto mwheel_rim = chrono_types::make_shared<ChBody>();
    mwheel_rim->SetMass(80);
    mwheel_rim->SetInertiaXX(ChVector3d(60, 60, 60));
    mwheel_rim->SetPos(tire_center);
    mwheel_rim->SetRot(tire_alignment);
    mwheel_rim->SetPosDt(ChVector3d(0, 0, tire_vel_z0));
    mwheel_rim->SetAngVelParent(ChVector3d(tire_w0, 0, 0));
    sys.Add(mwheel_rim);

    // Connect rim and tire using constraints.
    // the BC_RIMTIRE nodeset, in the Abaqus INP file, lists the nodes involved
    auto nodeset_sel = "BC_RIMTIRE";
    for (auto i = 0; i < node_sets.at(nodeset_sel).size(); ++i) {
        auto mlink = chrono_types::make_shared<ChLinkNodeFrame>();
        mlink->Initialize(std::dynamic_pointer_cast<ChNodeFEAxyz>(node_sets[nodeset_sel][i]), mwheel_rim);
        sys.Add(mlink);
    }

    // Create a mesh surface, for applying loads:
    auto mmeshsurf = chrono_types::make_shared<ChMeshSurface>();
    my_mesh->AddMeshSurface(mmeshsurf);

    // Exclude internal faces shared by two tetrahedra in the pressure set.
    std::ifstream boundary("build/mesh/wheel2.faces");
    int element, face_id;
    while (boundary >> element >> face_id) {
        auto tet = std::dynamic_pointer_cast<ChElementTetrahedron>(my_mesh->GetElement(element));
        mmeshsurf->AddFace(chrono_types::make_shared<ChTetrahedronFace>(tet, face_id));
    }
    if (mmeshsurf->GetFaces().size() != (36880))
        throw std::runtime_error("incomplete pressure boundary");

    // Apply load to all surfaces in the mesh surface
    auto mloadcontainer = chrono_types::make_shared<ChLoadContainer>();
    sys.Add(mloadcontainer);

    for (const auto& face : mmeshsurf->GetFaces()) {
        auto face_loader = chrono_types::make_shared<ChLoaderPressure>(face);
        face_loader->SetPressure(10000);  // low pressure... the tire has no ply!
        auto face_load = chrono_types::make_shared<ChLoad>(face_loader);
        mloadcontainer->Add(face_load);
    }

    sys.SetTimestepperType(ChTimestepper::Type::EULER_IMPLICIT_LINEARIZED);
    auto probe = [&]() { return mwheel_rim->GetPos().z(); };
    std::cout << "WHEEL nodes=" << my_mesh->GetNumNodes() << " tet=" << my_mesh->GetNumElements() << " pressure_faces=" << mmeshsurf->GetFaces().size()
              << " rim_nodes=" << node_sets.at("BC_RIMTIRE").size() << std::endl;
    std::cout << "NOTE: This wheel benchmark checks linear solves only. "
                 "Large nodal motion was observed at 3 ms. Validate time integration before physical use.\n";
    advance(run, sys, probe, true);
}
