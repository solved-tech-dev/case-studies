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
// Authors: Alessandro Tasora, Radu Serban
// =============================================================================
//
// FEA for 3D beams and constraints
//
// =============================================================================

#include "simulation.h"
#include "chrono/fea/ChLinkNodeFrame.h"
#include "chrono/fea/ChElementHexaCorot_8.h"
#include <cmath>

#include "chrono/physics/ChLinkLock.h"
#include "chrono/physics/ChLinkMate.h"
#include "chrono/physics/ChLinkMotorRotationAngle.h"
#include "chrono/physics/ChSystemSMC.h"

#include "chrono/fea/ChBuilderBeam.h"
#include "chrono/fea/ChElementBeamEuler.h"
#include "chrono/fea/ChMesh.h"
using namespace chrono;
using namespace chrono::fea;
void crank(const Run& run) {
    ChSystemSMC sys;
    sys.SetNumThreads(std::min(4, ChOMP::GetNumProcs()), 0, 1);
    sys.SetGravityY();

    double L = 1;
    double H = 0.25;
    double K = 0.05;

    ChVector3d vC(L, 0, 0);
    ChVector3d vB(L, -H, 0);
    ChVector3d vG(L - K, -H, 0);
    ChVector3d vd(0, 0, 0.0001);

    // Create a truss:
    auto body_truss = chrono_types::make_shared<ChBody>();
    body_truss->SetFixed(true);

    sys.AddBody(body_truss);

    // Create body for crank
    auto body_crank = chrono_types::make_shared<ChBody>();

    body_crank->SetPos((vB + vG) * 0.5);
    sys.AddBody(body_crank);

    // Create a motor between the truss and the crank:
    class ChFunctionMyFun : public ChFunction {
      public:
        virtual ChFunctionMyFun* Clone() const override { return new ChFunctionMyFun(); }

        virtual double GetVal(double x) const override {
            if (x > 0.4)
                return CH_PI;
            else
                return -CH_PI * (1.0 - std::cos(CH_PI * x / 0.4)) / 2.0;
        }
    };

    auto motor = chrono_types::make_shared<ChLinkMotorRotationAngle>();
    motor->Initialize(body_truss, body_crank, ChFrame<>(vG));
    motor->SetAngleFunction(chrono_types::make_shared<ChFunctionMyFun>());
    sys.Add(motor);

    // Create a FEM mesh, that is a container for groups
    // of elements and their referenced nodes.
    auto my_mesh = chrono_types::make_shared<ChMesh>();

    // Resolve the rectangular beam cross section with corotational solid elements.
    const int nx = 824;
    const int ny = 80;
    const int nz = 4;
    auto material = chrono_types::make_shared<ChContinuumElastic>();
    material->SetDensity(2700);
    material->SetYoungModulus(73.0e9);
    material->SetPoissonRatio(0.3);
    std::vector<std::shared_ptr<ChNodeFEAxyz>> nodes;
    auto at = [&](int i, int j, int k) { return nodes.at((i * (ny + 1) + j) * (nz + 1) + k); };
    for (int i = 0; i <= nx; ++i) {
        for (int j = 0; j <= ny; ++j) {
            for (int k = 0; k <= nz; ++k) {
                ChVector3d pos(L * i / nx, 0.10 * (double(j) / ny - 0.5), 0.01 * (double(k) / nz - 0.5));
                auto node = chrono_types::make_shared<ChNodeFEAxyz>(pos);
                if (i == 0)
                    node->SetFixed(true);
                my_mesh->AddNode(node);
                nodes.push_back(node);
            }
        }
    }
    for (int i = 0; i < nx; ++i) {
        for (int j = 0; j < ny; ++j) {
            for (int k = 0; k < nz; ++k) {
                auto hex = chrono_types::make_shared<ChElementHexaCorot_8>();
                hex->SetNodes(at(i, j, k), at(i, j, k + 1), at(i + 1, j, k + 1), at(i + 1, j, k), at(i, j + 1, k), at(i, j + 1, k + 1), at(i + 1, j + 1, k + 1),
                              at(i + 1, j + 1, k));
                hex->SetMaterial(material);
                my_mesh->AddElement(hex);
            }
        }
    }
    auto node_tip = at(nx, ny / 2, nz / 2);
    auto node_mid = at(nx / 2, ny / 2, nz / 2);
    std::cout << "SOLID nodes=" << nodes.size() << " hex=" << nx * ny * nz << std::endl;

    // Create the vertical beam (Here use Euler beams, for example).
    auto msection2 = chrono_types::make_shared<ChBeamSectionEulerAdvanced>();

    double hbeam_d = 0.024;
    msection2->SetDensity(2700);
    msection2->SetYoungModulus(73.0e9);
    msection2->SetShearModulusFromPoisson(0.3);
    msection2->SetRayleighDamping(0.000);
    msection2->SetAsCircularSection(hbeam_d);

    ChBuilderBeamEuler builder;
    builder.BuildBeam(my_mesh,               // the mesh where to put the created nodes and elements
                      msection2,             // the ChBeamSectionEuler to use for the ChElementBeamEuler elements
                      3,                     // the number of ChElementBeamEuler to create
                      vC + vd,               // the 'A' point in space (beginning of beam)
                      vB + vd,               // the 'B' point in space (end of beam)
                      ChVector3d(1, 0, 0));  // the 'Y' up direction of the section for the beam
    auto node_top = std::shared_ptr<ChNodeFEAxyzrot>(builder.GetLastBeamNodes().front());
    auto node_down = std::shared_ptr<ChNodeFEAxyzrot>(builder.GetLastBeamNodes().back());

    // Create a constraint between the vertical and horizontal beams:
    auto constr_bb = chrono_types::make_shared<ChLinkNodeFrame>();
    constr_bb->Initialize(node_tip, node_top);
    sys.Add(constr_bb);

    // Create a beam as a crank
    auto msection3 = chrono_types::make_shared<ChBeamSectionEulerAdvanced>();

    double crankbeam_d = 0.048;
    msection3->SetDensity(2700);
    msection3->SetYoungModulus(73.0e9);
    msection3->SetShearModulusFromPoisson(0.3);
    msection3->SetRayleighDamping(0.000);
    msection3->SetAsCircularSection(crankbeam_d);

    builder.BuildBeam(my_mesh,               // the mesh where to put the created nodes and elements
                      msection3,             // the ChBeamSectionEuler to use for the ChElementBeamEuler elements
                      3,                     // the number of ChElementBeamEuler to create
                      vG + vd,               // the 'A' point in space (beginning of beam)
                      vB + vd,               // the 'B' point in space (end of beam)
                      ChVector3d(0, 1, 0));  // the 'Y' up direction of the section for the beam

    auto node_crankG = std::shared_ptr<ChNodeFEAxyzrot>(builder.GetLastBeamNodes().front());
    auto node_crankB = std::shared_ptr<ChNodeFEAxyzrot>(builder.GetLastBeamNodes().back());
    // Create a constraint between the crank beam and body crank:
    auto constr_cbd = chrono_types::make_shared<ChLinkMateFix>();
    constr_cbd->Initialize(node_crankG, body_crank, false, node_crankG->Frame(), node_crankG->Frame());
    sys.Add(constr_cbd);

    // Create a constraint between the vertical beam and the crank beam:
    auto constr_bc = chrono_types::make_shared<ChLinkMateRevolute>();
    constr_bc->Initialize(node_down, node_crankB, false, node_crankB->Frame(), node_crankB->Frame());
    sys.Add(constr_bc);

    //
    // Final touches..
    //

    // We do not want gravity effect on FEA elements in this demo
    my_mesh->SetAutomaticGravity(false);

    // Remember to add the mesh to the system!
    sys.Add(my_mesh);

    sys.SetTimestepperType(ChTimestepper::Type::HHT);
    auto hht = std::dynamic_pointer_cast<ChTimestepperHHT>(sys.GetTimestepper());
    hht->SetStepControl(false);
    hht->SetMaxIters(25);
    hht->SetAbsTolerances(1e-6);
    if (std::getenv("HHT_DEBUG"))
        hht->SetVerbose(true);
    hht->AcceptTerminatedStep(false);
    advance(run, sys, [&]() { return node_mid->GetPos().y(); }, false);
}
