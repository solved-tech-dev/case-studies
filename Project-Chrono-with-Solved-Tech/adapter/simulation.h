#pragma once
#include "chrono/physics/ChSystemSMC.h"
#include "chrono/fea/ChContactSurfaceNodeCloud.h"
#include "chrono/solver/ChDirectSolverLS.h"
#include "chrono/timestepper/ChTimestepperHHT.h"
#include "chrono/fea/ChElementTetraCorot_4.h"
#include "chrono/fea/ChMeshSurface.h"
#include "chrono/physics/ChContactContainer.h"
#include "chrono/physics/ChLoad.h"
#include <iostream>
#include <iomanip>
#include <fstream>
#include <cmath>
#include <string>
#include <algorithm>
using namespace chrono;
using namespace chrono::fea;
#include <filesystem>
#include <stdexcept>

struct Run {
    std::filesystem::path output;
    bool matching;
};
std::shared_ptr<chrono::ChDirectSolverLS> MakeSolver(bool matching);
void shell(const Run& run);
void wheel(const Run& run);
void crank(const Run& run);
struct Count : ChContactContainer::ReportContactCallback {
    int tire = 0;
    bool OnReportContact(const ChVector3d&, const ChVector3d&, const ChMatrix33<>&, double, double, const ChVector3d&, const ChVector3d&, ChContactable* a, ChContactable* b, int)
        override {
        if (dynamic_cast<ChContactNodeXYZ*>(a) || dynamic_cast<ChContactNodeXYZ*>(b))
            ++tire;
        return true;
    }
};
template <class Probe>
void advance(const Run& run, ChSystemSMC& sys, Probe probe, bool tire) {
    auto solver = MakeSolver(run.matching);
    sys.SetNumThreads(1, 1, 1);
    sys.SetSolver(solver);
    solver->LockSparsityPattern(true);
    auto hht = std::dynamic_pointer_cast<ChTimestepperHHT>(sys.GetTimestepper());
    std::ofstream out(run.output, std::ios::binary);
    out.exceptions(std::ios::failbit | std::ios::badbit);
    int contacts = 0;
    for (int step = 1; step <= 3; step++) {
        auto before = solver->GetNumSolveCalls();
        if (!sys.DoStepDynamics(0.001))
            throw std::runtime_error("integration failed");
        if (solver->GetNumSolveCalls() <= before || solver->b().size() != solver->A().rows() || !(solver->b().norm() > 0))
            throw std::runtime_error("no valid linear solve");
        ChState q(sys.GetNumCoordsPosLevel(), &sys);
        ChStateDelta v(sys.GetNumCoordsVelLevel(), &sys);
        q.setConstant(0.);
        v.setConstant(0.);
        double t = 0.;
        sys.StateGather(q, v, t);
        if (!q.allFinite() || !v.allFinite() || std::abs(t - step * 0.001) > 1e-10)
            throw std::runtime_error("incorrect state");
        auto count = std::make_shared<Count>();
        if (tire)
            sys.GetContactContainer()->ReportAllContacts(count);
        contacts += count->tire;
        auto& A = solver->A();
        auto& x = solver->x();
        auto& b = solver->b();
        double residual = (A * x - b).norm() / std::max(b.norm(), 1.e-30);
        std::cout << "STEP " << step << " t=" << t << " n=" << A.rows() << " nnz=" << A.nonZeros() << " q=" << q.size() << " v=" << v.size()
                  << " setups=" << solver->GetNumSetupCalls() << " solves=" << solver->GetNumSolveCalls() << " rel=" << residual << " probe=" << probe()
                  << " contacts=" << sys.GetNumContacts() << " tire=" << count->tire << " iters=" << (hht ? hht->GetNumStepIterations() : 0)
                  << " terminated=" << (hht ? hht->GetNumTerminated() : 0) << std::endl;
        if (!(residual < 1.e-8) || (hht && hht->GetNumTerminated()))
            throw std::runtime_error("step did not pass");
        out.write((char*)q.data(), q.size() * 8);
        out.write((char*)v.data(), v.size() * 8);
    }
    if (tire && !contacts)
        throw std::runtime_error("no wheel contact");
    out.close();
}
