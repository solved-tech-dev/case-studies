/*! \file    Solver.cpp
 *  \brief   Solver class definition
 *  \author  Shizhe Li
 *  \date    Oct/21/2021
 *
 *-----------------------------------------------------------------------------------
 *  Copyright (C) 2021--present by the OpenCAEPoro team. All rights reserved.
 *  Released under the terms of the GNU Lesser General Public License 3.0 or later.
 *-----------------------------------------------------------------------------------
 */

// OpenCAEPoro header files
#include "Solver.hpp"
#include <cstdio>
#include <cstdlib>
#include <fstream>

void Solver::Setup(Reservoir& rs, const OCPControl& ctrl)
{
    OCPModel = ctrl.GetModel();
    switch (OCPModel) {
        case ISOTHERMALMODEL:
            SetupIsoT(rs, ctrl);
            break;
        case THERMALMODEL:
            SetupT(rs, ctrl);
            break;
        default:
            OCP_ABORT("Wrong model type specified!");
            break;
    }
}

void Solver::SetupIsoT(Reservoir& rs, const OCPControl& ctrl)
{
    // Setup static infomation for reservoir
    rs.SetupIsoT();
    IsoTSolver.SetupMethod(rs, ctrl);
}

void Solver::SetupT(Reservoir& rs, const OCPControl& ctrl)
{
    rs.SetupT();
    TSolver.SetupMethod(rs, ctrl);
}

/// Initialize the reservoir setting for different solution methods.
void Solver::InitReservoir(Reservoir& rs) const
{
    switch (OCPModel) {
        case ISOTHERMALMODEL:
            IsoTSolver.InitReservoir(rs);
            break;
        case THERMALMODEL:
            TSolver.InitReservoir(rs);
            break;
        default:
            OCP_ABORT("Wrong model type specified!");
            break;
    }
}

/// Simulation will go through all time steps and call GoOneStep at each step.
void Solver::RunSimulation(Reservoir& rs, OCPControl& ctrl, OCPOutput& output)
{
    GetWallTime timer;
    timer.Start();
    output.PrintInfoSched(rs, ctrl, timer.Stop());
    USI numTSteps = ctrl.GetNumTSteps();
    const char* checkpoint = std::getenv("OCP_CHECKPOINT");
    if (!checkpoint) checkpoint = std::getenv("OCP_FIM_CHECKPOINT");
    const char* stopSeconds = std::getenv("OCP_SEGMENT_SECONDS");
    if (!stopSeconds) stopSeconds = std::getenv("OCP_FIM_SEGMENT_SECONDS");
    const char* stopStep = std::getenv("OCP_SEGMENT_ACCEPTED_STEPS");
    if (!stopStep) stopStep = std::getenv("OCP_FIM_SEGMENT_ACCEPTED_STEPS");
    const double segmentSeconds = stopSeconds ? std::stod(stopSeconds) : 0;
    const auto segmentSteps = stopStep ? std::stoul(stopStep) : 0;
    const bool audit = std::getenv("OCP_FIM_AUDIT") != nullptr;
    if (checkpoint && (OCPModel != ISOTHERMALMODEL || (ctrl.GetMethod() != FIM && ctrl.GetMethod() != IMPEC) || numTSteps != 2))
        OCP_ABORT("Checkpoint requires isothermal FIM or IMPEC and one schedule interval");
    auto checkpointIO = [&](bool load, double elapsed) {
        GetWallTime ioTimer; ioTimer.Start();
        IsoTSolver.Checkpoint(checkpoint, rs, ctrl, load, elapsed);
        std::printf("OCP_CHECKPOINT_IO action=%s wall_s=%.9f\n", load ? "read" : "save", ioTimer.Stop()/1000);
        std::fflush(stdout);
    };
    double lastCheckpoint = 0;

    for (USI d = 0; d < numTSteps - 1; d++) {
        GetWallTime controlSetup;
        controlSetup.Start();
        rs.ApplyControl(d);
        ctrl.ApplyControl(d, rs);
        if (audit) {
            std::printf("OCP_FIM_SEGMENT_SETUP compute_s=%.9f\n",
                        ctrl.totalSimTime + controlSetup.Stop() / 1000);
            std::fflush(stdout);
        }
        if (checkpoint && std::ifstream(checkpoint).good()) {
            checkpointIO(true, 0);
        }
        const auto startingStep = ctrl.numTstep;
        while (!ctrl.IsCriticalTime(d + 1)) {
            GetWallTime compute;
            compute.Start();
            GoOneStep(rs, ctrl);
            if (audit) {
                std::printf("OCP_FIM_STEP_TIME day=%.17g step=%llu compute_s=%.9f\n",
                            ctrl.GetCurTime(), static_cast<unsigned long long>(ctrl.numTstep),
                            compute.Stop() / 1000);
                std::fflush(stdout);
            }
            output.SetVal(rs, ctrl);
            if (checkpoint) {
                const double elapsed = timer.Stop() / 1000;
                const bool pause = (segmentSeconds > 0 && elapsed >= segmentSeconds) ||
                                   (segmentSteps && ctrl.numTstep - startingStep >= segmentSteps);
                const bool done = ctrl.IsCriticalTime(d + 1);
                if (pause || done || elapsed - lastCheckpoint >= 180) {
                    checkpointIO(false, elapsed);
                    lastCheckpoint = timer.Stop() / 1000;
                }
                if (pause && !done) {
                    ctrl.RecordTotalTime(timer.Stop() / 1000);
                    return;
                }
            }
            if (ctrl.printLevel >= PRINT_ALL) {
                // Print Summary and critical information at every time step
                output.PrintInfo();
            }
        }
        output.PrintInfoSched(rs, ctrl, timer.Stop());
        // rs.allWells.ShowWellStatus(rs.bulk);
    }
    rs.OutInfoFinal();
    ctrl.RecordTotalTime(timer.Stop() / 1000);
}

/// This is one time step of dynamic simulation in an abstract setting.
void Solver::GoOneStep(Reservoir& rs, OCPControl& ctrl)
{

    if (ctrl.printLevel >= PRINT_SOME) {
        cout << "### DEBUG: " << setprecision(3) << fixed << ctrl.GetCurTime()
             << " Days";
        cout << ",  NR: " << ctrl.GetNRiterT() << ",  LS: " << ctrl.GetLSiterT()
             << ",  Last dt: " << ctrl.last_dt << " Days" << endl;
    }

    switch (OCPModel) {
        case ISOTHERMALMODEL:
            GoOneStepIsoT(rs, ctrl);
            break;
        case THERMALMODEL:
            GoOneStepT(rs, ctrl);
            break;
        default:
            OCP_ABORT("Wrong model type specified!");
            break;
    }
}

void Solver::GoOneStepIsoT(Reservoir& rs, OCPControl& ctrl)
{
    // Prepare for time marching
    IsoTSolver.Prepare(rs, ctrl);

    // Time marching with adaptive time stepsize
    while (OCP_TRUE) {
        if (ctrl.GetCurDt() < MIN_TIME_CURSTEP)
            OCP_ABORT("Time stepsize is too small!");
        // Assemble linear system
        IsoTSolver.AssembleMat(rs, ctrl);
        // Solve linear system
        if (!IsoTSolver.SolveLinearSystem(rs, ctrl)) continue;
        if (!IsoTSolver.UpdateProperty(rs, ctrl)) {
            continue;
        }
        if (IsoTSolver.FinishNR(rs, ctrl)) break;
    }

    // Finish current time step
    IsoTSolver.FinishStep(rs, ctrl);
}

void Solver::GoOneStepT(Reservoir& rs, OCPControl& ctrl)
{
    // Prepare for time marching
    TSolver.Prepare(rs, ctrl);

    // Time marching with adaptive time stepsize
    while (OCP_TRUE) {
        if (ctrl.GetCurDt() < MIN_TIME_CURSTEP)
            OCP_ABORT("Time stepsize is too small!");
        // Assemble linear system
        TSolver.AssembleMat(rs, ctrl);
        // Solve linear system
        TSolver.SolveLinearSystem(rs, ctrl);
        if (!TSolver.UpdateProperty(rs, ctrl)) {
            ctrl.ResetIterNRLS();
            continue;
        }
        if (TSolver.FinishNR(rs, ctrl)) break;
    }

    // Finish current time step
    TSolver.FinishStep(rs, ctrl);
}

/*----------------------------------------------------------------------------*/
/*  Brief Change History of This File                                         */
/*----------------------------------------------------------------------------*/
/*  Author              Date             Actions                              */
/*----------------------------------------------------------------------------*/
/*  Shizhe Li           Oct/21/2021      Create file                          */
/*----------------------------------------------------------------------------*/
