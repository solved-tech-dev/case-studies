/*! \file    LinearSystem.cpp
 *  \brief   Contains Internal Matrix structure, ptr to external linearsolver and
 *interface \author  Shizhe Li \date    Oct/01/2021
 *
 *-----------------------------------------------------------------------------------
 *  Copyright (C) 2021--present by the OpenCAEPoro team. All rights reserved.
 *  Released under the terms of the GNU Lesser General Public License 3.0 or later.
 *-----------------------------------------------------------------------------------
 */

#include "LinearSystem.hpp"
#include "UtilTiming.hpp"
#include "SolverTiming.hpp"
#ifdef OCP_USE_LINGLONGAMG
#include "LinglongAMGSolver.hpp"
#endif

#ifdef WITH_XIANZHIKRYLOV
#include "XianzhiKrylovSolver.hpp"
#endif

#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <sstream>

void LinearSystem::AllocateRowMem(const OCP_USI& dimMax, const USI& nb)
{
    blockSize = nb * nb;
    blockDim  = nb;
    dim       = 0;
    maxDim    = dimMax;
    rowCapacity.resize(maxDim);
    colId.resize(maxDim);
    val.resize(maxDim);
    b.resize(maxDim * blockDim);
    u.resize(maxDim * blockDim);
}

void LinearSystem::AllocateColMem(const vector<USI>&            bulk2bulk,
                                  const vector<vector<OCP_USI>> well2bulk)
{
    // Bulk to Bulk
    const OCP_USI bulkNum = bulk2bulk.size();
    for (OCP_USI n = 0; n < bulkNum; n++) {
        rowCapacity[n] = bulk2bulk[n];
    }

    // Bulk to Well
    const OCP_USI wellNum    = well2bulk.size();
    USI           maxPerfNum = 0;
    for (auto& w : well2bulk) {
        for (auto& p : w) rowCapacity[p]++;
        if (maxPerfNum < w.size()) {
            maxPerfNum = w.size();
        }
    }

    // If Reinjection is considered, then more memory is needed
    // Well to Bulk
    for (OCP_USI w = bulkNum; w < bulkNum + wellNum; w++) {
        rowCapacity[w] += (maxPerfNum + 1);
    }

    for (OCP_USI n = 0; n < maxDim; n++) {
        colId[n].reserve(rowCapacity[n]);
        val[n].reserve(rowCapacity[n] * blockSize);
    }
}

void LinearSystem::ClearData()
{
    for (OCP_USI i = 0; i < maxDim; i++) {
        colId[i].clear(); // actually, only parts of bulks needs to be clear
        val[i].clear();
    }
    // diagPtr.assign(maxDim, 0);
    fill(b.begin(), b.end(), 0.0);
    dim = 0;
    // In fact, for linear system the current solution is a good initial solution for
    // next step, so u will not be set to zero. u.assign(maxDim, 0);
}

void LinearSystem::AssembleRhsAccumulate(const vector<OCP_DBL>& rhs)
{
    OCP_USI nrow = dim * blockDim;
    for (OCP_USI i = 0; i < nrow; i++) {
        b[i] += rhs[i];
    }
}

void LinearSystem::AssembleRhsCopy(const vector<OCP_DBL>& rhs)
{
    Dcopy(dim * blockDim, &b[0], &rhs[0]);
}

void LinearSystem::OutputLinearSystem(const string& fileA, const string& fileb) const
{
    string FileA = solveDir + fileA;
    string Fileb = solveDir + fileb;

    // out A
    // csr or bsr
    ofstream outA(FileA);
    if (!outA.is_open()) cout << "Can not open " << FileA << endl;
    outA << dim << "\n";
    if (blockDim != 1) {
        outA << blockDim << "\n";
    }
    // IA
    OCP_USI rowId = 1;
    for (OCP_USI i = 0; i < dim; i++) {
        outA << rowId << "\n";
        rowId += colId[i].size();
    }
    outA << rowId << "\n";
    // JA
    USI rowSize = 0;
    for (OCP_USI i = 0; i < dim; i++) {
        rowSize = colId[i].size();
        for (USI j = 0; j < rowSize; j++) {
            outA << colId[i][j] + 1 << "\n";
        }
    }
    // val
    for (OCP_USI i = 0; i < dim; i++) {
        rowSize = val[i].size();
        for (USI j = 0; j < rowSize; j++) {
            outA << val[i][j] << "\n";
        }
    }
    outA.close();

    // out b
    OCP_USI  nRow = dim * blockDim;
    ofstream outb(Fileb);
    if (!outb.is_open()) cout << "Can not open " << Fileb << endl;
    outb << dim << "\n";
    for (OCP_USI i = 0; i < nRow; i++) {
        outb << b[i] << "\n";
    }
}

void LinearSystem::OutputSolution(const string& fileU) const
{
    string   FileU = solveDir + fileU;
    ofstream outu(FileU);
    if (!outu.is_open()) cout << "Can not open " << FileU << endl;
    outu << dim << "\n";
    OCP_USI nrow = dim * blockDim;
    for (OCP_USI i = 0; i < nrow; i++) outu << u[i] << "\n";
    outu.close();
}

void LinearSystem::CheckEquation() const
{
    // check A
    for (OCP_USI n = 0; n < dim; n++) {
        for (auto v : val[n]) {
            if (!isfinite(v)) {
                OCP_ABORT("NAN or INF in MAT");
            }
        }
    }
    // check b
    OCP_USI len = dim * blockDim;
    for (OCP_USI n = 0; n < len; n++) {
        if (!isfinite(b[n])) {
            OCP_ABORT("NAN or INF in rhs");
        }
    }
}

void LinearSystem::CheckSolution() const
{
    OCP_USI len = dim * blockDim;
    for (OCP_USI n = 0; n < len; n++) {
        if (!isfinite(u[n])) {
            OCP_ABORT("NAN or INF in u");
        }
    }
}

/// Setup LinearSolver
void LinearSystem::SetupLinearSolver(const USI&    i,
                                     const string& dir,
                                     const string& file)
{
    solveDir = dir;
    const char* verify = std::getenv("OCP_VERIFY_LINEAR_SOLVE");
    verifyLinearSolve = verify && string(verify) == "1";
    enforceBsrIluTolerance = std::getenv("OCP_FIM_STRICT_BSR_ILU0") != nullptr;
    if (enforceBsrIluTolerance && blockDim != 3)
        OCP_ABORT("The strict block ILU(0) comparison requires BSR3");
    verifyLinearSolve = verifyLinearSolve || enforceBsrIluTolerance;
    const char* selected = std::getenv("OCP_LINEAR_SOLVER");
    const string backend = selected && *selected ? selected : "fasp";
    if (backend == "xianzhikrylov" || backend == "xianzhikrylov_cpr") {
#ifdef WITH_XIANZHIKRYLOV
        if (blockDim != 3 && blockDim != 4) {
            OCP_ABORT("XianzhiKrylov requires a BSR3 or BSR4 linear system");
        }
        const char* config = std::getenv("OCP_XIANZHIKRYLOV_CONFIG");
        if (!config || !*config) OCP_ABORT("Set OCP_XIANZHIKRYLOV_CONFIG to a solver JSON file");
        const bool cpr = backend == "xianzhikrylov_cpr";
        if (cpr && blockDim != 3) OCP_ABORT("XianzhiKrylov CPR requires BSR3");
        LS = std::make_unique<XianzhiKrylovSolver>(verifyLinearSolve, cpr);
        if (cpr) {
            const char* pressure=std::getenv("OCP_CPR_AMG_BACKEND");
            cout << "CPR stages: " << (pressure?pressure:"linglongamg") << " pressure AMG and XianzhiKrylov block ILU(0)" << endl;
        }
        LS->SetupParam(dir, config);
        cout << "Linear solver: XianzhiKrylov BSR" << blockDim << " CUDA."
             << " LSiter is unavailable through the SDK status API;"
             << " OCP_VERIFY_LINEAR_SOLVE=1 prints actual solver iterations." << endl;
#else
        OCP_ABORT("XianzhiKrylov requires a build with USE_XIANZHIKRYLOV=ON");
#endif
    } else if (backend == "linglongamg") {
#ifdef OCP_USE_LINGLONGAMG
        if (blockDim != 1) OCP_ABORT("LinglongAMG scalar backend requires IMPEC; use xianzhikrylov_cpr for FIM");
        LS = std::make_unique<LinglongAMGSolver>();
        LS->SetupParam(dir, file);
#else
        OCP_ABORT("Build with OCP_USE_LINGLONGAMG=ON");
#endif
    } else if (backend == "fasp") {
        switch (i) {
            case SCALARFASP:
                LS = std::make_unique<ScalarFaspSolver>();
                break;
            case VECTORFASP:
                LS = std::make_unique<VectorFaspSolver>();
                break;
            default:
                OCP_ABORT("Wrong Linear Solver type!");
        }
        LS->SetupParam(dir, file);
    } else {
        OCP_ABORT("Unknown OCP_LINEAR_SOLVER: " + backend);
    }
    LS->Allocate(rowCapacity, maxDim, blockDim);
}

void LinearSystem::AssembleMatLinearSolver()
{
    if (ocp_timing::Enabled()) {
        std::size_t nnz = 0;
        for (OCP_USI row = 0; row < dim; ++row) nnz += colId[row].size();
        std::printf("OCP_LINEAR_BEGIN rows=%llu block_size=%u blocks=%zu before_linear_s=%.9f\n",
                    static_cast<unsigned long long>(dim), blockDim, nnz,
                    ocp_timing::Seconds(ocp_timing::Origin()));
        std::fflush(stdout);
    }
    LS->AssembleMat(colId, val, dim, blockDim, b, u);
}

OCP_INT LinearSystem::Solve()
{
    lastResidualCheckSeconds = 0.0;
    const OCP_INT result = LS->Solve();
    if (result == OCP_LINEAR_STEP_REJECTED) return result;
    if (verifyLinearSolve) {
        GetWallTime audit;
        audit.Start();
        long double residualSquared = 0;
        long double rhsSquared = 0;
        for (OCP_USI row = 0; row < dim; ++row) {
            for (USI i = 0; i < blockDim; ++i) {
                const long double rhs = b[row * blockDim + i];
                long double residual = rhs;
                for (std::size_t k = 0; k < colId[row].size(); ++k) {
                    const OCP_USI column = colId[row][k];
                    for (USI j = 0; j < blockDim; ++j) {
                        residual -= static_cast<long double>(
                            val[row][k * blockSize + i * blockDim + j]) *
                            u[column * blockDim + j];
                    }
                }
                residualSquared += residual * residual;
                rhsSquared += rhs * rhs;
            }
        }
        const long double residual = std::sqrt(residualSquared);
        const long double rhsNorm = std::sqrt(rhsSquared);
        const long double relative = rhsNorm > 0 ? residual / rhsNorm : residual;
        std::ostringstream line;
        line << std::scientific << std::setprecision(12)
             << "OCP_LINEAR_CHECK rows=" << dim * blockDim << " block_size=" << blockDim
             << " return_code=" << result
             << " norm_b=" << rhsNorm << " norm_r=" << residual
             << " relative_l2=" << relative;
        cout << line.str() << '\n';
        lastResidualCheckSeconds = audit.Stop() / 1000;
        if (enforceBsrIluTolerance) {
            if (result < 0 && result != ERROR_SOLVER_MAXIT && result != ERROR_SOLVER_STAG)
                OCP_ABORT("FASP BSR3 returned error " + to_string(result));
            if (!std::isfinite(relative) || relative > 1e-3L || result == ERROR_SOLVER_STAG)
                return OCP_LINEAR_STEP_REJECTED;
        }
    }
    return result;
}

/*----------------------------------------------------------------------------*/
/*  Brief Change History of This File                                         */
/*----------------------------------------------------------------------------*/
/*  Author              Date             Actions                              */
/*----------------------------------------------------------------------------*/
/*  Shizhe Li           Oct/01/2021      Create file                          */
/*  Shizhe Li           Nov/22/2021      renamed to LinearSystem              */
/*----------------------------------------------------------------------------*/
