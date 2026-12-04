// External LinglongAMG adapter for the serial OpenCAEPoro LinearSolver interface.
#ifndef OCP_LINGLONGAMG_SOLVER_HPP
#define OCP_LINGLONGAMG_SOLVER_HPP

#include "LinearSolver.hpp"

class LinglongAMGSolver final : public LinearSolver
{
public:
    void SetupParam(const string& dir, const string& file) override;
    void InitParam() override;
    void Allocate(const vector<USI>& rowCapacity, const OCP_USI& maxDim,
                  const USI& blockDim) override;
    void AssembleMat(const vector<vector<USI>>& colId,
                     const vector<vector<OCP_DBL>>& val, const OCP_USI& dim,
                     const USI& blockDim, vector<OCP_DBL>& rhs,
                     vector<OCP_DBL>& u) override;
    OCP_INT Solve() override;
    USI GetNumIters() const override { return iterations; }

private:
    string configPath;
    vector<int> rowPtr, columns;
    vector<OCP_DBL> values, rhsValues, initialSolution;
    vector<OCP_DBL>* solutionTarget = nullptr;
    const vector<vector<USI>>* originalColumns = nullptr;
    const vector<vector<OCP_DBL>>* originalValues = nullptr;
    USI iterations = 0;
    bool verify = false;
    bool deviceReported = false;
};

#endif
