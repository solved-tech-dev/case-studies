#include "CPRDecoupling.hpp"
#include "FaspSolver.hpp"
#include <algorithm>
#include <cmath>
#include <climits>
#include <cstdio>
namespace ocp_cpr {
void TransformBsr3(const std::vector<int>& cprRows, const std::vector<int>& cprColumns,
                  const std::vector<double>& values, const std::vector<double>& rhs,
                  std::vector<double>& cprMatrix, std::vector<double>& cprRhs,
                  std::vector<double>& cprColumnSums)
{
    cprMatrix.resize(values.size());
    cprRhs.resize((cprRows.size()-1)*3);
    cprColumnSums.resize((cprRows.size()-1)*9);
    const std::size_t n = cprRows.size()-1;
    // Identical ABF/analytical + True-IMPES formulas to the serial CPU path,
    // but all coefficient offsets/products use size_t. Legacy FASPCPR uses
    // int for block*9 and cannot address r4/r5 values even with 64-bit BSR.
    for (std::size_t i = 0; i < n; ++i) {
        double d[9];
        const double* diagonal = nullptr;
        for (int k = cprRows[i]; k < cprRows[i+1]; ++k)
            if (cprColumns[k] == static_cast<int>(i)) diagonal = values.data()+std::size_t(k)*9;
        if (!diagonal) OCP_ABORT("Missing CPR diagonal");
        std::copy_n(diagonal, 9, d);
        fasp_smat_inv(d, 3);
        d[0] = 1; d[1] = -diagonal[1]; d[2] = -diagonal[2];
        for (int k = cprRows[i]; k < cprRows[i+1]; ++k) {
            const std::size_t offset = std::size_t(k)*9;
            fasp_blas_smat_mul_nc3(d, values.data()+offset, cprMatrix.data()+offset);
        }
        fasp_blas_smat_mxv_nc3(d, rhs.data()+i*3, cprRhs.data()+i*3);
    }
    std::fill(cprColumnSums.begin(), cprColumnSums.end(), 0.0);
    // Preserve the CPU reference's accumulation order, including all 9 entries.
    for (std::size_t i = 0; i < n; ++i)
        for (int k = cprRows[i]; k < cprRows[i+1]; ++k) {
            double* sum = cprColumnSums.data()+std::size_t(cprColumns[k])*9;
            const double* a = cprMatrix.data()+std::size_t(k)*9;
            for (int j = 0; j < 9; ++j) sum[j] += a[j];
        }
    for (std::size_t i = 0; i < n; ++i) {
        const double* a = cprColumnSums.data()+i*9;
        double det = a[4]*a[8]-a[5]*a[7];
        if (std::abs(det) < SMALLREAL) det = SMALLREAL;
        const double w0 = (a[2]*a[7]-a[1]*a[8])/det;
        const double w1 = (a[1]*a[5]-a[4]*a[2])/det;
        for (int k = cprRows[i]; k < cprRows[i+1]; ++k) {
            double* block = cprMatrix.data()+std::size_t(k)*9;
            block[0] = block[0]+w0*block[3]+w1*block[6];
            block[1] = block[1]+w0*block[4]+w1*block[7];
            block[2] = block[2]+w0*block[5]+w1*block[8];
        }
        cprRhs[i*3] = cprRhs[i*3]+w0*cprRhs[i*3+1]+w1*cprRhs[i*3+2];
    }
}
void ValidateAgainstLegacy(const std::vector<int>& cprRows, const std::vector<int>& cprColumns,
                  const std::vector<double>& values, const std::vector<double>& rhs,
                  const std::vector<double>& cprMatrix, const std::vector<double>& cprRhs)
{
    const std::size_t n=cprRows.size()-1;
        if (values.size() > std::size_t(INT_MAX)) OCP_ABORT("Legacy validation only supports small systems");
        const int m = static_cast<int>(n), entries = static_cast<int>(cprColumns.size());
        vector<int> rp(n+1), ci(entries), order(n);
        vector<double> scaledValues(values.size()), scaledB(n*3), sums(n*9), weights(n*2), referenceB(n*3);
        dBSRmat source{m,m,entries,3,0,const_cast<double*>(values.data()),const_cast<int*>(cprRows.data()),const_cast<int*>(cprColumns.data())};
        dBSRmat scaled{m,m,entries,3,0,scaledValues.data(),rp.data(),ci.data()};
        dvector b{m*3,const_cast<double*>(rhs.data())}, sb{m*3,scaledB.data()};
        ivector permutation{m,order.data()};
        VectorFaspSolver::Decoupling(&source,&b,&scaled,&sb,&permutation,sums.data(),6);
        dBSRmat reference = fasp_dbsr_timpes_decoupling2(&scaled,sums.data(),weights.data());
        fasp_precond_dbsr_timpes_decoupling2(scaledB.data(),weights.data(),m,3,referenceB.data());
        std::size_t mismatch = 0; double maxDiff = 0;
        for (std::size_t k=0;k<values.size();++k) {
            mismatch += cprMatrix[k] != reference.val[k];
            maxDiff = std::max(maxDiff,std::abs(cprMatrix[k]-reference.val[k]));
        }
        for (std::size_t k=0;k<n*3;++k) mismatch += cprRhs[k] != referenceB[k];
        fasp_dbsr_free(&reference);
        std::printf("OCP_CPR_HOST_AUDIT rows=%zu blocks=%d compared_coefficients=%zu rhs_entries=%zu mismatches=%zu max_coefficient_diff=%.17g\n", n,entries,values.size(),n*3,mismatch,maxDiff);
        if(mismatch) OCP_ABORT("Wide CPR transform differs from original FASPCPR");
}
}
