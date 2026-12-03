#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <omp.h>
namespace {
void require(bool ok, const char *message) {
    if (!ok) throw std::runtime_error(message);
}
void status(int value, const char *phase) {
    if (value) throw std::runtime_error(std::string(phase) + " status=" + std::to_string(value));
}
struct Sparse {
    std::vector<int64_t> ptr;
    std::vector<int32_t> col;
    std::vector<double> values;
    std::vector<int32_t> from_csr;
    void refresh(const double *a) {
        for (size_t i=0; i<values.size(); ++i) {
            values[i] = a[from_csr[i]];
            require(std::isfinite(values[i]), "nonfinite updated coefficient");
        }

    }
};
Sparse csr_to_csc(int n, int64_t nz, const int64_t *rp, const int32_t *ci, const double *a) {
    require(rp[0] == 0 && rp[n] == nz, "invalid CSR endpoints");
    Sparse out;
    out.ptr.assign(n + 1ULL, 0);
    out.col.resize(nz);
    out.values.resize(nz);
    out.from_csr.resize(nz);
    for (int row = 0; row < n; ++row) {
        require(rp[row] >= 0 && rp[row] <= rp[row+1] && rp[row+1] <= nz, "invalid CSR row pointer");
        for (auto k = rp[row]; k < rp[row+1]; ++k) {
            require(ci[k] >= 0 && ci[k] < n && std::isfinite(a[k]), "invalid original coefficient");
            ++out.ptr[ci[k]+1];
        }
    }
    for (int i = 0; i < n; ++i) out.ptr[i+1] += out.ptr[i];
    auto next = out.ptr;
    for (int row = 0; row < n; ++row)
        for (auto k = rp[row]; k < rp[row+1]; ++k) {
            auto pos = next[ci[k]]++;
            out.col[pos] = row;
            out.values[pos] = a[k];
            out.from_csr[pos] = int32_t(k);
        }
    for (int i = 0; i < n; ++i)
        for (auto k = out.ptr[i]+1; k < out.ptr[i+1]; ++k)
            require(out.col[k] > out.col[k-1], "duplicate original coefficient");

    return out;
}
} // namespace
