#include <cuda_runtime_api.h>
#include <pangulu.h>
#include <omp.h>
#include <type_traits>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using Clock = std::chrono::steady_clock;
void check(int status, const char *what) {
    if (status)
        throw std::runtime_error(std::string(what) + " status=" + std::to_string(status));
}
#define CHECK(call) check((call), #call)

template <class T> std::vector<T> read_array(std::ifstream &in, size_t n) {
    std::vector<T> dst(n);
    in.read(reinterpret_cast<char *>(dst.data()), n * sizeof(T));
    if (!in)
        throw std::runtime_error("truncated system");
    return dst;
}
struct Device {
    void *ptr = nullptr;
    explicit Device(size_t len, const void *src = nullptr) {
        CHECK(cudaMalloc(&ptr, len));
        if (src)
            CHECK(cudaMemcpy(ptr, src, len, cudaMemcpyHostToDevice));
        else
            CHECK(cudaMemset(ptr, 0, len));
    }
    ~Device() {
        if (ptr)
            cudaFree(ptr);
    }
    Device(const Device &) = delete;
};
template <class F> double time_phase(const char *name, F exec) {
    CHECK(cudaDeviceSynchronize());
    auto t = Clock::now();
    CHECK(exec());
    CHECK(cudaDeviceSynchronize());
    double sec = std::chrono::duration<double>(Clock::now() - t).count();
    std::printf("PHASE %s %.9f\n", name, sec);
    return sec;
}

void solve(std::ifstream &in, int n, int64_t nz, const char *output) {
    using T = double;
    auto row = read_array<int64_t>(in, size_t(n) + 1);
    auto col = read_array<int32_t>(in, nz);
    auto a = read_array<T>(in, nz), b = read_array<T>(in, n);
    if (in.peek() != EOF || row.front() != 0 || row.back() != nz)
        throw std::runtime_error("invalid CSR file");
    std::printf("MATRIX n=%d nnz=%lld scalar=%s omp_threads=%d\n", n, (long long)nz, "float64",
                omp_get_max_threads());
    const size_t bytes = size_t(n) * sizeof(T);

    for (int i = 0; i < n; i++) {
        if (row[i] < 0 || row[i + 1] <= row[i] || row[i + 1] > nz || !std::isfinite(b[i]))
            throw std::runtime_error("invalid CSR row or RHS");
        for (int64_t k = row[i]; k < row[i + 1]; k++) {
            if (col[k] < 0 || col[k] >= n || (k > row[i] && col[k - 1] >= col[k]) || !std::isfinite(a[k]))
                throw std::runtime_error("invalid CSR entry");
        }
    }
    CHECK(cudaSetDevice(0));
    cudaDeviceProp dev{};
    CHECK(cudaGetDeviceProperties(&dev, 0));
    std::printf("DEVICE %s\n", dev.name);
    Device rhs(bytes, b.data()), solution(bytes);
    // Convert CSR to CSC before timing, preserving all numerical values.
    std::vector<int64_t> ptr(n + 1, 0);
    for (auto j : col)
        ++ptr.at(size_t(j) + 1);
    std::partial_sum(ptr.begin(), ptr.end(), ptr.begin());
    auto next = ptr;
    std::vector<int32_t> indices(nz);
    std::vector<T> vals(nz);
    for (int i = 0; i < n; ++i)
        for (auto k = row[i]; k < row[i + 1]; ++k) {
            auto dest = next[col[k]]++;
            indices[dest] = i;
            vals[dest] = a[k];
        }

    const auto type = PANGULU_R_64F;
    pangulu_handle_t h{};
    pangulu_matrix_t mat{};
    pangulu_vector_t x{}, r{};
    CHECK(pangulu_create(0, &h));
    CHECK(pangulu_config_set(h, PANGULU_REORDERING_METHOD, L0));
    CHECK(pangulu_reordering_algo_set(h, PANGULU_REORDERING_ALGO_ND));
    CHECK(pangulu_matrix_create(&mat, PANGULU_MATRIX_LAYOUT_CSC, n, n, nz, 1, ptr.data(), indices.data(),
                                vals.data(), PANGULU_R_64I, PANGULU_R_32I, type, PANGULU_LU,
                                PANGULU_MEMORY_HOST));
    CHECK(pangulu_multiple_vector_create(&r, n, 1, n, rhs.ptr, type, PANGULU_MEMORY_DEVICE));
    CHECK(pangulu_multiple_vector_create(&x, n, 1, n, solution.ptr, type, PANGULU_MEMORY_DEVICE));

    std::printf("PanguLU %s ND-L0\n", PANGULU_VERSION_STRING);
    auto run = [&](auto p) {
        return pangulu_execute(h, p, mat, p == PANGULU_PHASE_SOLVE ? x : nullptr,
                               p == PANGULU_PHASE_SOLVE ? r : nullptr);
    };

    double analysis = time_phase("analysis", [&] { return run(PANGULU_PHASE_ANALYSIS); });
    double factor = time_phase("factor", [&] { return run(PANGULU_PHASE_NUMERIC_FACTORISATION); });
    double solve = time_phase("solve", [&] { return run(PANGULU_PHASE_SOLVE); });
    std::vector<T> host(n);
    CHECK(cudaMemcpy(host.data(), solution.ptr, bytes, cudaMemcpyDeviceToHost));
    double r2 = 0, b2 = 0;
#pragma omp parallel for reduction(+ : r2, b2)
    for (int i = 0; i < n; ++i) {
        T res = -b[i];
        for (auto k = row[i]; k < row[i + 1]; ++k)
            res += a[k] * host[col[k]];
        r2 += res * res;
        b2 += b[i] * b[i];
    }
    const double rel = std::sqrt(r2 / b2);
    std::printf("RESULT analysis=%.9f factor=%.9f solve=%.9f total=%.9f residual=%.12e\n", analysis, factor,
                solve, analysis + factor + solve, rel);
    if (!(rel <= 1.e-8) || !(b2 > 0))
        throw std::runtime_error("residual check failed");
    CHECK(pangulu_vector_destroy(x));
    CHECK(pangulu_vector_destroy(r));
    CHECK(pangulu_matrix_destroy(mat));
    CHECK(pangulu_destroy(h));

    std::ofstream out(output, std::ios::binary);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out.write(reinterpret_cast<const char *>(host.data()), bytes);
    out.close();
}
int main(int argc, char **argv) try {
    if (argc != 3)
        throw std::runtime_error("usage: pangulu_solve system.bin solution.bin");
    std::ifstream in(argv[1], std::ios::binary);
    auto h = read_array<int64_t>(in, 3);
    if (h[0] <= 0 || h[0] >= INT32_MAX || h[1] <= 0 || h[1] > INT32_MAX || h[2] != 8)
        throw std::runtime_error("expected a real FP64 Firedrake matrix");
    solve(in, h[0], h[1], argv[2]);
    return 0;
} catch (const std::exception &e) {
    std::fprintf(stderr, "FAIL %s\n", e.what());
    return 1;
}
