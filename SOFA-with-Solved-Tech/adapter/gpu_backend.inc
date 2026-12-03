#include <cuda_runtime_api.h>
#include <pangulu.h>
static_assert(PANGULU_ABI_VERSION == 2);
#include "sparse.inc"
namespace {
struct DeviceBuffer {
    void *data = nullptr;
    explicit DeviceBuffer(size_t bytes) { status(cudaMalloc(&data, bytes), "cudaMalloc"); }
    ~DeviceBuffer() { if (data) cudaFree(data); }
    void upload(const void *values, size_t bytes) { status(cudaMemcpy(data, values, bytes, cudaMemcpyHostToDevice), "H2D"); }
    void download(void *values, size_t bytes) { status(cudaMemcpy(values, data, bytes, cudaMemcpyDeviceToHost), "D2H"); }
};
struct Context {
    Sparse input;
    DeviceBuffer rhs, sol;
    pangulu_handle_t handle = nullptr;
    pangulu_matrix_t matrix = nullptr;
    pangulu_vector_t b = nullptr, x = nullptr;
    Context(Sparse a, size_t bytes) : input(std::move(a)), rhs(bytes), sol(bytes) {}
    ~Context() {

        if (x) pangulu_vector_destroy(x);
        if (b) pangulu_vector_destroy(b);
        if (matrix) pangulu_matrix_destroy(matrix);
        if (handle) pangulu_destroy(handle);

    }
};

std::unique_ptr<Context> create_context(int n, const std::vector<int64_t>& rp,
                                       const int* ci, const double* a) {

    auto nz = rp.back();

    auto state = std::make_unique<Context>(csr_to_csc(n, nz, rp.data(), ci, a), n*sizeof(double));
    auto &ctx = *state;
    status(pangulu_create(0, &ctx.handle), "PanguLU create");
    status(pangulu_config_set(ctx.handle, PANGULU_REORDERING_METHOD, L0), "PanguLU ordering");
    status(pangulu_config_set(ctx.handle, PANGULU_REUSE_LEVEL, L2), "PanguLU reuse");

    auto &matrix = ctx.input;
    status(pangulu_matrix_create(&ctx.matrix, PANGULU_MATRIX_LAYOUT_CSC, n, n, nz, 1,
                                  matrix.ptr.data(), matrix.col.data(), matrix.values.data(),
                                  PANGULU_R_64I, PANGULU_R_32I, PANGULU_R_64F,
                                  PANGULU_LU, PANGULU_MEMORY_HOST), "PanguLU matrix");
    status(pangulu_multiple_vector_create(&ctx.b, n, 1, n, ctx.rhs.data, PANGULU_R_64F, PANGULU_MEMORY_DEVICE), "PanguLU RHS");
    status(pangulu_multiple_vector_create(&ctx.x, n, 1, n, ctx.sol.data, PANGULU_R_64F, PANGULU_MEMORY_DEVICE), "PanguLU solution");
    status(pangulu_execute(ctx.handle, PANGULU_PHASE_ANALYSIS, ctx.matrix, nullptr, nullptr), "PanguLU analysis");
    status(cudaDeviceSynchronize(), "complete analysis");
    return state;
}
void factor(Context& ctx, bool fresh, const double* values) {
    if (!fresh) ctx.input.refresh(values);
    auto phase = fresh ? PANGULU_PHASE_NUMERIC_FACTORISATION : PANGULU_PHASE_REFACTORISATION;
    status(pangulu_execute(ctx.handle, phase, ctx.matrix, nullptr, nullptr), "PanguLU factorization");
    status(cudaDeviceSynchronize(), "complete factorization");
}
void backsolve(Context& ctx, int n, double* x, const double* b) {
    ctx.rhs.upload(b,n*sizeof(double));
    status(cudaMemset(ctx.sol.data,0,n*sizeof(double)), "reset solution");
    status(pangulu_execute(ctx.handle, PANGULU_PHASE_SOLVE, ctx.matrix, ctx.x, ctx.b), "PanguLU solve");
    status(cudaDeviceSynchronize(), "complete solve");
    ctx.sol.download(x,n*sizeof(double));
}
} // namespace
