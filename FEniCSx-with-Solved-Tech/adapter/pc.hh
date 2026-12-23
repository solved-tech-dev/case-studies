#include <linglongamg.h>
struct PC {
    linglongamg_handle_t ll{};
    linglongamg_csr_t *csr{};
    int setup = 0, calls = 0;
    ~PC() {
        if (ll)
            linglongamg_destroy(ll);
        if (csr)
            linglongamg_csr_destroy(csr);
    }

    // 分析阶段跳过数值构造，每个系统只调用一次 linglongamg_setup。
    static int prepare(void *p, const xianzhikrylov_pc_prepare_args_t *a) {
        auto &c = *static_cast<PC *>(p);
        if (!(a->prepare_flags & XIANZHIKRYLOV_PREPARE_NUMERIC))
            return 0;
        ++c.setup;
        return cudaDeviceSynchronize() || linglongamg_setup(c.ll, c.csr) ||
                       cudaDeviceSynchronize()
                   ? XIANZHIKRYLOV_DEVICE_ERROR
                   : 0;
    }

    // 给定残差 r，执行一个 V 循环，返回近似解 z 供下一步 Krylov 迭代器使用。
    static int apply(void *p, const xianzhikrylov_pc_apply_args_t *a) {
        auto &c = *static_cast<PC *>(p);
        if (a->memory_space != XIANZHIKRYLOV_DEVICE || a->rhs_count != 1 ||
            a->value_type != XIANZHIKRYLOV_FP64)
            return XIANZHIKRYLOV_UNSUPPORTED;
        ++c.calls;
        linglongamg_vec_t b{int(a->length), (double *)a->input_r},
            x{int(a->length), (double *)a->output_z};
        return cudaStreamSynchronize((cudaStream_t)a->stream) ||
                       linglongamg_apply_cycle(c.ll, &b, &x) || cudaDeviceSynchronize()
                   ? XIANZHIKRYLOV_DEVICE_ERROR
                   : 0;
    }
};
