#pragma once
#include <linglongamg.h>
#include "reuse.hh"
struct PC
{
    linglongamg_handle_t ll{};
    linglongamg_csr_t *csr{};
    bench::Action action = bench::Build;
    int setup = 0, updates = 0, calls = 0, last_status = 0;
    void begin(bench::Action next)
    {
        setup = updates = calls = last_status = 0;
        action = next;
    }
    ~PC()
    {
        if (ll)
            linglongamg_destroy(ll);
        if (csr)
            linglongamg_csr_destroy(csr);
    }

    // XianzhiKrylov requests numeric preparation only for a new matrix
    // or new values. Never silently replace a failed update with a full setup.
    static int prepare(void *p, const xianzhikrylov_pc_prepare_args_t *a)
    {
        auto &c = *static_cast<PC *>(p);
        if (!(a->prepare_flags & XIANZHIKRYLOV_PREPARE_NUMERIC))
            return 0;
        if (c.action == bench::Reuse || c.setup || c.updates)
            return XIANZHIKRYLOV_STATE_ERROR;
        if (cudaDeviceSynchronize())
            return XIANZHIKRYLOV_DEVICE_ERROR;
        if (c.action == bench::Build) {
            ++c.setup;
            c.last_status = linglongamg_setup(c.ll,c.csr);
        } else {
            ++c.updates;
            c.last_status = linglongamg_update_values(c.ll,c.csr);
        }
        return c.last_status || cudaDeviceSynchronize() ? XIANZHIKRYLOV_DEVICE_ERROR : 0;
    }

    // 给定残差 r，执行一个 V 循环，返回近似解 z 供下一步 FGMRES 使用。
    static int apply(void *p, const xianzhikrylov_pc_apply_args_t *a)
    {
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
