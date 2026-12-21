#pragma once
#include <bit>
#include <cstdint>
#include <chrono>
#include <cmath>
#include <vector>
#include <fstream>
#include <iomanip>
#include <dlfcn.h>
#include <stdexcept>
#include <cstdlib>
#include <string>
namespace bench
{
using Clock = std::chrono::steady_clock;
inline double now()
{
    return std::chrono::duration<double>(Clock::now().time_since_epoch()).count();
}

// 一个线性系统对应一条记录。数据先暂存于内存，在整个算例结束后写出。
struct Row
{
    std::uint64_t first = 0, nz = 0;
    double rhs = 0;
    int step = 0, n = 0, it = 0, status = -1, route = -1, fallback = 0, calls = -1;
    double dt = 0, analysis = 0, setup = 0, solve = 0, rel = 0, tol = 0;
};
inline Row cur;
inline std::vector<Row> rows;
inline void dump()
{
    std::ofstream o("linear.csv");
    o << "step,dt,n,tol,analysis_s,setup_s,solve_s,iterations,status,true_relative,route,fallback,"
         "amg_calls,stored_entries,rhs_norm,first_system_id\n"
      << std::setprecision(15);
    for (auto r : rows)
        o << r.step << ',' << r.dt << ',' << r.n << ',' << r.tol << ',' << r.analysis << ','
          << r.setup << ',' << r.solve << ',' << r.it << ',' << r.status << ',' << r.rel << ','
          << r.route << ',' << r.fallback << "," << r.calls << "," << r.nz << "," << r.rhs << ","
          << r.first << '\n';
}

// 同一程序通过环境变量选择设备端求解器。没有设置插件时使用原生 ISTL。
using Gpu = int (*)(int, int, int *, int *, double *, double *, double *, Row *);
inline Gpu gpu()
{
    static Gpu f = []() -> Gpu
    {
        auto path = std::getenv("DMX_PLUGIN");
        if (!path)
            return nullptr;
        auto h = dlopen(path, RTLD_NOW | RTLD_LOCAL);
        if (!h)
            throw std::runtime_error(dlerror());
        auto p = (Gpu)dlsym(h, "gpu_solve");
        if (!p)
            throw std::runtime_error(dlerror());
        return p;
    }();
    return f;
}

// 按块内的行、列顺序将 DUNE 稀疏矩阵展开成标量 CSR。转换开销单独排除。
template <class M, class X, class V> void device(M &A, X &x, const V &b, int bs)
{
    int n = A.N() * bs;
    std::vector<int> ia(1, 0), ja;
    std::vector<double> a, r(n), z(n);
    a.reserve(A.nonzeroes() * bs * bs);
    ja.reserve(a.capacity());
    for (auto i = A.begin(); i != A.end(); ++i)
        for (int s = 0; s < bs; s++)
        {
            int k = i.index() * bs + s;
            r[k] = b[i.index()][s];
            z[k] = x[i.index()][s];
            for (auto j = i->begin(); j != i->end(); ++j)
                for (int t = 0; t < bs; t++)
                {
                    ja.push_back(j.index() * bs + t);
                    a.push_back((*j)[s][t]);
                }
            ia.push_back(a.size());
        }
    cur.status = gpu()(n, a.size(), ia.data(), ja.data(), a.data(), r.data(), z.data(), &cur);
    for (int k = 0; k < n; k++)
        x[k / bs][k % bs] = z[k];
}
} // namespace bench
