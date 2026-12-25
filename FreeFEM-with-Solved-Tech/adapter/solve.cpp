#include <petscksp.h>
#include <dlfcn.h>
#include <vector>
#include <fstream>
#include <iostream>
#include <cmath>
#include <numeric>
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <type_traits>
#include <climits>
#include <string>
#include <cstdlib>
#include "result.hpp"
using namespace std;
static_assert(is_same<PetscScalar, double>::value && is_same<PetscInt, int>::value,
              "Use PETSc with real doubles and 32-bit indices");
#define C MPI_COMM_WORLD
#define OK(f) PetscCallAbort(C, f)
static int rankid, np;
static double tick() {
  MPI_Barrier(C);
  return MPI_Wtime();
}
using GPU = int (*)(int, int, int *, int *, double *, double *, double *, Row *, const char *);
extern "C" long start(int k) {
  if (k == 0) {
    if (PetscInitializeNoArguments()) std::abort();
    MPI_Comm_rank(C, &rankid);
    MPI_Comm_size(C, &np);
    if (!getenv("GRID") || !getenv("CASE_NAME") || !getenv("MODE") || !getenv("TARGET") ||
        np < 2 || np > atoi(getenv("GRID"))) {
      if (!rankid) cerr << "Use scripts/run-all.sh with 2 <= NP <= GRID" << endl;
      MPI_Abort(C, 70);
    }
    return rankid;
  }
  if (k == 1)
    return np;
  return atoi(getenv("GRID"));
}
// Explicitly prepare reciprocal diagonal so no lazy setup is charged to iterations.
static int prepared = 0, applied = 0;
static double jacobi_seconds = 0;
static PetscErrorCode prepare(PC pc) {
  ++prepared;
  Mat A;
  Vec d;
  PetscCall(PCGetOperators(pc, &A, nullptr));
  PetscCall(PCShellGetContext(pc, &d));
  const double begin = MPI_Wtime();
  PetscCall(MatGetDiagonal(A, d));
  PetscCall(VecReciprocal(d));
  jacobi_seconds = MPI_Wtime() - begin;
  return 0;
}
static PetscErrorCode apply(PC pc, Vec x, Vec y) {
  Vec d;
  PetscCall(PCShellGetContext(pc, &d));
  ++applied;
  return VecPointwiseMult(y, x, d);
}
struct Layout {
  vector<int> counts, offsets;
  int total;
  Layout(int n) : counts(np), offsets(np) {
    MPI_Allgather(&n, 1, MPI_INT, counts.data(), 1, MPI_INT, C);
    partial_sum(counts.begin(), counts.end() - 1, offsets.begin() + 1);
    total = offsets.back() + counts.back();
  }
  template <class T> vector<T> collect(const T *a, MPI_Datatype type) {
    vector<T> result(rankid ? 0 : total);
    MPI_Gatherv(a, counts[rankid], type, result.data(), counts.data(), offsets.data(), type, 0, C);
    return result;
  }
};
static void cpu_pcg(Mat A, Vec rhs, Vec x, Vec d, Row &r) {
  KSP k;
  PC p;
  OK(KSPCreate(C, &k));
  OK(KSPSetOperators(k, A, A));
  OK(KSPSetType(k, KSPCG));
  OK(KSPSetNormType(k, KSP_NORM_UNPRECONDITIONED));
  OK(KSPSetTolerances(k, 1e-10, 0, 1e8, 30000));
  OK(KSPGetPC(k, &p));
  OK(PCSetType(p, PCSHELL));
  OK(PCShellSetContext(p, d));
  OK(PCShellSetSetUp(p, prepare));
  OK(PCShellSetApply(p, apply));
  prepared = applied = 0;
  jacobi_seconds = 0;
  const double t = tick();
  OK(KSPSetUp(k));
  r.full_setup = MPI_Wtime() - t;
  if (prepared != 1 || applied != 0)
    MPI_Abort(C, 97);
  const double startSolve = tick();
  OK(KSPSolve(k, rhs, x));
  r.solve = MPI_Wtime() - startSolve;
  if (prepared != 1 || applied < 1)
    MPI_Abort(C, 98);
  r.setup = jacobi_seconds;
  r.build_calls = prepared;
  r.apply_calls = applied;
  KSPConvergedReason reason;
  KSPGetConvergedReason(k, &reason);
  r.converged = reason > 0;
  KSPGetIterationNumber(k, &r.it);
  KSPDestroy(&k);
}
static constexpr int warmN = 160;
// Separate tiny, well-conditioned tridiagonal problem. No test entries or factors
// are accessible to either initialization path. Both solve with fresh handles.
static void initialize_cpu(Row &out) {
  Mat mat;
  Vec b, x, d;
  OK(MatCreateAIJ(C, PETSC_DECIDE, PETSC_DECIDE, warmN, warmN, 3, nullptr, 2, nullptr, &mat));
  int lo, hi;
  OK(MatGetOwnershipRange(mat, &lo, &hi));
  for (int i = lo; i < hi; i++) {
    for (int j = max(0, i - 1); j <= min(warmN - 1, i + 1); j++)
      OK(MatSetValue(mat, i, j, i == j ? 4. : -1., INSERT_VALUES));
  }
  OK(MatAssemblyBegin(mat, MAT_FINAL_ASSEMBLY));
  OK(MatAssemblyEnd(mat, MAT_FINAL_ASSEMBLY));
  OK(MatCreateVecs(mat, &x, &b));
  OK(VecDuplicate(x, &d));
  OK(VecSet(x, 0));
  OK(VecSet(b, 1));
  cpu_pcg(mat, b, x, d, out);
  if (!out.converged)
    MPI_Abort(C, 95);
  OK(VecDestroy(&b));
  OK(VecDestroy(&d));
  OK(VecDestroy(&x));
  OK(MatDestroy(&mat));
}
static void initialize_gpu(GPU f, const string &cfg, Row &out) {
  vector<int> ptr(1, 0), col;
  vector<double> a, b(warmN, 1), x(warmN, 0);
  for (int i = 0; i < warmN; i++) {
    for (int j = max(0, i - 1); j <= min(warmN - 1, i + 1); j++) {
      col.push_back(j);
      a.push_back(i == j ? 4. : -1.);
    }
    ptr.push_back(col.size());
  }
  if (f(warmN, a.size(), ptr.data(), col.data(), a.data(), b.data(), x.data(), &out, cfg.c_str()))
    MPI_Abort(C, 96);
}
// Apply essential conditions after global assembly so each constrained diagonal is one.
// All of this is part of assembly. Both solvers receive the same constrained matrix.
static void constrain(const string &name, int nn, int N, Mat A, Vec rhs, Vec x, Vec scratch,
                      const vector<int> &dof, const double *boundary) {
  int lo, hi;
  OK(MatGetOwnershipRange(A, &lo, &hi));
  vector<int> fixed;
  if (name == "periodic") {
    const int q = 2 * nn;
    if (q % 4 || N != q * q * q)
      MPI_Abort(C, 72);
    // The exact periodic solution vanishes at (0, 1/4, 0).
    const int pin = (q / 4) * q;
    if (pin >= lo && pin < hi)
      fixed.push_back(pin);
  } else if (name == "plates") {
    const int nz = 2 * nn / 3;
    if (nn % 30 || N != (nn + 1) * (nn + 1) * (nz + 1))
      MPI_Abort(C, 73);
    // Plates span [0.225,0.525]^2 in a box of width 0.75 and height 0.5.
    // Grounded electrode z=[0.17,0.20], upper 2 V electrode z=[0.30,0.33].
    const int left = 3 * nn / 10, right = 7 * nn / 10;
    const int k0 = lround(0.34 * nz), k1 = lround(0.40 * nz);
    const int k2 = lround(0.60 * nz), k3 = lround(0.66 * nz);
    double *lift;
    OK(VecGetArray(x, &lift));
    for (int i = lo; i < hi; ++i) {
      const int iz = i % (nz + 1), xy = i / (nz + 1);
      const int ix = xy / (nn + 1), iy = xy % (nn + 1);
      if (ix < left || ix > right || iy < left || iy > right)
        continue;
      const bool lower = k0 <= iz && iz <= k1, upper = k2 <= iz && iz <= k3;
      if (!lower && !upper)
        continue;
      if (upper)
        lift[i - lo] = 2.;
      if (ix == left || ix == right || iy == left || iy == right || iz == k0 || iz == k1 ||
          iz == k2 || iz == k3)
        fixed.push_back(i);
    }
    OK(VecRestoreArray(x, &lift));
    // Solve for the correction relative to the lift, preserving the original electrode values.
    OK(MatMult(A, x, scratch));
    OK(VecAXPY(rhs, -1., scratch));
    OK(VecSet(x, 0));
  } else {
    // A shared vertex can carry tags from two subdomains. Only its global owner
    // enters the index into the collective symmetric elimination.
    OK(VecSet(scratch, 0.));
    OK(VecSetValues(scratch, dof.size(), dof.data(), boundary, ADD_VALUES));
    OK(VecAssemblyBegin(scratch));
    OK(VecAssemblyEnd(scratch));
    const double *tag;
    OK(VecGetArrayRead(scratch, &tag));
    for (int i = lo; i < hi; ++i)
      if (tag[i - lo] > 0.5)
        fixed.push_back(i);
    OK(VecRestoreArrayRead(scratch, &tag));
  }
  OK(MatZeroRowsColumns(A, fixed.size(), fixed.data(), 1., x, rhs));
}
extern "C" long bench(int nz, long *i, long *j, double *v, int n, double *id, double *b, int N,
                      double *boundary) {
  vector<int> map(n), I(nz), J(nz);
  for (int k = 0; k < n; k++) {
    map[k] = lround(id[k]);
    if (map[k] < 0 || map[k] >= N)
      MPI_Abort(C, 71);
  }
  for (int k = 0; k < nz; k++) {
    if (i[k] < 0 || i[k] >= n || j[k] < 0 || j[k] >= n)
      MPI_Abort(C, 73);
    I[k] = map[i[k]];
    J[k] = map[j[k]];
  }
  Mat A;
  Vec rhs, x, d;
  OK(MatCreate(C, &A));
  OK(MatSetSizes(A, PETSC_DECIDE, PETSC_DECIDE, N, N));
  OK(MatSetType(A, MATAIJ));
  OK(MatSetPreallocationCOO(A, nz, I.data(), J.data()));
  OK(MatSetValuesCOO(A, v, INSERT_VALUES));
  OK(MatCreateVecs(A, &x, &rhs));
  OK(VecDuplicate(x, &d));
  OK(VecSet(rhs, 0));
  OK(VecSetValues(rhs, n, map.data(), b, ADD_VALUES));
  OK(VecAssemblyBegin(rhs));
  OK(VecAssemblyEnd(rhs));
  OK(VecSet(x, 0));
  string name = getenv("CASE_NAME") ? getenv("CASE_NAME") : "";
  constrain(name, atoi(getenv("GRID")), N, A, rhs, x, d, map, boundary);
  int m;
  OK(VecGetLocalSize(x, &m));
  Layout rows(m);
  MatInfo meta;
  OK(MatGetInfo(A, MAT_GLOBAL_SUM, &meta));
  double bn;
  OK(VecNorm(rhs, NORM_2, &bn));
  if (!(bn > 0) || !isfinite(bn))
    MPI_Abort(C, 74);
  Row r{}, warmup{};
  string mode = getenv("MODE");
  const bool gpu = mode == "gpu";
  if (!gpu && mode != "cpu")
    MPI_Abort(C, 69);
  // Reproducibility fingerprint per PETSc ownership range, outside the timed region.
  uint64_t hash = 14695981039346656037ull;
  auto mix = [&](uint64_t v) { hash = (hash ^ v) * 1099511628211ull; };
  auto value = [&](double v) {
    uint64_t bits;
    memcpy(&bits, &v, 8);
    mix(bits);
  };
  int lo, hi;
  OK(MatGetOwnershipRange(A, &lo, &hi));
  const double *rb;
  OK(VecGetArrayRead(rhs, &rb));
  for (int k = lo; k < hi; k++) {
    const int *cols;
    const double *vals;
    int cnt;
    OK(MatGetRow(A, k, &cnt, &cols, &vals));
    mix(k);
    mix(cnt);
    value(rb[k - lo]);
    for (int l = 0; l < cnt; l++) {
      mix(cols[l]);
      value(vals[l]);
    }
    OK(MatRestoreRow(A, k, &cnt, &cols, &vals));
  }
  OK(VecRestoreArrayRead(rhs, &rb));
  vector<uint64_t> hashes(np);
  MPI_Gather(&hash, 1, MPI_UINT64_T, hashes.data(), 1, MPI_UINT64_T, 0, C);
  if (!gpu) {
    initialize_cpu(warmup);
    cpu_pcg(A, rhs, x, d, r);
  } else {
    GPU f = nullptr;
    string config;
    if (!rankid) {
      void *so = dlopen("./work/build/gpu.so", RTLD_NOW);
      if (!so) {
        cerr << dlerror() << endl;
        MPI_Abort(C, 81);
      }
      f = (GPU)dlsym(so, "gpu_solve");
      ifstream is("examples/common/xianzhikrylov.json");
      if (!f || !is)
        MPI_Abort(C, 82);
      config.assign(istreambuf_iterator<char>(is), {});
      initialize_gpu(f, config, warmup);
    }
    // All subsequent runs use a fresh handle, independent of the warm-up.
    MPI_Barrier(C);
    Mat local;
    OK(MatMPIAIJGetLocalMat(A, MAT_INITIAL_MATRIX, &local));
    const int *ia, *ja;
    const double *val, *bb;
    double *xx;
    int nr;
    PetscBool done;
    OK(MatGetRowIJ(local, 0, PETSC_FALSE, PETSC_FALSE, &nr, &ia, &ja, &done));
    if (!done || nr != m)
      MPI_Abort(C, 83);
    OK(MatSeqAIJGetArrayRead(local, &val));
    OK(VecGetArrayRead(rhs, &bb));
    OK(VecGetArray(x, &xx));
    Layout entries(ia[m]);
    vector<int> lens(m);
    for (int l = 0; l < m; l++)
      lens[l] = ia[l + 1] - ia[l];
    auto ptr = rows.collect(lens.data(), MPI_INT);
    auto col = entries.collect(ja, MPI_INT);
    auto a = entries.collect(val, MPI_DOUBLE);
    auto B = rows.collect(bb, MPI_DOUBLE);
    vector<double> X(rankid ? 0 : N);
    if (!rankid) {
      ptr.insert(ptr.begin(), 0);
      partial_sum(ptr.begin(), ptr.end(), ptr.begin());
      if (f(N, entries.total, ptr.data(), col.data(), a.data(), B.data(), X.data(), &r,
            config.c_str()))
        MPI_Abort(C, 84);
    }
    MPI_Scatterv(X.data(), rows.counts.data(), rows.offsets.data(), MPI_DOUBLE, xx, m, MPI_DOUBLE,
                 0, C);
    OK(VecRestoreArray(x, &xx));
    OK(VecRestoreArrayRead(rhs, &bb));
    OK(MatSeqAIJRestoreArrayRead(local, &val));
    OK(MatRestoreRowIJ(local, 0, PETSC_FALSE, PETSC_FALSE, &nr, &ia, &ja, &done));
    OK(MatDestroy(&local));
  }
  OK(MatMult(A, x, d));
  OK(VecAXPY(d, -1, rhs));
  double res;
  OK(VecNorm(d, NORM_2, &res));
  const double *localx;
  OK(VecGetArrayRead(x, &localx));
  auto all = rows.collect(localx, MPI_DOUBLE);
  OK(VecRestoreArrayRead(x, &localx));
  // As in the reference runs, take the rank maximum for each CPU stage.
  if (!gpu) {
    double local[] = {r.full_setup, r.solve};
    double maxima[2];
    MPI_Allreduce(local, maxima, 2, MPI_DOUBLE, MPI_MAX, C);
    r.full_setup = maxima[0];
    r.solve = maxima[1];
    if (r.converged <= 0 || r.build_calls != 1 || r.apply_calls < 1)
      MPI_Abort(C, 85);
  }
  if (!(res / bn < 1e-8))
    MPI_Abort(C, 86);
  if (!rankid) {
    const double prep = gpu ? r.analysis + r.setup : r.full_setup;
    const string path = getenv("TARGET");
    ofstream sol(path + ".bin", ios::binary);
    sol.write(reinterpret_cast<const char *>(all.data()), all.size() * sizeof(double));
    sol.close();
    ofstream fp(path + ".input");
    for (auto h : hashes)
      fp << hex << h << endl;
    fp.close();
    ofstream log(path + ".csv");
    log.precision(17);
    log << "case,backend,grid,ranks,rows,nnz,iterations,preprocessing_s,iteration_s,"
           "full_s,relative_residual,converged,fallback" << endl;
    log << name << "," << mode << "," << getenv("GRID") << "," << np << "," << N << ","
        << (long long)meta.nz_used << "," << r.it << "," << prep << "," << r.solve << ","
        << prep + r.solve << "," << res / bn << "," << r.converged << "," << r.fallback << endl;
    log.close();
    if (!sol || !fp || !log)
      MPI_Abort(C, 87);
  }
  OK(VecDestroy(&x));
  OK(VecDestroy(&d));
  OK(VecDestroy(&rhs));
  OK(MatDestroy(&A));
  return PetscFinalize();
}
