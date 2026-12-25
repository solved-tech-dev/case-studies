#include <climits>
#include "ff++.hpp"
#include "AFunction_ext.hpp"
extern "C" long start(int);
extern "C" long bench(int, long *, long *, double *, int, double *, double *, int, double *);
static long ffstart(long k) { return start(k); }
static KN<long> *ii, *jj;
static KN<double> *aa;
static long entries(KN<long> *const &i, KN<long> *const &j, KN<double> *const &a) {
  if (i->N() != a->N() || j->N() != a->N() || a->N() <= 0 || a->N() > INT_MAX)
    ExecError("Invalid COO matrix");
  ii = i;
  jj = j;
  aa = a;
  return a->N();
}
static long solveff(KN<double> *const &id, KN<double> *const &b, const long &n,
                    KN<double> *const &boundary) {
  if (!aa || n <= 0 || n > INT_MAX || id->N() <= 0 || id->N() > INT_MAX)
    ExecError("Expected entriesFF followed by a system with 32-bit indices");
  if (id->N() != boundary->N() || id->N() != b->N())
    ExecError("Incompatible local vectors");
  return bench(aa->N(), &(*ii)[0], &(*jj)[0], &(*aa)[0], id->N(), &(*id)[0], &(*b)[0], n,
               &(*boundary)[0]);
}
static void initFF() {
  Global.Add("ffstart", "(", new OneOperator1<long, long>(ffstart));
  Global.Add("entriesFF", "(",
             new OneOperator3_<long, KN<long> *, KN<long> *, KN<double> *>(entries));
  Global.Add("solveFF", "(",
             new OneOperator4_<long, KN<double> *, KN<double> *, long, KN<double> *>(solveff));
}
LOADFUNC(initFF)
