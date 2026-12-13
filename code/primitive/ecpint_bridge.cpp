// Standalone validation only: intercept the type-2 primitive integral call
// in the unmodified CP2K binary at link time. Preserve its force driver.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <libecpint.hpp>
#include <memory>

extern "C" void __wrap_libgrpp_type2_integrals_(
    double *a, int32_t *la, int32_t *na, double *ca, double *za, double *b,
    int32_t *lb, int32_t *nb, double *cb, double *zb, double *r, int32_t *l,
    int32_t *nt, int32_t *powers, double *coef, double *expnt, double *result) {
  using namespace libecpint;
  static thread_local std::unique_ptr<ECPIntegral> engine;
  static thread_local int maxl = 0, maxu = 0;
  if (!engine || std::max(*la, *lb) > maxl || *l + 1 > maxu) {
    maxl = std::max({*la, *lb, maxl, 3});
    maxu = std::max({*l + 1, maxu, 3});
    engine = std::make_unique<ECPIntegral>(maxl, maxu, 0, 1e-16);
    std::fprintf(stderr, "ECPINT validation engine %d %d\n", maxl, maxu);
  }
  GaussianShell sa(a, *la), sb(b, *lb);
  auto norm = [](double z, int l) {
    return std::pow(2 * z / M_PI, .75) * std::pow(4 * z, .5 * l);
  };
  for (int p = 0; p < *na; p++)
    sa.addPrim(za[p], ca[p] * norm(za[p], *la));
  for (int p = 0; p < *nb; p++)
    sb.addPrim(zb[p], cb[p] * norm(zb[p], *lb));
  ECP u(r);
  for (int j = 0; j < *nt; j++)
    u.addPrimitive(powers[j], *l, expnt[j], coef[j]);
  u.addPrimitive(2, *l + 1, 1., 0.);
  TwoIndex<double> buf;
  engine->compute_shell_pair(u, sa, sb, buf);
  int k = 0;
  for (int i = 0; i < (*la + 1) * (*la + 2) / 2; ++i)
    for (int j = 0; j < (*lb + 1) * (*lb + 2) / 2; ++j)
      result[k++] = buf(i, j);
}
