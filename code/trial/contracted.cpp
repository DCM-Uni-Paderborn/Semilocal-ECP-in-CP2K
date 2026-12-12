// Benchmark only. Each OpenMP worker owns its libecpint state. Coordinates
// are relative to the potential centre; sphi already includes normalization.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <libecpint.hpp>
#include <memory>
#include <vector>
using namespace libecpint;
namespace {
struct Term {
  int cart, col;
  double value;
};
struct Shell {
  GaussianShell g;
  std::vector<double> radial;
  std::vector<Term> map;
  Shell(std::array<double, 3> xyz, int l, int n, const double *z,
        std::vector<double> v)
      : g(xyz, l), radial(std::move(v)) {
    for (int p = 0; p < n; p++)
      if (radial[p] != 0.)
        g.addPrim(z[p], radial[p]);
  }
};
struct Work {
  double origin[3] = {};
  std::unique_ptr<ECP> u;
  int L = -1, U = -1;
  std::unique_ptr<ECPIntegral> engine;
  std::vector<std::vector<Shell>> groups;
  std::array<TwoIndex<double>, 9> der;
  TwoIndex<double> h;
};
thread_local Work ctx;
} // namespace
extern "C" void ext_begin_(int *l, int *u) {
  if (ctx.L < *l || ctx.U < *u) {
    ctx.L = std::max(ctx.L, *l);
    ctx.U = std::max(ctx.U, *u);
    ctx.engine = std::make_unique<ECPIntegral>(ctx.L, ctx.U, 1, 1.e-16);
  }
  ctx.groups.clear();
  ctx.u = std::make_unique<ECP>(ctx.origin);
}
extern "C" void ext_pot_(int *l, int *n, int *powers, double *c, double *a) {
  for (int j = 0; j < *n; j++)
    ctx.u->addPrimitive(powers[j], *l, a[j], c[j]);
  if (*n == 0)
    ctx.u->addPrimitive(2, *l, 1., 0.);
}
extern "C" void ext_shell_(int *id, double *r, int *degree, int *n, double *z,
                           int *ncol, int *stride, int *ld, double *phi) {
  const int l = *degree, nc = (l + 1) * (l + 2) / 2;
  ctx.groups.resize(*id);
  auto &shells = ctx.groups.back();
  std::array<double, 3> xyz{-r[0], -r[1], -r[2]};
  std::vector<double> v(*n);
  for (int j = 0; j < *ncol; j++)
    for (int s = 0; s < nc; s++) {
      double pivot = 0.;
      for (int p = 0; p < *n; p++) {
        v[p] = phi[p * (*stride) + s + j * (*ld)];
        if (std::abs(v[p]) > std::abs(pivot))
          pivot = v[p];
      }
      if (!pivot)
        continue;
      // Keep the original primitive scale in the engine for screening.
      for (auto &sh : shells) {
        if (sh.g.am() != l)
          continue;
        int pmax = 0;
        for (int p = 1; p < *n; p++)
          if (std::abs(v[p]) > std::abs(v[pmax]))
            pmax = p;
        if (!sh.radial[pmax])
          continue;
        double scale = pivot / sh.radial[pmax];
        bool match = true;
        for (int p = 0; p < *n; p++)
          if (std::abs(v[p] - scale * sh.radial[p]) > 2.e-14 * std::abs(v[p]))
            match = false;
        if (match) {
          sh.map.push_back({s, j, scale});
          pivot = 0.;
          break;
        }
      }
      if (pivot) {
        shells.emplace_back(xyz, l, *n, z, v);
        shells.back().map.push_back({s, j, 1.});
      }
    }
}
extern "C" void ext_pair_(int *a, int *b, int *nf, int *rows, int *cols,
                          double *v) {
  const int nn = *rows * (*cols);
  std::fill_n(v, nn * (1 + 6 * (*nf)), 0.);
  for (const auto &sa : ctx.groups.at(*a - 1))
    for (const auto &sb : ctx.groups.at(*b - 1)) {
      ctx.engine->compute_shell_pair(*ctx.u, sa.g, sb.g, ctx.h);
      if (*nf)
        ctx.engine->compute_shell_pair_derivative(*ctx.u, sa.g, sb.g, ctx.der);
      for (auto x : sa.map)
        for (auto y : sb.map) {
          const auto fac = x.value * y.value;
          int off = x.col + *rows * y.col;
          v[off] += fac * ctx.h(x.cart, y.cart);
          if (*nf)
            for (int k = 0; k < 6; k++)
              v[off + nn * (k + 1)] += fac * ctx.der[k](x.cart, y.cart);
        }
    }
}
