// Polychoric correlations and their asymptotic covariance matrix
//
// The bivariate normal CDF (Genz's MVBVU), its density and the density
// derivative are ported from the polychoric correlation routine in the EGAnet
// package (src/polychoric_matrix.c, Copyright 2023 Hudson Golino and
// Alexander P. Christensen, GPL >= 2), which translates Alan Genz's TVPACK
// routine MVBVU (Genz, 2004, Statistics and Computing, 14, 251-260; Genz & Ge;
// Drezner & Wesolowsky, 1990) via the pbivnorm R package.
//
// Differences from the EGAnet routine:
//   - thresholds use R's exact inverse normal CDF (not an approximation)
//   - any number of categories (not capped at 11)
//   - rho is solved by exact Newton steps to full precision
//   - thresholds and the asymptotic covariance of the correlations
//
// Estimation is two-step (Olsson, 1979): thresholds from the marginal
// proportions, then each correlation by maximum likelihood given the
// thresholds. The asymptotic covariance follows Muthen (1984) and
// Joreskog (1994): the influence function of a correlation is its score minus
// the part explained by the estimated thresholds, divided by the information
// (outer products of the scores, i.e., the empirical cell frequencies as weights).

#ifndef _GNU_SOURCE
#define _GNU_SOURCE // RTLD_DEFAULT
#endif
#define USE_FC_LEN_T
#include <math.h>
#include <stdbool.h>
#include <string.h>
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <R_ext/BLAS.h>
#include "polycor.h"
#include "blas_threads.h"
#ifndef FCONE
# define FCONE
#endif

#define GENZ_COR_MAX 0.925
#define GENZ_HK_MIN -160.0
#define TWO_PI 6.283185307179586
#define SQRT_TWO_PI 2.5066282746310002
#define RHO_BOUND 0.99999

// Constants in `genz_bivariate_normal`
// Gauss-Legendre points/weights (positive half only) for N = 6, 12, and 20
static const double GENZ_X6[3] = {-0.9324695142031522, -0.6612093864662647, -0.2386191860831970};
static const double GENZ_W6[3] = {0.1713244923791705, 0.3607615730481384, 0.4679139345726904};
static const double GENZ_X12[6] = {
  -0.9815606342467191, -0.9041172563704750, -0.7699026741943050,
  -0.5873179542866171, -0.3678314989981802, -0.1252334085114692
};
static const double GENZ_W12[6] = {
  0.04717533638651177, 0.1069393259953183, 0.1600783285433464,
  0.2031674267230659, 0.2334925365383547, 0.2491470458134029
};
static const double GENZ_X20[10] = {
  -0.9931285991850949, -0.9639719272779138, -0.9122344282513259,
  -0.8391169718222188, -0.7463319064601508, -0.6360536807265150,
  -0.5108670019508271, -0.3737060887154196, -0.2277858511416451,
  -0.07652652113349733
};
static const double GENZ_W20[10] = {
  0.01761400713915212, 0.04060142980038694, 0.06267204833410906,
  0.08327674157670475, 0.1019301198172404, 0.1181945319615184,
  0.1316886384491766, 0.1420961093183821, 0.1491729864726037,
  0.1527533871307259
};

// Univariate normal CDF
// Implements Genz's `MVPHI` via the standard library's `erfc`: Phi(z) =
// 0.5 * erfc(-z / sqrt(2)). Correct at the +-Inf limits (erfc saturates to
// 0/2 well before overflowing) without a separate early-return, and is
// roughly 3x faster than a from-scratch Chebyshev expansion (e.g.
// Schonfelder, 1978) since it's backed by a tuned libm implementation
static inline double genz_normal_cdf(double z) {

  return 0.5 * erfc(-z * 0.70710678118654752440); // 1 / sqrt(2)

}

// Precomputed, rho-only derived quantities shared by `genz_bivariate_normal`,
// `bivariate_normal_density`, and `bivariate_normal_density_derivative`.
// Within one Newton iteration, rho is fixed while these three functions are
// each called once per corner of a `(cat_X + 1) x (cat_Y + 1)` grid -- so
// building this once per iteration (see `make_rho_context`) avoids
// redoing the same `asin`/`sqrt`/quadrature-rule-selection work at every
// single grid point
struct RhoContext {
  double rho;
  double rho_abs;
  bool near_boundary; // rho_abs >= GENZ_COR_MAX

  // Used when !near_boundary (`genz_bivariate_normal`'s main branch)
  double asr;         // asin(rho)
  const double* nodes;
  const double* weights;
  int points;
  // sin(asr * (+-nodes[i] + 1) / 2) for i in [0, points) -- depend only on
  // rho (via asr) and the fixed node constants, *not* on the grid corner
  // (h1, h2), so precomputing them once per Newton iteration here (instead
  // of recomputing via `sin()` on every `genz_bivariate_normal` call, up to
  // (cat_X + 1) * (cat_Y + 1) times per iteration) removes a large amount
  // of redundant transcendental-function work with no change to the result
  double sn_pos[10];
  double sn_neg[10];

  // Used when near_boundary (`genz_bivariate_normal`'s tail branch)
  bool negative;       // rho < 0
  double as;           // (1 - rho) * (1 + rho)
  double a;             // sqrt(as)
  double a_half;       // a / 2
  // xs/rs terms from the 20-point tail-correction quadrature -- likewise
  // depend only on rho, not on the grid corner, so precomputed once here
  double xs1[10], rs1[10];
  double xs2[10], rs2[10];

  // Used by `bivariate_normal_density(_derivative)`
  double c;            // 1 - rho^2
  double sqrt_c;
  double c2;           // c^2
};

static inline struct RhoContext make_rho_context(double rho) {

  struct RhoContext ctx;
  ctx.rho = rho;
  ctx.rho_abs = fabs(rho);
  ctx.near_boundary = ctx.rho_abs >= GENZ_COR_MAX;

  if(!ctx.near_boundary) {

    ctx.asr = asin(rho);

    // Select Gauss-Legendre rule based on |rho|
    if(ctx.rho_abs < 0.3) {
      ctx.nodes = GENZ_X6; ctx.weights = GENZ_W6; ctx.points = 3;
    } else if(ctx.rho_abs < 0.75) {
      ctx.nodes = GENZ_X12; ctx.weights = GENZ_W12; ctx.points = 6;
    } else {
      ctx.nodes = GENZ_X20; ctx.weights = GENZ_W20; ctx.points = 10;
    }

    // Precompute the (corner-independent) quadrature-node sines once per
    // rho -- see the `sn_pos`/`sn_neg` comment above
    for(int i = 0; i < ctx.points; i++) {
      ctx.sn_pos[i] = sin(ctx.asr * (ctx.nodes[i] + 1) / 2);
      ctx.sn_neg[i] = sin(ctx.asr * (-ctx.nodes[i] + 1) / 2);
    }

  } else {

    ctx.negative = rho < 0.0;
    ctx.as = (1 - rho) * (1 + rho);
    ctx.a = sqrt(ctx.as);
    ctx.a_half = ctx.a / 2;

    // Precompute the (corner-independent) 20-point tail-correction
    // quadrature terms once per rho -- see the `xs1`/`rs1`/`xs2`/`rs2`
    // comment above. Guarded the same way the tail-correction loop in
    // `genz_bivariate_normal` is (`rho_abs < 1.0`)
    if(ctx.rho_abs < 1.0) {
      for(int i = 0; i < 10; i++) {

        double xs = (ctx.a_half * (GENZ_X20[i] + 1)) * (ctx.a_half * (GENZ_X20[i] + 1));
        ctx.xs1[i] = xs;
        ctx.rs1[i] = sqrt(1 - xs);

        xs = ctx.as * (-GENZ_X20[i] + 1) * (-GENZ_X20[i] + 1) / 4;
        ctx.xs2[i] = xs;
        ctx.rs2[i] = sqrt(1 - xs);

      }
    }

  }

  ctx.c = 1 - rho * rho;
  ctx.sqrt_c = sqrt(ctx.c);
  ctx.c2 = ctx.c * ctx.c;

  return ctx;

}

// Bivariate normal CDF
// Implements Genz's `MVBVU` (Genz & Ge's double-precision extension of
// Drezner & Wesolowsky, 1990), which uses a variable-order (6-, 12-, or
// 20-point) Gauss-Legendre rule depending on |rho| and an extended series
// correction for |rho| close to 1, giving higher accuracy than the fixed
// 5-point rule it replaces (Genz, 2004, Statistics and Computing, 14, 251-260)
// Translated from Fortran (TVPACK, `MVBVU`): https://github.com/cran/pbivnorm/blob/master/src/pbivnorm.f
//
// `genz_bivariate_normal(h1, h2, ctx, p1, p2)` returns Phi_2(h1, h2; rho),
// obtained via `MVBVU(-h1, -h2, rho)` and simplified using the identity
// Phi_2(h1, h2; rho) = P(X > -h1, Y > -h2), with `p1 = Phi(h1)` and
// `p2 = Phi(h2)` supplied by the caller (already known exactly from the
// empirical cumulative frequencies) rather than recomputed. `ctx` bundles
// every quantity that depends on rho alone (see `RhoContext`).
// `static inline` (like the density functions below) so the compiler can
// fully inline it at its two call sites in `newton_raphson`/
// `newton_raphson_arcsin`, keeping `ctx`'s fields in registers across the
// grid loop instead of re-reading them through the pointer on every call
static inline double genz_bivariate_normal(double h1, double h2, const struct RhoContext* ctx, double p1, double p2) {

  // Check for infinities
  if(h1 == -INFINITY || h2 == -INFINITY) return(0.0);
  if(h1 == INFINITY) return(p2);
  if(h2 == INFINITY) return(p1);

  double rho = ctx->rho;

  // Obtain h*k
  double hk = h1 * h2;

  // Initialize probability
  double bv = 0.0;

  // Check for correlation lower than maximum
  if(!ctx->near_boundary) {

    // Obtain h12
    double h12 = (h1 * h1 + h2 * h2) / 2;
    double asr = ctx->asr;

    const double* weights = ctx->weights;
    int points = ctx->points;

    // Gauss-Legendre quadrature over the correlation "arc" -- `sn` values
    // are precomputed per-rho in `ctx` (see `make_rho_context`), since they
    // don't depend on this corner's (h1, h2)
    for(int i = 0; i < points; i++) {
      double sn = ctx->sn_pos[i];
      bv += weights[i] * exp((sn * hk - h12) / (1 - sn * sn));
      sn = ctx->sn_neg[i];
      bv += weights[i] * exp((sn * hk - h12) / (1 - sn * sn));
    }

    // Finalize probability
    bv = bv * asr / (2 * TWO_PI) + p1 * p2;

  } else { // At or beyond the maximum correlation (0.925)

    // Local (possibly sign-flipped) versions of h2 and h*k
    double k = h2;
    double hk_local = hk;

    // Reverse sign for negative correlation
    if(ctx->negative) {
      k = -k;
      hk_local = -hk_local;
    }

    // Check for correlation less than 1
    if(ctx->rho_abs < 1.0) {

      // Set up variables
      double as = ctx->as;
      double a = ctx->a;
      double bs = (h1 - k) * (h1 - k);
      double c = (4 - hk_local) / 8;
      double d = (12 - hk_local) / 16;

      // Compute initial probability
      bv = a * exp(-(bs / as + hk_local) / 2) *
        (1 - c * (bs - as) * (1 - d * bs / 5) / 3 + c * d * as * as / 5);

      // Add tail correction
      if(hk_local > GENZ_HK_MIN) {
        double b = sqrt(bs);
        bv -= exp(-hk_local / 2) * SQRT_TWO_PI * genz_normal_cdf(-b / a) * b *
          (1 - c * bs * (1 - d * bs / 5) / 3);
      }

      // Beyond the maximum correlation always uses the 20-point rule.
      // `xs`/`rs` are precomputed per-rho in `ctx` (see `make_rho_context`),
      // since they don't depend on this corner's (h1, h2)
      double a_half = ctx->a_half;
      for(int i = 0; i < 10; i++) {

        double xs = ctx->xs1[i];
        double rs = ctx->rs1[i];
        bv += a_half * GENZ_W20[i] * (
          exp(-bs / (2 * xs) - hk_local / (1 + rs)) / rs -
          exp(-(bs / xs + hk_local) / 2) * (1 + c * xs * (1 + d * xs))
        );

        xs = ctx->xs2[i];
        rs = ctx->rs2[i];
        bv += a_half * GENZ_W20[i] * exp(-(bs / xs + hk_local) / 2) * (
          exp(-hk_local * (1 - rs) / (2 * (1 + rs))) / rs -
          (1 + c * xs * (1 + d * xs))
        );

      }

      bv = -bv / TWO_PI;

    }

    // Adjust for correlation sign
    if(rho > 0) {
      bv += fmin(p1, p2);
    } else {
      bv = -bv + fmax(0.0, p1 + p2 - 1);
    }

  }

  // Return probability
  return bv;

}

// Bivariate normal density (standard, mean 0, variance 1)
// Used for the score (gradient) of the polychoric log-likelihood with
// respect to rho. `ctx->c`/`ctx->sqrt_c` (1 - rho^2 and its square root)
// are precomputed once per iteration rather than once per grid corner
static inline double bivariate_normal_density(const struct RhoContext* ctx, double x, double y) {

  // Density is zero in the limit as either margin goes to infinity
  if(!isfinite(x) || !isfinite(y)) return 0.0;

  // Obtain the quadratic form
  double q = x * x + y * y - 2 * ctx->rho * x * y;

  // Return density
  return exp(-q / (2 * ctx->c)) / (TWO_PI * ctx->sqrt_c);

}

// Derivative of the bivariate normal density with respect to rho
// Used for the exact Hessian in `newton_raphson_arcsin`
static inline double bivariate_normal_density_derivative(const struct RhoContext* ctx, double x, double y) {

  if(!isfinite(x) || !isfinite(y)) return 0.0;

  double rho = ctx->rho;
  double c = ctx->c;

  // Obtain the quadratic form
  double q = x * x + y * y - 2 * rho * x * y;
  double density = exp(-q / (2 * c)) / (TWO_PI * ctx->sqrt_c);

  // d(density)/d(rho) = density * [c * (rho + x * y) - rho * q] / c^2
  return density * (c * (rho + x * y) - rho * q) / ctx->c2;

}


/* ---------------- grid evaluation and the correlation of one pair ---------------- */

typedef struct {
  int Ka, Kb;
  double *bx, *by, *px, *py;   // boundaries (-Inf, thresholds, Inf) and their cumulative probabilities
  double *cdf, *dens, *dder;   // (Ka + 1) x (Kb + 1) grids
  double *w;                   // Ka x Kb cell proportions
  double *wfit;                // proportions used to fit rho (2 x 2 tables with an empty cell are adjusted)
} pair_grid;

static void evaluate_grid(pair_grid *g, double rho)
{
  struct RhoContext ctx = make_rho_context(rho);
  int ld = g->Ka + 1;
  for (int b = 0; b <= g->Kb; b++)
    for (int a = 0; a <= g->Ka; a++) {
      size_t k = a + (size_t) b * ld;
      g->cdf[k] = genz_bivariate_normal(g->bx[a], g->by[b], &ctx, g->px[a], g->py[b]);
      g->dens[k] = bivariate_normal_density(&ctx, g->bx[a], g->by[b]);
      g->dder[k] = bivariate_normal_density_derivative(&ctx, g->bx[a], g->by[b]);
    }
}

// Cell probability and its first two derivatives with respect to rho
static inline void cell_values(const pair_grid *g, int a, int b, double *p, double *dp, double *d2p)
{
  int ld = g->Ka + 1;
  size_t k00 = a + (size_t) b * ld, k10 = k00 + 1, k01 = k00 + ld, k11 = k01 + 1;
  *p = g->cdf[k11] - g->cdf[k10] - g->cdf[k01] + g->cdf[k00];
  *dp = g->dens[k11] - g->dens[k10] - g->dens[k01] + g->dens[k00];
  *d2p = g->dder[k11] - g->dder[k10] - g->dder[k01] + g->dder[k00];
}

// Cell weight times score over probability: w (dp / p) / p (zero for empty cells)
static inline double score_weight(const pair_grid *g, int a, int b)
{
  double w = g->w[a + (size_t) g->Ka * b];
  if (w <= 0.0) return 0.0;
  double p, dp, d2p;
  cell_values(g, a, b, &p, &dp, &d2p);
  if (p < 1e-14) p = 1e-14;
  return w * (dp / p) / p;
}

// Maximum likelihood estimate of rho given the thresholds (exact Newton steps,
// Fisher scoring when the Hessian is not negative, step capped, rho kept in
// (-1, 1))
static double solve_rho(pair_grid *g, double rho)
{
  for (int iter = 0; iter < 100; iter++) {
    evaluate_grid(g, rho);
    double grad = 0.0, hess = 0.0, info = 0.0;
    for (int b = 0; b < g->Kb; b++)
      for (int a = 0; a < g->Ka; a++) {
        double w = g->wfit[a + (size_t) b * g->Ka];
        if (w == 0.0) continue;
        double p, dp, d2p;
        cell_values(g, a, b, &p, &dp, &d2p);
        if (p < 1e-14) p = 1e-14;
        double s = dp / p;
        grad += w * s;
        info += w * s * s;
        hess += w * (d2p / p - s * s);
      }
    if (info <= 0.0) return rho;
    double step = hess < 0.0 ? -grad / hess : grad / info;
    if (step > 0.3) step = 0.3;
    if (step < -0.3) step = -0.3;
    double proposed = rho + step;
    if (proposed > RHO_BOUND) proposed = rho + 0.5 * (RHO_BOUND - rho);
    if (proposed < -RHO_BOUND) proposed = rho + 0.5 * (-RHO_BOUND - rho);
    double change = fabs(proposed - rho);
    rho = proposed;
    if (change < 1e-14 || fabs(grad) < 1e-15) break;
  }
  return rho;
}

/* ---------------- all pairs ---------------- */

void polychoric_estimate(
    const int *x, int n, int p, const int *ncat,
    double *R, double *tau, double *Gamma)
{
  int q = p * (p - 1) / 2, ntau = 0, kmax = 0;
  int *toff = (int *) R_alloc(p + 1, sizeof(int));
  toff[0] = 0;
  for (int j = 0; j < p; j++) {
    if (ncat[j] < 2) error("variable %d has fewer than two categories", j + 1);
    toff[j + 1] = toff[j] + ncat[j] - 1;
    if (ncat[j] > kmax) kmax = ncat[j];
  }
  ntau = toff[p];

  // Thresholds, cumulative probabilities, and the normal density at the thresholds
  double *pi = (double *) R_alloc(ntau > 0 ? ntau : 1, sizeof(double));
  double *phi = (double *) R_alloc(ntau > 0 ? ntau : 1, sizeof(double));
  for (int j = 0; j < p; j++) {
    int K = ncat[j];
    double *cnt = (double *) R_alloc(K, sizeof(double));
    memset(cnt, 0, sizeof(double) * K);
    double nobs = 0.0;
    for (int i = 0; i < n; i++) {
      int v = x[i + (size_t) j * n];
      if (v >= 0) { cnt[v] += 1.0; nobs += 1.0; }
    }
    double cum = 0.0;
    for (int k = 0; k < K - 1; k++) {
      cum += cnt[k];
      pi[toff[j] + k] = cum / nobs;
      tau[toff[j] + k] = qnorm(cum / nobs, 0.0, 1.0, 1, 0);
      phi[toff[j] + k] = dnorm(tau[toff[j] + k], 0.0, 1.0, 0);
    }
  }

  // Workspaces
  size_t grid_size = (size_t) (kmax + 1) * (kmax + 1);
  pair_grid g;
  g.bx = (double *) R_alloc(kmax + 1, sizeof(double)); g.by = (double *) R_alloc(kmax + 1, sizeof(double));
  g.px = (double *) R_alloc(kmax + 1, sizeof(double)); g.py = (double *) R_alloc(kmax + 1, sizeof(double));
  g.cdf = (double *) R_alloc(grid_size, sizeof(double));
  g.dens = (double *) R_alloc(grid_size, sizeof(double));
  g.dder = (double *) R_alloc(grid_size, sizeof(double));
  g.w = (double *) R_alloc((size_t) kmax * kmax, sizeof(double));
  g.wfit = (double *) R_alloc((size_t) kmax * kmax, sizeof(double));
  double *cx = (double *) R_alloc(kmax, sizeof(double)), *cy = (double *) R_alloc(kmax, sizeof(double));
  double *cumx = (double *) R_alloc(kmax + 1, sizeof(double)), *cumy = (double *) R_alloc(kmax + 1, sizeof(double));

  // Per-pair cell tables of the influence function
  size_t *tab_off = NULL; double *tabs = NULL; int *pair_i = NULL, *pair_j = NULL;
  if (Gamma) {
    tab_off = (size_t *) R_alloc(q + 1, sizeof(size_t));
    pair_i = (int *) R_alloc(q > 0 ? q : 1, sizeof(int)); pair_j = (int *) R_alloc(q > 0 ? q : 1, sizeof(int));
    size_t total = 0; int k = 0;
    for (int j = 0; j < p - 1; j++) for (int i = j + 1; i < p; i++) {
      tab_off[k] = total; total += (size_t) ncat[i] * ncat[j]; pair_i[k] = i; pair_j[k] = j; k++;
    }
    tab_off[q] = total;
    tabs = (double *) R_alloc(total > 0 ? total : 1, sizeof(double));
  }

  int pair = 0;
  for (int i = 0; i < p; i++) R[i + (size_t) i * p] = 1.0;
  for (int j = 0; j < p - 1; j++)
    for (int i = j + 1; i < p; i++, pair++) {
      int Ka = ncat[i], Kb = ncat[j];
      g.Ka = Ka; g.Kb = Kb;
      // Joint proportions
      double *w = g.w;
      memset(w, 0, sizeof(double) * (size_t) Ka * Kb);
      int npair = 0;
      for (int r = 0; r < n; r++) {
        int a = x[r + (size_t) i * n], b = x[r + (size_t) j * n];
        if (a < 0 || b < 0) continue;
        w[a + (size_t) Ka * b] += 1.0; npair++;
      }
      if (npair < 2) {
        R[i + (size_t) j * p] = NA_REAL; R[j + (size_t) i * p] = NA_REAL;
        continue;
      }
      double mx = 0.0, my = 0.0, sxx = 0.0, syy = 0.0, sxy = 0.0;
      for (int b = 0; b < Kb; b++) for (int a = 0; a < Ka; a++) {
        double c = w[a + (size_t) Ka * b];
        mx += c * a; my += c * b; sxx += c * a * a; syy += c * b * b; sxy += c * a * b;
      }
      // Table used to fit rho: a 2 x 2 table with exactly one empty cell gets 0.5 added to the
      // empty cell and its diagonal partner and subtracted from the other two (margins are
      // kept), as in lavaan; two empty cells imply a correlation of +-1
      memcpy(g.wfit, w, sizeof(double) * (size_t) Ka * Kb);
      if (Ka == 2 && Kb == 2) {
        int zeros = 0, empty = -1;
        for (int k = 0; k < 4; k++) if (w[k] == 0.0) { zeros++; empty = k; }
        if (zeros == 2)
          error("variables %d and %d have two empty cells in their 2 x 2 table (correlation of +-1)", i + 1, j + 1);
        if (zeros == 1) {
          double add = (empty == 0 || empty == 3) ? 0.5 : -0.5;
          g.wfit[0] += add; g.wfit[3] += add; g.wfit[1] -= add; g.wfit[2] -= add;
        }
      }
      for (size_t k = 0; k < (size_t) Ka * Kb; k++) { w[k] /= npair; g.wfit[k] /= npair; }
      mx /= npair; my /= npair;
      double vx = sxx / npair - mx * mx, vy = syy / npair - my * my;
      double start = (vx > 0 && vy > 0) ? (sxy / npair - mx * my) / sqrt(vx * vy) : 0.0;
      if (start > 0.9) start = 0.9;
      if (start < -0.9) start = -0.9;

      // Boundaries
      g.bx[0] = g.by[0] = -INFINITY; g.px[0] = g.py[0] = 0.0;
      for (int k = 1; k < Ka; k++) { g.bx[k] = tau[toff[i] + k - 1]; g.px[k] = pi[toff[i] + k - 1]; }
      for (int k = 1; k < Kb; k++) { g.by[k] = tau[toff[j] + k - 1]; g.py[k] = pi[toff[j] + k - 1]; }
      g.bx[Ka] = g.by[Kb] = INFINITY; g.px[Ka] = g.py[Kb] = 1.0;

      double rho = solve_rho(&g, start);
      R[i + (size_t) j * p] = rho; R[j + (size_t) i * p] = rho;

      if (!Gamma) continue;

      // Influence function table
      evaluate_grid(&g, rho);
      double sd = sqrt(1.0 - rho * rho);
      double *T = tabs + tab_off[pair];
      double irr = 0.0;
      for (int b = 0; b < Kb; b++) for (int a = 0; a < Ka; a++) {
        double wc = w[a + (size_t) Ka * b], pc, dp, d2p;
        cell_values(&g, a, b, &pc, &dp, &d2p);
        if (pc < 1e-14) pc = 1e-14;
        double s = dp / pc;
        T[a + (size_t) Ka * b] = s;                       // cell score
        if (wc > 0.0) irr += wc * s * s;
      }
      double constant = 0.0;
      for (int k = 0; k < Ka - 1; k++) {                  // thresholds of the row variable
        double t = g.bx[k + 1], sum = 0.0;
        for (int b = 0; b < Kb; b++) {
          double gk = genz_normal_cdf((g.by[b + 1] - rho * t) / sd) - genz_normal_cdf((g.by[b] - rho * t) / sd);
          sum += gk * (score_weight(&g, k, b) - score_weight(&g, k + 1, b));
        }
        cx[k] = sum; constant += sum * pi[toff[i] + k];
      }
      for (int k = 0; k < Kb - 1; k++) {                  // thresholds of the column variable
        double t = g.by[k + 1], sum = 0.0;
        for (int a = 0; a < Ka; a++) {
          double gk = genz_normal_cdf((g.bx[a + 1] - rho * t) / sd) - genz_normal_cdf((g.bx[a] - rho * t) / sd);
          sum += gk * (score_weight(&g, a, k) - score_weight(&g, a, k + 1));
        }
        cy[k] = sum; constant += sum * pi[toff[j] + k];
      }
      // Cumulative sums of the coefficients (indicator that the category is at or below the threshold)
      cumx[Ka - 1] = 0.0; for (int a = Ka - 2; a >= 0; a--) cumx[a] = cumx[a + 1] + cx[a];
      cumy[Kb - 1] = 0.0; for (int b = Kb - 2; b >= 0; b--) cumy[b] = cumy[b + 1] + cy[b];
      // The coefficients above are I_rt / phi(tau): each threshold's influence is
      // (1[x <= k] - pi_k) / phi(tau_k), and the density cancels
      for (int b = 0; b < Kb; b++) for (int a = 0; a < Ka; a++) {
        size_t k = a + (size_t) Ka * b;
        T[k] = (T[k] - cumx[a] - cumy[b] + constant) / irr;
      }
    }

  if (!Gamma) return;

  // Gamma = (1 / n) sum_i IF_i IF_i', accumulated over blocks of cases
  int block = n < 512 ? n : 512;
  double *IF = (double *) R_alloc((size_t) block * (q > 0 ? q : 1), sizeof(double));
  memset(Gamma, 0, sizeof(double) * (size_t) q * q);
  char uplo = 'L', trans = 'T';
  double one = 1.0;
  for (int start = 0; start < n; start += block) {
    int nb = n - start < block ? n - start : block;
    for (int k = 0; k < q; k++) {
      const double *T = tabs + tab_off[k];
      const int *xi = x + (size_t) pair_i[k] * n + start, *xj = x + (size_t) pair_j[k] * n + start;
      int Ka = ncat[pair_i[k]];
      for (int r = 0; r < nb; r++) IF[r + (size_t) k * nb] = T[xi[r] + (size_t) Ka * xj[r]];
    }
    F77_CALL(dsyrk)(&uplo, &trans, &q, &nb, &one, IF, &nb, &one, Gamma, &q FCONE FCONE);
  }
  for (int l = 0; l < q; l++)
    for (int r = l; r < q; r++) {
      double v = Gamma[r + (size_t) l * q] / n;
      Gamma[r + (size_t) l * q] = v; Gamma[l + (size_t) r * q] = v;
    }
}

/* ---------------- R interface ---------------- */

typedef struct { SEXP x, ncat, gamma; } polychoric_args;

static SEXP polychoric_run(void *data)
{
  polychoric_args *a = (polychoric_args *) data;
  int n = Rf_nrows(a->x), p = Rf_ncols(a->x), q = p * (p - 1) / 2;
  int *ncat = INTEGER(a->ncat), ntau = 0;
  for (int j = 0; j < p; j++) ntau += ncat[j] - 1;
  SEXP r_R = PROTECT(Rf_allocMatrix(REALSXP, p, p));
  SEXP r_tau = PROTECT(Rf_allocVector(REALSXP, ntau));
  int want = Rf_asLogical(a->gamma);
  if (want)
    for (size_t k = 0; k < (size_t) n * p; k++)
      if (INTEGER(a->x)[k] < 0) Rf_error("the asymptotic covariance matrix requires complete data");
  SEXP r_G = PROTECT(want ? Rf_allocMatrix(REALSXP, q, q) : Rf_allocVector(REALSXP, 0));
  polychoric_estimate(INTEGER(a->x), n, p, ncat, REAL(r_R), REAL(r_tau), want ? REAL(r_G) : NULL);
  const char *names[] = {"cor", "thresholds", "gamma", ""};
  SEXP out = PROTECT(Rf_mkNamed(VECSXP, names));
  SET_VECTOR_ELT(out, 0, r_R); SET_VECTOR_ELT(out, 1, r_tau); SET_VECTOR_ELT(out, 2, r_G);
  UNPROTECT(4);
  return out;
}

SEXP r_polychoric(SEXP r_x, SEXP r_ncat, SEXP r_gamma)
{
  polychoric_args a = { r_x, r_ncat, r_gamma };
  return with_single_thread(polychoric_run, &a);
}
