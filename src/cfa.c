/*  Written in 2026 by Alexander P. Christensen

To the extent possible under law, the author has dedicated all copyright
and related and neighboring rights to this software to the public domain
worldwide.

Permission to use, copy, modify, and/or distribute this software for any
purpose with or without fee is hereby granted.

THE SOFTWARE IS PROVIDED "AS IS" AND THE AUTHOR DISCLAIMS ALL WARRANTIES
WITH REGARD TO THIS SOFTWARE INCLUDING ALL IMPLIED WARRANTIES OF
MERCHANTABILITY AND FITNESS. IN NO EVENT SHALL THE AUTHOR BE LIABLE FOR
ANY SPECIAL, DIRECT, INDIRECT, OR CONSEQUENTIAL DAMAGES OR ANY DAMAGES
WHATSOEVER RESULTING FROM LOSS OF USE, DATA OR PROFITS, WHETHER IN AN
ACTION OF CONTRACT, NEGLIGENCE OR OTHER TORTIOUS ACTION, ARISING OUT OF OR
IN CONNECTION WITH THE USE OR PERFORMANCE OF THIS SOFTWARE. */

// Confirmatory factor analysis on a covariance matrix
//
// Model: Sigma = Lambda Phi Lambda' + Theta, with each element of Lambda
// (p x m), Phi (m x m, symmetric) and Theta (p x p, symmetric) either fixed
// or a free parameter (no equality constraints).
//
// Fit functions (as defined in lavaan), with s = vech(S), sigma = vech(Sigma):
//   0 ML    log|Sigma| + tr(S Sigma^-1) - log|S| - p
//   1 GLS   1/2 tr[(S^-1 (S - Sigma))^2]
//   2 ULS   (s - sigma)'(s - sigma)
//   3 WLS   (s - sigma)' Gamma^-1 (s - sigma)         Gamma: ADF
//   4 DWLS  (s - sigma)' diag(Gamma)^-1 (s - sigma)   Gamma: normal theory
//   5 DWLS  as 4 with the ADF diagonal
//   6 ULS   as 2, as a weighted least squares problem with unit weights (used for
//           ordinal data, where only the correlations are modeled)
// For ordinal data, S holds the polychoric correlations, Gamma is the asymptotic
// covariance of the correlations (supplied), and only the off-diagonal elements
// of Sigma are modeled (thresholds are saturated, so they drop out of every
// quantity below).
//
// Every fit function is locally a weighted least squares problem with weight
// V (q x q), so standard errors, robust (sandwich) standard errors, and the
// scaled test statistics all follow from V, Delta = d sigma / d theta, and
// Gamma, the asymptotic covariance of s (U = V - V Delta (Delta' V Delta)^-1
// Delta' V; E = (Delta' V Delta)^-1, K = Delta' V Gamma V Delta):
//   standard errors          sqrt(diag(E / N)); robust: sqrt(diag(E K E / N))
//   standard test            T = N F
//   Satorra-Bentler          T df / tr(U Gamma)
//   scaled and shifted       a T + (df - a tr(U Gamma)), a = sqrt(df / tr[(U Gamma)^2])
//   mean and variance adj.   T tr(U Gamma) / tr[(U Gamma)^2], df* = tr(U Gamma)^2 / tr[(U Gamma)^2]
//   Browne residual (NT)     N r' U_NT r
//   Yuan-Bentler (MLR)       T / c, c df = tr(Gamma V_S) - tr(A^-1 K), with the observed
//                            information A (Huber-White standard errors A^-1 K A^-1 / N)
// The robust standard errors for ordinal data replace E^-1 by the observed
// information of the least squares fit function, as lavaan does.
//
// Every derivative d Sigma / d theta_t is c_t (u_t v_t' + v_t u_t'), with u_t
// and v_t columns of the basis V = [I | Lambda | Lambda Phi]. For ML, GLS,
// and ULS the gradient and information then only need inner products among
// the p + 2m basis vectors. The optimizer is damped Gauss-Newton with step
// halving.

#ifndef _GNU_SOURCE
#define _GNU_SOURCE // RTLD_DEFAULT
#endif
#define USE_FC_LEN_T
#include <math.h>
#include <string.h>
#include <R.h>
#include <Rinternals.h>
#include <R_ext/BLAS.h>
#include <R_ext/Lapack.h>
#include "blas_threads.h"
#ifndef FCONE
# define FCONE
#endif

enum { E_ML = 0, E_GLS, E_ULS, E_WLS, E_DWLS_NT, E_DWLS_ADF, E_ULS_W };
enum { SE_STANDARD = 0, SE_ROBUST, SE_ROBUST_NT, SE_ROBUST_OBS, SE_ROBUST_OBS_LS };
enum { TEST_STANDARD = 0, TEST_SB, TEST_SHIFTED, TEST_MEANVAR, TEST_BROWNE, TEST_YB };

typedef struct {
  int p, m, np, nb, q, est, offdiag;
  const double *S;
  const int *lam_idx, *phi_idx, *th_idx;
  const double *lam_val, *phi_val, *th_val;
  int *pu, *pv, *ptype, *pa, *pb;     // parameter descriptors
  double *pc;
  double *Sinv;                       // S^-1
  double *Lam, *Phi, *The, *Sig, *LP; // current model matrices
  double *V, *B, *BV, *GB;            // basis, weight, B V, V' B V
  double *E, *T1, *T2, *Q;            // residual and work matrices
  double *g, *H, *Hc, *delta, *theta_try;
  double logdetS;
  // weighted least squares (WLS, DWLS)
  double *svec, *rvec, *Delta;        // vech(S), residual, Jacobian (q x np)
  double *wd, *wv;                    // weight: dense (q x q) or diagonal (q)
} cfa_ctx;

static void mm(const char *ta, const char *tb, int m, int n, int k, double alpha,
               const double *A, int lda, const double *B, int ldb,
               double beta, double *C, int ldc)
{
  F77_CALL(dgemm)(ta, tb, &m, &n, &k, &alpha, A, &lda, B, &ldb, &beta, C, &ldc FCONE FCONE);
}

// Cholesky factor of a symmetric matrix (lower); returns 0 on success
static int chol(double *A, int n)
{
  int info = 0; char uplo = 'L';
  F77_CALL(dpotrf)(&uplo, &n, A, &n, &info FCONE);
  return info;
}

// Inverse (full symmetric) from a Cholesky factor in A
static void chol_inverse(double *A, int n)
{
  int info = 0; char uplo = 'L';
  F77_CALL(dpotri)(&uplo, &n, A, &n, &info FCONE);
  for (int j = 0; j < n; j++)
    for (int i = j + 1; i < n; i++) A[j + (size_t) i * n] = A[i + (size_t) j * n];
}

// Inverse of a symmetric positive definite matrix (copy); 0 on success
static int sym_inverse(const double *A, double *out, int n)
{
  memcpy(out, A, sizeof(double) * (size_t) n * n);
  if (chol(out, n) != 0) return 1;
  chol_inverse(out, n);
  return 0;
}

static inline size_t vech_index(int i, int j, int p) // i >= j
{
  return (size_t) j * p - (size_t) j * (j - 1) / 2 + (size_t)(i - j);
}

static void vech(const double *A, int p, int offdiag, double *out)
{
  size_t k = 0;
  for (int j = 0; j < p; j++)
    for (int i = offdiag ? j + 1 : j; i < p; i++) out[k++] = A[i + (size_t) j * p];
}

// Fill Lambda, Phi, Theta from fixed values and the parameter vector
static void fill_matrices(cfa_ctx *c, const double *th)
{
  int p = c->p, m = c->m;
  for (size_t k = 0; k < (size_t) p * m; k++)
    c->Lam[k] = c->lam_idx[k] >= 0 ? th[c->lam_idx[k]] : c->lam_val[k];
  for (size_t k = 0; k < (size_t) m * m; k++)
    c->Phi[k] = c->phi_idx[k] >= 0 ? th[c->phi_idx[k]] : c->phi_val[k];
  for (size_t k = 0; k < (size_t) p * p; k++)
    c->The[k] = c->th_idx[k] >= 0 ? th[c->th_idx[k]] : c->th_val[k];
}

// Sigma = Lambda Phi Lambda' + Theta (and LP = Lambda Phi)
static void implied(cfa_ctx *c)
{
  int p = c->p, m = c->m;
  mm("N", "N", p, m, m, 1.0, c->Lam, p, c->Phi, m, 0.0, c->LP, p);
  memcpy(c->Sig, c->The, sizeof(double) * (size_t) p * p);
  mm("N", "T", p, p, m, 1.0, c->LP, p, c->Lam, p, 1.0, c->Sig, p);
}

// Basis V = [I | Lambda | Lambda Phi] (p x nb)
static void build_basis(cfa_ctx *c)
{
  int p = c->p, m = c->m, nb = c->nb;
  double *V = c->V;
  memset(V, 0, sizeof(double) * (size_t) p * nb);
  for (int i = 0; i < p; i++) V[i + (size_t) i * p] = 1.0;
  memcpy(V + (size_t) p * p, c->Lam, sizeof(double) * (size_t) p * m);
  memcpy(V + (size_t) p * (p + m), c->LP, sizeof(double) * (size_t) p * m);
}

// Jacobian of vech(Sigma) with respect to the parameters (q x np)
static void build_delta(cfa_ctx *c, double *Delta)
{
  int p = c->p, np = c->np;
  size_t q = c->q;
  for (int t = 0; t < np; t++) {
    const double *u = c->V + (size_t) c->pu[t] * p, *v = c->V + (size_t) c->pv[t] * p;
    double cc = c->pc[t];
    double *col = Delta + (size_t) t * q;
    size_t k = 0;
    for (int j = 0; j < p; j++)
      for (int i = c->offdiag ? j + 1 : j; i < p; i++) col[k++] = cc * (u[i] * v[j] + v[i] * u[j]);
  }
}

// Weighted quadratic form r' V r
static double weighted_quadratic(const cfa_ctx *c, const double *r)
{
  int q = c->q;
  double f = 0.0;
  if (c->wv) {
    for (int k = 0; k < q; k++) f += c->wv[k] * r[k] * r[k];
  } else {
    double *tmp = (double *) R_alloc(q, sizeof(double));
    char tr = 'N'; int one = 1; double a = 1.0, b = 0.0;
    F77_CALL(dgemv)(&tr, &q, &q, &a, c->wd, &q, r, &one, &b, tmp, &one FCONE);
    for (int k = 0; k < q; k++) f += r[k] * tmp[k];
  }
  return f;
}

// Objective at the current Sigma. For ML, leaves B = Sigma^-1.
// Returns Inf if Sigma is not PD (ML)
static double objective(cfa_ctx *c)
{
  int p = c->p;
  size_t pp = (size_t) p * p;
  if (c->est == E_ML) {
    double *W = c->B;
    memcpy(W, c->Sig, sizeof(double) * pp);
    if (chol(W, p) != 0) return R_PosInf;
    double logdet = 0.0;
    for (int i = 0; i < p; i++) logdet += 2.0 * log(W[i + (size_t) i * p]);
    chol_inverse(W, p);
    double tr = 0.0;
    for (size_t k = 0; k < pp; k++) tr += c->S[k] * W[k];
    return logdet + tr - c->logdetS - p;
  }
  if (c->est == E_GLS) {
    for (size_t k = 0; k < pp; k++) c->E[k] = c->S[k] - c->Sig[k];
    mm("N", "N", p, p, p, 1.0, c->Sinv, p, c->E, p, 0.0, c->T1, p);
    double f = 0.0;
    for (int j = 0; j < p; j++)
      for (int i = 0; i < p; i++) f += c->T1[i + (size_t) j * p] * c->T1[j + (size_t) i * p];
    return 0.5 * f;
  }
  if (c->est == E_ULS) {
    double f = 0.0;
    for (int j = 0; j < p; j++)
      for (int i = j; i < p; i++) {
        double d = c->S[i + (size_t) j * p] - c->Sig[i + (size_t) j * p];
        f += d * d;
      }
    return f;
  }
  // WLS, DWLS
  vech(c->Sig, p, c->offdiag, c->rvec);
  for (int k = 0; k < c->q; k++) c->rvec[k] = c->svec[k] - c->rvec[k];
  return weighted_quadratic(c, c->rvec);
}

static inline double bf(const double *G, int nb, int a, int b) { return G[a + (size_t) b * nb]; }

// Gradient g and (Gauss-Newton) Hessian H of F at the current Sigma. For ML,
// c->B must hold Sigma^-1 (set by `objective`)
static void grad_hess(cfa_ctx *c)
{
  int p = c->p, np = c->np, nb = c->nb;
  size_t pp = (size_t) p * p;
  double *V = c->V;
  build_basis(c);

  if (c->est >= E_WLS) {
    int q = c->q;
    build_delta(c, c->Delta);
    // WD = V Delta (q x np); g = -2 Delta' V r; H = 2 Delta' V Delta
    double *WD = c->T2;
    if (c->wv) {
      for (int t = 0; t < np; t++)
        for (int k = 0; k < q; k++) WD[k + (size_t) t * q] = c->wv[k] * c->Delta[k + (size_t) t * q];
    } else {
      mm("N", "N", q, np, q, 1.0, c->wd, q, c->Delta, q, 0.0, WD, q);
    }
    mm("T", "N", np, np, q, 2.0, c->Delta, q, WD, q, 0.0, c->H, np);
    for (int t = 0; t < np; t++) {
      double s = 0.0;
      for (int k = 0; k < q; k++) s += WD[k + (size_t) t * q] * c->rvec[k];
      c->g[t] = -2.0 * s;
    }
    return;
  }

  if (c->est == E_ULS) {
    // F = sum_vech d^2, d = S - Sigma; g_t = -2 c (u'd v + sum_i d_ii u_i v_i)
    for (size_t k = 0; k < pp; k++) c->E[k] = c->S[k] - c->Sig[k];
    mm("N", "N", p, nb, p, 1.0, c->E, p, V, p, 0.0, c->T1, p);          // E V
    mm("T", "N", nb, nb, p, 1.0, V, p, c->T1, p, 0.0, c->Q, nb);         // V' E V
    mm("T", "N", nb, nb, p, 1.0, V, p, V, p, 0.0, c->GB, nb);            // V' V
    for (int t = 0; t < np; t++) {
      int u = c->pu[t], v = c->pv[t];
      double s = 0.0;
      for (int i = 0; i < p; i++)
        s += c->E[i + (size_t) i * p] * V[i + (size_t) u * p] * V[i + (size_t) v * p];
      c->g[t] = -2.0 * c->pc[t] * (bf(c->Q, nb, u, v) + s);
    }
    for (int t = 0; t < np; t++)
      for (int s = t; s < np; s++) {
        int u = c->pu[t], v = c->pv[t], x = c->pu[s], y = c->pv[s];
        double d4 = 0.0;
        for (int i = 0; i < p; i++)
          d4 += V[i + (size_t) u * p] * V[i + (size_t) v * p] * V[i + (size_t) x * p] * V[i + (size_t) y * p];
        double h = 2.0 * (bf(c->GB, nb, u, x) * bf(c->GB, nb, v, y) + bf(c->GB, nb, u, y) * bf(c->GB, nb, v, x)) + 4.0 * d4;
        h *= c->pc[t] * c->pc[s];
        c->H[t + (size_t) s * np] = h; c->H[s + (size_t) t * np] = h;
      }
    return;
  }

  // ML (B = Sigma^-1, E = Sigma - S) and GLS (B = S^-1, E = Sigma - S)
  const double *B = c->est == E_ML ? c->B : c->Sinv;
  for (size_t k = 0; k < pp; k++) c->E[k] = c->Sig[k] - c->S[k];
  mm("N", "N", p, nb, p, 1.0, B, p, V, p, 0.0, c->BV, p);                // B V
  mm("T", "N", nb, nb, p, 1.0, V, p, c->BV, p, 0.0, c->GB, nb);          // V' B V
  mm("N", "N", p, nb, p, 1.0, c->E, p, c->BV, p, 0.0, c->T1, p);         // E B V
  mm("N", "N", p, nb, p, 1.0, B, p, c->T1, p, 0.0, c->T2, p);            // B E B V
  mm("T", "N", nb, nb, p, 1.0, V, p, c->T2, p, 0.0, c->Q, nb);           // V' B E B V
  for (int t = 0; t < np; t++) c->g[t] = 2.0 * c->pc[t] * bf(c->Q, nb, c->pu[t], c->pv[t]);
  for (int t = 0; t < np; t++)
    for (int s = t; s < np; s++) {
      int u = c->pu[t], v = c->pv[t], x = c->pu[s], y = c->pv[s];
      double h = 2.0 * c->pc[t] * c->pc[s] *
        (bf(c->GB, nb, u, x) * bf(c->GB, nb, v, y) + bf(c->GB, nb, u, y) * bf(c->GB, nb, v, x));
      c->H[t + (size_t) s * np] = h; c->H[s + (size_t) t * np] = h;
    }
}

// Observed information of the ML fit function (second derivatives of F / 2).
// Needs the state left by `grad_hess` for ML: B = Sigma^-1, E = Sigma - S,
// GB = V'BV, Q = V'MV with M = B E B, and H (the expected Hessian, tr(B D_s B D_t)).
//   F'' = tr(M d2Sigma) + H - 2 tr(D_s M D_t B)
static void hessian_observed(cfa_ctx *c, double *Aobs)
{
  int p = c->p, m = c->m, np = c->np, nb = c->nb;
  size_t pp = (size_t) p * p;
  double *Mm = (double *) R_alloc(pp, sizeof(double));
  double *T = (double *) R_alloc(pp, sizeof(double));
  mm("N", "N", p, p, p, 1.0, c->E, p, c->B, p, 0.0, T, p);          // E B
  mm("N", "N", p, p, p, 1.0, c->B, p, T, p, 0.0, Mm, p);            // M = B E B
  double *ML = (double *) R_alloc((size_t) p * m, sizeof(double));
  mm("N", "N", p, m, p, 1.0, Mm, p, c->Lam, p, 0.0, ML, p);         // M Lambda

  for (int t = 0; t < np; t++)
    for (int s = t; s < np; s++) {
      int u = c->pu[s], v = c->pv[s], x = c->pu[t], y = c->pv[t];
      double cc = c->pc[s] * c->pc[t];
      // -2 tr(D_s M D_t B)
      double t3 = bf(c->Q, nb, v, x) * bf(c->GB, nb, y, u) + bf(c->Q, nb, v, y) * bf(c->GB, nb, x, u) +
                  bf(c->Q, nb, u, x) * bf(c->GB, nb, y, v) + bf(c->Q, nb, u, y) * bf(c->GB, nb, x, v);
      double h = c->H[s + (size_t) t * np] - 2.0 * cc * t3;
      // tr(M d2Sigma / ds dt): loading-loading and loading-phi pairs
      int ts = c->ptype[s], tt = c->ptype[t];
      if (ts == 0 && tt == 0) {
        h += 2.0 * Mm[c->pa[s] + (size_t) c->pa[t] * p] * c->Phi[c->pb[s] + (size_t) c->pb[t] * m];
      } else if (ts == 0 && tt == 1) {
        int i = c->pa[s], k = c->pb[s], k1 = c->pa[t], l1 = c->pb[t];
        double v2 = 0.0;
        if (l1 == k) v2 += ML[i + (size_t) k1 * p];
        if (k1 == k) v2 += ML[i + (size_t) l1 * p];
        h += 2.0 * c->pc[t] * v2;
      } else if (ts == 1 && tt == 0) {
        int i = c->pa[t], k = c->pb[t], k1 = c->pa[s], l1 = c->pb[s];
        double v2 = 0.0;
        if (l1 == k) v2 += ML[i + (size_t) k1 * p];
        if (k1 == k) v2 += ML[i + (size_t) l1 * p];
        h += 2.0 * c->pc[s] * v2;
      }
      Aobs[s + (size_t) t * np] = 0.5 * h; Aobs[t + (size_t) s * np] = 0.5 * h;
    }
}

// Second-derivative part of the observed information of a least squares fit
// function on the off-diagonal moments: C = sum_k g_k d2 sigma_k / dtheta dtheta',
// with g = V r (the weighted residuals). The observed information is
// Delta' V Delta - C. sigma_ij = sum_kl lambda_ik phi_kl lambda_jl is bilinear in
// the loadings of the two variables and linear in phi, so the only non-zero
// terms are loading-loading (different variables) and loading-phi
static void least_squares_curvature(const cfa_ctx *c, const double *g, double *C)
{
  int p = c->p, m = c->m, np = c->np;
  double *G = (double *) R_alloc((size_t) p * p, sizeof(double));
  memset(G, 0, sizeof(double) * (size_t) p * p);
  size_t k = 0;
  for (int j = 0; j < p; j++)
    for (int i = j + 1; i < p; i++, k++) { G[i + (size_t) j * p] = g[k]; G[j + (size_t) i * p] = g[k]; }
  memset(C, 0, sizeof(double) * (size_t) np * np);
  for (int s = 0; s < np; s++) {
    if (c->ptype[s] != 0) continue;
    int i = c->pa[s], a = c->pb[s];
    for (int t = 0; t < np; t++) {
      double v = 0.0;
      if (c->ptype[t] == 0) {
        int j = c->pa[t], b = c->pb[t];
        if (j != i) v = G[i + (size_t) j * p] * c->Phi[a + (size_t) b * m];
      } else if (c->ptype[t] == 1) {
        int b = c->pa[t], d = c->pb[t];
        for (int j = 0; j < p; j++) {
          if (j == i) continue;
          double w = 0.0;
          if (b == d) { if (a == b) w = c->Lam[j + (size_t) b * p]; }
          else {
            if (a == b) w += c->Lam[j + (size_t) d * p];
            if (a == d) w += c->Lam[j + (size_t) b * p];
          }
          v += G[i + (size_t) j * p] * w;
        }
      }
      C[s + (size_t) t * np] = v; C[t + (size_t) s * np] = v;
    }
  }
}

// Solve (H + mu diag) delta = -g by Cholesky; returns 0 on success
static int newton_step(cfa_ctx *c, double mu)
{
  int np = c->np, one = 1, info = 0; char uplo = 'L';
  memcpy(c->Hc, c->H, sizeof(double) * (size_t) np * np);
  for (int t = 0; t < np; t++) c->Hc[t + (size_t) t * np] += mu * (1.0 + c->H[t + (size_t) t * np]);
  for (int t = 0; t < np; t++) c->delta[t] = -c->g[t];
  F77_CALL(dpotrf)(&uplo, &np, c->Hc, &np, &info FCONE);
  if (info != 0) return info;
  F77_CALL(dpotrs)(&uplo, &np, &one, c->Hc, &np, c->delta, &np, &info FCONE);
  return info;
}

/* ---------------- weights and asymptotic covariances (vech space) ---------------- */

// Weight of the normal theory fit functions, V = 1/2 D'(B x B)D, dense q x q
static void weight_normal(const double *B, int p, double *Vq)
{
  int q = p * (p + 1) / 2;
  int *ri = (int *) R_alloc(q, sizeof(int)), *rj = (int *) R_alloc(q, sizeof(int));
  size_t k = 0;
  for (int j = 0; j < p; j++) for (int i = j; i < p; i++) { ri[k] = i; rj[k] = j; k++; }
  for (int l = 0; l < q; l++)
    for (int r = 0; r < q; r++) {
      int i = ri[r], j = rj[r], a = ri[l], b = rj[l];
      double v = B[i + (size_t) a * p] * B[j + (size_t) b * p] + B[i + (size_t) b * p] * B[j + (size_t) a * p];
      v *= (i != j ? (a != b ? 1.0 : 0.5) : (a != b ? 0.5 : 0.25));
      Vq[r + (size_t) l * q] = v;
    }
}

// Normal theory Gamma of vech(S): cov(s_ij, s_kl) = S_ik S_jl + S_il S_jk
static void gamma_normal(const double *S, int p, double *G)
{
  int q = p * (p + 1) / 2;
  int *ri = (int *) R_alloc(q, sizeof(int)), *rj = (int *) R_alloc(q, sizeof(int));
  size_t k = 0;
  for (int j = 0; j < p; j++) for (int i = j; i < p; i++) { ri[k] = i; rj[k] = j; k++; }
  for (int l = 0; l < q; l++)
    for (int r = 0; r < q; r++) {
      int i = ri[r], j = rj[r], a = ri[l], b = rj[l];
      G[r + (size_t) l * q] = S[i + (size_t) a * p] * S[j + (size_t) b * p] + S[i + (size_t) b * p] * S[j + (size_t) a * p];
    }
}

// Asymptotic distribution free Gamma: (1 / N) sum (d_i - dbar)(d_i - dbar)',
// d_i = vech(z_i z_i'), z_i = x_i - xbar
static void gamma_adf(const double *X, int n, int p, double *G)
{
  int q = p * (p + 1) / 2;
  double *mean = (double *) R_alloc(p, sizeof(double));
  for (int j = 0; j < p; j++) {
    double s = 0.0;
    for (int i = 0; i < n; i++) s += X[i + (size_t) j * n];
    mean[j] = s / n;
  }
  int block = n < 256 ? n : 256;
  double *Z = (double *) R_alloc((size_t) block * p, sizeof(double));
  double *D = (double *) R_alloc((size_t) block * q, sizeof(double));
  double *dsum = (double *) R_alloc(q, sizeof(double));
  memset(G, 0, sizeof(double) * (size_t) q * q);
  memset(dsum, 0, sizeof(double) * q);
  char uplo = 'L', trans = 'T';
  for (int start = 0; start < n; start += block) {
    int nb = n - start < block ? n - start : block;
    for (int j = 0; j < p; j++)
      for (int i = 0; i < nb; i++) Z[i + (size_t) j * nb] = X[start + i + (size_t) j * n] - mean[j];
    size_t k = 0;
    for (int j = 0; j < p; j++)
      for (int i = j; i < p; i++, k++)
        for (int r = 0; r < nb; r++) {
          double v = Z[r + (size_t) i * nb] * Z[r + (size_t) j * nb];
          D[r + k * nb] = v; dsum[k] += v;
        }
    double one = 1.0;
    F77_CALL(dsyrk)(&uplo, &trans, &q, &nb, &one, D, &nb, &one, G, &q FCONE FCONE);
  }
  for (int l = 0; l < q; l++) {
    for (int r = l; r < q; r++) {
      double v = G[r + (size_t) l * q] / n - (dsum[r] / n) * (dsum[l] / n);
      G[r + (size_t) l * q] = v; G[l + (size_t) r * q] = v;
    }
  }
}

/* ---------------- post-estimation: standard errors and tests ---------------- */

// Apply the weight (diagonal or dense) to a q x k matrix
static void weight_apply(const double *wd, const double *wv, int q, int k, const double *X, double *out)
{
  if (wv) {
    for (int t = 0; t < k; t++)
      for (int i = 0; i < q; i++) out[i + (size_t) t * q] = wv[i] * X[i + (size_t) t * q];
  } else {
    mm("N", "N", q, k, q, 1.0, wd, q, X, q, 0.0, out, q);
  }
}

static double trace_prod(const double *A, const double *B, int n) // tr(A B), n x n
{
  double s = 0.0;
  for (int j = 0; j < n; j++) for (int i = 0; i < n; i++) s += A[i + (size_t) j * n] * B[j + (size_t) i * n];
  return s;
}

// Matrix inverse of a symmetric positive definite k x k matrix in place; 0 on success
static int spd_invert(double *A, int k)
{
  if (chol(A, k) != 0) return 1;
  chol_inverse(A, k);
  return 0;
}

// For weight V (diagonal wv or dense wd), Jacobian Delta (q x k), and Gamma:
// E = (Delta' V Delta)^-1 (returned, k x k), K = Delta' V Gamma V Delta, and the traces
// tr(U Gamma), tr[(U Gamma)^2]. Returns 1 if (Delta' V Delta) is singular
static int sandwich_pieces(
    int q, int k, const double *wd, const double *wv, const double *Delta, const double *Gamma,
    double *E, double *K, double *t1, double *t2, int want_traces)
{
  double *W1 = (double *) R_alloc((size_t) q * k, sizeof(double));
  double *G1 = (double *) R_alloc((size_t) q * k, sizeof(double));
  weight_apply(wd, wv, q, k, Delta, W1);                                    // V Delta
  mm("T", "N", k, k, q, 1.0, Delta, q, W1, q, 0.0, E, k);                   // Delta' V Delta
  if (spd_invert(E, k)) return 1;
  mm("N", "N", q, k, q, 1.0, Gamma, q, W1, q, 0.0, G1, q);                  // Gamma V Delta
  mm("T", "N", k, k, q, 1.0, W1, q, G1, q, 0.0, K, k);                      // Delta' V Gamma V Delta
  if (want_traces) {
    double *A = (double *) R_alloc((size_t) q * q, sizeof(double));         // V Gamma
    if (wv) { weight_apply(wd, wv, q, q, Gamma, A); }
    else { mm("N", "N", q, q, q, 1.0, wd, q, Gamma, q, 0.0, A, q); }
    double trA = 0.0;
    for (int i = 0; i < q; i++) trA += A[i + (size_t) i * q];
    double *EK = (double *) R_alloc((size_t) k * k, sizeof(double));
    mm("N", "N", k, k, k, 1.0, E, k, K, k, 0.0, EK, k);
    double trEK = 0.0;
    for (int i = 0; i < k; i++) trEK += EK[i + (size_t) i * k];
    *t1 = trA - trEK;
    double *X2 = (double *) R_alloc((size_t) q * k, sizeof(double));
    weight_apply(wd, wv, q, k, G1, X2);                                     // V Gamma V Delta
    double *M2 = (double *) R_alloc((size_t) k * k, sizeof(double));
    mm("T", "N", k, k, q, 1.0, G1, q, X2, q, 0.0, M2, k);                   // (Gamma V Delta)' V (Gamma V Delta)
    double trEM2 = trace_prod(E, M2, k);
    double trEKEK = trace_prod(EK, EK, k);
    *t2 = trace_prod(A, A, q) - 2.0 * trEM2 + trEKEK;
  }
  return 0;
}

static SEXP cfa_core(
    SEXP r_S, SEXP r_m, SEXP r_lam_idx, SEXP r_lam_val, SEXP r_phi_idx, SEXP r_phi_val,
    SEXP r_th_idx, SEXP r_th_val, SEXP r_start, SEXP r_est, SEXP r_nstat,
    SEXP r_maxit, SEXP r_tol, SEXP r_X, SEXP r_se, SEXP r_test, SEXP r_gamma)
{
  int p = Rf_nrows(r_S), m = Rf_asInteger(r_m), est = Rf_asInteger(r_est);
  int np = Rf_length(r_start), maxit = Rf_asInteger(r_maxit);
  int se_type = Rf_asInteger(r_se), test_type = Rf_asInteger(r_test);
  double tol = Rf_asReal(r_tol), nstat = Rf_asReal(r_nstat);
  size_t pp = (size_t) p * p;
  // Ordinal data: a supplied Gamma for the correlations and only off-diagonal moments
  int ordinal = !Rf_isNull(r_gamma);
  int q = ordinal ? p * (p - 1) / 2 : p * (p + 1) / 2;

  cfa_ctx cx; cfa_ctx *c = &cx;
  c->p = p; c->m = m; c->np = np; c->nb = p + 2 * m; c->est = est; c->q = q;
  c->offdiag = ordinal;
  if (ordinal && est < E_WLS) error("ordinal data require a least squares estimator");
  int nb = c->nb;
  c->S = REAL(r_S);
  c->lam_idx = INTEGER(r_lam_idx); c->lam_val = REAL(r_lam_val);
  c->phi_idx = INTEGER(r_phi_idx); c->phi_val = REAL(r_phi_val);
  c->th_idx = INTEGER(r_th_idx);   c->th_val = REAL(r_th_val);

  c->pu = (int *) R_alloc(np, sizeof(int)); c->pv = (int *) R_alloc(np, sizeof(int));
  c->ptype = (int *) R_alloc(np, sizeof(int)); c->pa = (int *) R_alloc(np, sizeof(int));
  c->pb = (int *) R_alloc(np, sizeof(int)); c->pc = (double *) R_alloc(np, sizeof(double));
  for (int t = 0; t < np; t++) c->ptype[t] = -1;

  // Parameter descriptors: derivative = c (u v' + v u') with u, v in the basis
  // (index i: e_i, p + k: Lambda column k, p + m + k: (Lambda Phi) column k)
  for (int k = 0; k < m; k++)
    for (int i = 0; i < p; i++) {
      int t = c->lam_idx[i + (size_t) k * p];
      if (t < 0) continue;
      if (t >= np) error("invalid loading parameter index");
      c->ptype[t] = 0; c->pa[t] = i; c->pb[t] = k;
      c->pu[t] = i; c->pv[t] = p + m + k; c->pc[t] = 1.0;
    }
  for (int l = 0; l < m; l++)
    for (int k = 0; k <= l; k++) {
      int t = c->phi_idx[k + (size_t) l * m];
      if (t != c->phi_idx[l + (size_t) k * m]) error("factor covariance parameters must be symmetric");
      if (t < 0) continue;
      if (t >= np) error("invalid factor covariance parameter index");
      c->ptype[t] = 1; c->pa[t] = k; c->pb[t] = l;
      c->pu[t] = p + k; c->pv[t] = p + l; c->pc[t] = k == l ? 0.5 : 1.0;
    }
  for (int j = 0; j < p; j++)
    for (int i = 0; i <= j; i++) {
      int t = c->th_idx[i + (size_t) j * p];
      if (t != c->th_idx[j + (size_t) i * p]) error("residual covariance parameters must be symmetric");
      if (t < 0) continue;
      if (t >= np) error("invalid residual parameter index");
      c->ptype[t] = 2; c->pa[t] = i; c->pb[t] = j;
      c->pu[t] = i; c->pv[t] = j; c->pc[t] = i == j ? 0.5 : 1.0;
    }
  for (int t = 0; t < np; t++) if (c->ptype[t] < 0) error("parameter %d is not used in the model", t + 1);

  c->Lam = (double *) R_alloc((size_t) p * m, sizeof(double));
  c->LP = (double *) R_alloc((size_t) p * m, sizeof(double));
  c->Phi = (double *) R_alloc((size_t) m * m, sizeof(double));
  c->The = (double *) R_alloc(pp, sizeof(double));
  c->Sig = (double *) R_alloc(pp, sizeof(double));
  c->B = (double *) R_alloc(pp, sizeof(double));
  c->E = (double *) R_alloc(pp, sizeof(double));
  c->Sinv = (double *) R_alloc(pp, sizeof(double));
  c->V = (double *) R_alloc((size_t) p * nb, sizeof(double));
  c->BV = (double *) R_alloc((size_t) p * nb, sizeof(double));
  size_t t_cols = (size_t) (nb > p ? nb : p);
  size_t t_size = (size_t) p * t_cols;
  if (est >= E_WLS && (size_t) q * np > t_size) t_size = (size_t) q * np;
  c->T1 = (double *) R_alloc(t_size, sizeof(double));
  c->T2 = (double *) R_alloc(t_size, sizeof(double));
  c->GB = (double *) R_alloc((size_t) nb * nb, sizeof(double));
  c->Q = (double *) R_alloc((size_t) nb * nb, sizeof(double));
  c->g = (double *) R_alloc(np, sizeof(double));
  c->H = (double *) R_alloc((size_t) np * np, sizeof(double));
  c->Hc = (double *) R_alloc((size_t) np * np, sizeof(double));
  c->delta = (double *) R_alloc(np, sizeof(double));
  c->theta_try = (double *) R_alloc(np, sizeof(double));
  c->svec = (double *) R_alloc(q, sizeof(double));
  c->rvec = (double *) R_alloc(q, sizeof(double));
  c->Delta = (double *) R_alloc((size_t) q * np, sizeof(double));
  c->wd = NULL; c->wv = NULL;
  vech(c->S, p, c->offdiag, c->svec);

  // Sample covariance: log-determinant (ML) and inverse (GLS)
  if (!ordinal) {
    double *W = (double *) R_alloc(pp, sizeof(double));
    memcpy(W, c->S, sizeof(double) * pp);
    if (chol(W, p) != 0) error("the sample covariance matrix is not positive definite");
    c->logdetS = 0.0;
    for (int i = 0; i < p; i++) c->logdetS += 2.0 * log(W[i + (size_t) i * p]);
    chol_inverse(W, p);
    memcpy(c->Sinv, W, sizeof(double) * pp);
  }

  // Asymptotic covariance of vech(S) (when requested) and weights
  const double *X = Rf_isNull(r_X) ? NULL : REAL(r_X);
  int n_obs = X ? Rf_nrows(r_X) : 0;
  int adf = est == E_WLS || est == E_DWLS_ADF || se_type == SE_ROBUST || se_type == SE_ROBUST_OBS ||
            test_type == TEST_SB || test_type == TEST_SHIFTED || test_type == TEST_MEANVAR || test_type == TEST_YB;
  int nt = se_type == SE_ROBUST_NT || est == E_DWLS_NT;
  double *Gadf = NULL, *Gnt = NULL;
  if (ordinal) {
    Gadf = REAL(r_gamma);
    if (Rf_nrows(r_gamma) != q) error("the asymptotic covariance matrix has the wrong dimensions");
  } else if (adf) {
    if (!X) error("raw data are required for this estimator");
    Gadf = (double *) R_alloc((size_t) q * q, sizeof(double));
    gamma_adf(X, n_obs, p, Gadf);
  }
  if (nt) {
    Gnt = (double *) R_alloc((size_t) q * q, sizeof(double));
    gamma_normal(c->S, p, Gnt);
  }
  if (est == E_WLS) {
    c->wd = (double *) R_alloc((size_t) q * q, sizeof(double));
    if (sym_inverse(Gadf, c->wd, q))
      error("the asymptotic covariance matrix is singular: WLS needs more cases than variances and covariances (%d)", q);
  } else if (est == E_DWLS_NT || est == E_DWLS_ADF) {
    c->wv = (double *) R_alloc(q, sizeof(double));
    const double *Gd = est == E_DWLS_NT ? Gnt : Gadf;
    for (int k = 0; k < q; k++) c->wv[k] = 1.0 / Gd[k + (size_t) k * q];
  } else if (est == E_ULS_W) {
    c->wv = (double *) R_alloc(q, sizeof(double));
    for (int k = 0; k < q; k++) c->wv[k] = 1.0;
  }

  SEXP r_est_out = PROTECT(Rf_allocVector(REALSXP, np));
  SEXP r_se_out = PROTECT(Rf_allocVector(REALSXP, np));
  SEXP r_sigma = PROTECT(Rf_allocMatrix(REALSXP, p, p));
  double *theta = REAL(r_est_out), *se = REAL(r_se_out);
  memcpy(theta, REAL(r_start), sizeof(double) * np);

  // Damped Gauss-Newton (Fisher scoring for ML)
  fill_matrices(c, theta); implied(c);
  double f = objective(c);
  if (!R_FINITE(f)) error("the starting values give a model-implied covariance that is not positive definite");
  int convergence = 1, it = 0;
  double mu = 0.0;
  for (it = 0; it < maxit; it++) {
    if (c->est == E_ML) objective(c);  // B = Sigma^-1 at the current point
    grad_hess(c);

    int ok = 0;
    for (int tries = 0; tries < 40 && !ok; tries++) {
      if (newton_step(c, mu) != 0) { mu = mu > 0 ? mu * 10.0 : 1e-6; continue; }
      double dec = 0.0, step = 0.0;
      for (int t = 0; t < np; t++) {
        dec -= c->g[t] * c->delta[t];
        double s1 = fabs(c->delta[t]) / (1.0 + fabs(theta[t]));
        if (s1 > step) step = s1;
      }
      // Converged: the Newton step is negligible (objective differences are
      // below rounding error at this point, so it cannot be tested directly)
      if (mu == 0.0 && step < tol) {
        for (int t = 0; t < np; t++) theta[t] += c->delta[t];
        convergence = 0; ok = 2; break;
      }
      double alpha = 1.0, fnew = R_PosInf;
      for (int ls = 0; ls < 40; ls++) {
        for (int t = 0; t < np; t++) c->theta_try[t] = theta[t] + alpha * c->delta[t];
        fill_matrices(c, c->theta_try); implied(c);
        fnew = objective(c);
        // Armijo condition, relaxed to rounding error in the objective
        if (R_FINITE(fnew) && fnew <= f - 1e-4 * alpha * dec + 1e-13 * (1.0 + fabs(f))) break;
        alpha *= 0.5; fnew = R_PosInf;
      }
      if (R_FINITE(fnew)) {
        memcpy(theta, c->theta_try, sizeof(double) * np);
        f = fnew; ok = 1; mu = mu > 1e-10 ? mu * 0.2 : 0.0;
      } else {
        mu = mu > 0 ? mu * 10.0 : 1e-6;
      }
    }
    if (ok == 2) break;
    if (!ok) { convergence = 2; break; }
  }

  // Final matrices and Sigma
  fill_matrices(c, theta); implied(c);
  f = objective(c);
  if (c->est == E_ML) objective(c);
  grad_hess(c);
  double gmax = 0.0;
  for (int t = 0; t < np; t++) if (fabs(c->g[t]) > gmax) gmax = fabs(c->g[t]);

  // Standard errors of ML and GLS from the structured Hessian, (2 / N) H^-1
  // (all other cases are handled below)
  for (int t = 0; t < np; t++) se[t] = NA_REAL;
  int generic = est >= E_WLS || se_type != SE_STANDARD || test_type != TEST_STANDARD;
  if (!generic && est != E_ULS && R_FINITE(f)) {
    int info = 0; char uplo = 'L';
    memcpy(c->Hc, c->H, sizeof(double) * (size_t) np * np);
    F77_CALL(dpotrf)(&uplo, &np, c->Hc, &np, &info FCONE);
    if (info == 0) {
      F77_CALL(dpotri)(&uplo, &np, c->Hc, &np, &info FCONE);
      if (info == 0)
        for (int t = 0; t < np; t++) se[t] = sqrt(2.0 / nstat * c->Hc[t + (size_t) t * np]);
    }
  }

  // Reported test statistics
  double stat = nstat * f;               // standard (or Browne) statistic
  double stat_scaled = NA_REAL, df_scaled = NA_REAL, stat0_scaled = NA_REAL, df0_scaled = NA_REAL;
  double t1 = NA_REAL, t1_0 = NA_REAL, t2_0 = NA_REAL;
  int df = q - np, df0 = p * (p - 1) / 2;

  // Baseline (independence) model: free variances, zero covariances
  double f0 = NA_REAL, stat0 = NA_REAL;
  int *dpos = (int *) R_alloc(p, sizeof(int));
  for (int i = 0; i < p; i++) dpos[i] = (int) vech_index(i, i, p);
  {
    if (ordinal) {
      // no free correlations: the baseline model implies all correlations are zero
      f0 = weighted_quadratic(c, c->svec);
    } else if (est == E_ML) {
      f0 = -c->logdetS;
      for (int i = 0; i < p; i++) f0 += log(c->S[i + (size_t) i * p]);
    } else if (est == E_ULS) {
      f0 = 0.0;
      for (int j = 0; j < p; j++) for (int i = j + 1; i < p; i++) f0 += c->S[i + (size_t) j * p] * c->S[i + (size_t) j * p];
    } else if (est == E_GLS) {
      double *d = (double *) R_alloc(p, sizeof(double));
      double *A = (double *) R_alloc(pp, sizeof(double));
      for (size_t k = 0; k < pp; k++) A[k] = c->Sinv[k] * c->Sinv[k];
      for (int i = 0; i < p; i++) d[i] = c->Sinv[i + (size_t) i * p];
      int one = 1, info = 0; char uplo = 'L';
      F77_CALL(dpotrf)(&uplo, &p, A, &p, &info FCONE);
      if (info == 0) F77_CALL(dpotrs)(&uplo, &p, &one, A, &p, d, &p, &info FCONE);
      if (info == 0) {
        for (size_t k = 0; k < pp; k++) c->E[k] = c->S[k];
        for (int i = 0; i < p; i++) c->E[i + (size_t) i * p] -= d[i];
        mm("N", "N", p, p, p, 1.0, c->Sinv, p, c->E, p, 0.0, c->T1, p);
        f0 = 0.0;
        for (int j = 0; j < p; j++) for (int i = 0; i < p; i++) f0 += c->T1[i + (size_t) j * p] * c->T1[j + (size_t) i * p];
        f0 *= 0.5;
      }
    } else if (est == E_WLS) {
      // d = (P'VP)^-1 P'V s; F0 = s'Vs - (P'Vs)' d
      double *Vs = (double *) R_alloc(q, sizeof(double));
      char tr = 'N'; int one = 1; double a1 = 1.0, b0 = 0.0, *PVP = (double *) R_alloc((size_t) p * p, sizeof(double));
      F77_CALL(dgemv)(&tr, &q, &q, &a1, c->wd, &q, c->svec, &one, &b0, Vs, &one FCONE);
      double sVs = 0.0; for (int k = 0; k < q; k++) sVs += c->svec[k] * Vs[k];
      double *PVs = (double *) R_alloc(p, sizeof(double));
      for (int i = 0; i < p; i++) {
        PVs[i] = Vs[dpos[i]];
        for (int j = 0; j < p; j++) PVP[i + (size_t) j * p] = c->wd[dpos[i] + (size_t) dpos[j] * q];
      }
      double *dd = (double *) R_alloc(p, sizeof(double)); memcpy(dd, PVs, sizeof(double) * p);
      int info = 0; char uplo = 'L';
      F77_CALL(dpotrf)(&uplo, &p, PVP, &p, &info FCONE);
      if (info == 0) {
        F77_CALL(dpotrs)(&uplo, &p, &one, PVP, &p, dd, &p, &info FCONE);
        double sub = 0.0; for (int i = 0; i < p; i++) sub += PVs[i] * dd[i];
        f0 = sVs - sub;
      }
    } else { // DWLS: diagonal weights decouple the variances
      f0 = 0.0;
      for (int j = 0; j < p; j++) for (int i = j + 1; i < p; i++) {
        size_t k = vech_index(i, j, p);
        f0 += c->wv[k] * c->svec[k] * c->svec[k];
      }
    }
    stat0 = nstat * f0;
  }

  if (generic) {
    // Delta and weights at the solution
    build_basis(c);
    build_delta(c, c->Delta);
    double *Vq = NULL; const double *wd = NULL, *wv = NULL;
    if (est == E_ML) { Vq = (double *) R_alloc((size_t) q * q, sizeof(double)); weight_normal(c->B, p, Vq); wd = Vq; }
    else if (est == E_GLS) { Vq = (double *) R_alloc((size_t) q * q, sizeof(double)); weight_normal(c->Sinv, p, Vq); wd = Vq; }
    else if (est == E_ULS) { double *one = (double *) R_alloc(q, sizeof(double)); for (int k = 0; k < q; k++) one[k] = 1.0; wv = one; }
    else if (est == E_WLS) { wd = c->wd; }
    else { wv = c->wv; }

    // Gamma for the sandwich: ADF (robust.sem) or normal theory (robust.sem.nt)
    const double *Gse = (se_type == SE_ROBUST || se_type == SE_ROBUST_OBS || se_type == SE_ROBUST_OBS_LS) ? Gadf : (se_type == SE_ROBUST_NT ? Gnt : NULL);
    int want_traces = test_type == TEST_SB || test_type == TEST_SHIFTED || test_type == TEST_MEANVAR;
    int observed = se_type == SE_ROBUST_OBS || test_type == TEST_YB;
    int observed_ls = se_type == SE_ROBUST_OBS_LS;
    double *E = (double *) R_alloc((size_t) np * np, sizeof(double));
    double *K = (double *) R_alloc((size_t) np * np, sizeof(double));
    double tt1 = NA_REAL, tt2 = NA_REAL;
    int have = 0;
    if (want_traces) have = sandwich_pieces(q, np, wd, wv, c->Delta, Gadf, E, K, &tt1, &tt2, 1) == 0;
    else if (Gse) have = sandwich_pieces(q, np, wd, wv, c->Delta, Gse, E, K, &tt1, &tt2, 0) == 0;
    else {
      double *W1 = (double *) R_alloc((size_t) q * np, sizeof(double));
      weight_apply(wd, wv, q, np, c->Delta, W1);
      mm("T", "N", np, np, q, 1.0, c->Delta, q, W1, q, 0.0, E, np);
      have = spd_invert(E, np) == 0;
    }
    if (observed_ls && have) {
      // Observed information bread: Delta' V Delta - sum_k (V r)_k d2 sigma_k
      double *W1 = (double *) R_alloc((size_t) q * np, sizeof(double));
      weight_apply(wd, wv, q, np, c->Delta, W1);
      double *Aobs = (double *) R_alloc((size_t) np * np, sizeof(double));
      mm("T", "N", np, np, q, 1.0, c->Delta, q, W1, q, 0.0, Aobs, np);
      double *vr = (double *) R_alloc(q, sizeof(double));
      weight_apply(wd, wv, q, 1, c->rvec, vr);
      double *Cur = (double *) R_alloc((size_t) np * np, sizeof(double));
      least_squares_curvature(c, vr, Cur);
      // lavaan scales this observed information by (N - 1) / N (nstat = N - 1)
      for (size_t t = 0; t < (size_t) np * np; t++) Aobs[t] = (Aobs[t] - Cur[t]) * nstat / (nstat + 1.0);
      memcpy(E, Aobs, sizeof(double) * (size_t) np * np);
      have = spd_invert(E, np) == 0;
    }
    if (observed && have) {
      // Observed information replaces the expected one: E <- A^-1
      if (est != E_ML) error("observed information is only available for maximum likelihood");
      hessian_observed(c, E);
      have = spd_invert(E, np) == 0;
    }
    if (have) {
      if (se_type == SE_STANDARD) {
        for (int t = 0; t < np; t++) se[t] = sqrt(E[t + (size_t) t * np] / nstat);
      } else {
        // Var = E K E / N
        double *EK = (double *) R_alloc((size_t) np * np, sizeof(double));
        mm("N", "N", np, np, np, 1.0, E, np, K, np, 0.0, EK, np);
        for (int t = 0; t < np; t++) {
          double v = 0.0;
          for (int s2 = 0; s2 < np; s2++) v += EK[t + (size_t) s2 * np] * E[s2 + (size_t) t * np];
          se[t] = sqrt(v / nstat);
        }
      }
    }
    double tr_gvs = NA_REAL;  // tr(Gamma V_S), V_S from the sample covariance (Yuan-Bentler)
    if (test_type == TEST_YB && have) {
      double *VS = (double *) R_alloc((size_t) q * q, sizeof(double));
      weight_normal(c->Sinv, p, VS);
      tr_gvs = 0.0;
      for (int a1 = 0; a1 < q; a1++) for (int b1 = 0; b1 < q; b1++) tr_gvs += Gadf[a1 + (size_t) b1 * q] * VS[b1 + (size_t) a1 * q];
      double *EK = (double *) R_alloc((size_t) np * np, sizeof(double));
      mm("N", "N", np, np, np, 1.0, E, np, K, np, 0.0, EK, np);
      double trEK = 0.0;
      for (int t = 0; t < np; t++) trEK += EK[t + (size_t) t * np];
      t1 = tr_gvs - trEK;
      stat_scaled = stat * df / t1; df_scaled = df;

      // Baseline (independence) model: diagonal weights from Sigma_0 = diag(S)
      double *D0 = (double *) R_alloc((size_t) q * p, sizeof(double));
      memset(D0, 0, sizeof(double) * (size_t) q * p);
      for (int i = 0; i < p; i++) D0[dpos[i] + (size_t) i * q] = 1.0;
      double *wv_ml = (double *) R_alloc(q, sizeof(double));
      for (int j = 0; j < p; j++) for (int i = j; i < p; i++) {
        double bi = 1.0 / c->S[i + (size_t) i * p], bj = 1.0 / c->S[j + (size_t) j * p];
        wv_ml[vech_index(i, j, p)] = i == j ? 0.5 * bi * bi : bi * bj;
      }
      double *E0 = (double *) R_alloc((size_t) p * p, sizeof(double));
      double *K0 = (double *) R_alloc((size_t) p * p, sizeof(double));
      double u1, u2;
      if (sandwich_pieces(q, p, NULL, wv_ml, D0, Gadf, E0, K0, &u1, &u2, 0) == 0) {
        double *E0K0 = (double *) R_alloc((size_t) p * p, sizeof(double));
        mm("N", "N", p, p, p, 1.0, E0, p, K0, p, 0.0, E0K0, p);
        double tr0 = 0.0; for (int i = 0; i < p; i++) tr0 += E0K0[i + (size_t) i * p];
        t1_0 = tr_gvs - tr0;
        stat0_scaled = stat0 * df0 / t1_0; df0_scaled = df0;
      }
    }

    if (want_traces) {
      t1 = tt1;
      if (test_type == TEST_SB) { stat_scaled = stat * df / t1; df_scaled = df; }
      else if (test_type == TEST_SHIFTED) {
        double a = sqrt(df / tt2);
        stat_scaled = a * stat + (df - a * t1); df_scaled = df;
      } else {
        df_scaled = t1 * t1 / tt2; stat_scaled = stat * t1 / tt2;
      }

      // Baseline model scaled statistic: Delta0 selects the variances
      if (ordinal) {
        // U0 = V: no parameters to partial out
        double *A0 = (double *) R_alloc((size_t) q * q, sizeof(double));
        weight_apply(c->wd, c->wv, q, q, Gadf, A0);
        t1_0 = 0.0; for (int k = 0; k < q; k++) t1_0 += A0[k + (size_t) k * q];
        t2_0 = trace_prod(A0, A0, q);
        if (test_type == TEST_SB) { stat0_scaled = stat0 * df0 / t1_0; df0_scaled = df0; }
        else if (test_type == TEST_SHIFTED) {
          double a = sqrt(df0 / t2_0);
          stat0_scaled = a * stat0 + (df0 - a * t1_0); df0_scaled = df0;
        } else { df0_scaled = t1_0 * t1_0 / t2_0; stat0_scaled = stat0 * t1_0 / t2_0; }
      } else {
      double *D0 = (double *) R_alloc((size_t) q * p, sizeof(double));
      memset(D0, 0, sizeof(double) * (size_t) q * p);
      for (int i = 0; i < p; i++) D0[dpos[i] + (size_t) i * q] = 1.0;
      double *V0q = NULL; const double *wd0 = NULL, *wv0 = NULL;
      if (est == E_ML) {
        double *wv_ml = (double *) R_alloc(q, sizeof(double));
        for (int j = 0; j < p; j++) for (int i = j; i < p; i++) {
          double bi = 1.0 / c->S[i + (size_t) i * p], bj = 1.0 / c->S[j + (size_t) j * p];
          wv_ml[vech_index(i, j, p)] = i == j ? 0.5 * bi * bi : bi * bj;
        }
        wv0 = wv_ml;
      } else if (est == E_WLS) { wd0 = c->wd; }
      else if (est == E_GLS) { V0q = (double *) R_alloc((size_t) q * q, sizeof(double)); weight_normal(c->Sinv, p, V0q); wd0 = V0q; }
      else { wv0 = wv; }
      double *E0 = (double *) R_alloc((size_t) p * p, sizeof(double));
      double *K0 = (double *) R_alloc((size_t) p * p, sizeof(double));
      if (sandwich_pieces(q, p, wd0, wv0, D0, Gadf, E0, K0, &t1_0, &t2_0, 1) == 0) {
        if (test_type == TEST_SB) { stat0_scaled = stat0 * df0 / t1_0; df0_scaled = df0; }
        else if (test_type == TEST_SHIFTED) {
          double a = sqrt(df0 / t2_0);
          stat0_scaled = a * stat0 + (df0 - a * t1_0); df0_scaled = df0;
        } else { df0_scaled = t1_0 * t1_0 / t2_0; stat0_scaled = stat0 * t1_0 / t2_0; }
      }
      }
    }

    if (test_type == TEST_BROWNE) {
      // N r' U_NT r with the normal theory weight V = 1/2 D'(S^-1 x S^-1)D
      double *Vg = (double *) R_alloc((size_t) q * q, sizeof(double));
      weight_normal(c->Sinv, p, Vg);
      vech(c->Sig, p, c->offdiag, c->rvec);
      for (int k = 0; k < q; k++) c->rvec[k] = c->svec[k] - c->rvec[k];
      double *Vr = (double *) R_alloc(q, sizeof(double));
      char tr = 'N'; int one = 1; double a1 = 1.0, b0 = 0.0;
      F77_CALL(dgemv)(&tr, &q, &q, &a1, Vg, &q, c->rvec, &one, &b0, Vr, &one FCONE);
      double rVr = 0.0; for (int k = 0; k < q; k++) rVr += c->rvec[k] * Vr[k];
      double *W1 = (double *) R_alloc((size_t) q * np, sizeof(double));
      mm("N", "N", q, np, q, 1.0, Vg, q, c->Delta, q, 0.0, W1, q);
      double *Eg = (double *) R_alloc((size_t) np * np, sizeof(double));
      mm("T", "N", np, np, q, 1.0, c->Delta, q, W1, q, 0.0, Eg, np);
      if (spd_invert(Eg, np) == 0) {
        double *b = (double *) R_alloc(np, sizeof(double));
        for (int t = 0; t < np; t++) { double s2 = 0.0; for (int k = 0; k < q; k++) s2 += c->Delta[k + (size_t) t * q] * Vr[k]; b[t] = s2; }
        double quad = 0.0;
        for (int t = 0; t < np; t++) for (int s2 = 0; s2 < np; s2++) quad += b[t] * Eg[t + (size_t) s2 * np] * b[s2];
        stat = nstat * (rVr - quad);
      }
      // Baseline: invariant to the baseline estimates (U0 P = 0)
      double *Vs = (double *) R_alloc(q, sizeof(double));
      F77_CALL(dgemv)(&tr, &q, &q, &a1, Vg, &q, c->svec, &one, &b0, Vs, &one FCONE);
      double sVs = 0.0; for (int k = 0; k < q; k++) sVs += c->svec[k] * Vs[k];
      double *PVP = (double *) R_alloc((size_t) p * p, sizeof(double)), *PVs = (double *) R_alloc(p, sizeof(double));
      for (int i = 0; i < p; i++) {
        PVs[i] = Vs[dpos[i]];
        for (int j = 0; j < p; j++) PVP[i + (size_t) j * p] = Vg[dpos[i] + (size_t) dpos[j] * q];
      }
      char uplo = 'L'; int info = 0;
      F77_CALL(dpotrf)(&uplo, &p, PVP, &p, &info FCONE);
      if (info == 0) {
        double *dd = (double *) R_alloc(p, sizeof(double)); memcpy(dd, PVs, sizeof(double) * p);
        F77_CALL(dpotrs)(&uplo, &p, &one, PVP, &p, dd, &p, &info FCONE);
        double sub = 0.0; for (int i = 0; i < p; i++) sub += PVs[i] * dd[i];
        stat0 = nstat * (sVs - sub);
      }
    }
  }

  memcpy(REAL(r_sigma), c->Sig, sizeof(double) * pp);
  const char *names[] = {"est", "se", "objective", "baseline", "sigma", "convergence",
                         "iterations", "gradient", "statistic", "baseline_statistic",
                         "scaled", "baseline_scaled", "trace", ""};
  SEXP out = PROTECT(Rf_mkNamed(VECSXP, names));
  SET_VECTOR_ELT(out, 0, r_est_out);
  SET_VECTOR_ELT(out, 1, r_se_out);
  SET_VECTOR_ELT(out, 2, Rf_ScalarReal(f));
  SET_VECTOR_ELT(out, 3, Rf_ScalarReal(f0));
  SET_VECTOR_ELT(out, 4, r_sigma);
  SET_VECTOR_ELT(out, 5, Rf_ScalarInteger(convergence));
  SET_VECTOR_ELT(out, 6, Rf_ScalarInteger(it));
  SET_VECTOR_ELT(out, 7, Rf_ScalarReal(gmax));
  SET_VECTOR_ELT(out, 8, Rf_ScalarReal(stat));
  SET_VECTOR_ELT(out, 9, Rf_ScalarReal(stat0));
  SEXP sc = PROTECT(Rf_allocVector(REALSXP, 2)); REAL(sc)[0] = stat_scaled; REAL(sc)[1] = df_scaled;
  SEXP sc0 = PROTECT(Rf_allocVector(REALSXP, 2)); REAL(sc0)[0] = stat0_scaled; REAL(sc0)[1] = df0_scaled;
  SET_VECTOR_ELT(out, 10, sc);
  SET_VECTOR_ELT(out, 11, sc0);
  SET_VECTOR_ELT(out, 12, Rf_ScalarReal(t1));  // tr(U Gamma), for the RMSEA of scaled tests
  UNPROTECT(6);
  return out;
}

/* ---------------- single-threaded entry point ---------------- */

typedef struct {
  SEXP S, m, lam_idx, lam_val, phi_idx, phi_val, th_idx, th_val, start, est, nstat, maxit, tol, X, se, test, gamma;
} cfa_args;

static SEXP cfa_run(void *data)
{
  cfa_args *a = (cfa_args *) data;
  return cfa_core(a->S, a->m, a->lam_idx, a->lam_val, a->phi_idx, a->phi_val,
                  a->th_idx, a->th_val, a->start, a->est, a->nstat, a->maxit, a->tol,
                  a->X, a->se, a->test, a->gamma);
}

SEXP r_cfa(SEXP r_S, SEXP r_m, SEXP r_lam_idx, SEXP r_lam_val, SEXP r_phi_idx, SEXP r_phi_val,
           SEXP r_th_idx, SEXP r_th_val, SEXP r_start, SEXP r_est, SEXP r_nstat,
           SEXP r_maxit, SEXP r_tol, SEXP r_X, SEXP r_se, SEXP r_test, SEXP r_gamma)
{
  cfa_args a = { r_S, r_m, r_lam_idx, r_lam_val, r_phi_idx, r_phi_val,
                 r_th_idx, r_th_val, r_start, r_est, r_nstat, r_maxit, r_tol, r_X, r_se, r_test, r_gamma };
  return with_single_thread(cfa_run, &a);
}
