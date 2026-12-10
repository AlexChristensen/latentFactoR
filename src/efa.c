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

// Exploratory factor analysis (unrotated) on a correlation matrix
//
// Factor methods follow those of `psych::fa`:
//   0 minres, 1 uls, 2 ols, 3 old.min, 4 wls, 5 gls, 6 ml, 7 minchi, 8 pa, 9 alpha
//
// Uniqueness-based methods (0-7) minimize their discrepancy function over
// the uniquenesses (Psi) with bounded L-BFGS-B and analytic gradients,
// so the solution is the optimum of the stated objective. `pa` and `alpha`
// are the iterative procedures used in `psych::fa`.
//
// No rotation is performed here (done in R with GPArotation).

#ifndef _GNU_SOURCE
#define _GNU_SOURCE // RTLD_DEFAULT
#endif
#define USE_FC_LEN_T
#include <float.h>
#include <math.h>
#include <string.h>
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Applic.h>
#include <R_ext/BLAS.h>
#include <R_ext/Lapack.h>
#ifndef _WIN32
#include <dlfcn.h>
#endif
#ifndef FCONE
# define FCONE
#endif

enum {
  M_MINRES = 0, M_ULS, M_OLS, M_OLDMIN, M_WLS, M_GLS, M_ML, M_MINCHI, M_PA, M_ALPHA
};

#define PSI_LOWER 0.005

typedef struct {
  int p, nf, method;
  const double *R;      // correlation matrix (p x p)
  double *wts;          // 1 / diag(Rinv) (wls)
  double n_obs;         // sample size (minchi)
  // Workspace
  double *S, *U, *lam, *E, *G, *T, *L, *Rinv2;
  double *GUt, *Gtt, *Z, *Y;
  double *work; int lwork; int *iwork; int liwork;
  double *psi_cache; int valid;
  double fval;
} fa_ctx;

/* ---------------- linear algebra helpers (column-major) ---------------- */

// Symmetric eigendecomposition, descending order
// `A` is copied; vectors in U (n x n), values in lam; vectors = 0 skips U
static void eig_desc(fa_ctx *c, int n, const double *A, double *lam, double *U, int vectors)
{
  char jobz = vectors ? 'V' : 'N', uplo = 'L';
  int info = 0, lda = n;
  double *Z = U;
  memcpy(Z, A, sizeof(double) * (size_t) n * n);
  F77_CALL(dsyevd)(&jobz, &uplo, &n, Z, &lda, lam, c->work, &c->lwork,
                   c->iwork, &c->liwork, &info FCONE FCONE);
  if (info != 0) error("eigendecomposition failed (info = %d)", info);
  // reverse to descending
  for (int i = 0; i < n / 2; i++) {
    double t = lam[i]; lam[i] = lam[n - 1 - i]; lam[n - 1 - i] = t;
  }
  if (vectors) {
    for (int i = 0; i < n / 2; i++) {
      double *a = Z + (size_t) i * n, *b = Z + (size_t) (n - 1 - i) * n;
      for (int r = 0; r < n; r++) { double t = a[r]; a[r] = b[r]; b[r] = t; }
    }
  }
}

// C (m x n) = alpha * op(A) op(B) + beta * C
static void mm(const char *ta, const char *tb, int m, int n, int k, double alpha,
               const double *A, int lda, const double *B, int ldb,
               double beta, double *C, int ldc)
{
  F77_CALL(dgemm)(ta, tb, &m, &n, &k, &alpha, A, &lda, B, &ldb, &beta, C, &ldc FCONE FCONE);
}

// L (p x nf) = U[, 1:nf] %*% diag(sqrt(max(lam[1:nf], 0)))
static void loadings_from_eigen(const fa_ctx *c, const double *U, const double *lam, double *L)
{
  int p = c->p, nf = c->nf;
  for (int j = 0; j < nf; j++) {
    double s = lam[j] > 0 ? sqrt(lam[j]) : 0.0;
    for (int i = 0; i < p; i++) L[i + (size_t) j * p] = U[i + (size_t) j * p] * s;
  }
}

/* ---------------- objectives over Psi ---------------- */

// Residual-based families (uls, minres, ols, old.min, wls, gls, minchi)
static void eval_resid(fa_ctx *c, const double *psi)
{
  int p = c->p, nf = c->nf;
  size_t pp = (size_t) p * p;
  memcpy(c->S, c->R, sizeof(double) * pp);
  for (int i = 0; i < p; i++) c->S[i + (size_t) i * p] -= psi[i];
  eig_desc(c, p, c->S, c->lam, c->U, 1);
  loadings_from_eigen(c, c->U, c->lam, c->L);
  // E = S - L L'
  memcpy(c->E, c->S, sizeof(double) * pp);
  mm("N", "T", p, p, nf, -1.0, c->L, p, c->L, p, 1.0, c->E, p);

  double f = 0.0;
  const double *E = c->E;
  switch (c->method) {
  case M_ULS:
    for (size_t k = 0; k < pp; k++) f += E[k] * E[k];
    break;
  case M_MINRES: case M_OLS: case M_OLDMIN:
    for (int j = 0; j < p; j++)
      for (int i = j + 1; i < p; i++) f += E[i + (size_t) j * p] * E[i + (size_t) j * p];
    break;
  case M_WLS:
    for (int j = 0; j < p; j++)
      for (int i = 0; i < p; i++) {
        double e = E[i + (size_t) j * p];
        f += c->wts[i] * c->wts[j] * e * e;
      }
    break;
  case M_GLS: {
    // T = Rinv^2 %*% E; f = sum(E * T) = || Rinv E ||^2
    mm("N", "N", p, p, p, 1.0, c->Rinv2, p, E, p, 0.0, c->T, p);
    for (size_t k = 0; k < pp; k++) f += E[k] * c->T[k];
    break;
  }
  case M_MINCHI:
    for (int j = 0; j < p; j++)
      for (int i = 0; i < p; i++)
        if (i != j) { double e = E[i + (size_t) j * p]; f += e * e; }
    f *= c->n_obs;
    break;
  }
  c->fval = f;
}

// Gradient of the residual-based objectives with respect to Psi
// With G = df / dE, d f / d Psi_m = -[U ((U' G U) o C) U']_mm where
// C_ij = 0 (i, j <= nf), 1 (i, j > nf), lam_j / (lam_j - lam_i) otherwise.
// Writing C = 1 - D (D nonzero only when i <= nf) gives
//   d f / d Psi_m = -( G_mm - [Ut Gtt Ut']_mm
//                      - 2 sum_{i<=nf, j>nf} U_mi U_mj Gt_ij lam_i / (lam_i - lam_j) )
// which only needs products with the leading nf eigenvectors: O(p^2 nf)
static void grad_resid(fa_ctx *c, double *gr)
{
  int p = c->p, nf = c->nf, nb = p - c->nf;
  size_t pp = (size_t) p * p;
  const double *E = c->E;

  if (c->method == M_ULS) {
    for (int i = 0; i < p; i++) gr[i] = -2.0 * E[i + (size_t) i * p];
    return;
  }

  // G = df / dE
  double *G = c->G;
  switch (c->method) {
  case M_MINRES: case M_OLS: case M_OLDMIN:
    memcpy(G, E, sizeof(double) * pp);
    for (int i = 0; i < p; i++) G[i + (size_t) i * p] = 0.0;
    break;
  case M_WLS:
    for (int j = 0; j < p; j++)
      for (int i = 0; i < p; i++)
        G[i + (size_t) j * p] = 2.0 * c->wts[i] * c->wts[j] * E[i + (size_t) j * p];
    break;
  case M_GLS: // symmetrized (dE is symmetric): G = T + T'
    for (int j = 0; j < p; j++)
      for (int i = 0; i < p; i++)
        G[i + (size_t) j * p] = c->T[i + (size_t) j * p] + c->T[j + (size_t) i * p];
    break;
  case M_MINCHI:
    for (int j = 0; j < p; j++)
      for (int i = 0; i < p; i++)
        G[i + (size_t) j * p] = (i == j) ? 0.0 : 2.0 * c->n_obs * E[i + (size_t) j * p];
    break;
  }

  const double *U = c->U, *lam = c->lam;
  const double *Ub = U + (size_t) nf * p; // bottom eigenvectors (p x nb)

  // GUt = G Ut (p x nf), Gtt = Ut' GUt (nf x nf)
  mm("N", "N", p, nf, p, 1.0, G, p, U, p, 0.0, c->GUt, p);
  mm("T", "N", nf, nf, p, 1.0, U, p, c->GUt, p, 0.0, c->Gtt, nf);

  // Z_ij = (Ut' G Ub)_ij lam_i / (lam_i - lam_j), nf x nb
  if (nb > 0) {
    mm("T", "N", nf, nb, p, 1.0, c->GUt, p, Ub, p, 0.0, c->Z, nf);
    for (int j = 0; j < nb; j++)
      for (int i = 0; i < nf; i++) {
        double den = lam[i] - lam[nf + j];
        if (fabs(den) < 1e-12) den = 1e-12;
        c->Z[i + (size_t) j * nf] *= lam[i] / den;
      }
    // Y = Ub Z' (p x nf)
    mm("N", "T", p, nf, nb, 1.0, Ub, p, c->Z, nf, 0.0, c->Y, p);
  } else {
    memset(c->Y, 0, sizeof(double) * (size_t) p * nf);
  }

  // Q = Ut Gtt (p x nf) stored in GUt
  mm("N", "N", p, nf, nf, 1.0, U, p, c->Gtt, nf, 0.0, c->GUt, p);

  for (int m = 0; m < p; m++) {
    double t1 = 0.0, t2 = 0.0;
    for (int i = 0; i < nf; i++) {
      double u = U[m + (size_t) i * p];
      t1 += u * c->GUt[m + (size_t) i * p];
      t2 += u * c->Y[m + (size_t) i * p];
    }
    gr[m] = -(G[m + (size_t) m * p] - t1 - 2.0 * t2);
  }
}

// Maximum likelihood
static void eval_ml(fa_ctx *c, const double *psi)
{
  int p = c->p, nf = c->nf;
  for (int j = 0; j < p; j++)
    for (int i = 0; i < p; i++)
      c->S[i + (size_t) j * p] = c->R[i + (size_t) j * p] / sqrt(psi[i] * psi[j]);
  eig_desc(c, p, c->S, c->lam, c->U, 1);
  double s = 0.0;
  for (int j = nf; j < p; j++) {
    double e = c->lam[j] > 1e-12 ? c->lam[j] : 1e-12;
    s += log(e) - e;
  }
  c->fval = -(s - nf + p);
}

static void grad_ml(fa_ctx *c, const double *psi, double *gr)
{
  int p = c->p, nf = c->nf;
  // L = diag(sqrt(psi)) U[, 1:nf] diag(sqrt(max(lam - 1, 0)))
  for (int j = 0; j < nf; j++) {
    double s = c->lam[j] > 1.0 ? sqrt(c->lam[j] - 1.0) : 0.0;
    for (int i = 0; i < p; i++)
      c->L[i + (size_t) j * p] = sqrt(psi[i]) * c->U[i + (size_t) j * p] * s;
  }
  for (int i = 0; i < p; i++) {
    double h = 0.0;
    for (int j = 0; j < nf; j++) h += c->L[i + (size_t) j * p] * c->L[i + (size_t) j * p];
    gr[i] = (h + psi[i] - c->R[i + (size_t) i * p]) / (psi[i] * psi[i]);
  }
}

static void ensure(fa_ctx *c, const double *psi)
{
  if (c->valid && memcmp(c->psi_cache, psi, sizeof(double) * c->p) == 0) return;
  if (c->method == M_ML) eval_ml(c, psi); else eval_resid(c, psi);
  memcpy(c->psi_cache, psi, sizeof(double) * c->p);
  c->valid = 1;
}

static double fa_fn(int n, double *par, void *ex)
{
  fa_ctx *c = (fa_ctx *) ex;
  ensure(c, par);
  return c->fval;
}

static void fa_gr(int n, double *par, double *gr, void *ex)
{
  fa_ctx *c = (fa_ctx *) ex;
  ensure(c, par);
  if (c->method == M_ML) grad_ml(c, par, gr); else grad_resid(c, gr);
}

/* ---------------- main entry ---------------- */

static SEXP efa_core(SEXP r_R, SEXP r_nf, SEXP r_method, SEXP r_h2, SEXP r_n,
                     SEXP r_min_err, SEXP r_max_iter, SEXP r_factr)
{
  int p = Rf_nrows(r_R), nf = Rf_asInteger(r_nf), method = Rf_asInteger(r_method);
  int max_iter = Rf_asInteger(r_max_iter);
  double min_err = Rf_asReal(r_min_err), factr = Rf_asReal(r_factr);
  size_t pp = (size_t) p * p;
  const double *R = REAL(r_R);

  if (nf < 1 || nf > p) error("`factors` must be between 1 and the number of variables");

  fa_ctx ctx;
  fa_ctx *c = &ctx;
  c->p = p; c->nf = nf; c->method = method; c->R = R;
  c->n_obs = Rf_asReal(r_n);
  c->S = (double *) R_alloc(pp, sizeof(double));
  c->U = (double *) R_alloc(pp, sizeof(double));
  c->E = (double *) R_alloc(pp, sizeof(double));
  c->G = (double *) R_alloc(pp, sizeof(double));
  c->T = (double *) R_alloc(pp, sizeof(double));
  c->L = (double *) R_alloc((size_t) p * nf, sizeof(double));
  c->GUt = (double *) R_alloc((size_t) p * nf, sizeof(double));
  c->Y = (double *) R_alloc((size_t) p * nf, sizeof(double));
  c->Z = (double *) R_alloc((size_t) p * nf, sizeof(double));
  c->Gtt = (double *) R_alloc((size_t) nf * nf, sizeof(double));
  c->Rinv2 = NULL;
  c->lam = (double *) R_alloc(p, sizeof(double));
  c->psi_cache = (double *) R_alloc(p, sizeof(double));
  c->valid = 0;
  c->wts = NULL;

  // LAPACK workspace
  {
    char jobz = 'V', uplo = 'L'; int info = 0, n = p, lwork = -1, liwork = -1, iwq; double wq;
    F77_CALL(dsyevd)(&jobz, &uplo, &n, c->S, &n, c->lam, &wq, &lwork, &iwq, &liwork, &info FCONE FCONE);
    c->lwork = (int) wq + 1; c->liwork = iwq + 1;
    c->work = (double *) R_alloc(c->lwork, sizeof(double));
    c->iwork = (int *) R_alloc(c->liwork, sizeof(int));
  }

  // Eigenvalues (and vectors) of R
  double *e_values = (double *) R_alloc(p, sizeof(double));
  double *RU = (double *) R_alloc(pp, sizeof(double));
  eig_desc(c, p, R, e_values, RU, 1);

  // Pseudo-inverse of R (SMC, wls, gls)
  double *Rinv = (double *) R_alloc(pp, sizeof(double));
  {
    double tol = sqrt(DBL_EPSILON) * (e_values[0] > 0 ? e_values[0] : 1.0);
    double *tmp = (double *) R_alloc(pp, sizeof(double));
    for (int j = 0; j < p; j++) {
      double s = e_values[j] > tol ? 1.0 / e_values[j] : 0.0;
      for (int i = 0; i < p; i++) tmp[i + (size_t) j * p] = RU[i + (size_t) j * p] * s;
    }
    mm("N", "T", p, p, p, 1.0, tmp, p, RU, p, 0.0, Rinv, p);
  }

  // Starting communalities (SMC unless supplied)
  double *h2 = (double *) R_alloc(p, sizeof(double));
  if (Rf_isNull(r_h2)) {
    for (int i = 0; i < p; i++) {
      double v = 1.0 - 1.0 / Rinv[i + (size_t) i * p];
      h2[i] = ISNAN(v) ? 1.0 : (v > 1.0 ? 1.0 : (v < 0.0 ? 0.0 : v));
    }
  } else {
    if (Rf_length(r_h2) != p) error("`smc` must have one value per variable");
    memcpy(h2, REAL(r_h2), sizeof(double) * p);
  }

  SEXP r_loadings = PROTECT(Rf_allocMatrix(REALSXP, p, nf));
  SEXP r_h2out = PROTECT(Rf_allocVector(REALSXP, p));
  SEXP r_values = PROTECT(Rf_allocVector(REALSXP, p));
  SEXP r_evalues = PROTECT(Rf_allocVector(REALSXP, p));
  SEXP r_psi = PROTECT(Rf_allocVector(REALSXP, p));
  double *loadings = REAL(r_loadings), *h2out = REAL(r_h2out), *values = REAL(r_values);
  double objective = NA_REAL;
  int convergence = 0, iterations = 0;

  if (method == M_PA || method == M_ALPHA) {

    double *rmat = (double *) R_alloc(pp, sizeof(double));
    double *A = (double *) R_alloc(pp, sizeof(double));
    memcpy(rmat, R, sizeof(double) * pp);
    for (int i = 0; i < p; i++) rmat[i + (size_t) i * p] = h2[i];
    double comm = 0.0;
    for (int i = 0; i < p; i++) comm += h2[i];
    double err = comm;
    int it = 1;
    double *L = c->L;

    if (method == M_PA) {
      while (err > min_err) {
        eig_desc(c, p, rmat, c->lam, c->U, 1);
        loadings_from_eigen(c, c->U, c->lam, L);
        double comm1 = 0.0;
        int bad = 0;
        for (int i = 0; i < p; i++) {
          double h = 0.0;
          for (int j = 0; j < nf; j++) h += L[i + (size_t) j * p] * L[i + (size_t) j * p];
          h2[i] = h; comm1 += h;
        }
        for (int j = 0; j < nf; j++) if (c->lam[j] < 0) bad = 1;
        for (int i = 0; i < p; i++) rmat[i + (size_t) i * p] = h2[i];
        err = fabs(comm - comm1);
        comm = comm1;
        if (bad) convergence = 3;
        it++;
        if (it > max_iter) { convergence = convergence ? convergence : 1; err = 0.0; }
      }
      memcpy(values, c->lam, sizeof(double) * p);
    } else {
      double *H2 = (double *) R_alloc(p, sizeof(double));
      memcpy(H2, h2, sizeof(double) * p);
      while (err > min_err) {
        // cov2cor
        for (int j = 0; j < p; j++)
          for (int i = 0; i < p; i++)
            A[i + (size_t) j * p] = rmat[i + (size_t) j * p] /
              sqrt(rmat[i + (size_t) i * p] * rmat[j + (size_t) j * p]);
        for (int i = 0; i < p; i++) A[i + (size_t) i * p] = 1.0;
        eig_desc(c, p, A, c->lam, c->U, 1);
        loadings_from_eigen(c, c->U, c->lam, L);
        err = 0.0;
        for (int i = 0; i < p; i++) {
          double h = 0.0;
          for (int j = 0; j < nf; j++) h += L[i + (size_t) j * p] * L[i + (size_t) j * p];
          double nh = H2[i] * h;
          err += fabs(H2[i] - nh);
          H2[i] = nh;
        }
        memcpy(rmat, R, sizeof(double) * pp);
        for (int i = 0; i < p; i++) rmat[i + (size_t) i * p] = H2[i];
        it++;
        if (it > max_iter) { convergence = 1; err = 0.0; }
      }
      for (int j = 0; j < nf; j++)
        for (int i = 0; i < p; i++) L[i + (size_t) j * p] *= sqrt(H2[i]);
      for (int i = 0; i < p; i++) values[i] = sqrt(H2[i]) * c->lam[i];
      memcpy(h2, H2, sizeof(double) * p);
    }
    iterations = it - 1;
    memcpy(loadings, L, sizeof(double) * (size_t) p * nf);

  } else {

    // Uniqueness-based methods
    if (method == M_WLS || method == M_GLS) {
      if (method == M_GLS) {
        c->Rinv2 = (double *) R_alloc(pp, sizeof(double));
        mm("N", "N", p, p, p, 1.0, Rinv, p, Rinv, p, 0.0, c->Rinv2, p);
      }
      if (method == M_WLS) {
        c->wts = (double *) R_alloc(p, sizeof(double));
        for (int i = 0; i < p; i++) c->wts[i] = 1.0 / Rinv[i + (size_t) i * p];
      }
    }

    double *psi = (double *) R_alloc(p, sizeof(double));
    double *lo = (double *) R_alloc(p, sizeof(double));
    double *up = (double *) R_alloc(p, sizeof(double));
    int *nbd = (int *) R_alloc(p, sizeof(int));
    double upper = 1.0;
    for (int i = 0; i < p; i++) if (h2[i] > upper) upper = h2[i];
    for (int i = 0; i < p; i++) {
      double s = 1.0 - h2[i];
      psi[i] = s < PSI_LOWER ? PSI_LOWER : (s > upper ? upper : s);
      lo[i] = PSI_LOWER; up[i] = upper; nbd[i] = 2;
    }
    int fail = 0, fncount = 0, grcount = 0;
    char msg[60];
    double fmin = 0.0;
    lbfgsb(p, 5, psi, lo, up, nbd, &fmin, fa_fn, fa_gr, &fail, c,
           factr, 0.0, &fncount, &grcount, 1000, msg, 0, 10);
    objective = fmin;
    convergence = fail;
    iterations = grcount;

    // Final decomposition at the solution
    c->valid = 0;
    ensure(c, psi);
    if (method == M_ML) {
      for (int j = 0; j < nf; j++) {
        double s = c->lam[j] > 1.0 ? sqrt(c->lam[j] - 1.0) : 0.0;
        for (int i = 0; i < p; i++)
          loadings[i + (size_t) j * p] = sqrt(psi[i]) * c->U[i + (size_t) j * p] * s;
      }
    } else {
      memcpy(loadings, c->L, sizeof(double) * (size_t) p * nf);
    }
    for (int i = 0; i < p; i++) h2[i] = 1.0 - psi[i];

    // Eigenvalues of R with the model-implied diagonal
    double *Sm = c->S;
    memcpy(Sm, R, sizeof(double) * pp);
    for (int i = 0; i < p; i++) {
      double h = 0.0;
      for (int j = 0; j < nf; j++) h += loadings[i + (size_t) j * p] * loadings[i + (size_t) j * p];
      Sm[i + (size_t) i * p] = h;
    }
    eig_desc(c, p, Sm, values, c->U, 0);
  }

  // Sign (column sums non-negative) and zero handling, as `psych::fa`
  for (int j = 0; j < nf; j++) {
    double s = 0.0;
    for (int i = 0; i < p; i++) s += loadings[i + (size_t) j * p];
    if (s < 0) for (int i = 0; i < p; i++) loadings[i + (size_t) j * p] = -loadings[i + (size_t) j * p];
    for (int i = 0; i < p; i++) if (loadings[i + (size_t) j * p] == 0.0) loadings[i + (size_t) j * p] = 1e-15;
  }
  for (int i = 0; i < p; i++) {
    double h = 0.0;
    for (int j = 0; j < nf; j++) h += loadings[i + (size_t) j * p] * loadings[i + (size_t) j * p];
    h2out[i] = h;
  }
  memcpy(REAL(r_evalues), e_values, sizeof(double) * p);

  // Results
  for (int i = 0; i < p; i++) REAL(r_psi)[i] = 1.0 - h2[i];
  const char *names[] = {"loadings", "communalities", "values", "e.values",
                         "objective", "convergence", "iterations", "psi", ""};
  SEXP out = PROTECT(Rf_mkNamed(VECSXP, names));
  SET_VECTOR_ELT(out, 0, r_loadings);
  SET_VECTOR_ELT(out, 1, r_h2out);
  SET_VECTOR_ELT(out, 2, r_values);
  SET_VECTOR_ELT(out, 3, r_evalues);
  SET_VECTOR_ELT(out, 4, Rf_ScalarReal(objective));
  SET_VECTOR_ELT(out, 5, Rf_ScalarInteger(convergence));
  SET_VECTOR_ELT(out, 6, Rf_ScalarInteger(iterations));
  SET_VECTOR_ELT(out, 7, r_psi);
  UNPROTECT(6);
  return out;
}

/* ---------------- single-threaded BLAS ---------------- */

// efa() is called repeatedly in simulations, so a multithreaded BLAS would
// only oversubscribe cores on these small matrices. While the routine runs,
// OpenBLAS or MKL (found at run time, nothing is linked against them) is set
// to one thread and the previous setting is restored afterwards, including on
// an R error. Other BLAS builds, and Windows, are left untouched.

typedef struct {
  SEXP R, nf, method, h2, n, min_err, max_iter, factr;
  int (*get)(void);    // OpenBLAS: current threads
  void (*set)(int);    // OpenBLAS: set threads
  int (*mkl)(int);     // MKL: set thread-local threads, returns previous
  int previous, pinned;
} efa_call;

#ifndef _WIN32
// dlsym() returns void *; copying the bytes avoids the object-to-function
// pointer cast that ISO C (-Wpedantic) forbids. `fn` points at a function pointer.
static void lookup_symbol(void *fn, const char *name)
{
  void *sym = dlsym(RTLD_DEFAULT, name);
  memcpy(fn, &sym, sizeof sym);
}
#endif

static SEXP efa_run(void *data)
{
  efa_call *a = (efa_call *) data;
#ifndef _WIN32
  lookup_symbol(&a->get, "openblas_get_num_threads");
  lookup_symbol(&a->set, "openblas_set_num_threads");
  lookup_symbol(&a->mkl, "MKL_Set_Num_Threads_Local");
  if (a->get && a->set) { a->previous = a->get(); a->set(1); }
  else if (a->mkl) a->previous = a->mkl(1);
  a->pinned = 1;
#endif
  return efa_core(a->R, a->nf, a->method, a->h2, a->n, a->min_err, a->max_iter, a->factr);
}

// Runs on normal return and when an R error unwinds through efa_core
static void efa_cleanup(void *data)
{
  efa_call *a = (efa_call *) data;
  if (!a->pinned) return;
  if (a->get && a->set) a->set(a->previous);
  else if (a->mkl) a->mkl(a->previous);
}

SEXP r_efa(SEXP r_R, SEXP r_nf, SEXP r_method, SEXP r_h2, SEXP r_n,
           SEXP r_min_err, SEXP r_max_iter, SEXP r_factr)
{
  efa_call a = { r_R, r_nf, r_method, r_h2, r_n, r_min_err, r_max_iter, r_factr,
                 NULL, NULL, NULL, 0, 0 };
  return R_ExecWithCleanup(efa_run, &a, efa_cleanup, &a);
}
