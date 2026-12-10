#ifndef LATENTFACTOR_POLYCOR_H
#define LATENTFACTOR_POLYCOR_H

#include <Rinternals.h>

// Polychoric correlations, thresholds, and the asymptotic covariance of the
// polychoric correlations (see polycor.c)
//
//   x      n x p integer matrix of category codes in 0, ..., ncat[j] - 1
//   ncat   number of categories of each variable (each at least 2)
//   R      p x p polychoric correlation matrix
//   tau    thresholds, sum(ncat - 1) values (variable by variable)
//   Gamma  q x q (q = p (p - 1) / 2) asymptotic covariance of the lower
//          triangle of R (column-wise), or NULL
void polychoric_estimate(
    const int *x, int n, int p, const int *ncat,
    double *R, double *tau, double *Gamma
);

SEXP r_polychoric(SEXP r_x, SEXP r_ncat, SEXP r_gamma);

#endif
