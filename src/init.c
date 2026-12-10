#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

// Declare the C functions you want to make available to R here
extern SEXP r_ziggurat(SEXP n, SEXP r_seed);
extern SEXP r_xoshiro_seeds(SEXP n, SEXP r_seed);
extern SEXP r_xoshiro_uniform(SEXP n, SEXP r_seed);
extern SEXP r_xoshiro_shuffle(SEXP r_vector, SEXP r_seed);
extern SEXP r_xoshiro_weighted_shuffle(SEXP r_vector, SEXP r_prob, SEXP r_seed);
extern SEXP r_xoshiro_shuffle_replace(SEXP r_vector, SEXP r_size, SEXP r_seed);
extern SEXP r_efa(SEXP r_R, SEXP r_nf, SEXP r_method, SEXP r_h2, SEXP r_n,
                  SEXP r_min_err, SEXP r_max_iter, SEXP r_factr);
extern SEXP r_cfa(SEXP r_S, SEXP r_m, SEXP r_lam_idx, SEXP r_lam_val, SEXP r_phi_idx, SEXP r_phi_val,
                  SEXP r_th_idx, SEXP r_th_val, SEXP r_start, SEXP r_est, SEXP r_nstat,
                  SEXP r_maxit, SEXP r_tol, SEXP r_X, SEXP r_se, SEXP r_test, SEXP r_gamma);
extern SEXP r_polychoric(SEXP r_x, SEXP r_ncat, SEXP r_gamma);


// Register native routine
static const R_CallMethodDef CallEntries[] = {

    {
        "r_ziggurat",
        (DL_FUNC)&r_ziggurat,
         2
    },
    {
        "r_xoshiro_uniform",
        (DL_FUNC)&r_xoshiro_uniform,
         2
    },
    {
        "r_xoshiro_seeds",
        (DL_FUNC)&r_xoshiro_seeds,
         2
    },
    {
        "r_xoshiro_shuffle",
        (DL_FUNC)&r_xoshiro_shuffle,
         2
    },
    {
        "r_xoshiro_weighted_shuffle",
        (DL_FUNC)&r_xoshiro_weighted_shuffle,
         3
    },
    {
        "r_xoshiro_shuffle_replace",
        (DL_FUNC)&r_xoshiro_shuffle_replace,
         3
    },
    {
        "r_efa",
        (DL_FUNC)&r_efa,
         8
    },
    {
        "r_cfa",
        (DL_FUNC)&r_cfa,
         17
    },
    {
        "r_polychoric",
        (DL_FUNC)&r_polychoric,
         3
    },
    {NULL, NULL, 0}

};

// Set up call in package
void R_init_latentFactoR(DllInfo *dll) {
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
