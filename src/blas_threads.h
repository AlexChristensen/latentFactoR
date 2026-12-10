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

// Run a routine with the linked BLAS set to one thread.
//
// efa() and cfa() are called repeatedly in simulations, so a multithreaded
// BLAS would only oversubscribe cores on these small matrices. While the
// routine runs, OpenBLAS or MKL (found at run time, nothing is linked against
// them) is set to one thread and the previous setting is restored afterwards,
// including on an R error. Other BLAS builds, and Windows, are left untouched.
//
// Include after defining _GNU_SOURCE (needed for RTLD_DEFAULT) and before any
// other header.

#ifndef LATENTFACTOR_BLAS_THREADS_H
#define LATENTFACTOR_BLAS_THREADS_H

#include <Rinternals.h>
#ifndef _WIN32
#include <dlfcn.h>
#endif

typedef struct {
  SEXP (*fun)(void *);
  void *data;
  int (*get)(void);    // OpenBLAS: current threads
  void (*set)(int);    // OpenBLAS: set threads
  int (*mkl)(int);     // MKL: set thread-local threads, returns previous
  int previous, pinned;
} single_thread_call;

static SEXP single_thread_run(void *data)
{
  single_thread_call *a = (single_thread_call *) data;
#ifndef _WIN32
  a->get = (int (*)(void)) dlsym(RTLD_DEFAULT, "openblas_get_num_threads");
  a->set = (void (*)(int)) dlsym(RTLD_DEFAULT, "openblas_set_num_threads");
  a->mkl = (int (*)(int)) dlsym(RTLD_DEFAULT, "MKL_Set_Num_Threads_Local");
  if (a->get && a->set) { a->previous = a->get(); a->set(1); }
  else if (a->mkl) a->previous = a->mkl(1);
  a->pinned = 1;
#endif
  return a->fun(a->data);
}

// Runs on normal return and when an R error unwinds through the routine
static void single_thread_cleanup(void *data)
{
  single_thread_call *a = (single_thread_call *) data;
  if (!a->pinned) return;
  if (a->get && a->set) a->set(a->previous);
  else if (a->mkl) a->mkl(a->previous);
}

static SEXP with_single_thread(SEXP (*fun)(void *), void *data)
{
  single_thread_call a = { fun, data, NULL, NULL, NULL, 0, 0 };
  return R_ExecWithCleanup(single_thread_run, &a, single_thread_cleanup, &a);
}

#endif /* LATENTFACTOR_BLAS_THREADS_H */
