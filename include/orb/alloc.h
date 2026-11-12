#ifndef ORB_ALLOC_H
#define ORB_ALLOC_H

#include "orb/common.h"

#define FMPZ_INIT(...) init_fmpz_list((fmpz *const[]){__VA_ARGS__, NULL})
#define FMPZ_CLEAR(...) clear_fmpz_list((fmpz *const[]){__VA_ARGS__, NULL})
#define FMPZ_POLY_INIT(...)                                                    \
  init_fmpz_poly_list((fmpz_poly_struct *const[]){__VA_ARGS__, NULL})
#define FMPZ_POLY_CLEAR(...)                                                   \
  clear_fmpz_poly_list((fmpz_poly_struct *const[]){__VA_ARGS__, NULL})
#define FMPZ_MAT_INIT(rows, cols, ...)                                         \
  init_fmpz_mat_list((rows), (cols),                                           \
                     (fmpz_mat_struct *const[]){__VA_ARGS__, NULL})
#define FMPZ_MAT_CLEAR(...)                                                    \
  clear_fmpz_mat_list((fmpz_mat_struct *const[]){__VA_ARGS__, NULL})

static inline void init_fmpz_list(fmpz *const *list) {
  for (; *list != NULL; list++) {
    fmpz_init(*list);
  }
}

static inline void clear_fmpz_list(fmpz *const *list) {
  for (; *list != NULL; list++) {
    fmpz_clear(*list);
  }
}

static inline void init_fmpz_poly_list(fmpz_poly_struct *const *list) {
  for (; *list != NULL; list++) {
    fmpz_poly_init(*list);
  }
}

static inline void clear_fmpz_poly_list(fmpz_poly_struct *const *list) {
  for (; *list != NULL; list++) {
    fmpz_poly_clear(*list);
  }
}

static inline void init_fmpz_mat_list(slong rows, slong cols,
                                      fmpz_mat_struct *const *list) {
  for (; *list != NULL; list++) {
    fmpz_mat_init(*list, rows, cols);
  }
}

static inline void clear_fmpz_mat_list(fmpz_mat_struct *const *list) {
  for (; *list != NULL; list++) {
    fmpz_mat_clear(*list);
  }
}

void init_divisor_terms(divisor_terms_t *terms, int n);

void clear_divisor_terms(divisor_terms_t *terms);

void init_lyndon_terms(divisor_terms_t *terms, int n);

orb_ctx_t alloc_ctx(int n, int q, word_method_t method);

void free_ctx(orb_ctx_t ctx);

necklace_mass_t *alloc_necklace_mass(int n, int q, const int *periods,
                                     const fmpz *masses, size_t count);

necklace_mass_t *alloc_necklace_weights(int n, int q, const int *divisors,
                                        const fmpz *weights, size_t count,
                                        const fmpz_t scale);

void free_necklace_mass(necklace_mass_t *model);

#endif
