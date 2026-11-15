#ifndef ORB_MATH_H
#define ORB_MATH_H

#include "orb/common.h"

typedef int (*search_predicate_t)(int value, void *context);

void count_lyndon(fmpz_t out, int n, int q);

void count_weighted(fmpz_t out, const divisor_terms_t *terms, int n, int q);

void compute_necklace_weights(divisor_terms_t *terms, const fmpz_mat_t mass,
                              int n);

void compute_necklace_masses(fmpz_mat_t mass, const fmpz_mat_t weights,
                             const divisor_terms_t *terms, const fmpz_t scale);

void compute_gf_divisor_sum(orb_ctx_t ctx, fmpz_t sum, const int *word);

void unrank_gf(int *word, const fmpz_t rank, orb_ctx_t ctx);

void rank_gf(orb_ctx_t ctx, fmpz_t rank, const int *word);

void rank_sw(orb_ctx_t ctx, fmpz_t rank, const int *word);

void rank_krr(orb_ctx_t ctx, fmpz_t rank, const int *word);

int search_first(int lo, int hi, search_predicate_t predicate, void *context);

#endif
