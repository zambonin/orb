#ifndef ORB_MATH_H
#define ORB_MATH_H

#include "orb/common.h"

typedef int (*search_predicate_t)(int value, void *context);

void count_weighted(fmpz_t out, const divisor_terms_t *terms, int n, int q);

void count_lyndon(fmpz_t out, int n, int q);

int search_first(int lo, int hi, search_predicate_t predicate, void *context);

void rank_sw(orb_ctx_t ctx, fmpz_t out, const int *w);

void rank_krr(orb_ctx_t ctx, fmpz_t out, const int *word);

void compute_gf_divisor_sum(orb_ctx_t ctx, fmpz_t sum, const int *word);

void rank_gf(orb_ctx_t ctx, fmpz_t rank, const int *word);

#endif
