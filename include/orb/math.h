#ifndef ORB_MATH_H
#define ORB_MATH_H

#include "orb/common.h"

typedef int (*search_predicate_t)(int value, void *context);

void count_lyndon(fmpz_t out, int n, int q);

int search_first(int lo, int hi, search_predicate_t predicate, void *context);

void rank_sw(orb_ctx_t ctx, fmpz_t out, const int *w);

void rank_krr(orb_ctx_t ctx, fmpz_t out, const int *word);

#endif
