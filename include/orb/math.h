#ifndef ORB_MATH_H
#define ORB_MATH_H

#include "orb/common.h"

void count_lyndon(fmpz_t out, int n, int q);

void rank_sw(orb_ctx_t ctx, fmpz_t out, const int *w);

#endif
