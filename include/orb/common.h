#ifndef ORB_COMMON_H
#define ORB_COMMON_H

#include <limits.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpz_mat.h>
#include <flint/ulong_extras.h>

#define ARRAY_LENGTH(a) (sizeof(a) / sizeof((a)[0]))

typedef struct {
  fmpz_mat_t power, B;
  int *neck, *suf, *threshold;
  fmpz_t tmp, term;
} sw_state_t;

typedef struct {
  int n, q;
  fmpz_t total, candidate, target, selected;
  sw_state_t state;
} *orb_ctx_t;

void assert_length(int n);

void assert_linear_length(int n);

void assert_alphabet(int q, int minimum);

void assert_word(const int *word, int n, int q);

void assert_rank(const fmpz_t rank, const fmpz_t total);

#endif
