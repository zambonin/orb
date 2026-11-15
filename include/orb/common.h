#ifndef ORB_COMMON_H
#define ORB_COMMON_H

#include <errno.h>
#include <inttypes.h>
#include <limits.h>
#include <math.h>
#include <stdalign.h>
#include <stdarg.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpz_mat.h>
#include <flint/fmpz_poly.h>
#include <flint/ulong_extras.h>
#include <gmp.h>

#define ARRAY_LENGTH(a) (sizeof(a) / sizeof((a)[0]))

typedef enum {
  WORD_METHOD_GF,
  WORD_METHOD_SW,
  WORD_METHOD_KRR_SERIES,
  WORD_METHOD_KRR_DP,
  WORD_METHOD_COUNT,
} word_method_t;

typedef struct {
  int count;
  int *value;
  fmpz_mat_t weight;
} divisor_terms_t;

typedef struct {
  divisor_terms_t divisors;
  int *threshold;
  fmpz_t base, term, fixed, linear, quadratic, gap;
  fmpz_poly_t source, numerator, denominator, pe, po, qe, qo, product;
} gf_state_t;

typedef struct {
  int *normalized, *neck;
  fmpz_mat_t beta;
  fmpz_poly_t denominator, paths, accepting, product;
  fmpz_mat_t from0, to0, next_from0, next_to0;
  fmpz_t tmp, term;
} krr_state_t;

typedef struct {
  fmpz_mat_t power, B;
  int *neck, *suf, *threshold;
  fmpz_t tmp, term;
} sw_state_t;

typedef struct {
  word_method_t method;
  int n, q;
  fmpz_t total, candidate, target, selected;
  union {
    gf_state_t gf;
    krr_state_t krr;
    sw_state_t sw;
  } state;
} *orb_ctx_t;

typedef struct necklace_mass {
  int n, q;
  orb_ctx_t ctx;
  fmpz_mat_t mass;
  fmpz_t total;
} necklace_mass_t;

void assert_length(int n);

void assert_linear_length(int n);

void assert_alphabet(int q, int minimum);

void assert_word(const int *word, int n, int q);

void assert_rank(const fmpz_t rank, const fmpz_t total);

void assert_ctx_parameters(int n, int q, word_method_t method);

void assert_mass_arguments(int n, int q, const int *keys, const fmpz *values,
                           size_t count);

void assert_mass_divisor(int d, int n, const unsigned char *seen);

void assert_mass_nonnegative(const fmpz_t mass);

void assert_mass_scale(const fmpz_t scale);

void assert_mass_weight(const fmpz_t value, const fmpz_t scale);

void assert_necklace_period(int period);

void assert_mass_residual(const fmpz_t residual, const fmpz_t mass);

void assert_unit_denominator(const fmpz_poly_t denominator);

void assert_normalization(int last);

void assert_self_minimal(int symbol, int reference);

int is_ctx_supported(int n, int q, word_method_t method);

#endif
