#include "orb/common.h"

void assert_length(int n) {
  size_t width = (size_t)n + 2;
  if (n < 1 || width > (size_t)INT_MAX / width ||
      width * width > SIZE_MAX / sizeof(fmpz)) {
    flint_throw(FLINT_DOMERR, "lyndon: unsupported word length\n");
  }
}

void assert_linear_length(int n) {
  if (n < 1 || n >= INT_MAX || (size_t)n + 1 > SIZE_MAX / sizeof(fmpz) ||
      (size_t)n + 1 > SIZE_MAX / sizeof(int)) {
    flint_throw(FLINT_DOMERR, "lyndon: unsupported word length\n");
  }
}

void assert_alphabet(int q, int minimum) {
  if (q < minimum) {
    flint_throw(FLINT_DOMERR, "alphabet: expected at least %d symbols\n",
                minimum);
  }
}

void assert_word(const int *word, int n, int q) {
  for (int i = 1; i <= n; i++) {
    if (word[i] < 1 || word[i] > q) {
      flint_throw(FLINT_DOMERR, "word: symbol outside 1..q\n");
    }
  }
}

void assert_rank(const fmpz_t rank, const fmpz_t total) {
  if (fmpz_sgn(rank) <= 0 || fmpz_cmpabs(rank, total) > 0) {
    flint_throw(FLINT_DOMERR, "rank outside 1..total\n");
  }
}

void assert_ctx_parameters(int n, int q, word_method_t method) {
  assert_alphabet(q, method == WORD_METHOD_SW ? 1 : 2);
  if (!is_ctx_supported(n, q, method)) {
    flint_throw(FLINT_DOMERR, "ctx: unsupported word parameters or method\n");
  }
  if (method == WORD_METHOD_GF) {
    assert_linear_length(n);
  } else {
    assert_length(n);
  }
}

void assert_mass_arguments(int n, int q, const int *keys, const fmpz *values,
                           size_t count) {
  assert_length(n);
  assert_alphabet(q, 1);
  if (count > (size_t)n || (count && (!keys || !values))) {
    flint_throw(FLINT_DOMERR, "necklace mass: invalid arguments\n");
  }
}

void assert_mass_divisor(int d, int n, const unsigned char *seen) {
  if (d < 1 || d > n || n % d || seen[d]) {
    flint_throw(FLINT_DOMERR,
                "necklace mass: keys must be distinct divisors of n\n");
  }
}

void assert_mass_nonnegative(const fmpz_t mass) {
  if (fmpz_sgn(mass) < 0) {
    flint_throw(FLINT_DOMERR, "necklace mass: masses must be nonnegative\n");
  }
}

void assert_mass_scale(const fmpz_t scale) {
  if (!scale || fmpz_sgn(scale) <= 0) {
    flint_throw(FLINT_DOMERR, "necklace mass: scale must be positive\n");
  }
}

void assert_mass_weight(const fmpz_t value, const fmpz_t scale) {
  if (fmpz_sgn(value) < 0 || !fmpz_divisible(value, scale)) {
    flint_throw(
        FLINT_DOMERR,
        "necklace mass: weights must induce nonnegative integer masses\n");
  }
}

void assert_necklace_period(int period) {
  if (!period) {
    flint_throw(FLINT_DOMERR, "necklace mass: rank requires a necklace\n");
  }
}

void assert_mass_residual(const fmpz_t residual, const fmpz_t mass) {
  if (fmpz_sgn(residual) <= 0 || fmpz_cmp(residual, mass) > 0) {
    flint_throw(FLINT_DOMERR, "necklace mass: residual outside 1..J(period)\n");
  }
}

void assert_unit_denominator(const fmpz_poly_t denominator) {
  if (fmpz_poly_length(denominator) == 0 ||
      !fmpz_is_one(fmpz_poly_get_coeff_ptr(denominator, 0))) {
    flint_throw(FLINT_ERROR, "gf: denominator constant is not one\n");
  }
}

void assert_normalization(int last) {
  if (last <= 0) {
    flint_throw(FLINT_ERROR, "gf: invalid prenecklace normalization\n");
  }
}

void assert_self_minimal(int symbol, int reference) {
  if (symbol < reference) {
    flint_throw(FLINT_ERROR, "krr: non-self-minimal automaton input\n");
  }
}

int is_ctx_supported(int n, int q, word_method_t method) {
  return n >= 1 && method >= WORD_METHOD_GF && method < WORD_METHOD_COUNT &&
         q >= (method == WORD_METHOD_SW ? 1 : 2);
}
