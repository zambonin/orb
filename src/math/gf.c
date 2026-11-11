#include "orb/math.h"
#include "orb/word.h"

// Bostan--Mori (2021), Algorithm 1, adapted.
static void one_coeff(orb_ctx_t ctx, fmpz_t out, int d) {
  gf_state_t *state = &ctx->state.gf;

  for (int t = d; t > 0; t /= 2) {
    fmpz_poly_truncate(state->numerator, t + 1);
    fmpz_poly_truncate(state->denominator, t + 1);
    fmpz_poly_set(state->negative, state->denominator);
    for (slong i = 1; i < fmpz_poly_length(state->negative); i += 2) {
      fmpz *coefficient = fmpz_poly_get_coeff_ptr(state->negative, i);
      fmpz_neg(coefficient, coefficient);
    }

    fmpz_poly_mullow(state->product, state->numerator, state->negative, t + 1);
    fmpz_poly_mullow(state->square, state->denominator, state->negative, t + 1);
    fmpz_poly_zero(state->numerator);
    fmpz_poly_zero(state->denominator);
    for (int i = 0; i <= t / 2; i++) {
      fmpz_poly_get_coeff_fmpz(state->term, state->product, (2L * i) + (t % 2));
      fmpz_poly_set_coeff_fmpz(state->numerator, i, state->term);
      fmpz_poly_get_coeff_fmpz(state->term, state->square, 2L * i);
      fmpz_poly_set_coeff_fmpz(state->denominator, i, state->term);
    }
    assert_unit_denominator(state->denominator);
  }
  fmpz_poly_get_coeff_fmpz(out, state->numerator, 0);
}

static void count_comparison_complement(orb_ctx_t ctx, fmpz_t out,
                                        const int *word, int d) {
  gf_state_t *state = &ctx->state.gf;

  fmpz_poly_zero(state->numerator);
  fmpz_poly_one(state->denominator);
  for (int i = 1; i <= d; i++) {
    ulong a = (ulong)(ctx->q - word[i]);
    fmpz_set_ui(state->term, a);
    fmpz_mul_ui(state->term, state->term, (ulong)i);
    fmpz_poly_set_coeff_fmpz(state->numerator, i, state->term);
    fmpz_poly_set_coeff_si(state->denominator, i, -(slong)a);
  }
  one_coeff(ctx, out, d);
}

void compute_gf_divisor_sum(orb_ctx_t ctx, fmpz_t sum, const int *word) {
  gf_state_t *state = &ctx->state.gf;
  int drop = 0;
  int period, last;

  period = scan_fkm(word, ctx->n, &drop);
  if (drop) {
    last = period > 1 || word[1] > 1 ? period : 0;
    assert_normalization(last);
    if (state->threshold == NULL) {
      state->threshold =
          flint_malloc(((size_t)ctx->n + 1) * sizeof(*state->threshold));
    }
    for (int i = 1; i < last; i++) {
      state->threshold[i] = word[i];
    }
    state->threshold[last] = word[last] - 1;
    for (int i = last + 1; i <= ctx->n; i++) {
      state->threshold[i] = ctx->q;
    }
    word = state->threshold;
  }
  fmpz_set(sum, state->base);
  for (int t = 0; t < state->divisors.count; t++) {
    const fmpz *weight = fmpz_mat_entry(state->divisors.weight, t, 0);
    if (!fmpz_is_zero(weight)) {
      count_comparison_complement(ctx, state->term, word,
                                  state->divisors.value[t]);
      fmpz_submul(sum, weight, state->term);
    }
  }
}

void rank_gf(orb_ctx_t ctx, fmpz_t rank, const int *word) {
  compute_gf_divisor_sum(ctx, rank, word);
  fmpz_divexact_ui(rank, rank, (ulong)ctx->n);
}
