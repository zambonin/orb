#include "orb/math.h"
#include "orb/word.h"

static void split(fmpz_poly_t even, fmpz_poly_t odd, const fmpz_poly_t poly,
                  slong limit) {
  slong length = FLINT_MIN(poly->length, limit);
  slong ne = (length + 1) / 2;
  slong no = length / 2;
  fmpz_poly_fit_length(even, ne);
  fmpz_poly_fit_length(odd, no);
  for (slong i = 0; i < ne; i++) {
    fmpz_set(even->coeffs + i, poly->coeffs + 2 * i);
  }
  for (slong i = 0; i < no; i++) {
    fmpz_set(odd->coeffs + i, poly->coeffs + 2 * i + 1);
  }
  _fmpz_poly_set_length(even, ne);
  _fmpz_poly_set_length(odd, no);
  _fmpz_poly_normalise(even);
  _fmpz_poly_normalise(odd);
}

// Bostan--Mori (2021), Algorithm 1, adapted.
static void complement(gf_state_t *state, fmpz_t out, int d) {
  fmpz_poly_set_trunc(state->denominator, state->source, (slong)d + 1);
  if (state->denominator->length <= 2) {
    // Q = 1 - az gives a^d
    fmpz_poly_get_coeff_fmpz(out, state->denominator, 1);
    fmpz_neg(out, out);
    fmpz_pow_ui(out, out, (ulong)d);
    return;
  }
  int derivative = 1;
  for (int t = d; t > 1; t /= 2) {
    slong length = (slong)(t / 2) + 1;
    split(state->qe, state->qo, state->denominator, (slong)t + 1);
    if (!derivative || (t % 2)) {
      if (derivative) {
        fmpz_poly_derivative(state->numerator, state->denominator);
        fmpz_poly_shift_left(state->numerator, state->numerator, 1);
        fmpz_poly_neg(state->numerator, state->numerator);
        derivative = 0;
      }
      split(state->pe, state->po, state->numerator, (slong)t + 1);
      if (t % 2) {
        fmpz_poly_mullow(state->numerator, state->po, state->qe, length);
        fmpz_poly_mullow(state->product, state->pe, state->qo, length);
      } else {
        fmpz_poly_mullow(state->numerator, state->pe, state->qe, length);
        fmpz_poly_mullow(state->product, state->po, state->qo, length - 1);
        fmpz_poly_shift_left(state->product, state->product, 1);
      }
      fmpz_poly_sub(state->numerator, state->numerator, state->product);
    }
    fmpz_poly_sqrlow(state->denominator, state->qe, length);
    fmpz_poly_sqrlow(state->product, state->qo, length - 1);
    fmpz_poly_shift_left(state->product, state->product, 1);
    fmpz_poly_sub(state->denominator, state->denominator, state->product);
    assert_unit_denominator(state->denominator);
  }
  // Q(0) = 1, so the coefficient is P_1 - P_0 Q_1
  if (derivative) {
    fmpz_poly_get_coeff_fmpz(out, state->denominator, 1);
    fmpz_neg(out, out);
  } else {
    fmpz_poly_get_coeff_fmpz(out, state->numerator, 1);
    if (state->numerator->length && state->denominator->length > 1) {
      fmpz_submul(out, state->numerator->coeffs,
                  state->denominator->coeffs + 1);
    }
  }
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
  fmpz_poly_one(state->source);
  for (int i = 1; i <= ctx->n; i++) {
    fmpz_poly_set_coeff_si(state->source, i, (slong)word[i] - ctx->q);
  }
  fmpz_set(sum, state->base);
  for (int t = 0; t < state->divisors.count; t++) {
    const fmpz *weight = fmpz_mat_entry(state->divisors.weight, t, 0);
    if (!fmpz_is_zero(weight)) {
      complement(state, state->term, state->divisors.value[t]);
      fmpz_submul(sum, weight, state->term);
    }
  }
}

void rank_gf(orb_ctx_t ctx, fmpz_t rank, const int *word) {
  compute_gf_divisor_sum(ctx, rank, word);
  fmpz_divexact_ui(rank, rank, (ulong)ctx->n);
}
