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

static void candidate_numerator(gf_state_t *state, fmpz_t out, int first,
                                int m, int deficit) {
  fmpz_poly_set_coeff_si(state->source, m, -(slong)deficit);
  fmpz_set(out, state->fixed);
  for (int t = first; t < state->divisors.count; t++) {
    const fmpz *weight = fmpz_mat_entry(state->divisors.weight, t, 0);
    if (!fmpz_is_zero(weight)) {
      complement(state, state->term, state->divisors.value[t]);
      fmpz_submul(out, weight, state->term);
    }
  }
}

// D(t) = D(1)t + (D(2) - 2D(1))t(t - 1)/2
static void quadratic_deficit(orb_ctx_t ctx, ulong t) {
  gf_state_t *state = &ctx->state.gf;
  fmpz_set_ui(state->term, t);
  fmpz_mul_ui(state->term, state->term, t ? t - 1 : 0);
  fmpz_divexact_ui(state->term, state->term, 2);
  fmpz_mul(ctx->candidate, state->quadratic, state->term);
  fmpz_addmul_ui(ctx->candidate, state->linear, t);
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

static int select_by_search(orb_ctx_t ctx, int m, int first, int active) {
  gf_state_t *state = &ctx->state.gf;
  // for 2m <= n < 3m, the deficit is quadratic in t
  int quadratic = m > ctx->n / 3 && ctx->q - first > 3;

  if (quadratic) {
    candidate_numerator(state, ctx->candidate, active, m, 1);
    fmpz_sub(state->linear, ctx->selected, ctx->candidate);
    candidate_numerator(state, ctx->candidate, active, m, 2);
    fmpz_sub(state->quadratic, ctx->selected, ctx->candidate);
    fmpz_submul_ui(state->quadratic, state->linear, 2);
    fmpz_sub(state->gap, ctx->selected, ctx->target);
  }

  int lower = 0;
  int upper = ctx->q - first;
  while (lower < upper) {
    int t = lower + (upper - lower + 1) / 2;
    int passes;
    if (quadratic) {
      quadratic_deficit(ctx, (ulong)t);
      passes = fmpz_cmp(ctx->candidate, state->gap) <= 0;
    } else {
      candidate_numerator(state, ctx->candidate, active, m, t);
      passes = fmpz_cmp(ctx->candidate, ctx->target) >= 0;
      if (passes) {
        fmpz_set(ctx->selected, ctx->candidate);
      }
    }
    if (passes) {
      lower = t;
    } else {
      upper = t - 1;
    }
  }
  if (quadratic) {
    quadratic_deficit(ctx, (ulong)lower);
    fmpz_sub(ctx->selected, ctx->selected, ctx->candidate);
  }
  fmpz_poly_set_coeff_si(state->source, m, -(slong)lower);
  return ctx->q - lower;
}

// for 2m > n, the mass is linear in q - c
static int select_tail(orb_ctx_t ctx, int m, int first,
                       const fmpz *full_weight, int *tail_ready) {
  gf_state_t *state = &ctx->state.gf;
  if (first == ctx->q || full_weight == NULL) {
    return first;
  }
  if (!*tail_ready) {
    fmpz_poly_inv_series(state->numerator, state->source,
                         (slong)ctx->n - m + 1);
    *tail_ready = 1;
  }
  fmpz_poly_get_coeff_fmpz(state->term, state->numerator, ctx->n - m);
  fmpz_mul_ui(state->term, state->term, (ulong)ctx->n);
  fmpz_mul(state->term, state->term, full_weight);
  assert_mass_nonnegative(state->term);
  if (fmpz_is_zero(state->term)) {
    return first;
  }

  fmpz_sub(ctx->candidate, ctx->selected, ctx->target);
  assert_mass_nonnegative(ctx->candidate);
  ulong range = (ulong)(ctx->q - first);
  ulong skip;
  if (range == 1) {
    skip = fmpz_cmp(ctx->candidate, state->term) >= 0;
  } else {
    fmpz_fdiv_q(ctx->candidate, ctx->candidate, state->term);
    skip = fmpz_cmp_ui(ctx->candidate, range) >= 0
               ? range
               : fmpz_get_ui(ctx->candidate);
  }
  fmpz_submul_ui(ctx->selected, state->term, skip);
  return ctx->q - (int)skip;
}

void unrank_gf(int *word, const fmpz_t rank, orb_ctx_t ctx) {
  gf_state_t *state = &ctx->state.gf;
  fmpz_mul_ui(ctx->target, rank, (ulong)ctx->n);
  fmpz_set(ctx->selected, state->base);
  fmpz_set(state->fixed, state->base);
  fmpz_poly_one(state->source);
  for (int i = 1; i <= ctx->n; i++) {
    word[i] = ctx->q;
  }
  int p = 1;
  int active = 0;
  int tail_ready = 0;
  int last = state->divisors.count - 1;
  const fmpz *full_weight = NULL;
  if (last >= 0 && state->divisors.value[last] == ctx->n &&
      !fmpz_is_zero(fmpz_mat_entry(state->divisors.weight, last, 0))) {
    full_weight = fmpz_mat_entry(state->divisors.weight, last, 0);
  }
  for (int m = 1; m <= ctx->n; m++) {
    int first = m == 1 ? 1 : word[m - p];
    int label;
    if (m > ctx->n / 2) {
      label = select_tail(ctx, m, first, full_weight, &tail_ready);
    } else {
      while (active < state->divisors.count &&
             state->divisors.value[active] < m) {
        if (!fmpz_is_zero(fmpz_mat_entry(state->divisors.weight, active, 0))) {
          complement(state, state->term, state->divisors.value[active]);
          fmpz_submul(state->fixed,
                      fmpz_mat_entry(state->divisors.weight, active, 0),
                      state->term);
        }
        active++;
      }
      label = select_by_search(ctx, m, first, active);
    }
    word[m] = label;
    if (label > first) {
      p = m;
    }
  }
  fmpz_divexact_ui(ctx->selected, ctx->selected, (ulong)ctx->n);
}
