#include "orb/alloc.h"
#include "orb/math.h"

void init_divisor_terms(divisor_terms_t *terms, int n) {
  terms->count = 0;
  for (int d = 1; d <= n; d++) {
    terms->count += n % d == 0;
  }
  terms->value = flint_malloc((size_t)terms->count * sizeof(int));
  fmpz_mat_init(terms->weight, terms->count, 1);
  for (int d = 1, t = 0; d <= n; d++) {
    if (n % d == 0) {
      terms->value[t++] = d;
    }
  }
}

void clear_divisor_terms(divisor_terms_t *terms) {
  flint_free(terms->value);
  fmpz_mat_clear(terms->weight);
}

void init_lyndon_terms(divisor_terms_t *terms, int n) {
  int *mu;
  unsigned char *composite;

  init_divisor_terms(terms, n);

  mu = flint_malloc(((size_t)n + 1) * sizeof(*mu));
  composite = flint_calloc((size_t)n + 1, sizeof(*composite));
  mu[0] = 0;
  for (int i = 1; i <= n; i++) {
    mu[i] = 1;
  }
  for (int p = 2; p <= n; p++) {
    if (composite[p]) {
      continue;
    }
    for (size_t j = (size_t)p; j <= (size_t)n; j += (size_t)p) {
      mu[j] = -mu[j];
      if (j > (size_t)p) {
        composite[j] = 1;
      }
    }
    if (p <= n / p) {
      size_t square = (size_t)p * (size_t)p;
      for (size_t j = square; j <= (size_t)n; j += square) {
        mu[j] = 0;
      }
    }
  }
  for (int t = 0; t < terms->count; t++) {
    fmpz_set_si(fmpz_mat_entry(terms->weight, t, 0), mu[n / terms->value[t]]);
  }
  flint_free(composite);
  flint_free(mu);
}

static void init_gf(orb_ctx_t ctx, divisor_terms_t terms, const fmpz_t total) {
  gf_state_t *state = &ctx->state.gf;
  state->threshold = NULL;
  state->divisors = terms;
  FMPZ_INIT(state->base, state->term, state->fixed, state->linear,
            state->quadratic, state->gap);
  fmpz_set(ctx->total, total);
  fmpz_mul_ui(state->base, total, (ulong)ctx->n);
  FMPZ_POLY_INIT(state->source, state->numerator, state->denominator, state->pe,
                 state->po, state->qe, state->qo, state->product);
}

static void clear_gf(orb_ctx_t ctx) {
  gf_state_t *state = &ctx->state.gf;
  clear_divisor_terms(&state->divisors);
  flint_free(state->threshold);
  FMPZ_CLEAR(state->base, state->term, state->fixed, state->linear,
             state->quadratic, state->gap);
  FMPZ_POLY_CLEAR(state->source, state->numerator, state->denominator,
                  state->pe, state->po, state->qe, state->qo, state->product);
}

static void init_krr(orb_ctx_t ctx) {
  krr_state_t *state = &ctx->state.krr;
  int n = ctx->n;

  state->normalized = flint_calloc((size_t)n + 2, sizeof(int));
  state->neck = flint_calloc((size_t)n + 2, sizeof(int));
  fmpz_mat_init(state->beta, n + 1, n + 1);
  FMPZ_POLY_INIT(state->denominator, state->paths, state->accepting,
                 state->product);
  if (ctx->method == WORD_METHOD_KRR_DP) {
    FMPZ_MAT_INIT(n + 1, 1, state->from0, state->to0, state->next_from0,
                  state->next_to0);
  }
  FMPZ_INIT(state->tmp, state->term);
}

static void clear_krr(orb_ctx_t ctx) {
  krr_state_t *state = &ctx->state.krr;
  flint_free(state->normalized);
  flint_free(state->neck);
  fmpz_mat_clear(state->beta);
  if (ctx->method == WORD_METHOD_KRR_DP) {
    FMPZ_MAT_CLEAR(state->from0, state->to0, state->next_from0,
                   state->next_to0);
  }
  FMPZ_POLY_CLEAR(state->denominator, state->paths, state->accepting,
                  state->product);
  FMPZ_CLEAR(state->tmp, state->term);
}

static void init_sw(orb_ctx_t ctx) {
  sw_state_t *state = &ctx->state.sw;
  int n = ctx->n;
  size_t width = (size_t)n + 2;

  fmpz_mat_init(state->power, n + 2, 1);
  fmpz_one(fmpz_mat_entry(state->power, 0, 0));
  for (int i = 1; i <= n + 1; i++) {
    fmpz_mul_ui(fmpz_mat_entry(state->power, i, 0),
                fmpz_mat_entry(state->power, i - 1, 0), (ulong)ctx->q);
  }
  fmpz_mat_init(state->B, n + 2, n + 2);
  state->neck = flint_malloc(width * sizeof(int));
  state->suf = flint_malloc(width * width * sizeof(int));
  state->threshold = NULL;
  FMPZ_INIT(state->tmp, state->term);
}

static void clear_sw(orb_ctx_t ctx) {
  sw_state_t *state = &ctx->state.sw;
  FMPZ_MAT_CLEAR(state->power, state->B);
  flint_free(state->neck);
  flint_free(state->suf);
  flint_free(state->threshold);
  FMPZ_CLEAR(state->tmp, state->term);
}

static orb_ctx_t alloc_ctx_base(int n, int q, word_method_t method) {
  orb_ctx_t ctx;

  assert_ctx_parameters(n, q, method);
  ctx = flint_malloc(sizeof(*ctx));
  ctx->method = method;
  ctx->n = n;
  ctx->q = q;
  FMPZ_INIT(ctx->total, ctx->candidate, ctx->target, ctx->selected);
  return ctx;
}

orb_ctx_t alloc_ctx(int n, int q, word_method_t method) {
  orb_ctx_t ctx = alloc_ctx_base(n, q, method);
  divisor_terms_t terms;

  init_lyndon_terms(&terms, n);
  count_weighted(ctx->total, &terms, n, q);

  switch (method) {
  case WORD_METHOD_SW:
    clear_divisor_terms(&terms);
    init_sw(ctx);
    break;
  case WORD_METHOD_GF:
    init_gf(ctx, terms, ctx->total);
    break;
  default:
    clear_divisor_terms(&terms);
    init_krr(ctx);
  }
  return ctx;
}

void free_ctx(orb_ctx_t ctx) {
  if (!ctx) {
    return;
  }
  switch (ctx->method) {
  case WORD_METHOD_SW:
    clear_sw(ctx);
    break;
  case WORD_METHOD_GF:
    clear_gf(ctx);
    break;
  default:
    clear_krr(ctx);
  }
  FMPZ_CLEAR(ctx->total, ctx->candidate, ctx->target, ctx->selected);
  flint_free(ctx);
}

static void init_dense(fmpz_mat_t dense, int n, const int *keys,
                       const fmpz *values, size_t count) {
  unsigned char *seen;

  fmpz_mat_init(dense, n + 1, 1);
  seen = flint_calloc((size_t)n + 1, 1);
  for (size_t i = 0; i < count; i++) {
    int d = keys[i];
    assert_mass_divisor(d, n, seen);
    seen[d] = 1;
    fmpz_set(fmpz_mat_entry(dense, d, 0), values + i);
  }
  flint_free(seen);
}

static necklace_mass_t *alloc_mass(int n, int q, fmpz_mat_t mass) {
  necklace_mass_t *model = flint_calloc(1, sizeof(*model));
  divisor_terms_t terms;

  model->n = n;
  model->q = q;
  fmpz_mat_init(model->mass, 0, 0);
  fmpz_mat_swap(model->mass, mass);
  fmpz_init(model->total);
  init_divisor_terms(&terms, n);
  compute_necklace_weights(&terms, model->mass, n);
  count_weighted(model->total, &terms, n, q);
  if (n > 1 && q > 1 && !fmpz_is_zero(model->total)) {
    model->ctx = alloc_ctx_base(n, q, WORD_METHOD_GF);
    init_gf(model->ctx, terms, model->total);
  } else {
    clear_divisor_terms(&terms);
  }
  return model;
}

necklace_mass_t *alloc_necklace_mass(int n, int q, const int *periods,
                                     const fmpz *masses, size_t count) {
  fmpz_mat_t mass;
  necklace_mass_t *model;

  assert_mass_arguments(n, q, periods, masses, count);
  init_dense(mass, n, periods, masses, count);
  for (int d = 1; d <= n; d++) {
    assert_mass_nonnegative(fmpz_mat_entry(mass, d, 0));
  }
  model = alloc_mass(n, q, mass);
  fmpz_mat_clear(mass);
  return model;
}

necklace_mass_t *alloc_necklace_weights(int n, int q, const int *divisors,
                                        const fmpz *weights, size_t count,
                                        const fmpz_t scale) {
  fmpz_mat_t dense, mass;
  divisor_terms_t all;
  necklace_mass_t *model;

  assert_mass_arguments(n, q, divisors, weights, count);
  assert_mass_scale(scale);
  init_dense(dense, n, divisors, weights, count);
  fmpz_mat_init(mass, n + 1, 1);
  init_divisor_terms(&all, n);
  compute_necklace_masses(mass, dense, &all, scale);
  clear_divisor_terms(&all);
  fmpz_mat_clear(dense);
  model = alloc_mass(n, q, mass);
  fmpz_mat_clear(mass);
  return model;
}

void free_necklace_mass(necklace_mass_t *model) {
  if (!model) {
    return;
  }
  free_ctx(model->ctx);
  fmpz_mat_clear(model->mass);
  fmpz_clear(model->total);
  flint_free(model);
}
