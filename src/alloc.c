#include "orb/alloc.h"
#include "orb/math.h"

static void init_sw(orb_ctx_t ctx) {
  sw_state_t *state = &ctx->state;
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
  sw_state_t *state = &ctx->state;
  FMPZ_MAT_CLEAR(state->power, state->B);
  flint_free(state->neck);
  flint_free(state->suf);
  flint_free(state->threshold);
  FMPZ_CLEAR(state->tmp, state->term);
}

orb_ctx_t alloc_ctx(int n, int q) {
  orb_ctx_t ctx;
  assert_length(n);
  assert_alphabet(q, 1);
  ctx = flint_malloc(sizeof(*ctx));
  ctx->n = n;
  ctx->q = q;
  FMPZ_INIT(ctx->total, ctx->candidate, ctx->target, ctx->selected);
  count_lyndon(ctx->total, n, q);
  init_sw(ctx);
  return ctx;
}

void free_ctx(orb_ctx_t ctx) {
  if (!ctx) {
    return;
  }
  clear_sw(ctx);
  FMPZ_CLEAR(ctx->total, ctx->candidate, ctx->target, ctx->selected);
  flint_free(ctx);
}
