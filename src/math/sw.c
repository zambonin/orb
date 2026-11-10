#include "orb/math.h"
#include "orb/word.h"

// Sawada--Williams (2017), Algorithm 2, lines 3--6.
static void algorithm_2_b(orb_ctx_t ctx, int length) {
  sw_state_t *state = &ctx->state.sw;
  const int *neck = state->neck;
  fmpz_set_ui(fmpz_mat_entry(state->B, 0, 0), 1);
  for (int t = 1; t <= length; t++) {
    fmpz_set_ui(fmpz_mat_entry(state->B, t, t), 0);
    for (int j = t - 1; j >= 0; j--) {
      int coef = ctx->q - neck[j + 1];
      fmpz_set(fmpz_mat_entry(state->B, t, j),
               fmpz_mat_entry(state->B, t, j + 1));
      if (coef) {
        fmpz_addmul_ui(fmpz_mat_entry(state->B, t, j),
                       fmpz_mat_entry(state->B, t - j - 1, 0), (ulong)coef);
      }
    }
  }
}

// Sawada--Williams (2017), Algorithm 2, lines 8--12.
static void algorithm_2_suf(orb_ctx_t ctx, int length) {
  sw_state_t *state = &ctx->state.sw;
  int W = ctx->n + 2;
  const int *neck = state->neck;

  for (int i = 2; i <= length; i++) {
    int s = i;
    for (int j = i; j <= length; j++) {
      if (neck[j] > neck[j - s + 1]) {
        s = j + 1;
      }
      state->suf[(i * W) + j] = j - s + 1;
    }
  }
}

// Sawada--Williams (2017), Algorithm 2.
static void algorithm_2(orb_ctx_t ctx, fmpz_t out, int length) {
  sw_state_t *state = &ctx->state.sw;
  int W = ctx->n + 2;
  const int *neck = state->neck;

  algorithm_2_b(ctx, length);
  algorithm_2_suf(ctx, length);
  fmpz_set_ui(out, (ulong)get_fkm_period(neck, length));
  for (int t = 1; t <= length; t++) {
    for (int j = 0; j < length; j++) {
      if (j + t <= length) {
        int coef = neck[j + 1] - 1;
        if (coef) {
          fmpz_mul_ui(state->tmp, fmpz_mat_entry(state->B, t - 1, 0),
                      (ulong)coef);
          fmpz_addmul(out, state->tmp,
                      fmpz_mat_entry(state->power, length - t - j, 0));
        }
      } else {
        int s =
            (j < length - t + 2) ? 0 : state->suf[((length - t + 2) * W) + j];
        if (neck[j + 1] > neck[s + 1]) {
          int coef = neck[j + 1] - neck[s + 1] - 1;
          fmpz_add(out, out, fmpz_mat_entry(state->B, length - j + s, s + 1));
          if (coef) {
            fmpz_addmul_ui(out, fmpz_mat_entry(state->B, length - j - 1, 0),
                           (ulong)coef);
          }
        }
      }
    }
  }
}

// Sawada--Williams (2017), Theorem 1.
void rank_sw(orb_ctx_t ctx, fmpz_t out, const int *w) {
  sw_state_t *state = &ctx->state.sw;
  int n = ctx->n;

  if (!is_prenecklace(w, n)) {
    if (state->threshold == NULL) {
      state->threshold = flint_malloc(((size_t)n + 1) * sizeof(int));
    }
    find_largest_necklace(state->threshold, w, n, ctx->q);
    w = state->threshold;
  }
  fmpz_set_ui(out, 0);
  for (int i = 1; i <= n; i++) {
    int mu = n % i == 0 ? n_moebius_mu((ulong)(n / i)) : 0;
    if (mu == 0) {
      continue;
    }
    find_largest_necklace(state->neck, w, i, ctx->q);
    algorithm_2(ctx, state->term, i);
    if (mu == 1) {
      fmpz_add(out, out, state->term);
    } else {
      fmpz_sub(out, out, state->term);
    }
  }
  fmpz_fdiv_q_ui(out, out, (ulong)n);
}
