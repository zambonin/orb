#include "orb/math.h"
#include "orb/word.h"

// KRR (2016), Lemma 24, proof.
static void lemma_24_alpha(orb_ctx_t ctx, int n) {
  krr_state_t *state = &ctx->state.krr;
  const int *w = state->neck;
  for (int i = 0; i <= n; i++) {
    for (int j = 0; j <= n; j++) {
      fmpz_zero(fmpz_mat_entry(state->beta, i, j));
    }
  }
  for (int s = 1; s < n; s++) {
    int ell = 0;
    for (int k = s; k < n; k++) {
      int limit = w[k + 1] - 1 + (k == n - 1);
      int j = n - k - 1;
      if (limit > w[ell + 1]) {
        fmpz *b = fmpz_mat_entry(state->beta, 0, j);
        fmpz_add_ui(b, b, (ulong)(limit - w[ell + 1]));
      }
      if (limit >= w[ell + 1]) {
        fmpz *b = fmpz_mat_entry(state->beta, ell + 1, j);
        fmpz_add_ui(b, b, 1);
      }

      if (w[k + 1] == w[ell + 1]) {
        ell++;
      } else if (w[k + 1] > w[ell + 1]) {
        ell = 0;
      } else {
        assert_self_minimal(w[k + 1], w[ell + 1]);
      }
    }
  }
}

static void zero_prefix(fmpz_mat_t column, int n) {
  for (int i = 0; i <= n; i++) {
    fmpz_zero(fmpz_mat_entry(column, i, 0));
  }
}

// KRR (2016), Lemma 15(i), Lemma 25.
static void lemma_15_dynamic(orb_ctx_t ctx, fmpz_t out, int n) {
  krr_state_t *state = &ctx->state.krr;
  lemma_24_alpha(ctx, n);
  zero_prefix(state->from0, n);
  zero_prefix(state->to0, n);
  fmpz_one(fmpz_mat_entry(state->from0, 0, 0));
  fmpz_one(fmpz_mat_entry(state->to0, 0, 0));
  fmpz_set(out, fmpz_mat_entry(state->beta, 0, 0));
  for (int j = 1; j <= n; j++) {
    zero_prefix(state->next_from0, n);
    zero_prefix(state->next_to0, n);
    fmpz_mul_ui(fmpz_mat_entry(state->next_from0, n, 0),
                fmpz_mat_entry(state->from0, n, 0), (ulong)ctx->q);
    for (int i = 0; i < n; i++) {
      ulong reset = (ulong)(ctx->q - state->neck[i + 1]);
      int accepted = state->neck[i + 1] - 1 + (i == n - 1);
      ulong accept = (ulong)accepted;
      fmpz_addmul_ui(fmpz_mat_entry(state->next_from0, 0, 0),
                     fmpz_mat_entry(state->from0, i, 0), reset);
      fmpz_addmul_ui(fmpz_mat_entry(state->next_from0, n, 0),
                     fmpz_mat_entry(state->from0, i, 0), accept);
      fmpz_mul_ui(fmpz_mat_entry(state->next_to0, i, 0),
                  fmpz_mat_entry(state->to0, 0, 0), reset);
      if (i < n - 1) {
        fmpz_add(fmpz_mat_entry(state->next_from0, i + 1, 0),
                 fmpz_mat_entry(state->next_from0, i + 1, 0),
                 fmpz_mat_entry(state->from0, i, 0));
        fmpz_add(fmpz_mat_entry(state->next_to0, i, 0),
                 fmpz_mat_entry(state->next_to0, i, 0),
                 fmpz_mat_entry(state->to0, i + 1, 0));
      }
    }
    fmpz_mat_swap(state->from0, state->next_from0);
    fmpz_mat_swap(state->to0, state->next_to0);
    for (int i = 0; i < n; i++) {
      fmpz_addmul(out, fmpz_mat_entry(state->beta, i, j),
                  fmpz_mat_entry(state->to0, i, 0));
    }
  }
  fmpz_add(out, out, fmpz_mat_entry(state->from0, n, 0));
}

// KRR (2016), Theorem 17.
void rank_krr(orb_ctx_t ctx, fmpz_t out, const int *word) {
  krr_state_t *state = &ctx->state.krr;

  find_largest_necklace(state->normalized, word, ctx->n, ctx->q);
  fmpz_zero(out);
  for (int d = 1; d <= ctx->n; d++) {
    int mu = ctx->n % d == 0 ? n_moebius_mu((ulong)(ctx->n / d)) : 0;
    if (mu == 0) {
      continue;
    }
    find_largest_necklace(state->neck, state->normalized, d, ctx->q);
    lemma_15_dynamic(ctx, state->term, d);
    if (mu == 1) {
      fmpz_add(out, out, state->term);
    } else {
      fmpz_sub(out, out, state->term);
    }
  }
  fmpz_divexact_ui(out, out, (ulong)ctx->n);
}
