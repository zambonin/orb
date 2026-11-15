#include "orb/word.h"
#include "orb/math.h"

void fill_word(int *word, int n, int symbol) {
  for (int i = 1; i <= n; i++) {
    word[i] = symbol;
  }
}

// Sawada--Williams (2017), Algorithm 1, Lyn, adapted.
int scan_fkm(const int *w, int n, int *drop) {
  int p = 1;
  *drop = 0;
  for (int i = 2; i <= n; i++) {
    if (w[i] < w[i - p]) {
      *drop = 1;
      return p;
    }
    if (w[i] > w[i - p]) {
      p = i;
    }
  }
  return p;
}

int get_fkm_period(const int *w, int n) {
  int drop = 0;
  return scan_fkm(w, n, &drop);
}

int is_prenecklace(const int *w, int n) {
  int drop = 0;
  (void)scan_fkm(w, n, &drop);
  return !drop;
}

int get_necklace_period(const int *w, int n) {
  int drop = 0;
  int p = scan_fkm(w, n, &drop);
  return !drop && n % p == 0 ? p : 0;
}

int is_necklace(const int *w, int n) {
  return get_necklace_period(w, n) != 0;
}

// Sawada--Williams (2017), Algorithm 1, LargestNecklace.
void find_largest_necklace(int *neck, const int *w, int n, int q) {
  for (int i = 1; i <= n; i++) {
    neck[i] = w[i];
  }
  while (!is_necklace(neck, n)) {
    int p = get_fkm_period(neck, n);
    neck[p]--;
    for (int i = p + 1; i <= n; i++) {
      neck[i] = q;
    }
  }
}

void find_least_rotation(int *rot, const int *v, int n) {
  int best = 0;
  for (int s = 1; s < n; s++) {
    for (int i = 0; i < n; i++) {
      int d = v[1 + (((size_t)s + i) % n)] - v[1 + (((size_t)best + i) % n)];
      if (d < 0) {
        best = s;
      }
      if (d != 0) {
        break;
      }
    }
  }
  for (int i = 0; i < n; i++) {
    rot[1 + i] = v[1 + (((size_t)best + i) % n)];
  }
}

void rank_lyndon(fmpz_t rank, const int *word, orb_ctx_t ctx) {
  assert_word(word, ctx->n, ctx->q);
  switch (ctx->method) {
  case WORD_METHOD_SW:
    rank_sw(ctx, rank, word);
    break;
  case WORD_METHOD_GF:
    rank_gf(ctx, rank, word);
    break;
  default:
    rank_krr(ctx, rank, word);
  }
}

typedef struct {
  orb_ctx_t ctx;
  int *word;
  int position;
  const fmpz *rank;
} unrank_search_t;

static int passes_rank(int symbol, void *context) {
  unrank_search_t *search = context;
  orb_ctx_t ctx = search->ctx;

  search->word[search->position] = symbol;
  if (ctx->method == WORD_METHOD_GF) {
    compute_gf_divisor_sum(ctx, ctx->candidate, search->word);
  } else {
    rank_lyndon(ctx->candidate, search->word, ctx);
  }
  if (fmpz_cmp(ctx->candidate, search->rank) < 0) {
    return 0;
  }
  fmpz_set(ctx->selected, ctx->candidate);
  return 1;
}

// Sawada--Williams (2017), Section 4; KRR (2016), Theorem 18.
static void unrank_search(int *word, const fmpz_t rank, orb_ctx_t ctx) {
  unrank_search_t search = {.ctx = ctx, .word = word, .rank = ctx->target};
  ulong scale = ctx->method == WORD_METHOD_GF ? (ulong)ctx->n : 1;
  int period = 1;

  fmpz_mul_ui(ctx->target, rank, scale);

  fmpz_mul_ui(ctx->selected, ctx->total, scale);
  fill_word(word, ctx->n, ctx->q);
  for (int m = 1; m <= ctx->n; m++) {
    int first = m == 1 ? 1 : word[m - period];
    search.position = m;
    word[m] = search_first(first, ctx->q, passes_rank, &search);
    if (word[m] > first) {
      period = m;
    }
  }
  if (scale != 1) {
    fmpz_divexact_ui(ctx->selected, ctx->selected, scale);
  }
}

void unrank_lyndon(int *word, const fmpz_t rank, orb_ctx_t ctx) {
  assert_rank(rank, ctx->total);
  if (ctx->method == WORD_METHOD_GF) {
    unrank_gf(word, rank, ctx);
  } else {
    unrank_search(word, rank, ctx);
  }
}

void get_total_mass(fmpz_t out, const necklace_mass_t *model) {
  fmpz_set(out, model->total);
}

void rank_necklace_mass(necklace_mass_t *model, const int *word,
                        const fmpz_t residual, fmpz_t rank) {
  int period;
  const fmpz *mass;
  fmpz_t cumulative;

  assert_word(word, model->n, model->q);
  period = get_necklace_period(word, model->n);
  assert_necklace_period(period);
  mass = fmpz_mat_entry(model->mass, period, 0);
  assert_mass_residual(residual, mass);
  fmpz_init(cumulative);
  if (model->ctx) {
    rank_gf(model->ctx, cumulative, word);
  } else {
    fmpz_mul_ui(cumulative, fmpz_mat_entry(model->mass, 1, 0), (ulong)word[1]);
  }
  fmpz_sub(cumulative, cumulative, mass);
  fmpz_add(rank, cumulative, residual);
  fmpz_clear(cumulative);
}

void unrank_necklace_mass(necklace_mass_t *model, const fmpz_t rank, int *word,
                          fmpz_t residual) {
  assert_rank(rank, model->total);
  if (model->q == 1) {
    fill_word(word, model->n, 1);
    fmpz_set(residual, rank);
  } else if (model->n == 1) {
    fmpz_t quotient;
    fmpz_init(quotient);
    fmpz_sub_ui(residual, rank, 1);
    fmpz_fdiv_qr(quotient, residual, residual,
                 fmpz_mat_entry(model->mass, 1, 0));
    word[1] = (int)fmpz_get_ui(quotient) + 1;
    fmpz_add_ui(residual, residual, 1);
    fmpz_clear(quotient);
  } else {
    unrank_search(word, rank, model->ctx);
    fmpz_sub(residual, rank, model->ctx->selected);
    fmpz_add(residual, residual,
             fmpz_mat_entry(model->mass, get_fkm_period(word, model->n), 0));
  }
}
