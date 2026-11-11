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
} unrank_search_t;

static int passes_rank(int symbol, void *context) {
  unrank_search_t *search = context;
  orb_ctx_t ctx = search->ctx;
  search->word[search->position] = symbol;
  rank_lyndon(ctx->candidate, search->word, ctx);
  if (fmpz_cmp(ctx->candidate, ctx->target) < 0) {
    return 0;
  }
  fmpz_set(ctx->selected, ctx->candidate);
  return 1;
}

void unrank_lyndon(int *word, const fmpz_t rank, orb_ctx_t ctx) {
  unrank_search_t search = {.ctx = ctx, .word = word};
  int period = 1;
  assert_rank(rank, ctx->total);
  fmpz_set(ctx->target, rank);
  fmpz_set(ctx->selected, ctx->total);
  fill_word(word, ctx->n, ctx->q);
  for (int m = 1; m <= ctx->n; m++) {
    int first = m == 1 ? 1 : word[m - period];
    search.position = m;
    word[m] = search_first(first, ctx->q, passes_rank, &search);
    if (word[m] > first) {
      period = m;
    }
  }
}
