#include "orb/test.h"

static void check_cell(int n, int k, flint_rand_t state) {
  orb_ctx_t ctx[WORD_METHOD_COUNT];
  int *word, *reference;
  fmpz_t total, rank, actual, expected;

  word = flint_calloc((size_t)n + 1, sizeof(*word));
  reference = flint_calloc((size_t)n + 1, sizeof(*reference));
  FMPZ_INIT(total, rank, actual, expected);
  count_lyndon(total, n, k);
  for (word_method_t method = 0; method < WORD_METHOD_COUNT; method++) {
    ctx[method] = alloc_ctx(n, k, method);
  }
  for (int sample = 0; sample < 16; sample++) {
    if (sample == 0) {
      fmpz_one(rank);
    } else if (sample == 1) {
      fmpz_set(rank, total);
    } else {
      fmpz_randm(rank, state, total);
      fmpz_add_ui(rank, rank, 1);
    }
    unrank_lyndon(reference, rank, ctx[WORD_METHOD_GF]);
    CHECK(get_test_period(reference, n) == n);
    for (word_method_t method = 0; method < WORD_METHOD_COUNT; method++) {
      unrank_lyndon(word, rank, ctx[method]);
      CHECK(memcmp(word + 1, reference + 1, (size_t)n * sizeof(int)) == 0);
      rank_lyndon(actual, word, ctx[method]);
      CHECK(fmpz_equal(actual, rank));
    }
    for (int i = 1; i <= n; i++) {
      word[i] = 1 + (int)n_randint(state, (ulong)k);
    }
    memcpy(reference + 1, word + 1, (size_t)n * sizeof(int));
    rank_lyndon(expected, word, ctx[WORD_METHOD_GF]);
    for (word_method_t method = 0; method < WORD_METHOD_COUNT; method++) {
      rank_lyndon(actual, word, ctx[method]);
      CHECK(fmpz_equal(actual, expected));
      CHECK(memcmp(word + 1, reference + 1, (size_t)n * sizeof(int)) == 0);
    }
  }
  for (word_method_t method = 0; method < WORD_METHOD_COUNT; method++) {
    free_ctx(ctx[method]);
  }
  FMPZ_CLEAR(total, rank, actual, expected);
  flint_free(word);
  flint_free(reference);
}

int main(void) {
  const int cells[][2] = {{1, 2},  {1, INT_MAX}, {2, INT_MAX}, {4, INT_MAX},
                          {32, 2}, {60, 16},     {64, 8192},   {128, 2}};
  flint_rand_t state;

  flint_rand_init(state);
  flint_rand_set_seed(state, 20261101, 7);
  for (size_t i = 0; i < ARRAY_LENGTH(cells); i++) {
    check_cell(cells[i][0], cells[i][1], state);
  }
  flint_rand_clear(state);
  flint_cleanup_master();
  puts("roundtrip: all methods agree and invert ranks, including multiword "
       "integers");
  return 0;
}
