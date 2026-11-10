#include "orb/test.h"

static void check_cell(int n, int k) {
  orb_ctx_t ctx[WORD_METHOD_COUNT] = {0};
  int word[10] = {0}, recovered[10] = {0};
  fmpz_t expected, actual, total;
  ulong words = n_pow((ulong)k, (ulong)n);

  FMPZ_INIT(expected, actual, total);
  for (word_method_t method = 0; method < WORD_METHOD_COUNT; method++) {
    if (is_ctx_supported(n, k, method)) {
      ctx[method] = alloc_ctx(n, k, method);
    }
  }
  for (ulong code = 0; code < words; code++) {
    int lyndon;

    set_test_word(word, n, k, code);
    lyndon = get_test_period(word, n) == n;
    fmpz_add_ui(expected, expected, (ulong)lyndon);
    for (word_method_t method = 0; method < WORD_METHOD_COUNT; method++) {
      if (!ctx[method]) {
        continue;
      }
      rank_lyndon(actual, word, ctx[method]);
      CHECK(fmpz_equal(actual, expected));
      if (lyndon) {
        unrank_lyndon(recovered, expected, ctx[method]);
        CHECK(memcmp(word + 1, recovered + 1, (size_t)n * sizeof(int)) == 0);
      }
    }
  }
  count_lyndon(total, n, k);
  CHECK(fmpz_equal(total, expected));
  for (word_method_t method = 0; method < WORD_METHOD_COUNT; method++) {
    free_ctx(ctx[method]);
  }
  FMPZ_CLEAR(expected, actual, total);
}

int main(void) {
  const int limits[] = {0, 4, 9, 6, 5};

  for (int k = 1; k <= 4; k++) {
    for (int n = 1; n <= limits[k]; n++) {
      check_cell(n, k);
    }
  }
  flint_cleanup_master();
  puts("lyndon: every small-word threshold and Lyndon rank checked by "
       "enumeration");
  return 0;
}
