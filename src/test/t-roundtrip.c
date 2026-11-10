#include "orb/test.h"

static void check_cell(int n, int k) {
  orb_ctx_t ctx = alloc_ctx(n, k, WORD_METHOD_SW);
  int word[10] = {0}, recovered[10] = {0};
  fmpz_t expected, actual, total;
  ulong words = n_pow((ulong)k, (ulong)n);
  FMPZ_INIT(expected, actual, total);
  for (ulong code = 0; code < words; code++) {
    set_test_word(word, n, k, code);
    int lyndon = get_test_period(word, n) == n;
    fmpz_add_ui(expected, expected, (ulong)lyndon);
    rank_lyndon(actual, word, ctx);
    CHECK(fmpz_equal(actual, expected));
    if (lyndon) {
      unrank_lyndon(recovered, expected, ctx);
      CHECK(memcmp(word + 1, recovered + 1, (size_t)n * sizeof(int)) == 0);
    }
  }
  count_lyndon(total, n, k);
  CHECK(fmpz_equal(total, expected));
  free_ctx(ctx);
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
  puts("lyndon: enumerated thresholds and inverse ranks checked");
  return 0;
}
