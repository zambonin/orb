#include "orb/math.h"
#include "orb/alloc.h"

void count_weighted(fmpz_t out, const divisor_terms_t *terms, int n, int q) {
  fmpz_t power;
  fmpz_init(power);
  fmpz_zero(out);
  for (int t = 0; t < terms->count; t++) {
    if (!fmpz_is_zero(fmpz_mat_entry(terms->weight, t, 0))) {
      fmpz_ui_pow_ui(power, (ulong)q, (ulong)terms->value[t]);
      fmpz_addmul(out, fmpz_mat_entry(terms->weight, t, 0), power);
    }
  }
  fmpz_divexact_ui(out, out, (ulong)n);
  fmpz_clear(power);
}

void count_lyndon(fmpz_t out, int n, int q) {
  divisor_terms_t terms;

  assert_linear_length(n);
  assert_alphabet(q, 1);
  init_lyndon_terms(&terms, n);
  count_weighted(out, &terms, n, q);
  clear_divisor_terms(&terms);
}

int search_first(int lo, int hi, search_predicate_t predicate, void *context) {
  while (lo < hi) {
    unsigned int span = (unsigned int)hi - (unsigned int)lo;
    int mid = lo + (int)(span / 2);
    if (predicate(mid, context)) {
      hi = mid;
    } else {
      lo = mid + 1;
    }
  }
  return lo;
}
