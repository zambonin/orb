#include "orb/math.h"
#include "orb/alloc.h"

void count_lyndon(fmpz_t out, int n, int q) {
  fmpz_t term;
  assert_linear_length(n);
  assert_alphabet(q, 1);
  fmpz_init(term);
  fmpz_zero(out);
  for (int d = 1; d <= n; d++) {
    int mu = n % d == 0 ? n_moebius_mu((ulong)(n / d)) : 0;
    if (mu) {
      fmpz_ui_pow_ui(term, (ulong)q, (ulong)d);
      if (mu > 0) {
        fmpz_add(out, out, term);
      } else {
        fmpz_sub(out, out, term);
      }
    }
  }
  fmpz_divexact_ui(out, out, (ulong)n);
  fmpz_clear(term);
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
