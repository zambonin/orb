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

void compute_necklace_weights(divisor_terms_t *terms, const fmpz_mat_t mass,
                              int n) {
  fmpz_t term;

  fmpz_init(term);
  fmpz_mat_zero(terms->weight);
  for (int i = 0; i < terms->count; i++) {
    int d = terms->value[i];
    fmpz *lambda = fmpz_mat_entry(terms->weight, i, 0);
    for (int j = i; j < terms->count; j++) {
      int e = terms->value[j];
      int mu = e % d == 0 ? n_moebius_mu((ulong)(e / d)) : 0;
      const fmpz *period_mass = fmpz_mat_entry(mass, e, 0);
      if (mu != 0 && !fmpz_is_zero(period_mass)) {
        fmpz_mul_ui(term, period_mass, n / e);
        if (mu > 0) {
          fmpz_add(lambda, lambda, term);
        } else {
          fmpz_sub(lambda, lambda, term);
        }
      }
    }
  }
  fmpz_clear(term);
}

void compute_necklace_masses(fmpz_mat_t mass, const fmpz_mat_t weights,
                             const divisor_terms_t *terms, const fmpz_t scale) {
  fmpz_mat_zero(mass);
  for (int i = 0; i < terms->count; i++) {
    int e = terms->value[i];
    fmpz *value = fmpz_mat_entry(mass, e, 0);
    for (int j = i; j < terms->count; j++) {
      int d = terms->value[j];
      const fmpz *weight = fmpz_mat_entry(weights, d, 0);
      if (d % e == 0 && !fmpz_is_zero(weight)) {
        fmpz_add(value, value, weight);
      }
    }
    if (fmpz_is_zero(value)) {
      continue;
    }
    fmpz_mul_ui(value, value, e);
    assert_mass_weight(value, scale);
    fmpz_divexact(value, value, scale);
  }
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
