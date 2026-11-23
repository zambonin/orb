#include "orb/test.h"

static void check_cell(int n, int k, ulong shift, const slong *mass,
                       const slong *weight) {
  const int periods[] = {1, 2, 3, 6};
  int count = n == 1 ? 1 : 4;
  fmpz_mat_t masses, weights;
  fmpz_t scale, total, rank, residual, actual;
  necklace_mass_t *models[2];
  int word[7] = {0}, recovered[7] = {0};
  ulong words = n_pow((ulong)k, (ulong)n);

  FMPZ_MAT_INIT(count, 1, masses, weights);
  FMPZ_INIT(scale, total, rank, residual, actual);
  fmpz_set_ui(scale, 6);
  for (int i = 0; i < count; i++) {
    fmpz_set_si(fmpz_mat_entry(masses, i, 0), mass[i]);
    fmpz_set_si(fmpz_mat_entry(weights, i, 0),
                n == 1 ? 6 * mass[0] : weight[i]);
    fmpz_mul_2exp(fmpz_mat_entry(masses, i, 0), fmpz_mat_entry(masses, i, 0),
                  shift);
    fmpz_mul_2exp(fmpz_mat_entry(weights, i, 0), fmpz_mat_entry(weights, i, 0),
                  shift);
  }
  models[0] = alloc_necklace_mass(n, k, periods, fmpz_mat_entry(masses, 0, 0),
                                  (size_t)count);
  models[1] = alloc_necklace_weights(
      n, k, periods, fmpz_mat_entry(weights, 0, 0), (size_t)count, scale);
  for (ulong code = 0; code < words; code++) {
    int period, index = 0;
    const fmpz *size;

    set_test_word(word, n, k, code);
    period = get_test_period(word, n);
    if (!period) {
      continue;
    }
    while (periods[index] != period) {
      index++;
    }
    size = fmpz_mat_entry(masses, index, 0);
    if (fmpz_is_zero(size)) {
      continue;
    }
    for (int sample = 0; sample < 3; sample++) {
      if (sample == 0) {
        fmpz_one(residual);
      } else if (sample == 1) {
        fmpz_set(residual, size);
      } else {
        fmpz_cdiv_q_ui(residual, size, 2);
      }
      fmpz_add(rank, total, residual);
      for (int model = 0; model < 2; model++) {
        fmpz_set(actual, rank);
        unrank_necklace_mass(models[model], actual, recovered, actual);
        CHECK(memcmp(word + 1, recovered + 1, (size_t)n * sizeof(int)) == 0);
        CHECK(fmpz_equal(actual, residual));
        rank_necklace_mass(models[model], word, actual, actual);
        CHECK(fmpz_equal(actual, rank));
      }
    }
    fmpz_add(total, total, size);
  }
  for (int model = 0; model < 2; model++) {
    get_total_mass(actual, models[model]);
    CHECK(fmpz_equal(actual, total));
    free_necklace_mass(models[model]);
  }
  FMPZ_MAT_CLEAR(masses, weights);
  FMPZ_CLEAR(scale, total, rank, residual, actual);
}

int main(void) {
  const int cells[][2] = {{1, 3}, {6, 1}, {6, 2}, {6, 3}, {6, 5}};
  const slong mixed_mass[] = {1, 2, 0, 3};
  const slong mixed_weight[] = {3, 3, -3, 3};
  const slong period_three_mass[] = {0, 0, 1, 0};
  const slong period_three_weight[] = {-2, 0, 2, 0};

  for (size_t i = 0; i < ARRAY_LENGTH(cells); i++) {
    check_cell(cells[i][0], cells[i][1], 0, mixed_mass, mixed_weight);
    check_cell(cells[i][0], cells[i][1], 100, mixed_mass, mixed_weight);
  }
  // q = 5 reaches the quadratic search; period 3 gives zero slopes
  check_cell(6, 5, 100, period_three_mass, period_three_weight);
  flint_cleanup_master();
  puts("necklace: both mass representations invert enumerated weighted ranks");
  return 0;
}
