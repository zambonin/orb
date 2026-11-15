#define _POSIX_C_SOURCE 200809L
#include "orb/bench.h"

static uint64_t get_time(void) {
  struct timespec now;
  CHECK(clock_gettime(CLOCK_MONOTONIC, &now) == 0);
  return (uint64_t)now.tv_sec * UINT64_C(1000000000) + (uint64_t)now.tv_nsec;
}

static int compare_times(const void *a, const void *b) {
  double x = *(const double *)a, y = *(const double *)b;
  return (x > y) - (x < y);
}

void measure_time(result_t *result, word_method_t method,
                  const bench_t *bench) {
  const ulong count = bench->samples + FIXED_RANKS;
  orb_ctx_t ctx;
  fmpz_t rank, actual;
  int *word;
  double *times = malloc(count * sizeof(*times));
  uint64_t started, elapsed;

  CHECK(times != NULL);
  FMPZ_INIT(rank, actual);
  fmpz_setbit(rank, FLINT_BITS);
  CHECK(fmpz_set_str(rank, bench->inputs[2].rank, 10) == 0);
  word = flint_calloc(bench->n + 1, sizeof(*word));
  ctx = alloc_ctx(bench->n, bench->k, method);
  for (int warmup = 0; warmup < 4; warmup++) {
    run(ctx, bench->ranking, word, bench->inputs[2].word, rank, actual);
  }
  started = get_time();
  run(ctx, bench->ranking, word, bench->inputs[2].word, rank, actual);
  elapsed = get_time() - started;
  result->repetitions =
      elapsed == 0
          ? 10000
          : FLINT_MIN(UINT64_C(10000), UINT64_C(1000000) / elapsed +
                                           (UINT64_C(1000000) % elapsed != 0));
  result->repetitions = FLINT_MAX(result->repetitions, 1);
  for (ulong i = 0; i < count; i++) {
    CHECK(fmpz_set_str(rank, bench->inputs[i].rank, 10) == 0);
    started = get_time();
    for (uint64_t repetition = 0; repetition < result->repetitions;
         repetition++) {
      run(ctx, bench->ranking, word, bench->inputs[i].word, rank, actual);
    }
    elapsed = get_time() - started;
    times[i] = (double)elapsed / result->repetitions;
    if (bench->ranking) {
      CHECK(fmpz_equal(actual, rank));
    } else {
      CHECK(memcmp(word + 1, bench->inputs[i].word + 1,
                   bench->n * sizeof(int)) == 0);
    }
  }
  qsort(times, count, sizeof(*times), compare_times);
  result->minimum = times[0];
  result->maximum = times[count - 1];
  result->median = (times[(count - 1) / 2] + times[count / 2]) / 2;
  free(times);
  free_ctx(ctx);
  flint_free(word);
  FMPZ_CLEAR(rank, actual);
  flint_cleanup_master();
}
