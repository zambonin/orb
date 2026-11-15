#ifndef ORB_BENCH_H
#define ORB_BENCH_H

#include "orb/test.h"

enum { FIXED_RANKS = 5 };

typedef struct {
  char *rank;
  int *word;
} input_t;

typedef struct {
  ulong n, k, samples, seed;
  int ranking;
  input_t *inputs;
} bench_t;

typedef struct {
  uint64_t repetitions;
  double median, minimum, maximum;
  size_t baseline, peak;
} result_t;

static inline void run(orb_ctx_t ctx, int ranking, int *word,
                       const int *reference, const fmpz_t rank, fmpz_t actual) {
  if (ranking) {
    rank_lyndon(actual, reference, ctx);
  } else {
    unrank_lyndon(word, rank, ctx);
  }
}

void measure_time(result_t *result, word_method_t method, const bench_t *bench);

void measure_memory(result_t *result, word_method_t method,
                    const bench_t *bench);

#endif
