#include "orb/bench.h"

typedef union {
  struct {
    void *base;
    size_t size;
    uint64_t magic;
  } h;
  max_align_t align;
} header_t;

#define MAGIC UINT64_C(0x6c796e2d68656170)

// NOLINTNEXTLINE(cppcoreguidelines-avoid-non-const-global-variables)
static struct {
  size_t live, peak;
} counters;

static void *track(void *base, char *block, size_t size) {
  header_t *header = (header_t *)block - 1;
  header->h.base = base;
  header->h.size = size;
  header->h.magic = MAGIC;
  counters.live += size;
  counters.peak = FLINT_MAX(counters.peak, counters.live);
  return block;
}

static header_t *get_header(void *block) {
  header_t *header = (header_t *)block - 1;
  if (header->h.magic != MAGIC) {
    flint_throw(FLINT_ERROR, "memory tracker: invalid allocation header\n");
  }
  return header;
}

static void *allocate(size_t size) {
  header_t *base;

  if (size > SIZE_MAX - sizeof(header_t)) {
    return NULL;
  }
  base = malloc(sizeof *base + size);
  return base ? track(base, (char *)(base + 1), size) : NULL;
}

static void *allocate_zero(size_t count, size_t size) {
  void *block;

  if (size && count > SIZE_MAX / size) {
    return NULL;
  }
  block = allocate(count * size);
  return block ? memset(block, 0, count * size) : NULL;
}

static void *allocate_aligned(size_t alignment, size_t size) {
  char *base;
  uintptr_t start, padding;

  if (alignment == 0 || (alignment & (alignment - 1)) != 0) {
    return NULL;
  }
  alignment = FLINT_MAX(alignment, alignof(header_t));
  if (size > SIZE_MAX - sizeof(header_t) - alignment) {
    return NULL;
  }
  base = malloc(sizeof(header_t) + alignment - 1 + size);
  if (!base) {
    return NULL;
  }
  start = (uintptr_t)(base + sizeof(header_t));
  padding = (alignment - (start % alignment)) % alignment;
  return track(base, base + sizeof(header_t) + padding, size);
}

static void release(void *block) {
  if (block) {
    header_t *header = get_header(block);
    counters.live -= header->h.size;
    header->h.magic = 0;
    free(header->h.base);
  }
}

static void *reallocate(void *block, size_t size) {
  header_t *header, *base;
  size_t old;

  if (!block) {
    return allocate(size);
  }
  header = get_header(block);
  old = header->h.size;
  if (header->h.base != (void *)header) {
    void *moved = allocate(size);
    if (moved) {
      memcpy(moved, block, FLINT_MIN(old, size));
      release(block);
    }
    return moved;
  }
  if (size > SIZE_MAX - sizeof *header) {
    return NULL;
  }
  base = realloc(header, sizeof *header + size);
  if (!base) {
    return NULL;
  }
  counters.live -= old;
  return track(base, (char *)(base + 1), size);
}

static void *alloc_gmp(size_t size) {
  void *block = allocate(size);
  if (!block) {
    abort();
  }
  return block;
}

static void *realloc_gmp(void *block, size_t old, size_t size) {
  (void)old;
  block = reallocate(block, size);
  if (!block) {
    abort();
  }
  return block;
}

static void free_gmp(void *block, size_t size) {
  (void)size;
  release(block);
}

static void init_memory(void) {
  static int installed = 0;
  if (!installed) {
    __flint_set_all_memory_functions(allocate, allocate_zero, reallocate,
                                     release, allocate_aligned, release);
    mp_set_memory_functions(alloc_gmp, realloc_gmp, free_gmp);
    installed = 1;
  }
}

void measure_memory(result_t *result, word_method_t method,
                    const bench_t *bench) {
  orb_ctx_t ctx;
  fmpz_t rank, actual;
  int *word;

  CHECK(result->repetitions > 0);
  init_memory();
  FMPZ_INIT(rank, actual);
  fmpz_setbit(rank, FLINT_BITS);
  CHECK(fmpz_set_str(rank, bench->inputs[2].rank, 10) == 0);
  word = flint_calloc(bench->n + 1, sizeof(*word));
  result->baseline = counters.live;
  counters.peak = counters.live;
  ctx = alloc_ctx(bench->n, bench->k, method);
  for (int warmup = 0; warmup < 5; warmup++) {
    run(ctx, bench->ranking, word, bench->inputs[2].word, rank, actual);
  }
  for (ulong i = 0; i < bench->samples + FIXED_RANKS; i++) {
    CHECK(fmpz_set_str(rank, bench->inputs[i].rank, 10) == 0);
    for (uint64_t repetition = 0; repetition < result->repetitions;
         repetition++) {
      run(ctx, bench->ranking, word, bench->inputs[i].word, rank, actual);
    }
    if (bench->ranking) {
      CHECK(fmpz_equal(actual, rank));
    } else {
      CHECK(memcmp(word + 1, bench->inputs[i].word + 1,
                   bench->n * sizeof(int)) == 0);
    }
  }
  result->peak = counters.peak;
  free_ctx(ctx);
  flint_free(word);
  FMPZ_CLEAR(rank, actual);
  flint_cleanup_master();
  CHECK(counters.live == 0);
}
