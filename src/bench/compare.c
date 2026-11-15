#define _POSIX_C_SOURCE 200809L
#include "orb/bench.h"
#include <getopt.h>

static const word_method_t methods[] = {WORD_METHOD_GF, WORD_METHOD_KRR_DP,
                                        WORD_METHOD_KRR_SERIES, WORD_METHOD_SW};
static const char *const names[] = {"gf", "krr_dp", "krr_series", "sw"};

static const struct option options[] = {
    {"length", required_argument, NULL, 'n'},
    {"alphabet", required_argument, NULL, 'k'},
    {"iterations", required_argument, NULL, 'i'},
    {"seed", required_argument, NULL, 's'},
    {"rank", no_argument, NULL, 'r'},
    {"unrank", no_argument, NULL, 'u'},
    {"time", no_argument, NULL, 't'},
    {"memory", no_argument, NULL, 'm'},
    {"all", no_argument, NULL, 'a'},
    {"help", no_argument, NULL, 'h'},
    {NULL, 0, NULL, 0},
};

static const char *help =
    "Usage: %s [OPTIONS]\n"
    "  -n, --length N          Word length (default 16)\n"
    "  -k, --alphabet K        Alphabet size (default 2)\n"
    "  -i, --iterations N      Random ranks per method (default 32)\n"
    "  -s, --seed N            Random seed (default 42)\n"
    "  -r, --rank              Benchmark ranking\n"
    "  -u, --unrank            Benchmark unranking (default)\n"
    "  -t, --time              Measure time only\n"
    "  -m, --memory            Measure memory only\n"
    "  -a, --all               Measure time and memory (default)\n"
    "  -h, --help              Show this help\n";

static void sample_rank(fmpz_t rank, const fmpz_t total, flint_rand_t state) {
  flint_bitcnt_t bits = fmpz_bits(total);
  slong limbs = (slong)((bits + FLINT_BITS - 1) / FLINT_BITS);
  ulong *buffer = flint_malloc((size_t)limbs * sizeof(*buffer));

  do {
    for (slong i = 0; i < limbs; i++) {
      buffer[i] = n_randlimb(state);
    }
    if (bits % FLINT_BITS) {
      buffer[limbs - 1] &= (UWORD(1) << (bits % FLINT_BITS)) - 1;
    }
    fmpz_set_ui_array(rank, buffer, limbs);
  } while (fmpz_cmp(rank, total) >= 0);
  flint_free(buffer);
  fmpz_add_ui(rank, rank, 1);
}

static input_t *create_inputs(int n, int k, int samples, ulong seed) {
  input_t *inputs = calloc((size_t)samples + FIXED_RANKS, sizeof(*inputs));
  orb_ctx_t ctx = alloc_ctx(n, k, WORD_METHOD_GF);
  orb_ctx_t ctx_sw = alloc_ctx(n, k, WORD_METHOD_SW);
  fmpz_t total, rank, actual;
  flint_rand_t state;
  const ulong quarters[] = {0, 0, 2, 1, 3};

  CHECK(inputs != NULL);
  FMPZ_INIT(total, rank, actual);
  count_lyndon(total, n, k);
  srand((unsigned)seed);
  flint_rand_init(state);
  flint_rand_set_seed(state, seed, (ulong)rand());
  for (int i = 0; i < samples + FIXED_RANKS; i++) {
    if (i == 0) {
      fmpz_one(rank);
    } else if (i == 1) {
      fmpz_set(rank, total);
    } else if (i < FIXED_RANKS) {
      fmpz_mul_ui(rank, total, quarters[i]);
      fmpz_fdiv_q_2exp(rank, rank, 2);
      fmpz_add_ui(rank, rank, 1);
    } else {
      sample_rank(rank, total, state);
    }
    inputs[i].rank = malloc(fmpz_sizeinbase(total, 10) + 2);
    inputs[i].word = calloc((size_t)n + 1, sizeof(int));
    CHECK(inputs[i].rank != NULL && inputs[i].word != NULL);
    fmpz_get_str(inputs[i].rank, 10, rank);
    unrank_lyndon(inputs[i].word, rank, ctx);
    CHECK(get_test_period(inputs[i].word, n) == n);
    rank_lyndon(actual, inputs[i].word, ctx_sw);
    CHECK(fmpz_equal(actual, rank));
  }
  flint_rand_clear(state);
  FMPZ_CLEAR(total, rank, actual);
  free_ctx(ctx_sw);
  free_ctx(ctx);
  flint_cleanup_master();
  return inputs;
}

int main(int argc, char **argv) {
  bench_t bench = {.n = 16, .k = 2, .samples = 32, .seed = 42};
  result_t results[ARRAY_LENGTH(methods)] = {0};
  int timing = 1, memory = 1;

  errno = 0;
  for (;;) {
    int option = getopt_long(argc, argv, "n:k:i:s:rutmah", options, NULL);
    if (option == -1) {
      break;
    }
    switch (option) {
    case 'n':
      bench.n = strtoul(optarg, NULL, 10);
      break;
    case 'k':
      bench.k = strtoul(optarg, NULL, 10);
      break;
    case 'i':
      bench.samples = strtoul(optarg, NULL, 10);
      break;
    case 's':
      bench.seed = strtoul(optarg, NULL, 10);
      break;
    case 'r':
      bench.ranking = 1;
      break;
    case 'u':
      bench.ranking = 0;
      break;
    case 't':
      timing = 1;
      memory = 0;
      break;
    case 'm':
      timing = 0;
      memory = 1;
      break;
    case 'a':
      timing = 1;
      memory = 1;
      break;
    case 'h':
      printf(help, argv[0]);
      return 0;
    default:
      fprintf(stderr, help, argv[0]);
      return 2;
    }
  }
  if (errno || optind < argc || bench.n < 2 || bench.n > 65535 || bench.k < 2 ||
      bench.k > 65535 || bench.samples < 1 || bench.samples > 1000000 ||
      bench.seed > UINT32_MAX) {
    fprintf(stderr, help, argv[0]);
    return 2;
  }
  flint_set_num_threads(1);
  bench.inputs = create_inputs(bench.n, bench.k, bench.samples, bench.seed);
  for (size_t i = 0; i < ARRAY_LENGTH(methods); i++) {
    if (timing) {
      measure_time(&results[i], methods[i], &bench);
    } else {
      results[i].repetitions = 1;
    }
  }
  if (memory) {
    for (size_t i = 0; i < ARRAY_LENGTH(methods); i++) {
      measure_memory(&results[i], methods[i], &bench);
    }
  }
  puts("method,operation,n,k,samples,seed,repetitions,median_ns,min_ns,max_ns,"
       "peak_bytes,"
       "baseline_bytes,above_baseline_bytes");
  for (size_t i = 0; i < ARRAY_LENGTH(methods); i++) {
    printf("%s,%s,%lu,%lu,%lu,%lu,%" PRIu64, names[i],
           bench.ranking ? "rank" : "unrank", bench.n, bench.k, bench.samples,
           bench.seed, results[i].repetitions);
    if (timing) {
      printf(",%.17g,%.17g,%.17g", results[i].median, results[i].minimum,
             results[i].maximum);
    } else {
      printf(",,,");
    }
    if (memory) {
      printf(",%zu,%zu,%zu", results[i].peak, results[i].baseline,
             results[i].peak - results[i].baseline);
    } else {
      printf(",,,");
    }
    putchar('\n');
  }
  for (ulong i = 0; i < bench.samples + FIXED_RANKS; i++) {
    free(bench.inputs[i].rank);
    free(bench.inputs[i].word);
  }
  free(bench.inputs);
  return fflush(stdout) == EOF || ferror(stdout);
}
