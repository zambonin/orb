#ifndef ORB_TEST_H
#define ORB_TEST_H

#include "orb/alloc.h"
#include "orb/math.h"
#include "orb/word.h"

#define CHECK(condition)                                                       \
  ((condition) ? (void)0 : check_failed(#condition, __FILE__, __LINE__))

static inline void check_failed(const char *condition, const char *file,
                                int line) {
  flint_throw(FLINT_ERROR, "%s:%d: check failed: %s\n", file, line, condition);
}

static inline void set_test_word(int *word, int n, int k, ulong code) {
  for (int i = n; i >= 1; i--, code /= (ulong)k) {
    word[i] = 1 + (int)(code % (ulong)k);
  }
}

static inline int get_test_period(const int *word, int n) {
  int period = n;

  for (int shift = 1; shift < n; shift++) {
    int i = 1;
    while (i <= n && word[i] == word[1 + ((i - 1 + shift) % n)]) {
      i++;
    }
    if (i <= n && word[i] > word[1 + ((i - 1 + shift) % n)]) {
      return 0;
    }
    if (i > n && period == n) {
      period = shift;
    }
  }
  return period;
}

#endif
