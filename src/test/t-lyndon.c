#include "orb/word.h"
#include <assert.h>
#include <stdio.h>

int main(void) {
  int w[] = {0, 1, 2, 1}, v[] = {0, 2, 1, 1}, out[4];
  assert(is_prenecklace(w, 3));
  assert(!is_necklace(w, 3));
  find_largest_necklace(out, w, 3, 2);
  assert(out[1] == 1 && out[2] == 1 && out[3] == 2);
  assert(get_necklace_period(out, 3) == 3);
  find_least_rotation(out, v, 3);
  assert(out[1] == 1 && out[2] == 1 && out[3] == 2);
  puts("word: necklace prefixes and rotations checked");
  return 0;
}
