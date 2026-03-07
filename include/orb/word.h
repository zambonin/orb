#ifndef ORB_WORD_H
#define ORB_WORD_H

#include "orb/common.h"

void fill_word(int *word, int n, int symbol);

int scan_fkm(const int *w, int n, int *drop);

int get_fkm_period(const int *w, int n);

int is_prenecklace(const int *w, int n);

int get_necklace_period(const int *w, int n);

int is_necklace(const int *w, int n);

void find_largest_necklace(int *neck, const int *w, int n, int q);

void find_least_rotation(int *rot, const int *v, int n);

void rank_lyndon(fmpz_t rank, const int *word, orb_ctx_t ctx);

void unrank_lyndon(int *word, const fmpz_t rank, orb_ctx_t ctx);

#endif
