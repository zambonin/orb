#ifndef ORB_WORD_H
#define ORB_WORD_H

#include "orb/common.h"

void fill_word(int *word, int n, int symbol);

int scan_fkm(const int *word, int n, int *drop);

int get_fkm_period(const int *word, int n);

int is_prenecklace(const int *word, int n);

int get_necklace_period(const int *word, int n);

int is_necklace(const int *word, int n);

void find_largest_necklace(int *neck, const int *word, int n, int q);

void find_least_rotation(int *rot, const int *word, int n);

void rank_lyndon(fmpz_t rank, const int *word, orb_ctx_t ctx);

void unrank_lyndon(int *word, const fmpz_t rank, orb_ctx_t ctx);

void rank_necklace_mass(necklace_mass_t *model, const int *word,
                        const fmpz_t residual, fmpz_t rank);

void unrank_necklace_mass(necklace_mass_t *model, const fmpz_t rank, int *word,
                          fmpz_t residual);

void get_total_mass(fmpz_t out, const necklace_mass_t *model);

#endif
