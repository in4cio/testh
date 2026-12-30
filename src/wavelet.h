/* Internal: Abry-Veitch wavelet estimator. Not part of the public interface. */
#ifndef TESTH_WAVELET_H
#define TESTH_WAVELET_H

#include "testh.h"

#include <stddef.h>

#define WAV_OK      0
#define WAV_NOMEM   1
#define WAV_SHORT   2   /* too few octaves */
#define WAV_EINVAL  3

/* Daubechies low-pass filter with nvm vanishing moments (1..4); returns
 * its length 2 nvm and points *h at static storage. */
int wav_Daubechies (int nvm, const double **h);

/* digamma and trigamma for x > 0 */
double wav_Digamma (double x);
double wav_Trigamma (double x);

/*
 * Abry and Veitch (1998) estimator for fGn. j1..j2 are the octaves used in
 * the fit; j2 = 0 picks the largest octave with at least 8 coefficients.
 * The points at all octaves and the line go to ll unless it is NULL.
 */
int wav_AbryVeitch (const double *x, size_t n, int nvm, int j1, int j2,
	double *h, double *se, th_loglog *ll);

#endif
