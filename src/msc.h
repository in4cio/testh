/* Internal: the multiscale conditional (MSC) generator of fGn. Not part of
 * the public interface. */
#ifndef TESTH_MSC_H
#define TESTH_MSC_H

#include "seq.h"

#include <stddef.h>
#include <stdint.h>

#define MSC_OK     0
#define MSC_NOMEM  1

/*
 * Fill out[0..n-1] with approximate fGn of Hurst parameter h, 0 < h < 1,
 * one value at a time. Value t is drawn from the Gaussian conditional
 * distribution that it would have under fGn given q + J summaries of the past:
 * the last q values and the sums over the blocks [t - 2b, t - b) for b = q,
 * 2q, 4q, ... while 2b <= t and b < window (only complete blocks). The moments
 * of the output are therefore approximate; see msc.c. window = 0 means the
 * whole past. Standard normals come from dist_GaussPolar (rng_Seed).
 */
int msc_Generate (double h, size_t n, int q, size_t window, double *out);

/* most summaries: q <= 64 single values and up to 32 blocks */
#define MSC_MAXF 96

/* The same generator as a resumable state: msc_Init for a series of at most n
 * values, then any number of msc_Fill calls, then msc_Release. */
typedef struct {
	double h2, sd;
	size_t q, window;
	uint64_t t;                /* index of the next value */
	uint64_t change;           /* time at which the summaries change next */
	int used;                  /* summaries in use */
	double w[MSC_MAXF];
	size_t lo[MSC_MAXF], hi[MSC_MAXF];
	double *S;                 /* ring buffer of cap partial sums */
	size_t cap, pos;
} msc_State;

int msc_Init (msc_State *m, double h, size_t n, int q, size_t window);
void msc_Fill (msc_State *m, seq_Normal normal, void *ctx, double *out, size_t n);
void msc_Release (msc_State *m);

#endif
