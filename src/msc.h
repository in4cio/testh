/* Internal: the multiscale conditional (MSC) generator of fGn. Not part of
 * the public interface. */
#ifndef TESTH_MSC_H
#define TESTH_MSC_H

#include <stddef.h>

#define MSC_OK     0
#define MSC_NOMEM  1

/*
 * Fill out[0..n-1] with approximate fGn of Hurst parameter h, 0 < h < 1,
 * one value at a time. Value t is drawn from its exact Gaussian conditional
 * distribution given q + J summaries of the past: the last q values and the
 * sums over the blocks [t - 2b, t - b) for b = q, 2q, 4q, ... while b < t
 * and b < window (the last block is clipped at 0). window = 0 means the
 * whole past. Standard normals come from dist_GaussPolar (rng_Seed).
 */
int msc_Generate (double h, size_t n, int q, size_t window, double *out);

#endif
