/* Internal: exact sampling of stationary Gaussian series from an
 * autocovariance. Not part of the public interface. */
#ifndef TESTH_GAUSS_H
#define TESTH_GAUSS_H

#include <stddef.h>

/* Return codes */
#define GAUSS_OK        0
#define GAUSS_NOMEM     1
#define GAUSS_NOTPD     2   /* covariance not positive (semi)definite */

/* Size of the circulant embedding used by gauss_Circulant: the smallest
 * power of two >= 2(n - 1), at least 2. */
size_t gauss_EmbedSize (size_t n);

/* Davies-Harte / Wood-Chan circulant embedding. acov holds gamma(0..M/2),
 * M = gauss_EmbedSize (n). O(M log M). GAUSS_NOTPD when an eigenvalue of
 * the embedding is negative beyond rounding. */
int gauss_Circulant (const double *acov, size_t n, double *out);

/* Durbin-Levinson recursion (Hosking, 1984). acov holds gamma(0..n-1).
 * O(n^2) time, O(n) memory. */
int gauss_Levinson (const double *acov, size_t n, double *out);

/* Dense Cholesky factor of the n x n Toeplitz covariance, x = L z.
 * acov holds gamma(0..n-1). O(n^3) time, O(n^2) memory. */
int gauss_Cholesky (const double *acov, size_t n, double *out);

/* Autocovariances of unit-innovation ARFIMA(0, d, 0), |d| < 1/2,
 * for lags 0..m-1. */
void gauss_ArfimaAcov (double d, size_t m, double *acov);

#endif
