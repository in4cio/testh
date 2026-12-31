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

/* Autocovariance of unit-variance fGn at lag k, accurate at every lag. The
 * direct formula (stat_Covariance) loses digits at large lags, where it
 * subtracts numbers of order k^2H to obtain one of order k^(2H - 2). */
double gauss_FgnCovariance (size_t k, double h);

/* Autocovariances of unit-innovation ARFIMA(0, d, 0), |d| < 1/2,
 * for lags 0..m-1. */
void gauss_ArfimaAcov (double d, size_t m, double *acov);

/* Profile Gaussian log-likelihood of x (already centred) for a stationary
 * series with autocovariance sigma^2 acov, sigma^2 profiled out:
 * -(n/2) log(S / n) - (1/2) sum log v_t, S = sum e_t^2 / v_t, from the
 * Durbin-Levinson innovations e_t and relative prediction variances v_t.
 * Constants are dropped. O(n^2). Returns NAN when acov is not
 * positive definite or memory runs out. */
double gauss_ProfileLogLik (const double *acov, const double *x, size_t n);

/* Exact maximum likelihood for fGn: H maximising the profile likelihood
 * over (0, 1). The scale is profiled out; the sample mean is subtracted once,
 * before the search, and is not estimated again for each H. SE from the observed information. */
int gauss_FgnMle (const double *x, size_t n, double *h, double *se);

#endif
