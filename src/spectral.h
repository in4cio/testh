/* Internal: FFT, periodogram, fGn spectral density and the Whittle-type
 * estimators. Not part of the public interface. */
#ifndef TESTH_SPECTRAL_H
#define TESTH_SPECTRAL_H

#include "testh.h"

#include <stddef.h>

#define SPEC_OK      0
#define SPEC_NOMEM   1
#define SPEC_FAILED  2

/* In-place discrete Fourier transform of any length n,
 * X_k = sum_t x_t exp(-2 pi i k t / n). re and im have length n.
 * Radix-2 for powers of two, Bluestein's chirp-z otherwise. */
int spec_Fft (double *re, double *im, size_t n);

/* Periodogram of x (mean removed) at the Fourier frequencies
 * lambda_j = 2 pi j / n, j = 1..m, m = floor((n - 1) / 2):
 * I_j = |sum_t x_t exp(-i lambda_j t)|^2 / (2 pi n). I has length m. */
int spec_Periodogram (const double *x, size_t n, double *I, size_t *m);

/* Spectral density of unit-variance fGn at lambda in (0, pi]. */
double spec_FgnDensity (double lambda, double h);

/* Golden-section minimiser of a unimodal f on [a, b], tolerance 1e-7. */
double spec_Minimise (double (*f) (double, void *), void *p, double a, double b);

/* Whittle estimate of H under the fGn model, with its asymptotic SE. */
int spec_Whittle (const double *x, size_t n, double *h, double *se);

/* Local Whittle (Robinson, 1995) over the first m = floor(n^alpha)
 * Fourier frequencies. SE = 1 / (2 sqrt(m)). */
int spec_LocalWhittle (const double *x, size_t n, double alpha,
	double *h, double *se);

/* Geweke and Porter-Hudak (1983) log-periodogram regression over the
 * first m = floor(n^alpha) Fourier frequencies, regressor
 * -2 log(2 sin(lambda / 2)). SE from the log-periodogram error variance
 * pi^2 / 6 (Robinson, 1995b). The points at all Fourier frequencies and the
 * line go to ll unless it is NULL. */
int spec_Gph (const double *x, size_t n, double alpha, double *h, double *se,
	th_loglog *ll);

#endif
