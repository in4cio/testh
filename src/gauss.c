/*
 * Exact sampling of stationary Gaussian series from their autocovariance.
 * Shared by the Cholesky and ARFIMA generators of the array interface.
 * Standard normals come from dist_GaussPolar, which follows rng_Seed.
 */
#include "gauss.h"

#include <math.h>
#include <stdlib.h>

#include "dist.h"
#include "func.h"
#include "spectral.h"
#include "stat.h"

size_t gauss_EmbedSize (size_t n)
{
	size_t M = 2;
	while (M < 2 * (n - 1))
		M *= 2;
	return M;
}

int gauss_Circulant (const double *acov, size_t n, double *out)
{
	size_t i, M = gauss_EmbedSize (n), half = M / 2;
	func_complexNumber *w   = calloc (M, sizeof (func_complexNumber));
	func_complexNumber *tmp = calloc (M, sizeof (func_complexNumber));
	if (w == NULL || tmp == NULL) {
		free (w);
		free (tmp);
		return GAUSS_NOMEM;
	}

	for (i=0; i<=half; i++)
		w[i].real = acov[i];
	for (i=half+1; i<M; i++)
		w[i].real = w[M - i].real;
	func_FastFourierTransform (w, (int) M, tmp);

	double lmax = 0.0;
	for (i=0; i<M; i++)
		if (w[i].real > lmax)
			lmax = w[i].real;
	for (i=0; i<M; i++) {
		if (w[i].real < 0.0) {
			if (w[i].real < -1e-10 * lmax) {
				free (w);
				free (tmp);
				return GAUSS_NOTPD;
			}
			w[i].real = 0.0;
		}
		w[i].imag = 0.0;
	}

	double l0 = w[0].real, lh = w[half].real;
	w[0].real = sqrt (l0 / M) * dist_GaussPolar ();
	w[half].real = sqrt (lh / M) * dist_GaussPolar ();
	for (i=1; i<half; i++) {
		double s = sqrt (w[i].real / (2.0 * M));
		w[i].real = s * dist_GaussPolar ();
		w[i].imag = s * dist_GaussPolar ();
		w[M - i].real =  w[i].real;
		w[M - i].imag = -w[i].imag;
	}
	func_FastFourierTransform (w, (int) M, tmp);

	for (i=0; i<n; i++)
		out[i] = w[i].real;
	free (w);
	free (tmp);
	return GAUSS_OK;
}

int gauss_Levinson (const double *acov, size_t n, double *out)
{
	/*
	 * x_t = sum_j phi_tj x_{t-j} + sqrt(v_t) z_t, with the partial
	 * regression coefficients phi_t updated by Durbin-Levinson and v_t
	 * the one-step prediction variance.
	 */
	size_t t, j;
	double *phi = malloc (n * sizeof (double));
	double *prev = malloc (n * sizeof (double));
	if (phi == NULL || prev == NULL) {
		free (phi);
		free (prev);
		return GAUSS_NOMEM;
	}

	double v = acov[0];
	if (!(v > 0.0)) {
		free (phi);
		free (prev);
		return GAUSS_NOTPD;
	}
	out[0] = sqrt (v) * dist_GaussPolar ();
	for (t=1; t<n; t++) {
		double num = acov[t];
		for (j=1; j<t; j++)
			num -= prev[j] * acov[t - j];
		double k = num / v;
		phi[t] = k;
		for (j=1; j<t; j++)
			phi[j] = prev[j] - k * prev[t - j];
		v *= 1.0 - k * k;
		if (!(v > 0.0)) {
			free (phi);
			free (prev);
			return GAUSS_NOTPD;
		}
		double m = 0.0;
		for (j=1; j<=t; j++) {
			m += phi[j] * out[t - j];
			prev[j] = phi[j];
		}
		out[t] = m + sqrt (v) * dist_GaussPolar ();
	}
	free (phi);
	free (prev);
	return GAUSS_OK;
}

int gauss_Cholesky (const double *acov, size_t n, double *out)
{
	/*
	 * Row-wise Cholesky of the Toeplitz matrix C_ij = gamma(|i - j|),
	 * stored packed by rows (row i starts at i(i+1)/2). Row i of L is
	 * finished before row i + 1 starts, so x_i = sum_j L_ij z_j can be
	 * formed as soon as the row is known.
	 */
	size_t i, j, k;
	double *L = malloc (n * (n + 1) / 2 * sizeof (double));
	double *z = malloc (n * sizeof (double));
	if (L == NULL || z == NULL) {
		free (L);
		free (z);
		return GAUSS_NOMEM;
	}

	for (i=0; i<n; i++) {
		double *Li = L + i * (i + 1) / 2;
		for (j=0; j<i; j++) {
			const double *Lj = L + j * (j + 1) / 2;
			double s = acov[i - j];
			for (k=0; k<j; k++)
				s -= Li[k] * Lj[k];
			Li[j] = s / Lj[j];
		}
		double d = acov[0];
		for (k=0; k<i; k++)
			d -= Li[k] * Li[k];
		if (!(d > 0.0)) {
			free (L);
			free (z);
			return GAUSS_NOTPD;
		}
		Li[i] = sqrt (d);

		z[i] = dist_GaussPolar ();
		double x = 0.0;
		for (k=0; k<=i; k++)
			x += Li[k] * z[k];
		out[i] = x;
	}
	free (L);
	free (z);
	return GAUSS_OK;
}

double gauss_FgnCovariance (size_t k, double h)
{
	const double a = 2.0 * h;
	int j;
	if (k < 16)
		return stat_Covariance ((int) k, h);

	/* ((k+1)^a - 2 k^a + (k-1)^a) / 2 = k^a sum_{j>=1} C(a, 2j) k^(-2j), by
	 * the binomial series; each term is less than 1/256 of the one before */
	const double x = 1.0 / ((double) k * (double) k);
	double term = 0.5 * a * (a - 1.0), sum = term;
	for (j=2; j<=8; j++) {
		term *= (a - 2 * j + 2) * (a - 2 * j + 1) / ((2.0 * j - 1.0) * 2.0 * j) * x;
		sum += term;
	}
	return pow ((double) k, a - 2.0) * sum;
}

void gauss_ArfimaAcov (double d, size_t m, double *acov)
{
	/* gamma(0) = Gamma(1 - 2d) / Gamma(1 - d)^2,
	 * gamma(k) = gamma(k - 1) (k - 1 + d) / (k - d)  (Hosking, 1981) */
	size_t k;
	if (m == 0)
		return;
	acov[0] = exp (lgamma (1.0 - 2.0 * d) - 2.0 * lgamma (1.0 - d));
	for (k=1; k<m; k++)
		acov[k] = acov[k-1] * ((double) k - 1.0 + d) / ((double) k - d);
}

/* gauss_ProfileLogLik with the work arrays phi and prev, of length n */
static double gauss_LogLikWork (const double *acov, const double *x, size_t n,
	double *phi, double *prev)
{
	size_t t, j;
	double v = acov[0], S = 0.0, logv = 0.0;
	if (!(v > 0.0))
		return NAN;
	S += x[0] * x[0] / v;
	logv += log (v);
	for (t=1; t<n; t++) {
		double num = acov[t];
		for (j=1; j<t; j++)
			num -= prev[j] * acov[t - j];
		double k = num / v;
		phi[t] = k;
		for (j=1; j<t; j++)
			phi[j] = prev[j] - k * prev[t - j];
		v *= 1.0 - k * k;
		if (!(v > 0.0))
			return NAN;
		double e = x[t];
		for (j=1; j<=t; j++) {
			e -= phi[j] * x[t - j];
			prev[j] = phi[j];
		}
		S += e * e / v;
		logv += log (v);
	}
	return -0.5 * (double) n * log (S / (double) n) - 0.5 * logv;
}

double gauss_ProfileLogLik (const double *acov, const double *x, size_t n)
{
	double *phi = malloc (n * sizeof (double));
	double *prev = malloc (n * sizeof (double));
	double l = NAN;
	if (phi != NULL && prev != NULL)
		l = gauss_LogLikWork (acov, x, n, phi, prev);
	free (phi);
	free (prev);
	return l;
}

typedef struct {
	const double *x;
	double *acov, *phi, *prev;	/* work arrays of length n */
	size_t n;
} gauss_MleData;

static double gauss_FgnNegLogLik (double h, void *p)
{
	gauss_MleData *d = p;
	size_t k;
	for (k=0; k<d->n; k++)
		d->acov[k] = stat_Covariance ((int) k, h);
	double l = gauss_LogLikWork (d->acov, d->x, d->n, d->phi, d->prev);
	return isnan (l) ? HUGE_VAL : -l;
}

int gauss_FgnMle (const double *x, size_t n, double *h, double *se)
{
	size_t t;
	double mean = 0.0;
	double *y = malloc (n * sizeof (double));
	/* allocated once: a failure in the middle of the search would look like a
	 * likelihood of 0 and move the maximum */
	double *acov = malloc (n * sizeof (double));
	double *phi = malloc (n * sizeof (double));
	double *prev = malloc (n * sizeof (double));
	if (y == NULL || acov == NULL || phi == NULL || prev == NULL) {
		free (y); free (acov); free (phi); free (prev);
		return GAUSS_NOMEM;
	}
	for (t=0; t<n; t++)
		mean += x[t];
	mean /= (double) n;
	for (t=0; t<n; t++)
		y[t] = x[t] - mean;

	gauss_MleData d = { y, acov, phi, prev, n };
	double est = spec_Minimise (gauss_FgnNegLogLik, &d, 0.001, 0.999);

	/* observed information by a central second difference */
	const double e = 1e-3;
	double lo = est - e < 0.0005 ? 0.0005 : est - e;
	double hi = est + e > 0.9995 ? 0.9995 : est + e;
	double mid = 0.5 * (lo + hi), step = 0.5 * (hi - lo);
	double f0 = gauss_FgnNegLogLik (mid, &d);
	double fl = gauss_FgnNegLogLik (lo, &d);
	double fh = gauss_FgnNegLogLik (hi, &d);
	double info = (fh - 2.0 * f0 + fl) / (step * step);
	free (y);
	free (acov);
	free (phi);
	free (prev);

	if (est < 0.0011 || est > 0.9989 || !(info > 0.0))
		return GAUSS_NOTPD;
	*h = est;
	*se = 1.0 / sqrt (info);
	return GAUSS_OK;
}
