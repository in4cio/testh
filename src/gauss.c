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
