/*
 * Abry-Veitch wavelet estimator (Abry and Veitch, 1998; Veitch and Abry,
 * 1999). A Daubechies DWT with no boundary extension gives the detail
 * coefficients d_{j,k}; the log2 of their mean energy at octave j, after
 * the bias correction g_j, is regressed on j with weights 1 / var_j. For
 * fGn the energy grows as 2^{j (2H - 1)}, so H = (slope + 1) / 2.
 * The samples are used directly as the finest approximation coefficients,
 * which is exact for Haar and fGn; for longer filters it biases the first
 * octaves when H < 1/2 (see docs/known-defects.md).
 */
#include "wavelet.h"
#include "loglog.h"

#include <math.h>
#include <stdlib.h>

static const double wav_db1[] = {
	0.7071067811865476, 0.7071067811865476 };
static const double wav_db2[] = {
	0.48296291314469025, 0.836516303737469, 0.22414386804185735,
	-0.12940952255092145 };
static const double wav_db3[] = {
	0.3326705529509569, 0.8068915093133388, 0.4598775021193313,
	-0.13501102001039084, -0.08544127388224149, 0.035226291882100656 };
static const double wav_db4[] = {
	0.23037781330885523, 0.7148465705525415, 0.6308807679295904,
	-0.02798376941698385, -0.18703481171888114, 0.030841381835986965,
	0.032883011666982945, -0.010597401784997278 };

int wav_Daubechies (int nvm, const double **h)
{
	switch (nvm) {
		case 1: *h = wav_db1; return 2;
		case 2: *h = wav_db2; return 4;
		case 3: *h = wav_db3; return 6;
		case 4: *h = wav_db4; return 8;
		default: *h = NULL; return 0;
	}
}

double wav_Digamma (double x)
{
	double r = 0.0;
	while (x < 10.0) {
		r -= 1.0 / x;
		x += 1.0;
	}
	double f = 1.0 / (x * x);
	return r + log (x) - 0.5 / x
		- f * (1.0 / 12 - f * (1.0 / 120 - f * (1.0 / 252 - f * (1.0 / 240 - f / 132))));
}

double wav_Trigamma (double x)
{
	double r = 0.0;
	while (x < 10.0) {
		r += 1.0 / (x * x);
		x += 1.0;
	}
	double f = 1.0 / (x * x);
	return r + 1.0 / x + f / 2.0
		+ f / x * (1.0 / 6 - f * (1.0 / 30 - f * (1.0 / 42 - f / 30)));
}

int wav_AbryVeitch (const double *x, size_t n, int nvm, int j1, int j2,
	double *h, double *se, th_loglog *ll)
{
	const double *lo;
	int L = wav_Daubechies (nvm, &lo), j, J;
	size_t len = n, k, m;
	if (L == 0 || j1 < 1)
		return WAV_EINVAL;

	double hi[8];
	for (m=0; m<(size_t) L; m++)
		hi[m] = (m % 2 ? -1.0 : 1.0) * lo[L - 1 - m];

	double *a = malloc (n * sizeof (double)), *next = malloc (n * sizeof (double));
	double mu[64], nj[64];
	if (a == NULL || next == NULL) {
		free (a); free (next);
		return WAV_NOMEM;
	}
	for (k=0; k<n; k++)
		a[k] = x[k];

	/* pyramid without boundary extension: only coefficients whose filter
	 * support lies inside the data are kept */
	for (J=0; J<63 && len >= (size_t) L; J++) {
		size_t out = (len - L) / 2 + 1;
		double e = 0.0;
		for (k=0; k<out; k++) {
			double sa = 0.0, sd = 0.0;
			for (m=0; m<(size_t) L; m++) {
				sa += lo[m] * a[2 * k + m];
				sd += hi[m] * a[2 * k + m];
			}
			next[k] = sa;
			e += sd * sd;
		}
		mu[J] = e / out;
		nj[J] = (double) out;
		double *t = a; a = next; next = t;
		len = out;
	}
	free (a);
	free (next);

	/* octave j is index j - 1; default j2 keeps octaves with >= 8 coefficients */
	if (j2 == 0)
		for (j2=J; j2>0 && nj[j2-1] < 8.0; j2--)
			;
	if (j2 > J || j2 - j1 < 2)
		return WAV_SHORT;

	double oct[64], ly[64], lw[64];
	double S0 = 0.0, S1 = 0.0, S2 = 0.0, T0 = 0.0, T1 = 0.0;
	for (j=1; j<=J; j++) {
		double nn = nj[j-1];
		double y = log2 (mu[j-1]) - (wav_Digamma (nn / 2.0) / log (2.0) - log2 (nn / 2.0));
		double w = log (2.0) * log (2.0) / wav_Trigamma (nn / 2.0);
		oct[j-1] = j;
		ly[j-1] = y;
		lw[j-1] = j >= j1 && j <= j2 ? w : 0.0;
		if (lw[j-1] == 0.0)
			continue;
		S0 += w; S1 += w * j; S2 += w * j * j;
		T0 += w * y; T1 += w * j * y;
	}
	double det = S0 * S2 - S1 * S1;
	if (!(det > 0.0))
		return WAV_SHORT;
	double slope = (S0 * T1 - S1 * T0) / det;
	*h = 0.5 * (slope + 1.0);
	*se = 0.5 * sqrt (S0 / det);
	loglog_Fill (ll, oct, ly, lw, J, 0, 0, slope, (T0 - slope * S1) / S0);
	return WAV_OK;
}
