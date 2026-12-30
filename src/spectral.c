/*
 * Spectral tools for the Whittle-type estimators: an FFT of any length,
 * the periodogram, the spectral density of fGn, and the estimators.
 */
#include "spectral.h"
#include "loglog.h"

#include <math.h>
#include <stdlib.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static int spec_IsPow2 (size_t n)
{
	return n > 0 && (n & (n - 1)) == 0;
}

/* iterative radix-2, sign -1 forward, +1 inverse (unscaled) */
static void spec_Radix2 (double *re, double *im, size_t n, int sign)
{
	size_t i, j, k, len;
	for (i=1, j=0; i<n; i++) {
		size_t bit = n >> 1;
		for (; j & bit; bit >>= 1)
			j ^= bit;
		j ^= bit;
		if (i < j) {
			double t = re[i]; re[i] = re[j]; re[j] = t;
			t = im[i]; im[i] = im[j]; im[j] = t;
		}
	}
	for (len=2; len<=n; len<<=1) {
		double ang = sign * 2.0 * M_PI / (double) len;
		size_t half = len >> 1;
		for (k=0; k<half; k++) {
			double wr = cos (ang * k), wi = sin (ang * k);
			for (i=k; i<n; i+=len) {
				size_t m = i + half;
				double tr = re[m] * wr - im[m] * wi;
				double ti = re[m] * wi + im[m] * wr;
				re[m] = re[i] - tr; im[m] = im[i] - ti;
				re[i] += tr;        im[i] += ti;
			}
		}
	}
}

int spec_Fft (double *re, double *im, size_t n)
{
	if (n <= 1)
		return SPEC_OK;
	if (spec_IsPow2 (n)) {
		spec_Radix2 (re, im, n, -1);
		return SPEC_OK;
	}

	/* Bluestein: X_k = conj(w_k) sum_t (x_t conj(w_t)) w_{k-t},
	 * w_t = exp(i pi t^2 / n), as a power-of-two circular convolution */
	size_t M = 1, t;
	while (M < 2 * n - 1)
		M <<= 1;
	double *wr = malloc (n * sizeof (double)), *wi = malloc (n * sizeof (double));
	double *ar = calloc (M, sizeof (double)), *ai = calloc (M, sizeof (double));
	double *br = calloc (M, sizeof (double)), *bi = calloc (M, sizeof (double));
	if (!wr || !wi || !ar || !ai || !br || !bi) {
		free (wr); free (wi); free (ar); free (ai); free (br); free (bi);
		return SPEC_NOMEM;
	}
	for (t=0; t<n; t++) {
		/* t^2 mod 2n keeps the angle small and exact */
		unsigned long long q = ((unsigned long long) t * t) % (2ULL * n);
		double ang = M_PI * (double) q / (double) n;
		wr[t] = cos (ang);
		wi[t] = sin (ang);
	}
	for (t=0; t<n; t++) {
		ar[t] = re[t] * wr[t] + im[t] * wi[t];
		ai[t] = im[t] * wr[t] - re[t] * wi[t];
	}
	br[0] = wr[0]; bi[0] = wi[0];
	for (t=1; t<n; t++) {
		br[t] = br[M - t] = wr[t];
		bi[t] = bi[M - t] = wi[t];
	}
	spec_Radix2 (ar, ai, M, -1);
	spec_Radix2 (br, bi, M, -1);
	for (t=0; t<M; t++) {
		double r = ar[t] * br[t] - ai[t] * bi[t];
		double i = ar[t] * bi[t] + ai[t] * br[t];
		ar[t] = r; ai[t] = i;
	}
	spec_Radix2 (ar, ai, M, +1);
	for (t=0; t<n; t++) {
		double r = ar[t] / M, i = ai[t] / M;
		re[t] = r * wr[t] + i * wi[t];
		im[t] = i * wr[t] - r * wi[t];
	}
	free (wr); free (wi); free (ar); free (ai); free (br); free (bi);
	return SPEC_OK;
}

int spec_Periodogram (const double *x, size_t n, double *I, size_t *m)
{
	size_t t, j, mm = (n - 1) / 2;
	double mean = 0.0;
	double *re = malloc (n * sizeof (double)), *im = calloc (n, sizeof (double));
	if (re == NULL || im == NULL) {
		free (re); free (im);
		return SPEC_NOMEM;
	}
	for (t=0; t<n; t++)
		mean += x[t];
	mean /= (double) n;
	for (t=0; t<n; t++)
		re[t] = x[t] - mean;
	int rc = spec_Fft (re, im, n);
	if (rc == SPEC_OK)
		for (j=1; j<=mm; j++)
			I[j-1] = (re[j] * re[j] + im[j] * im[j]) / (2.0 * M_PI * n);
	free (re); free (im);
	*m = mm;
	return rc;
}

double spec_FgnDensity (double lambda, double h)
{
	/*
	 * f(l) = C_H (1 - cos l) sum_k |2 pi k + l|^(-2H-1),
	 * C_H = sin(pi H) Gamma(2H + 1) / pi, which integrates to the unit
	 * variance over (-pi, pi). Terms |k| <= K are summed and the two
	 * tails are replaced by the midpoint-rule integral from K + 1/2.
	 */
	const int K = 20;
	double d = -2.0 * h - 1.0, s = pow (lambda, d);
	int k;
	for (k=1; k<=K; k++)
		s += pow (2.0 * M_PI * k + lambda, d) + pow (2.0 * M_PI * k - lambda, d);
	double a = 2.0 * M_PI * (K + 0.5);
	s += (pow (a + lambda, d + 1.0) + pow (a - lambda, d + 1.0))
		/ (2.0 * M_PI * 2.0 * h);
	return sin (M_PI * h) * exp (lgamma (2.0 * h + 1.0)) / M_PI
		* (1.0 - cos (lambda)) * s;
}

/* Golden-section minimisation on [a, b]; f is unimodal here in
 * practice, and a final 1e-7 tolerance is far below any SE. */
double spec_Minimise (double (*f) (double, void *), void *p,
	double a, double b)
{
	const double g = 0.5 * (sqrt (5.0) - 1.0);
	double c = b - g * (b - a), d = a + g * (b - a);
	double fc = f (c, p), fd = f (d, p);
	while (b - a > 1e-7) {
		if (fc < fd) {
			b = d; d = c; fd = fc;
			c = b - g * (b - a); fc = f (c, p);
		}
		else {
			a = c; c = d; fc = fd;
			d = a + g * (b - a); fd = f (d, p);
		}
	}
	return 0.5 * (a + b);
}

typedef struct {
	const double *I;
	const double *lambda;
	size_t m;
} spec_Data;

static double spec_WhittleObjective (double h, void *p)
{
	/* profile Whittle: log((1/m) sum I_j / f_j) + (1/m) sum log f_j */
	const spec_Data *s = p;
	double a = 0.0, b = 0.0;
	size_t j;
	for (j=0; j<s->m; j++) {
		double f = spec_FgnDensity (s->lambda[j], h);
		a += s->I[j] / f;
		b += log (f);
	}
	return log (a / s->m) + b / s->m;
}

static int spec_Prepare (const double *x, size_t n, spec_Data *s)
{
	size_t j;
	double *I = malloc (((n - 1) / 2 + 1) * sizeof (double));
	double *lambda = malloc (((n - 1) / 2 + 1) * sizeof (double));
	if (I == NULL || lambda == NULL) {
		free (I); free (lambda);
		return SPEC_NOMEM;
	}
	int rc = spec_Periodogram (x, n, I, &s->m);
	if (rc != SPEC_OK) {
		free (I); free (lambda);
		return rc;
	}
	for (j=0; j<s->m; j++)
		lambda[j] = 2.0 * M_PI * (j + 1) / (double) n;
	s->I = I;
	s->lambda = lambda;
	return SPEC_OK;
}

static void spec_Release (spec_Data *s)
{
	free ((double *) s->I);
	free ((double *) s->lambda);
}

int spec_Whittle (const double *x, size_t n, double *h, double *se)
{
	spec_Data s;
	size_t j;
	int rc = spec_Prepare (x, n, &s);
	if (rc != SPEC_OK)
		return rc;

	double est = spec_Minimise (spec_WhittleObjective, &s, 0.001, 0.999);

	/*
	 * Asymptotic variance with the scale profiled out (Beran, 1994,
	 * ch. 5): var(H) = 4 pi / (n W), W = int (d log f / dH)^2 minus the
	 * squared mean. On the Fourier grid this is 1 / sum_j (s_j - s_bar)^2,
	 * s_j = d log f(lambda_j) / dH, taken by central differences.
	 */
	const double e = 1e-5;
	double *g = malloc (s.m * sizeof (double)), mean = 0.0, ss = 0.0;
	if (g == NULL) {
		spec_Release (&s);
		return SPEC_NOMEM;
	}
	for (j=0; j<s.m; j++) {
		g[j] = (log (spec_FgnDensity (s.lambda[j], est + e))
			- log (spec_FgnDensity (s.lambda[j], est - e))) / (2.0 * e);
		mean += g[j];
	}
	mean /= s.m;
	for (j=0; j<s.m; j++)
		ss += (g[j] - mean) * (g[j] - mean);
	free (g);
	spec_Release (&s);

	if (est < 0.0011 || est > 0.9989)
		return SPEC_FAILED;
	*h = est;
	*se = 1.0 / sqrt (ss);
	return SPEC_OK;
}

static double spec_LocalObjective (double h, void *p)
{
	/* Robinson (1995): log((1/m) sum l_j^(2H-1) I_j) - (2H-1)(1/m) sum log l_j */
	const spec_Data *s = p;
	double a = 0.0, b = 0.0, d2 = 2.0 * h - 1.0;
	size_t j;
	for (j=0; j<s->m; j++) {
		a += pow (s->lambda[j], d2) * s->I[j];
		b += log (s->lambda[j]);
	}
	return log (a / s->m) - d2 * b / s->m;
}

int spec_LocalWhittle (const double *x, size_t n, double alpha,
	double *h, double *se)
{
	spec_Data s;
	int rc = spec_Prepare (x, n, &s);
	if (rc != SPEC_OK)
		return rc;
	size_t m = (size_t) floor (pow ((double) n, alpha));
	if (m > s.m)
		m = s.m;
	if (m < 8) {
		spec_Release (&s);
		return SPEC_FAILED;
	}
	s.m = m;

	/* d = H - 1/2 in (-1/2, 1): the objective is defined beyond the
	 * stationary range, so search H in (0, 1.5) */
	double est = spec_Minimise (spec_LocalObjective, &s, 0.0, 1.5);
	spec_Release (&s);
	if (est < 0.0001 || est > 1.4999)
		return SPEC_FAILED;
	*h = est;
	*se = 1.0 / (2.0 * sqrt ((double) m));
	return SPEC_OK;
}

int spec_Gph (const double *x, size_t n, double alpha, double *h, double *se,
	th_loglog *ll)
{
	spec_Data s;
	size_t j;
	int rc = spec_Prepare (x, n, &s);
	if (rc != SPEC_OK)
		return rc;
	size_t m = (size_t) floor (pow ((double) n, alpha));
	if (m > s.m)
		m = s.m;
	if (m < 8) {
		spec_Release (&s);
		return SPEC_FAILED;
	}

	double mx = 0.0, my = 0.0, sxx = 0.0, sxy = 0.0;
	for (j=0; j<m; j++) {
		double X = -2.0 * log (2.0 * sin (0.5 * s.lambda[j]));
		mx += X;
		my += log (s.I[j]);
	}
	mx /= m;
	my /= m;
	for (j=0; j<m; j++) {
		double X = -2.0 * log (2.0 * sin (0.5 * s.lambda[j])) - mx;
		sxx += X * X;
		sxy += X * (log (s.I[j]) - my);
	}
	if (!(sxx > 0.0)) {
		spec_Release (&s);
		return SPEC_FAILED;
	}
	if (ll != NULL) {
		/* s is released below, so its arrays can hold the logarithms */
		double *X = (double *) s.lambda, *Y = (double *) s.I;
		for (j=0; j<s.m; j++) {
			X[j] = -2.0 * log (2.0 * sin (0.5 * X[j]));
			Y[j] = log (Y[j]);
		}
		loglog_Fill (ll, X, Y, NULL, s.m, 0, m, sxy / sxx, my - sxy / sxx * mx);
	}
	spec_Release (&s);
	*h = sxy / sxx + 0.5;
	*se = sqrt (M_PI * M_PI / 6.0 / sxx);
	return SPEC_OK;
}
