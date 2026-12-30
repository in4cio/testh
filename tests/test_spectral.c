/* Internal spectral tools in src/spectral.c. */
#include "check.h"
#include "../src/spectral.h"
#include "testh.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static void naive_dft (const double *x, size_t n, double *re, double *im)
{
	size_t k, t;
	for (k=0; k<n; k++) {
		re[k] = im[k] = 0.0;
		for (t=0; t<n; t++) {
			double a = 2.0 * M_PI * (double) ((k * t) % n) / (double) n;
			re[k] += x[t] * cos (a);
			im[k] -= x[t] * sin (a);
		}
	}
}

int main (void)
{
	static double x[1 << 14], re[1000], im[1000], r2[1000], i2[1000];
	size_t lens[] = {2, 3, 37, 64, 100, 997}, li, k;
	int h10;

	/* FFT of any length against the direct sum */
	for (li=0; li<sizeof lens / sizeof lens[0]; li++) {
		size_t n = lens[li];
		for (k=0; k<n; k++) {
			re[k] = sin (0.3 * k * k) + 0.1 * k;
			im[k] = 0.0;
		}
		naive_dft (re, n, r2, i2);
		CHECK (spec_Fft (re, im, n) == SPEC_OK);
		for (k=0; k<n; k++) {
			CHECK_NEAR (re[k], r2[k], 1e-8 * n);
			CHECK_NEAR (im[k], i2[k], 1e-8 * n);
		}
	}

	/* fGn density: flat 1 / (2 pi) at H = 1/2, unit integral otherwise */
	CHECK_NEAR (spec_FgnDensity (1.0, 0.5), 1.0 / (2.0 * M_PI), 1e-6);
	CHECK_NEAR (spec_FgnDensity (3.0, 0.5), 1.0 / (2.0 * M_PI), 1e-6);
	for (h10=1; h10<=7; h10+=3) {
		double h = h10 / 10.0, s = 0.0;
		int i, K = 100000;
		for (i=0; i<K; i++)
			s += spec_FgnDensity (M_PI * (i + 0.5) / K, h);
		CHECK_NEAR (2.0 * M_PI * s / K, 1.0, 2e-3);
	}

	/* Periodogram: Parseval, sum over all frequencies = sample variance */
	size_t n = 1001, m, j;
	double I[600], mean = 0.0, var = 0.0, sum;
	th_generate (TH_GEN_DAVIES_HARTE, 0.7, n, TH_FGN, 3, NULL, x);
	CHECK (spec_Periodogram (x, n, I, &m) == SPEC_OK);
	CHECK (m == 500);
	for (k=0; k<n; k++) mean += x[k];
	mean /= n;
	for (k=0; k<n; k++) var += (x[k] - mean) * (x[k] - mean);
	var /= n;
	for (sum=0.0, j=0; j<m; j++) sum += I[j];
	CHECK_NEAR (2.0 * (2.0 * M_PI / n) * sum, var, 1e-10);

	/* Whittle and local Whittle on exact fGn: within 4 standard errors */
	for (h10=2; h10<=8; h10+=3) {
		double h = h10 / 10.0, est, se;
		n = 1 << 14;
		th_generate (TH_GEN_DAVIES_HARTE, h, n, TH_FGN, 10 + h10, NULL, x);
		CHECK (spec_Whittle (x, n, &est, &se) == SPEC_OK);
		CHECK (se > 0.002 && se < 0.01);
		CHECK_NEAR (est, h, 4.0 * se);
		CHECK (spec_LocalWhittle (x, n, 0.65, &est, &se) == SPEC_OK);
		CHECK_NEAR (se, 1.0 / (2.0 * sqrt (floor (pow (n, 0.65)))), 1e-12);
		CHECK_NEAR (est, h, 4.0 * se);
		CHECK (spec_Gph (x, n, 0.65, &est, &se, NULL) == SPEC_OK);
		CHECK (se > 0.02 && se < 0.05);
		CHECK_NEAR (est, h, 4.0 * se);
	}

	CHECK_DONE ();
}
