/* Internal wavelet estimator in src/wavelet.c. */
#include "check.h"
#include "../src/wavelet.h"
#include "testh.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main (void)
{
	static double x[1 << 14];
	int nvm, m, p, h10;

	/* Daubechies filters: sum sqrt 2, unit energy, orthogonal to even
	 * shifts, and the high-pass filter has nvm vanishing moments */
	for (nvm=1; nvm<=4; nvm++) {
		const double *h;
		int L = wav_Daubechies (nvm, &h);
		double s = 0.0, s2 = 0.0, sh = 0.0;
		CHECK (L == 2 * nvm);
		for (m=0; m<L; m++) {
			s += h[m];
			s2 += h[m] * h[m];
			if (m + 2 < L)
				sh += h[m] * h[m+2];
		}
		CHECK_NEAR (s, sqrt (2.0), 1e-10);
		CHECK_NEAR (s2, 1.0, 1e-10);
		CHECK_NEAR (sh, 0.0, 1e-10);
		for (p=0; p<nvm; p++) {
			double v = 0.0;
			for (m=0; m<L; m++)
				v += (m % 2 ? -1.0 : 1.0) * h[L - 1 - m] * pow (m, p);
			CHECK_NEAR (v, 0.0, 1e-9);
		}
	}
	const double *none;
	CHECK (wav_Daubechies (5, &none) == 0);

	/* digamma and trigamma at known points */
	const double euler = 0.57721566490153286;
	CHECK_NEAR (wav_Digamma (1.0), -euler, 1e-12);
	CHECK_NEAR (wav_Digamma (0.5), -euler - 2.0 * log (2.0), 1e-12);
	CHECK_NEAR (wav_Digamma (100.0), 4.600161852738087, 1e-12);
	CHECK_NEAR (wav_Trigamma (1.0), M_PI * M_PI / 6.0, 1e-12);
	CHECK_NEAR (wav_Trigamma (0.5), M_PI * M_PI / 2.0, 1e-12);

	/* Haar on exact fGn: within 4 standard errors for every H */
	size_t n = sizeof x / sizeof x[0];
	for (h10=2; h10<=8; h10+=3) {
		double h = h10 / 10.0, est, se;
		th_generate (TH_GEN_DAVIES_HARTE, h, n, TH_FGN, 20 + h10, NULL, x);
		CHECK (wav_AbryVeitch (x, n, 1, 2, 0, &est, &se, NULL) == WAV_OK);
		CHECK (se > 0.005 && se < 0.02);
		CHECK_NEAR (est, h, 4.0 * se);
		/* longer filters are fine for H >= 1/2 */
		if (h10 >= 5) {
			CHECK (wav_AbryVeitch (x, n, 3, 2, 0, &est, &se, NULL) == WAV_OK);
			CHECK_NEAR (est, h, 4.0 * se);
		}
	}

	CHECK (wav_AbryVeitch (x, n, 0, 2, 0, NULL, NULL, NULL) == WAV_EINVAL);
	double est, se;
	CHECK (wav_AbryVeitch (x, n, 1, 2, 30, &est, &se, NULL) == WAV_SHORT);
	CHECK (wav_AbryVeitch (x, 64, 1, 2, 0, &est, &se, NULL) == WAV_SHORT);

	CHECK_DONE ();
}
