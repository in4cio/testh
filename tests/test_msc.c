/* Multiscale conditional generator (src/msc.c): unit variance and the fGn
 * autocorrelation at short and long lags, for H below and above 1/2. */
#include "check.h"
#include "stat.h"
#include "testh.h"

#include <math.h>
#include <stdlib.h>

#define N (1 << 14)
#define REPS 16

static double acf (const double *x, size_t n, size_t k)
{
	double s = 0.0;
	size_t i;
	for (i=0; i+k<n; i++)
		s += x[i] * x[i + k];
	return s / (double) (n - k);
}

int main (void)
{
	static const double hs[] = { 0.2, 0.5, 0.8 };
	static const size_t lags[] = { 1, 2, 3, 5, 16, 64 };
	static double x[N];
	int ih, r;
	size_t il;

	for (ih=0; ih<3; ih++) {
		double h = hs[ih], var = 0.0, c[6] = { 0 };
		for (r=0; r<REPS; r++) {
			CHECK (th_generate (TH_GEN_MSC, h, N, TH_FGN, 100 + r, NULL, x) == TH_OK);
			var += acf (x, N, 0) / REPS;
			for (il=0; il<6; il++)
				c[il] += acf (x, N, lags[il]) / REPS;
		}
		/* above H = 0.9 the sample moments of 16 series are too noisy
		 * for a tight check */
		CHECK_NEAR (var, 1.0, 0.03);
		for (il=0; il<6; il++)
			CHECK_NEAR (c[il] / var, stat_Covariance ((int) lags[il], h), 0.03);
	}

	/* a short window still gives a valid, finite series */
	th_gen_options o = th_gen_default_options ();
	o.msc_lags = 2;
	o.msc_window_log2 = 6;
	CHECK (th_generate (TH_GEN_MSC, 0.7, 4096, TH_FBM, 3, &o, x) == TH_OK);
	CHECK (isfinite (x[4095]));
	CHECK_DONE ();
}
