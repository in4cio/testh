/*
 * Prints the points of a variance-time estimate, which are the logarithm of
 * the block size and the logarithm of the variance of the block means. The
 * line fitted to them has slope 2H - 2.
 */
#include <stdio.h>
#include <stdlib.h>

#include "testh.h"

#define N 65536

int main (void)
{
	static double x[N];
	th_est_options o = th_est_default_options ();
	th_result r;
	th_loglog f;
	th_status st;
	size_t i;

	o.scale_min_log2 = 3;	/* blocks of 2^3 to 2^10 values */
	o.scale_max_log2 = 10;

	st = th_generate (TH_GEN_DAVIES_HARTE, 0.7, N, TH_FGN, 1, NULL, x);
	if (st == TH_OK)
		st = th_estimate_loglog (TH_EST_VT, x, N, TH_FGN, &o, &r, &f);
	if (st != TH_OK) {
		fprintf (stderr, "%s\n", th_status_message (st));
		return EXIT_FAILURE;
	}

	printf ("ln size  ln variance  fitted\n");
	for (i=0; i<f.n; i++)
		printf ("%7.3f  %11.3f  %6.3f\n", f.x[i], f.y[i],
			f.intercept + f.slope * f.x[i]);
	printf ("H = 1 + %.3f / 2 = %.3f, R2 = %.3f\n", f.slope, r.h, f.r2);

	th_loglog_free (&f);
	return EXIT_SUCCESS;
}
