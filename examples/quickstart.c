/*
 * Generates 4096 values of fractional Gaussian noise with H = 0.8 and
 * estimates H with every estimator. For each one, prints the estimate and,
 * if available, the standard error and the R^2 of the log-log fit.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "testh.h"

static void Print (double v)
{
	if (isnan (v))
		printf ("       -");
	else
		printf ("  %6.3f", v);
}

int main (void)
{
	const size_t n = 4096;
	double *x = malloc (n * sizeof (double));
	th_status st;
	th_result r;
	int e;

	if (x == NULL)
		return EXIT_FAILURE;
	st = th_generate (TH_GEN_DAVIES_HARTE, 0.8, n, TH_FGN, 42, NULL, x);
	if (st != TH_OK) {
		fprintf (stderr, "%s\n", th_status_message (st));
		free (x);
		return EXIT_FAILURE;
	}

	printf ("%-14s       H      SE      R2\n", "estimator");
	for (e=TH_EST_RS; e<=TH_EST_MLE; e++) {
		const char *name = th_estimator_name ((th_estimator) e);
		st = th_estimate ((th_estimator) e, x, n, TH_FGN, NULL, &r);
		if (st == TH_OK) {
			printf ("%-14s", name);
			Print (r.h);
			Print (r.se);
			Print (r.r2);
			printf ("\n");
		} else
			printf ("%-14s  %s\n", name, th_status_message (st));
	}
	free (x);
	return EXIT_SUCCESS;
}
