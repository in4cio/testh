/*
 * Estimates H for a series in a text file, with 95% confidence intervals.
 *
 *   datafile [FILE] [OCTAVES]
 *
 * The file has one number per line; lines that start with # are comments. The
 * default is data/traffic.txt, simulated traffic in kilobytes per 10 ms.
 * The wavelet estimator runs with its first octave, the log2 of the smallest
 * scale, from 1 to OCTAVES (5 by default). The octave from which the estimate is
 * stable should be selected, since smaller scales have short-range effects.
 */
#include <stdio.h>
#include <stdlib.h>

#include "testh.h"

#ifndef DATA_FILE
#define DATA_FILE "data/traffic.txt"
#endif

/* The numbers in the file, in an array the caller frees; NULL on error. */
static double *ReadSeries (const char *path, size_t *n)
{
	char line[256];
	double *x = NULL;
	size_t room = 0;
	FILE *f = fopen (path, "r");

	*n = 0;
	if (f == NULL)
		return NULL;
	while (fgets (line, sizeof (line), f) != NULL) {
		char *end;
		double v = strtod (line, &end);
		if (line[0] == '#' || end == line)
			continue;
		if (*n == room) {
			double *more;
			room = room ? 2 * room : 1024;
			more = realloc (x, room * sizeof (double));
			if (more == NULL) {
				free (x);
				fclose (f);
				return NULL;
			}
			x = more;
		}
		x[(*n)++] = v;
	}
	fclose (f);
	return x;
}

static void Print (const char *what, th_estimator e, const double *x, size_t n,
	const th_est_options *o)
{
	th_result r;
	th_status st = th_estimate (e, x, n, TH_FGN, o, &r);
	if (st == TH_OK)
		printf ("%-22s %.3f  [%.3f, %.3f]\n", what, r.h, r.h - 1.96 * r.se,
			r.h + 1.96 * r.se);
	else
		printf ("%-22s %s\n", what, th_status_message (st));
}

int main (int argc, char **argv)
{
	const char *path = argc > 1 ? argv[1] : DATA_FILE;
	const int last = argc > 2 ? atoi (argv[2]) : 5;
	th_est_options o = th_est_default_options ();
	size_t n;
	double *x = ReadSeries (path, &n);
	int j;

	if (x == NULL) {
		fprintf (stderr, "cannot read %s\n", path);
		return EXIT_FAILURE;
	}
	printf ("%lu values\n", (unsigned long) n);
	printf ("%-22s H      95%% interval\n", "estimator");
	Print ("whittle", TH_EST_WHITTLE, x, n, NULL);
	Print ("local-whittle", TH_EST_LOCAL_WHITTLE, x, n, NULL);
	for (j=1; j<=last; j++) {
		char what[32];
		sprintf (what, "wavelet, octaves %d+", j);
		o.scale_min_log2 = j;
		Print (what, TH_EST_WAVELET, x, n, &o);
	}
	free (x);
	return EXIT_SUCCESS;
}
