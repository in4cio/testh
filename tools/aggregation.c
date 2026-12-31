/*
 * Aggregation-scale study of a generator through testh.h.
 *
 * Draws `reps` fGn series of length n (seeds seed .. seed + reps - 1),
 * forms the aggregated series X^(m)_k = (X_{(k-1)m+1} + ... + X_{km}) / m
 * for every requested block size m, and estimates H on each aggregated
 * series with every requested estimator. For exact fGn, X^(m) is again
 * fGn with the same H, so the estimate should not depend on m; for an
 * asymptotically self-similar generator it should approach H as m grows.
 *
 * Prints one CSV row per (m, estimator):
 *
 *   generator,h,n,m,estimator,reps,ok,mean,bias,sd,rmse
 *
 * usage: testh_aggregation GEN H N REPS SEED M,M,... EST,EST,... [--header]
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "testh.h"

#define MAXM 32
#define MAXE 16

static int lookup (const char *s, int est)
{
	int i;
	for (i=0; i<64; i++) {
		const char *name = est ? th_estimator_name ((th_estimator) i)
			: th_generator_name ((th_generator) i);
		if (name && strcmp (name, s) == 0)
			return i;
	}
	return -1;
}

int main (int argc, char **argv)
{
	int header = 0, a, nargs = 0;
	char *args[7] = { 0 };
	for (a=1; a<argc; a++) {
		if (strcmp (argv[a], "--header") == 0)
			header = 1;
		else if (nargs < 7)
			args[nargs++] = argv[a];
	}
	if (header)
		printf ("generator,h,n,m,estimator,reps,ok,mean,bias,sd,rmse\n");
	if (nargs < 7)
		return header ? 0 : (fprintf (stderr,
			"usage: %s GEN H N REPS SEED M,... EST,... [--header]\n", argv[0]), 2);

	int g = lookup (args[0], 0);
	double h = atof (args[1]);
	size_t n = (size_t) atol (args[2]);
	int reps = atoi (args[3]);
	unsigned long long seed = strtoull (args[4], NULL, 10);
	size_t ms[MAXM];
	int nm = 0, est[MAXE], ne = 0, i, j, r;
	char *tok;
	for (tok = strtok (args[5], ","); tok && nm < MAXM; tok = strtok (NULL, ","))
		ms[nm++] = (size_t) atol (tok);
	for (tok = strtok (args[6], ","); tok && ne < MAXE; tok = strtok (NULL, ",")) {
		if ((est[ne++] = lookup (tok, 1)) < 0) {
			fprintf (stderr, "unknown estimator %s\n", tok);
			return 2;
		}
	}
	if (g < 0 || reps < 1 || n < 1 || nm == 0) {
		fprintf (stderr, "bad arguments\n");
		return 2;
	}
	for (j=0; j<nm; j++)
		if (ms[j] < 1 || n / ms[j] < 16) {
			fprintf (stderr, "block size %zu too large for n = %zu\n", ms[j], n);
			return 2;
		}

	double *x = malloc (n * sizeof (double)), *y = malloc (n * sizeof (double));
	double *s1 = calloc ((size_t) nm * ne, sizeof (double));
	double *s2 = calloc ((size_t) nm * ne, sizeof (double));
	int *ok = calloc ((size_t) nm * ne, sizeof (int));
	if (!x || !y || !s1 || !s2 || !ok) {
		fprintf (stderr, "out of memory\n");
		return 1;
	}

	/* The dyadic tree of fbm-sga and 3spg must cover the series: 2^levels >= n.
	 * The default, 16, covers 65,536 values; fbm-sga needs a power of two. */
	th_gen_options opts = th_gen_default_options ();
	while (opts.levels < 32 && ((size_t) 1 << opts.levels) < n)
		opts.levels = g == TH_GEN_FBM_SGA ? 2 * opts.levels : opts.levels + 1;

	for (r=0; r<reps; r++) {
		th_status st = th_generate ((th_generator) g, h, n, TH_FGN,
			seed + (unsigned long long) r, &opts, x);
		if (st != TH_OK) {
			fprintf (stderr, "generate: %s\n", th_status_message (st));
			return 1;
		}
		for (j=0; j<nm; j++) {
			size_t m = ms[j], k, l, nn = n / m;
			for (k=0; k<nn; k++) {
				double s = 0.0;
				for (l=0; l<m; l++)
					s += x[k * m + l];
				y[k] = s / (double) m;
			}
			for (i=0; i<ne; i++) {
				th_result res;
				if (th_estimate ((th_estimator) est[i], y, nn, TH_FGN, NULL, &res) != TH_OK)
					continue;
				ok[j * ne + i]++;
				s1[j * ne + i] += res.h;
				s2[j * ne + i] += (res.h - h) * (res.h - h);
			}
		}
	}

	for (j=0; j<nm; j++)
		for (i=0; i<ne; i++) {
			int c = ok[j * ne + i];
			double mean = c ? s1[j * ne + i] / c : NAN;
			double mse = c ? s2[j * ne + i] / c : NAN;
			double bias = mean - h;
			double sd = c > 1 ? sqrt (fmax (mse - bias * bias, 0.0) * c / (c - 1.0)) : NAN;
			printf ("%s,%.2f,%zu,%zu,%s,%d,%d,%.6f,%.6f,%.6f,%.6f\n",
				args[0], h, n, ms[j], th_estimator_name ((th_estimator) est[i]),
				reps, c, mean, bias, sd, sqrt (mse));
		}
	free (x); free (y); free (s1); free (s2); free (ok);
	return 0;
}
