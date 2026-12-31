/*
 * Monte Carlo benchmark of the TestH estimators through testh.h.
 *
 * For one generator, one Hurst parameter and one length, draws `reps`
 * series (seeds base_seed + 0 .. reps - 1) and runs every requested
 * estimator on each. Prints one CSV row per estimator:
 *
 *   generator,h,n,estimator,reps,ok,mean,bias,sd,rmse,mean_se,coverage95,seconds
 *
 * ok counts replications with TH_OK; the statistics use those only.
 * coverage95 is the share of |H_hat - h| <= 1.96 SE (NaN without an SE);
 * seconds is the mean time per estimate.
 *
 * usage: testh_benchmark GEN H N REPS [SEED] [EST,EST,...] [--header]
 */
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L /* clock_gettime */
#endif

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "testh.h"

static double now (void)
{
	struct timespec t;
	clock_gettime (CLOCK_MONOTONIC, &t);
	return t.tv_sec + 1e-9 * t.tv_nsec;
}

static int lookup_generator (const char *s)
{
	int i;
	for (i=0; i<64; i++)
		if (th_generator_name ((th_generator) i) &&
			strcmp (th_generator_name ((th_generator) i), s) == 0)
			return i;
	return -1;
}

static int lookup_estimator (const char *s)
{
	int i;
	for (i=0; i<64; i++)
		if (th_estimator_name ((th_estimator) i) &&
			strcmp (th_estimator_name ((th_estimator) i), s) == 0)
			return i;
	return -1;
}

int main (int argc, char **argv)
{
	int header = 0, i, a, nargs = 0;
	char *args[6] = { 0 };
	for (a=1; a<argc; a++) {
		if (strcmp (argv[a], "--header") == 0)
			header = 1;
		else if (nargs < 6)
			args[nargs++] = argv[a];
	}
	if (header)
		printf ("generator,h,n,estimator,reps,ok,mean,bias,sd,rmse,mean_se,coverage95,seconds\n");
	if (nargs < 4)
		return header ? 0 : (fprintf (stderr,
			"usage: %s GEN H N REPS [SEED] [EST,...] [--header]\n", argv[0]), 2);

	int g = lookup_generator (args[0]);
	double h = atof (args[1]);
	size_t n = (size_t) atol (args[2]);
	int reps = atoi (args[3]);
	unsigned long long seed = nargs > 4 ? strtoull (args[4], NULL, 10) : 1;
	if (g < 0 || reps < 1 || n < 1) {
		fprintf (stderr, "bad arguments\n");
		return 2;
	}

	int est[64], ne = 0;
	if (nargs > 5) {
		char *list = args[5], *tok;
		for (tok = strtok (list, ","); tok; tok = strtok (NULL, ",")) {
			int e = lookup_estimator (tok);
			if (e < 0) {
				fprintf (stderr, "unknown estimator %s\n", tok);
				return 2;
			}
			est[ne++] = e;
		}
	}
	else
		for (i=0; i<64; i++)
			if (th_estimator_name ((th_estimator) i))
				est[ne++] = i;

	double *x = malloc (n * sizeof (double));
	double *s1 = calloc (ne, sizeof (double)), *s2 = calloc (ne, sizeof (double));
	double *sse = calloc (ne, sizeof (double)), *tsec = calloc (ne, sizeof (double));
	int *ok = calloc (ne, sizeof (int)), *nse = calloc (ne, sizeof (int));
	int *cov = calloc (ne, sizeof (int));
	if (!x || !s1 || !s2 || !sse || !tsec || !ok || !nse || !cov) {
		fprintf (stderr, "out of memory\n");
		return 1;
	}

	int r;
	for (r=0; r<reps; r++) {
		th_status st = th_generate ((th_generator) g, h, n, TH_FGN,
			seed + (unsigned long long) r, NULL, x);
		if (st != TH_OK) {
			fprintf (stderr, "generate: %s\n", th_status_message (st));
			return 1;
		}
		for (i=0; i<ne; i++) {
			th_result res;
			double t0 = now ();
			st = th_estimate ((th_estimator) est[i], x, n, TH_FGN, NULL, &res);
			tsec[i] += now () - t0;
			if (st != TH_OK)
				continue;
			ok[i]++;
			s1[i] += res.h;
			s2[i] += (res.h - h) * (res.h - h);
			if (!isnan (res.se)) {
				nse[i]++;
				sse[i] += res.se;
				if (fabs (res.h - h) <= 1.96 * res.se)
					cov[i]++;
			}
		}
	}

	for (i=0; i<ne; i++) {
		double mean = ok[i] ? s1[i] / ok[i] : NAN;
		double mse = ok[i] ? s2[i] / ok[i] : NAN;
		double bias = mean - h;
		double sd = ok[i] > 1 ? sqrt ((mse - bias * bias) * ok[i] / (ok[i] - 1.0)) : NAN;
		printf ("%s,%.2f,%zu,%s,%d,%d,%.6f,%.6f,%.6f,%.6f,%.6f,%.4f,%.6f\n",
			args[0], h, n, th_estimator_name ((th_estimator) est[i]), reps, ok[i],
			mean, bias, sd, sqrt (mse),
			nse[i] ? sse[i] / nse[i] : NAN,
			nse[i] ? (double) cov[i] / nse[i] : NAN,
			tsec[i] / reps);
	}
	free (x); free (s1); free (s2); free (sse); free (tsec);
	free (ok); free (nse); free (cov);
	return 0;
}
