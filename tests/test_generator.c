/*
 * Checks one generator against theory, without using any estimator.
 *   usage: test_generator <generator id> <check> [N]
 * check is one of: reproducible, fbm, variance, acf, lowh
 * (lowh asks for H = 0.3, which some generators must reject by exiting)
 */
#include "check.h"
#include "gen.h"
#include "proc.h"
#include "rng.h"
#include "io.h"

#include <string.h>

static int N = 4096;
#define H 0.75

static proc_Process* make (gen g, int n, double h, tosig sig, uint64_t seed)
{
	rng_Seed (seed);
	switch (g) {
		case TestH_Gaussian: return gen_Gaussian (n, sig);
		case TestH_AR:       return gen_AggRenewal (n, h, 1000, 1, sig);
		case TestH_fBmSGA:   return gen_fBmSequentialGenerationAlgorithm (n, h, 16, sig);
		case TestH_3SPG:     return gen_SimpleSelfSimilarProcessGenerator (n, h, 16, sig);
		case TestH_Hosk:     return gen_Hosking (n, h, sig);
		case TestH_Pax:      return gen_Paxson (n, h, sig);
		case TestH_DavHart:  return gen_DaviesHart (n, h, sig);
		default:             return NULL;
	}
}

static double mean (const double *x, int n)
{
	double s = 0.0; int i;
	for (i=0; i<n; i++) s += x[i];
	return s / n;
}

static double fgn_acf (int k, double h)
{
	return 0.5 * (pow (k + 1, 2 * h) - 2 * pow (k, 2 * h) + pow (k - 1, 2 * h));
}

int main (int argc, char *argv[])
{
	if (argc != 3 && argc != 4) {
		fprintf (stderr, "usage: %s <generator id> <check> [N]\n", argv[0]);
		return EXIT_FAILURE;
	}
	TestHVerbosity = TestH_NONE;
	gen g = (gen) atoi (argv[1]);
	const char *what = argv[2];
	if (argc == 4)
		N = atoi (argv[3]);
	int i;
	double h = (g == TestH_Gaussian) ? 0.5 : H;
	if (strcmp (what, "lowh") == 0) {
		proc_Process *b = make (g, N, 0.3, TestH_fGn, 2026);
		for (i=0; i<N; i++)
			CHECK (isfinite (b->points->points[i]));
		CHECK_DONE ();
	}

	proc_Process *a = make (g, N, h, TestH_fGn, 2026);
	CHECK (a != NULL && a->points->size == N);
	for (i=0; i<N; i++)
		CHECK (isfinite (a->points->points[i]));

	if (strcmp (what, "reproducible") == 0) {
		proc_Process *b = make (g, N, h, TestH_fGn, 2026);
		CHECK (memcmp (a->points->points, b->points->points, N * sizeof (double)) == 0);
		proc_Process *c = make (g, N, h, TestH_fGn, 2027);
		CHECK (memcmp (a->points->points, c->points->points, N * sizeof (double)) != 0);
	}
	else if (strcmp (what, "fbm") == 0) {
		/* the fBm output must be the cumulative sum of the fGn output */
		proc_Process *b = make (g, N, h, TestH_fBm, 2026);
		double s = 0.0, scale = 0.0;
		for (i=0; i<N; i++) {
			s += a->points->points[i];
			scale = fmax (scale, fabs (s));
			CHECK_NEAR (b->points->points[i], s, 1e-9 * (1.0 + scale));
			if (check_failures > 3) break;
		}
	}
	else if (strcmp (what, "variance") == 0) {
		/* exact fGn generators produce unit-variance noise */
		double m = mean (a->points->points, N), v = 0.0;
		for (i=0; i<N; i++) v += (a->points->points[i] - m) * (a->points->points[i] - m);
		CHECK_NEAR (v / (N - 1), 1.0, 0.15);
	}
	else if (strcmp (what, "acf") == 0) {
		/* Sample autocorrelation at lags 1..4 against the exact fGn values,
		 * taken about the true mean 0 (the sample mean is badly biased under
		 * long memory) and pooled over enough replications to total about
		 * 2^16 points. */
		int k, r, reps = N >= 65536 ? 1 : 65536 / N;
		double c[5] = {0.0};
		for (r=0; r<reps; r++) {
			proc_Process *b = r == 0 ? a : make (g, N, h, TestH_fGn, 3000 + r);
			const double *x = b->points->points;
			for (k=0; k<=4; k++)
				for (i=0; i+k<N; i++)
					c[k] += x[i] * x[i+k] / (N - k);
			if (b != a)
				proc_DeleteProcess (b);
		}
		for (k=1; k<=4; k++)
			CHECK_NEAR (c[k] / c[0], fgn_acf (k, h), 0.03);
	}
	else {
		fprintf (stderr, "unknown check %s\n", what);
		return EXIT_FAILURE;
	}
	CHECK_DONE ();
}
