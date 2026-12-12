/*
 * Runs one estimator on exact fGn (fixed seed) and checks that the estimate
 * is finite and close to the target. Most estimators get 4096 points from
 * Hosking; EBP needs long series and gets 65536 points from Davies-Harte.
 *   usage: test_estimator <estimator id> <H>
 */
#include "check.h"
#include "gen.h"
#include "est.h"
#include "proc.h"
#include "rng.h"
#include "io.h"

#define N 4096

int main (int argc, char *argv[])
{
	if (argc != 3) {
		fprintf (stderr, "usage: %s <estimator id> <H>\n", argv[0]);
		return EXIT_FAILURE;
	}
	TestHVerbosity = TestH_NONE;
	est e = (est) atoi (argv[1]);
	double h = atof (argv[2]), hat = NAN;

	rng_Seed (2026);
	proc_Process *p = e == TestH_EBP
		? gen_DaviesHart (65536, h, TestH_fGn)
		: gen_Hosking (N, h, TestH_fGn);
	proc_ScalesConfig *conf = proc_CreateScalesConfig (TestH_POW, 2, 9, 2);
	proc_CreateScales (p, conf);

	switch (e) {
		case TestH_RS:   hat = est_RescaledRangeStatistics (p); break;
		case TestH_VT:   hat = est_VarianceTime (p); break;
		case TestH_AMT:  hat = est_AbsoluteMomentsTime (p, 1); break;
		case TestH_EBP:  hat = est_EmbeddedBranchingProcess (p, 24); break;
		case TestH_HEAF: hat = est_AutocorrelationFunction (p); break;
		case TestH_HIG:  hat = est_Higuchi (p); break;
		case TestH_DFA:  hat = est_DetrendedFluctuationAnalysis (p); break;
		case TestH_PER:  hat = est_Periodogram (p); break;
		default: fprintf (stderr, "unknown estimator\n"); return EXIT_FAILURE;
	}
	fprintf (stderr, "estimator %d: H = %.3f, estimate = %.4f\n", (int) e, h, hat);
	CHECK (isfinite (hat));
	/* loose bound: a single series of 4096 points; bias studies belong in
	 * the benchmark, not in unit tests */
	CHECK_NEAR (hat, h, 0.12);
	proc_DeleteProcess (p);
	CHECK_DONE ();
}
