/*
 * Uses the process interface (proc.h, gen.h, est.h), which prints reports
 * during execution. Generates a path of fractional Brownian motion, takes its increments,
 * aggregates them at blocks of 2^7 to 2^11 values, and estimates H.
 */
#include <stdio.h>
#include <stdlib.h>

#include "est.h"
#include "gen.h"
#include "io.h"
#include "proc.h"
#include "rng.h"

int main (void)
{
	TestHVerbosity = TestH_HIGH;
	rng_Seed (42);

	proc_Process *pr = gen_fBmSequentialGenerationAlgorithm (100000, 0.8, 16,
		TestH_fBm);
	proc_ScalesConfig *conf = proc_CreateScalesConfig (TestH_POW, 7, 11, 2);
	if (pr == NULL || conf == NULL)
		return EXIT_FAILURE;
	proc_FractionalGaussianNoise (pr);
	proc_CreateScales (pr, conf);
	if (pr->scales_on != ON)
		return EXIT_FAILURE;

	est_VarianceTime (pr);
	est_RescaledRangeStatistics (pr);

	proc_DeleteProcess (pr);
	free (conf->scales);
	free (conf);
	return EXIT_SUCCESS;
}
