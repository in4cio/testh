/*
 * Writes a CSV of every generator x H x estimator combination at a fixed
 * seed, so later fixes can be compared against the current behaviour.
 *   usage: testh_baseline [N] > baseline.csv
 * Each estimate runs in a child process, so an estimator that crashes is
 * recorded as "crash" instead of stopping the run. POSIX only.
 */
#define _POSIX_C_SOURCE 200809L
#include "gen.h"
#include "est.h"
#include "proc.h"
#include "rng.h"
#include "io.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>
#include <sys/wait.h>

static const char *GEN[] = {"Gaussian", "AggRenewal", "fBmSGA", "3SPG",
	"Hosking", "Paxson", "DaviesHarte"};
static const char *EST[] = {"", "RS", "VT", "AMT1", "EBP", "HEAF",
	"Higuchi", "DFA", "Periodogram"};

static double estimate (int e, proc_Process *p)
{
	switch (e) {
		case TestH_RS:   return est_RescaledRangeStatistics (p);
		case TestH_VT:   return est_VarianceTime (p);
		case TestH_AMT:  return est_AbsoluteMomentsTime (p, 1);
		case TestH_EBP:  return est_EmbeddedBranchingProcess (p, 8);
		case TestH_HEAF: return est_AutocorrelationFunction (p);
		case TestH_HIG:  return est_Higuchi (p);
		case TestH_DFA:  return est_DetrendedFluctuationAnalysis (p);
		case TestH_PER:  return est_Periodogram (p);
	}
	return NAN;
}

int main (int argc, char *argv[])
{
	int n = argc > 1 ? atoi (argv[1]) : 4096;
	const double H[] = {0.3, 0.5, 0.7, 0.9};
	int g, i, e;

	printf ("generator,H,N,seed,estimator,estimate\n");
	fflush (stdout);
	for (g=0; g<=6; g++) for (i=0; i<4; i++) for (e=1; e<=8; e++) {
		int fd[2];
		double v = NAN;
		if (pipe (fd) != 0) return EXIT_FAILURE;
		pid_t pid = fork ();
		if (pid == 0) {
			close (fd[0]);
			/* keep the library's own printing out of the CSV */
			if (freopen ("/dev/null", "w", stdout) == NULL) _exit (2);
			TestHVerbosity = TestH_NONE;
			uint64_t seed = 1000 + 10 * g + i;
			rng_Seed (seed);
			proc_Process *p = gen_GenProc ((gen) g, n, H[i]);
			proc_CreateScales (p, proc_CreateScalesConfig (TestH_POW, 2, 9, 2));
			v = estimate (e, p);
			if (write (fd[1], &v, sizeof v) != sizeof v) _exit (2);
			_exit (0);
		}
		close (fd[1]);
		int status, got = (int) read (fd[0], &v, sizeof v);
		close (fd[0]);
		waitpid (pid, &status, 0);
		printf ("%s,%.2f,%d,%d,%s,", GEN[g], H[i], n, 1000 + 10 * g + i, EST[e]);
		if (got == (int) sizeof v && WIFEXITED (status) && WEXITSTATUS (status) == 0)
			printf ("%.6f\n", v);
		else
			printf ("crash\n");
		fflush (stdout);
	}
	return EXIT_SUCCESS;
}
