/*
 * Array-based interface (testh.h) on top of the proc_Process implementation.
 *
 * Each call validates its arguments first, so that the legacy code paths,
 * which exit on bad input, are only reached with input they accept. Output
 * is switched off for the duration of the call.
 */
#include "testh.h"

#include "proc.h"
#include "gen.h"
#include "est.h"
#include "io.h"
#include "rng.h"

#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* below this length no estimator here gives a meaningful slope */
#define TH_MIN_ESTIMATE_N 64
/* the legacy code indexes with int and allocates a few multiples of n */
#define TH_MAX_N ((size_t) (INT_MAX / 8))

typedef struct {
	verb verbosity;
	int print_h;
} th_quiet;

static th_quiet th_Silence (void)
{
	th_quiet q = { TestHVerbosity, TestHEstPrintH };
	TestHVerbosity = TestH_NONE;
	TestHEstPrintH = OFF;
	return q;
}

static void th_Restore (th_quiet q)
{
	TestHVerbosity = q.verbosity;
	TestHEstPrintH = q.print_h;
}

th_gen_options th_gen_default_options (void)
{
	th_gen_options o;
	o.renewal_sources = 1000;
	o.levels = 16;
	return o;
}

th_est_options th_est_default_options (void)
{
	th_est_options o;
	o.scale_min_log2 = 2;
	o.scale_max_log2 = 0;
	o.moment = 1;
	o.ebp_levels = 24;
	return o;
}

const char *th_generator_name (th_generator g)
{
	switch (g) {
		case TH_GEN_GAUSSIAN:     return "gaussian";
		case TH_GEN_RENEWAL:      return "renewal";
		case TH_GEN_FBM_SGA:      return "fbm-sga";
		case TH_GEN_3SPG:         return "3spg";
		case TH_GEN_HOSKING:      return "hosking";
		case TH_GEN_PAXSON:       return "paxson";
		case TH_GEN_DAVIES_HARTE: return "davies-harte";
	}
	return NULL;
}

const char *th_estimator_name (th_estimator e)
{
	switch (e) {
		case TH_EST_RS:          return "rs";
		case TH_EST_VT:          return "vt";
		case TH_EST_AMT:         return "amt";
		case TH_EST_EBP:         return "ebp";
		case TH_EST_HEAF:        return "heaf";
		case TH_EST_HIGUCHI:     return "higuchi";
		case TH_EST_DFA:         return "dfa";
		case TH_EST_PERIODOGRAM: return "periodogram";
	}
	return NULL;
}

const char *th_status_message (th_status s)
{
	switch (s) {
		case TH_OK:      return "success";
		case TH_EINVAL:  return "invalid argument";
		case TH_EDOMAIN: return "Hurst parameter outside the range the method supports";
		case TH_ESHORT:  return "series too short for the method or its options";
		case TH_ENOMEM:  return "out of memory";
		case TH_EFAILED: return "the method could not produce an estimate";
	}
	return "unknown status";
}

static int th_IsPowerOfTwo (int v)
{
	return v > 0 && (v & (v - 1)) == 0;
}

th_status th_generate (th_generator g, double h, size_t n, th_signal sig,
	uint64_t seed, const th_gen_options *opts, double *out)
{
	th_gen_options o = opts ? *opts : th_gen_default_options ();
	tosig s;

	if (out == NULL || n == 0 || n > TH_MAX_N)
		return n > TH_MAX_N ? TH_ESHORT : TH_EINVAL;
	if (sig == TH_FGN) s = TestH_fGn;
	else if (sig == TH_FBM) s = TestH_fBm;
	else return TH_EINVAL;
	if (g != TH_GEN_GAUSSIAN && !(h > 0.0 && h < 1.0))
		return TH_EDOMAIN;

	switch (g) {
		case TH_GEN_GAUSSIAN:
		case TH_GEN_HOSKING:
		case TH_GEN_PAXSON:
		case TH_GEN_DAVIES_HARTE:
			break;
		case TH_GEN_RENEWAL:
			if (!(h > 0.5)) return TH_EDOMAIN;
			if (o.renewal_sources <= 0) return TH_EINVAL;
			break;
		case TH_GEN_FBM_SGA:
			if (h < 0.5) return TH_EDOMAIN;
			if (!th_IsPowerOfTwo (o.levels) || o.levels > 30) return TH_EINVAL;
			break;
		case TH_GEN_3SPG:
			if (o.levels < 2 || o.levels > 30) return TH_EINVAL;
			break;
		default:
			return TH_EINVAL;
	}

	th_quiet q = th_Silence ();
	proc_Process *pr = NULL;
	int ni = (int) n;
	rng_Seed (seed);
	switch (g) {
		case TH_GEN_GAUSSIAN:     pr = gen_Gaussian (ni, s); break;
		case TH_GEN_RENEWAL:      pr = gen_AggRenewal (ni, h, o.renewal_sources, 1, s); break;
		case TH_GEN_FBM_SGA:      pr = gen_fBmSequentialGenerationAlgorithm (ni, h, o.levels, s); break;
		case TH_GEN_3SPG:         pr = gen_SimpleSelfSimilarProcessGenerator (ni, h, o.levels, s); break;
		case TH_GEN_HOSKING:      pr = gen_Hosking (ni, h, s); break;
		case TH_GEN_PAXSON:       pr = gen_Paxson (ni, h, s); break;
		case TH_GEN_DAVIES_HARTE: pr = gen_DaviesHart (ni, h, s); break;
	}
	th_Restore (q);

	if (pr == NULL)
		return TH_ENOMEM;
	memcpy (out, pr->points->points, n * sizeof (double));
	proc_DeleteProcess (pr);
	return TH_OK;
}

th_status th_estimate (th_estimator e, const double *x, size_t n,
	th_signal sig, const th_est_options *opts, th_result *res)
{
	th_est_options o = opts ? *opts : th_est_default_options ();
	size_t i;

	if (res == NULL)
		return TH_EINVAL;
	res->h = NAN;
	res->se = NAN;
	if (x == NULL || (sig != TH_FGN && sig != TH_FBM) ||
		th_estimator_name (e) == NULL)
		return TH_EINVAL;
	if (n < TH_MIN_ESTIMATE_N || n > TH_MAX_N)
		return TH_ESHORT;
	for (i=0; i<n; i++)
		if (!isfinite (x[i]))
			return TH_EINVAL;
	if (e == TH_EST_AMT && o.moment < 1)
		return TH_EINVAL;
	if (e == TH_EST_EBP && (o.ebp_levels < 6 || o.ebp_levels > 60))
		return TH_EINVAL;

	/* the periodogram's FFT needs a power-of-two length: use the first 2^k */
	size_t len = n;
	if (e == TH_EST_PERIODOGRAM) {
		len = 1;
		while (len * 2 <= n)
			len *= 2;
		if (len < 256)
			return TH_ESHORT;
	}

	/* aggregation scales 2^min .. 2^max with at least 8 blocks at 2^max */
	int smax = 0;
	while (((size_t) 1 << (smax + 1)) * 8 <= len)
		smax++;
	int smin = o.scale_min_log2;
	if (o.scale_max_log2 > 0) {
		if (o.scale_max_log2 > smax)
			return TH_ESHORT;
		smax = o.scale_max_log2;
	}
	if (smin < 1 || smin > 30 || smax - smin < 2)
		return smin < 1 || smin > 30 ? TH_EINVAL : TH_ESHORT;

	/* the estimators other than EBP work on the noise */
	double *buf = (double *) malloc (len * sizeof (double));
	if (buf == NULL)
		return TH_ENOMEM;
	memcpy (buf, x, len * sizeof (double));
	tosig s = TestH_fGn;
	if (sig == TH_FBM) {
		if (e == TH_EST_EBP)
			s = TestH_fBm;
		else
			for (i=len-1; i>0; i--)
				buf[i] -= buf[i-1];
	}

	th_quiet q = th_Silence ();
	proc_Process *pr = proc_CreateProcess (th_estimator_name (e), buf,
		NULL, (int) len, s);
	free (buf);
	proc_ScalesConfig *conf = proc_CreateScalesConfig (TestH_POW, smin, smax, 2);
	proc_CreateScales (pr, conf);

	double h = NAN;
	switch (e) {
		case TH_EST_RS:          h = est_RescaledRangeStatistics (pr); break;
		case TH_EST_VT:          h = est_VarianceTime (pr); break;
		case TH_EST_AMT:         h = est_AbsoluteMomentsTime (pr, o.moment); break;
		case TH_EST_EBP:         h = est_EmbeddedBranchingProcess (pr, o.ebp_levels); break;
		case TH_EST_HEAF:        h = est_AutocorrelationFunction (pr); break;
		case TH_EST_HIGUCHI:     h = est_Higuchi (pr); break;
		case TH_EST_DFA:         h = est_DetrendedFluctuationAnalysis (pr); break;
		case TH_EST_PERIODOGRAM: h = est_Periodogram (pr); break;
	}
	th_Restore (q);
	proc_DeleteProcess (pr);
	free (conf->scales);
	free (conf);

	if (!isfinite (h))
		return TH_EFAILED;
	res->h = h;
	return TH_OK;
}
