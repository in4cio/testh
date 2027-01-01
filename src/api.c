/*
 * Array-based interface (testh.h) on top of the proc_Process implementation.
 *
 * Each call validates its arguments first, so that the process interface,
 * which ends the program on invalid arguments, is only reached with input it
 * accepts. When memory runs out, the process interface returns NULL, NAN or a
 * process without scales, and util_MemHasFailed tells that this was the
 * reason. Output is switched off for the duration of the call.
 */
#include "testh.h"
#include "gauss.h"
#include "loglog.h"
#include "msc.h"
#include "seq.h"
#include "spectral.h"
#include "wavelet.h"

#include "proc.h"
#include "gen.h"
#include "est.h"
#include "io.h"
#include "rng.h"
#include "stat.h"
#include "util.h"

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
	o.levels = 0;
	o.arfima_phi = 0.0;
	o.arfima_theta = 0.0;
	o.msc_lags = 16;
	o.msc_window_log2 = 0;
	return o;
}

th_est_options th_est_default_options (void)
{
	th_est_options o;
	o.scale_min_log2 = 2;
	o.scale_max_log2 = 0;
	o.moment = 1;
	o.ebp_levels = 24;
	o.bandwidth_exponent = 0.65;
	o.wavelet_moments = 1;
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
		case TH_GEN_CHOLESKY:     return "cholesky";
		case TH_GEN_ARFIMA:       return "arfima";
		case TH_GEN_MSC:          return "msc";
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
		case TH_EST_WHITTLE:     return "whittle";
		case TH_EST_LOCAL_WHITTLE: return "local-whittle";
		case TH_EST_GPH:         return "gph";
		case TH_EST_WAVELET:     return "wavelet";
		case TH_EST_MLE:         return "mle";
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

/* largest n the O(n^3) Cholesky generator accepts */
#define TH_CHOLESKY_MAX_N 4096
/* longest ARFIMA burn-in, for phi very close to 1 */
#define TH_ARFIMA_MAX_BURN 1000000

static th_status th_FromGauss (int rc)
{
	return rc == GAUSS_OK ? TH_OK : rc == GAUSS_NOMEM ? TH_ENOMEM : TH_EFAILED;
}

static th_status th_GenCholesky (double h, size_t n, double *out)
{
	size_t k;
	double *acov = malloc (n * sizeof (double));
	if (acov == NULL)
		return TH_ENOMEM;
	for (k=0; k<n; k++)
		acov[k] = stat_Covariance ((int) k, h);
	int rc = gauss_Cholesky (acov, n, out);
	free (acov);
	return th_FromGauss (rc);
}

static th_status th_GenArfima (double h, size_t n, double phi, double theta,
	double *out)
{
	/*
	 * ARFIMA(1, d, 1) with unit innovation variance: (1 - phi B) y =
	 * (1 + theta B) u, where u is exact ARFIMA(0, d, 0) noise, d = h - 1/2.
	 * u is drawn by circulant embedding, or by Durbin-Levinson if the
	 * embedding is not non-negative. With phi != 0 the filter starts at
	 * zero and runs through a burn-in long enough for phi^burn < 1e-12.
	 */
	double d = h - 0.5;
	size_t burn = 0, m, k, t;
	if (phi != 0.0) {
		double b = ceil (log (1e-12) / log (fabs (phi)));
		burn = b > TH_ARFIMA_MAX_BURN ? TH_ARFIMA_MAX_BURN : (size_t) b;
	}
	m = n + burn + 1;

	size_t na = gauss_EmbedSize (m) / 2 + 1;
	double *acov = malloc (na * sizeof (double));
	double *u = malloc (m * sizeof (double));
	if (acov == NULL || u == NULL) {
		free (acov);
		free (u);
		return TH_ENOMEM;
	}
	gauss_ArfimaAcov (d, na, acov);
	int rc = gauss_Circulant (acov, m, u);
	if (rc == GAUSS_NOTPD)
		rc = gauss_Levinson (acov, m, u);
	free (acov);
	if (rc != GAUSS_OK) {
		free (u);
		return th_FromGauss (rc);
	}

	double y = 0.0;
	for (t=1, k=0; t<m; t++) {
		y = phi * y + u[t] + theta * u[t-1];
		if (t > burn)
			out[k++] = y;
	}
	free (u);
	return TH_OK;
}

static int th_IsPowerOfTwo (int v)
{
	return v > 0 && (v & (v - 1)) == 0;
}

/* The levels of fbm-sga and 3spg for a series of n values when the caller does
 * not set them: the fewest that cover the series, 2^levels >= n, but at least
 * 16, and a power of two for fbm-sga. */
static int th_AutoLevels (th_generator g, size_t n)
{
	int levels = 16;
	while (levels < SEQ_MAX_LEVELS && ((uint64_t) 1 << levels) < n)
		levels = g == TH_GEN_FBM_SGA ? 2 * levels : levels + 1;
	return levels;
}

th_status th_check_generator (th_generator g, double h, size_t n,
	th_signal sig, const th_gen_options *opts)
{
	if (sig != TH_FGN && sig != TH_FBM)
		return TH_EINVAL;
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
			if (opts->renewal_sources <= 0) return TH_EINVAL;
			break;
		case TH_GEN_FBM_SGA:
			if (h < 0.5) return TH_EDOMAIN;
			if (!th_IsPowerOfTwo (opts->levels) || opts->levels > SEQ_MAX_LEVELS) return TH_EINVAL;
			break;
		case TH_GEN_3SPG:
			if (opts->levels < 2 || opts->levels > SEQ_MAX_LEVELS) return TH_EINVAL;
			break;
		case TH_GEN_CHOLESKY:
			if (n > TH_CHOLESKY_MAX_N) return TH_EINVAL;
			break;
		case TH_GEN_ARFIMA:
			if (!(fabs (opts->arfima_phi) < 1.0) || !(fabs (opts->arfima_theta) < 1.0))
				return TH_EINVAL;
			break;
		case TH_GEN_MSC:
			if (opts->msc_lags < 1 || opts->msc_lags > 64 || opts->msc_window_log2 < 0 ||
				opts->msc_window_log2 > 40)
				return TH_EINVAL;
			break;
		default:
			return TH_EINVAL;
	}
	return TH_OK;
}

th_status th_generate (th_generator g, double h, size_t n, th_signal sig,
	uint64_t seed, const th_gen_options *opts, double *out)
{
	th_gen_options o = opts ? *opts : th_gen_default_options ();

	if (out == NULL || n == 0 || n > TH_MAX_N)
		return n > TH_MAX_N ? TH_ESHORT : TH_EINVAL;
	if (o.levels == 0)
		o.levels = th_AutoLevels (g, n);
	th_status check = th_check_generator (g, h, n, sig, &o);
	if (check != TH_OK)
		return check;
	tosig s = sig == TH_FGN ? TestH_fGn : TestH_fBm;

	if (g == TH_GEN_CHOLESKY || g == TH_GEN_ARFIMA || g == TH_GEN_MSC) {
		th_status st;
		size_t i;
		rng_Seed (seed);
		if (g == TH_GEN_CHOLESKY)
			st = th_GenCholesky (h, n, out);
		else if (g == TH_GEN_ARFIMA)
			st = th_GenArfima (h, n, o.arfima_phi, o.arfima_theta, out);
		else
			st = msc_Generate (h, n, o.msc_lags, o.msc_window_log2 > 0 ?
				(size_t) 1 << o.msc_window_log2 : 0, out) == MSC_OK ? TH_OK : TH_ENOMEM;
		if (st == TH_OK && sig == TH_FBM)
			for (i=1; i<n; i++)
				out[i] += out[i-1];
		return st;
	}

	th_quiet q = th_Silence ();
	proc_Process *pr = NULL;
	int ni = (int) n;
	util_MemClearFailed ();
	rng_Seed (seed);
	switch (g) {
		case TH_GEN_GAUSSIAN:     pr = gen_Gaussian (ni, s); break;
		case TH_GEN_RENEWAL:      pr = gen_AggRenewal (ni, h, o.renewal_sources, 1, s); break;
		case TH_GEN_FBM_SGA:      pr = gen_fBmSequentialGenerationAlgorithm (ni, h, o.levels, s); break;
		case TH_GEN_3SPG:         pr = gen_SimpleSelfSimilarProcessGenerator (ni, h, o.levels, s); break;
		case TH_GEN_HOSKING:      pr = gen_Hosking (ni, h, s); break;
		case TH_GEN_PAXSON:       pr = gen_Paxson (ni, h, s); break;
		case TH_GEN_DAVIES_HARTE: pr = gen_DaviesHart (ni, h, s); break;
		default: break;
	}
	th_Restore (q);

	if (pr == NULL)
		return util_MemHasFailed () ? TH_ENOMEM : TH_EFAILED;
	memcpy (out, pr->points->points, n * sizeof (double));
	proc_DeleteProcess (pr);
	return TH_OK;
}

/* estimators written directly on arrays */
static th_status th_EstimateSpectral (th_estimator e, const double *x,
	size_t n, th_signal sig, th_est_options o, th_result *res, th_loglog *ll)
{
	size_t i;
	double h, se;
	const double *y = x;
	double *buf = NULL;
	if (sig == TH_FBM) {
		/* the path is taken to start at 0, as for the other estimators */
		buf = malloc (n * sizeof (double));
		if (buf == NULL)
			return TH_ENOMEM;
		buf[0] = x[0];
		for (i=1; i<n; i++)
			buf[i] = x[i] - x[i-1];
		y = buf;
	}
	int rc;
	if (e == TH_EST_MLE) {
		rc = gauss_FgnMle (y, n, &h, &se);
		free (buf);
		if (rc == GAUSS_NOMEM) return TH_ENOMEM;
		if (rc != GAUSS_OK || !isfinite (h)) return TH_EFAILED;
		res->h = h;
		res->se = se;
		return TH_OK;
	}
	if (e == TH_EST_WHITTLE)
		rc = spec_Whittle (y, n, &h, &se);
	else if (e == TH_EST_LOCAL_WHITTLE)
		rc = spec_LocalWhittle (y, n, o.bandwidth_exponent, &h, &se);
	else if (e == TH_EST_GPH)
		rc = spec_Gph (y, n, o.bandwidth_exponent, &h, &se, ll);
	else {
		rc = wav_AbryVeitch (y, n, o.wavelet_moments, o.scale_min_log2,
			o.scale_max_log2, &h, &se, ll);
		free (buf);
		if (rc == WAV_NOMEM) return TH_ENOMEM;
		if (rc == WAV_SHORT) return TH_ESHORT;
		if (rc != WAV_OK || !isfinite (h)) return TH_EFAILED;
		res->h = h;
		res->se = se;
		return TH_OK;
	}
	free (buf);
	if (rc == SPEC_NOMEM)
		return TH_ENOMEM;
	if (rc != SPEC_OK || !isfinite (h))
		return TH_EFAILED;
	res->h = h;
	res->se = se;
	return TH_OK;
}

/* the estimators that read H off the slope of a line */
static int th_FitsLine (th_estimator e)
{
	switch (e) {
		case TH_EST_RS:
		case TH_EST_VT:
		case TH_EST_AMT:
		case TH_EST_HIGUCHI:
		case TH_EST_DFA:
		case TH_EST_PERIODOGRAM:
		case TH_EST_GPH:
		case TH_EST_WAVELET:
			return 1;
		default:
			return 0;
	}
}

static th_status th_EstimateAny (th_estimator e, const double *x, size_t n,
	th_signal sig, const th_est_options *opts, th_result *res, th_loglog *ll)
{
	th_est_options o = opts ? *opts : th_est_default_options ();
	size_t i;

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

	if (e == TH_EST_WAVELET) {
		if (o.wavelet_moments < 1 || o.wavelet_moments > 4 ||
			o.scale_min_log2 < 1 || o.scale_max_log2 < 0)
			return TH_EINVAL;
		return th_EstimateSpectral (e, x, n, sig, o, res, ll);
	}
	if (e == TH_EST_WHITTLE || e == TH_EST_LOCAL_WHITTLE || e == TH_EST_GPH ||
		e == TH_EST_MLE) {
		if ((e == TH_EST_LOCAL_WHITTLE || e == TH_EST_GPH) &&
			!(o.bandwidth_exponent > 0.0 && o.bandwidth_exponent < 1.0))
			return TH_EINVAL;
		return th_EstimateSpectral (e, x, n, sig, o, res, ll);
	}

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
	util_MemClearFailed ();
	proc_Process *pr = proc_CreateProcess (th_estimator_name (e), buf,
		NULL, (int) len, s);
	free (buf);
	proc_ScalesConfig *conf = proc_CreateScalesConfig (TestH_POW, smin, smax, 2);
	if (pr != NULL && conf != NULL)
		proc_CreateScales (pr, conf);

	double h = NAN;
	if (!util_MemHasFailed ()) switch (e) {
		case TH_EST_RS:          h = est_RescaledRangeStatisticsFit (pr, ll); break;
		case TH_EST_VT:          h = est_VarianceTimeFit (pr, ll); break;
		case TH_EST_AMT:         h = est_AbsoluteMomentsTimeFit (pr, o.moment, ll); break;
		case TH_EST_EBP:         h = est_EmbeddedBranchingProcess (pr, o.ebp_levels); break;
		case TH_EST_HEAF:        h = est_AutocorrelationFunction (pr); break;
		case TH_EST_HIGUCHI:     h = est_HiguchiFit (pr, ll); break;
		case TH_EST_DFA:         h = est_DetrendedFluctuationAnalysisFit (pr, ll); break;
		case TH_EST_PERIODOGRAM: h = est_PeriodogramFit (pr, ll); break;
		default: break;
	}
	th_Restore (q);
	proc_DeleteProcess (pr);
	if (conf != NULL)
		free (conf->scales);
	free (conf);

	if (util_MemHasFailed ())
		return TH_ENOMEM;
	if (!isfinite (h))
		return TH_EFAILED;
	res->h = h;
	return TH_OK;
}

th_status th_estimate_loglog (th_estimator e, const double *x, size_t n,
	th_signal sig, const th_est_options *opts, th_result *res, th_loglog *ll)
{
	th_loglog fit = { 0, NULL, NULL, NULL, NAN, NAN, NAN };

	if (ll != NULL)
		*ll = fit;
	if (res == NULL)
		return TH_EINVAL;
	res->h = res->se = res->r2 = NAN;

	th_status st = th_EstimateAny (e, x, n, sig, opts, res, &fit);
	if (st == TH_OK && th_FitsLine (e) && fit.x == NULL)
		st = TH_ENOMEM;
	if (st != TH_OK) {
		res->h = res->se = NAN;
		th_loglog_free (&fit);
		return st;
	}
	res->r2 = fit.r2;
	if (ll != NULL)
		*ll = fit;
	else
		th_loglog_free (&fit);
	return TH_OK;
}

th_status th_estimate (th_estimator e, const double *x, size_t n,
	th_signal sig, const th_est_options *opts, th_result *res)
{
	return th_estimate_loglog (e, x, n, sig, opts, res, NULL);
}
