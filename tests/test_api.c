/* Tests for the array-based interface in testh.h. */
#define _POSIX_C_SOURCE 200809L /* fileno, dup */
#include "check.h"
#include "testh.h"

#include <stdio.h>
#include <string.h>
#include <unistd.h>

#define N 8192

static double x[1 << 16], y[1 << 16];

/* by default the levels of fbm-sga and 3spg are chosen from the length, and
 * levels that the caller sets are kept */
static void check_auto_levels (void)
{
	const struct { th_generator g; size_t n; int levels; } c[] = {
		{ TH_GEN_FBM_SGA, 1000, 16 }, { TH_GEN_3SPG, 1000, 16 },
		{ TH_GEN_FBM_SGA, 65536, 16 }, { TH_GEN_3SPG, 65536, 16 },
		{ TH_GEN_FBM_SGA, 65537, 32 }, { TH_GEN_3SPG, 65537, 17 },
		{ TH_GEN_FBM_SGA, 131073, 32 }, { TH_GEN_3SPG, 131073, 18 },
	};
	static double a[131073], b[131073];
	size_t i;
	for (i=0; i<sizeof c / sizeof c[0]; i++) {
		th_gen_options o = th_gen_default_options ();
		CHECK (o.levels == 0);
		CHECK (th_generate (c[i].g, 0.8, c[i].n, TH_FGN, 3, NULL, a) == TH_OK);
		o.levels = c[i].levels;
		CHECK (th_generate (c[i].g, 0.8, c[i].n, TH_FGN, 3, &o, b) == TH_OK);
		CHECK (memcmp (a, b, c[i].n * sizeof (double)) == 0);
		if (c[i].n > 65536) {
			o.levels = 16;
			CHECK (th_generate (c[i].g, 0.8, c[i].n, TH_FGN, 3, &o, b) == TH_OK);
			CHECK (memcmp (a, b, c[i].n * sizeof (double)) != 0);
		}
	}
}

int main (void)
{
	th_result r;
	th_status st;
	int g, e;
	size_t i;

	/* everything below must print nothing on stdout */
	fflush (stdout);
	FILE *cap = tmpfile ();
	int saved = dup (fileno (stdout));
	dup2 (fileno (cap), fileno (stdout));

	/* every generator runs, is reproducible and depends on the seed */
	for (g=TH_GEN_GAUSSIAN; g<=TH_GEN_MSC; g++) {
		CHECK (th_generate ((th_generator) g, 0.7, 1024, TH_FGN, 5, NULL, x) == TH_OK);
		CHECK (th_generate ((th_generator) g, 0.7, 1024, TH_FGN, 5, NULL, y) == TH_OK);
		CHECK (memcmp (x, y, 1024 * sizeof (double)) == 0);
		CHECK (th_generate ((th_generator) g, 0.7, 1024, TH_FGN, 6, NULL, y) == TH_OK);
		CHECK (memcmp (x, y, 1024 * sizeof (double)) != 0);
		CHECK (th_generator_name ((th_generator) g) != NULL);
	}

	/* fBm output is the cumulative sum of fGn output */
	CHECK (th_generate (TH_GEN_DAVIES_HARTE, 0.3, 1000, TH_FGN, 9, NULL, x) == TH_OK);
	CHECK (th_generate (TH_GEN_DAVIES_HARTE, 0.3, 1000, TH_FBM, 9, NULL, y) == TH_OK);
	for (i=1; i<1000; i++) x[i] += x[i-1];
	for (i=0; i<1000; i++) CHECK_NEAR (x[i], y[i], 1e-9 * (1.0 + fabs (x[i])));

	/* the new exact generators, also as paths */
	th_gen_options go = th_gen_default_options ();
	go.arfima_phi = 0.5;
	go.arfima_theta = -0.2;
	CHECK (th_generate (TH_GEN_ARFIMA, 0.3, 1000, TH_FGN, 4, &go, x) == TH_OK);
	CHECK (th_generate (TH_GEN_ARFIMA, 0.3, 1000, TH_FBM, 4, &go, y) == TH_OK);
	for (i=1; i<1000; i++) x[i] += x[i-1];
	for (i=0; i<1000; i++) CHECK_NEAR (x[i], y[i], 1e-9 * (1.0 + fabs (x[i])));
	CHECK (th_generate (TH_GEN_CHOLESKY, 0.3, 500, TH_FGN, 4, NULL, x) == TH_OK);
	CHECK (th_generate (TH_GEN_CHOLESKY, 0.3, 500, TH_FBM, 4, NULL, y) == TH_OK);
	for (i=1; i<500; i++) x[i] += x[i-1];
	for (i=0; i<500; i++) CHECK_NEAR (x[i], y[i], 1e-9 * (1.0 + fabs (x[i])));
	/* long memory of ARFIMA(0, d, 0) is seen by DFA */
	CHECK (th_generate (TH_GEN_ARFIMA, 0.8, N, TH_FGN, 8, NULL, x) == TH_OK);
	CHECK (th_estimate (TH_EST_DFA, x, N, TH_FGN, NULL, &r) == TH_OK);
	CHECK_NEAR (r.h, 0.8, 0.1);
	CHECK (th_generate (TH_GEN_CHOLESKY, 0.8, 2048, TH_FGN, 1, NULL, x) == TH_OK);
	CHECK (th_estimate (TH_EST_DFA, x, 2048, TH_FGN, NULL, &r) == TH_OK);
	CHECK_NEAR (r.h, 0.8, 0.1);

	/* every estimator recovers H = 0.7 from exact fGn, given fGn or fBm */
	CHECK (th_generate (TH_GEN_DAVIES_HARTE, 0.7, 1 << 16, TH_FGN, 11, NULL, x) == TH_OK);
	memcpy (y, x, sizeof x);
	for (i=1; i<(1 << 16); i++) y[i] += y[i-1];
	for (e=TH_EST_RS; e<=TH_EST_MLE; e++) {
		size_t n = e == TH_EST_EBP ? (1 << 16) : e == TH_EST_MLE ? 1024 : N;
		st = th_estimate ((th_estimator) e, x, n, TH_FGN, NULL, &r);
		CHECK (st == TH_OK);
		CHECK_NEAR (r.h, 0.7, 0.1);
		double h_fgn = r.h;
		st = th_estimate ((th_estimator) e, y, n, TH_FBM, NULL, &r);
		CHECK (st == TH_OK);
		if (e != TH_EST_EBP)
			CHECK_NEAR (r.h, h_fgn, 1e-9);
		else
			CHECK_NEAR (r.h, 0.7, 0.1);
		CHECK (th_estimator_name ((th_estimator) e) != NULL);
		/* only the Whittle-type estimators report a standard error */
		CHECK ((e >= TH_EST_WHITTLE) == !isnan (r.se));
	}

	/* the log-log points reproduce the fit, H and R^2 */
	for (e=TH_EST_RS; e<=TH_EST_MLE; e++) {
		th_loglog ll;
		th_result plain;
		int line = e != TH_EST_EBP && e != TH_EST_HEAF && e != TH_EST_WHITTLE &&
			e != TH_EST_LOCAL_WHITTLE && e != TH_EST_MLE;
		size_t n = e == TH_EST_EBP ? (1 << 16) : e == TH_EST_MLE ? 1024 : N;
		CHECK (th_estimate ((th_estimator) e, x, n, TH_FGN, NULL, &plain) == TH_OK);
		CHECK (th_estimate_loglog ((th_estimator) e, x, n, TH_FGN, NULL, &r, &ll) == TH_OK);
		CHECK (r.h == plain.h);
		CHECK (line == !isnan (plain.r2));
		CHECK (line == (ll.n > 0) && line == (ll.x != NULL));
		if (line) {
			double w = 0, mx = 0, my = 0, sxx = 0, sxy = 0, syy = 0;
			CHECK (r.r2 == plain.r2 && r.r2 == ll.r2);
			for (i=0; i<ll.n; i++) {
				CHECK (isfinite (ll.x[i]) && isfinite (ll.y[i]) && ll.weight[i] >= 0);
				w += ll.weight[i];
				mx += ll.weight[i] * ll.x[i];
				my += ll.weight[i] * ll.y[i];
			}
			mx /= w; my /= w;
			for (i=0; i<ll.n; i++) {
				sxx += ll.weight[i] * (ll.x[i] - mx) * (ll.x[i] - mx);
				sxy += ll.weight[i] * (ll.x[i] - mx) * (ll.y[i] - my);
				syy += ll.weight[i] * (ll.y[i] - my) * (ll.y[i] - my);
			}
			CHECK_NEAR (ll.slope, sxy / sxx, 1e-8);
			CHECK_NEAR (ll.intercept, my - sxy / sxx * mx, 1e-8);
			CHECK_NEAR (ll.r2, sxy * sxy / (sxx * syy), 1e-8);
			double b = ll.slope, h =
				e == TH_EST_VT ? 1 + b / 2 : e == TH_EST_AMT ? 1 + b :
				e == TH_EST_HIGUCHI ? 2 + b : e == TH_EST_PERIODOGRAM ? (1 - b) / 2 :
				e == TH_EST_GPH ? b + 0.5 : e == TH_EST_WAVELET ? (b + 1) / 2 : b;
			CHECK_NEAR (r.h, h, 1e-12);
		}
		th_loglog_free (&ll);
		CHECK (ll.n == 0 && ll.x == NULL);
		th_loglog_free (&ll);
		/* on error the points are empty */
		CHECK (th_estimate_loglog ((th_estimator) e, x, 10, TH_FGN, NULL, &r, &ll) == TH_ESHORT);
		CHECK (ll.n == 0 && ll.x == NULL && isnan (r.r2));
	}
	th_loglog_free (NULL);

	/* R/S leaves out blocks of constant values, where it is undefined */
	{
		th_loglog ll;
		double base;
		memcpy (y, x, N * sizeof (double));
		CHECK (th_estimate (TH_EST_RS, y, N, TH_FGN, NULL, &r) == TH_OK);
		base = r.h;
		for (i=100; i<140; i++) y[i] = 0.0;
		CHECK (th_estimate (TH_EST_RS, y, N, TH_FGN, NULL, &r) == TH_OK);
		CHECK_NEAR (r.h, base, 0.01);
		for (i=100; i<140; i++) y[i] = 0.1; /* not exact in binary */
		CHECK (th_estimate (TH_EST_RS, y, N, TH_FGN, NULL, &r) == TH_OK);
		CHECK_NEAR (r.h, base, 0.01);
		/* scales 4, 8 and 16 have only constant blocks: they give no point */
		for (i=0; i<N; i++) y[i] = x[i / 16];
		CHECK (th_estimate_loglog (TH_EST_RS, y, N, TH_FGN, NULL, &r, &ll) == TH_OK);
		CHECK (ll.n == 6);
		CHECK (ll.n > 0 && fabs (ll.x[0] - log (32.0)) < 1e-12);
		th_loglog_free (&ll);
		/* a constant series has no estimate */
		for (i=0; i<N; i++) y[i] = 3.0;
		CHECK (th_estimate_loglog (TH_EST_RS, y, N, TH_FGN, NULL, &r, &ll) == TH_EFAILED);
		CHECK (isnan (r.h) && ll.n == 0);
	}

	/* the periodogram uses the first power-of-two block */
	CHECK (th_estimate (TH_EST_PERIODOGRAM, x, 5000, TH_FGN, NULL, &r) == TH_OK);
	double h5000 = r.h;
	CHECK (th_estimate (TH_EST_PERIODOGRAM, x, 4096, TH_FGN, NULL, &r) == TH_OK);
	CHECK (r.h == h5000);

	/* errors are returned, not fatal */
	CHECK (th_generate (TH_GEN_HOSKING, 1.0, 100, TH_FGN, 1, NULL, x) == TH_EDOMAIN);
	CHECK (th_generate (TH_GEN_HOSKING, 0.0, 100, TH_FGN, 1, NULL, x) == TH_EDOMAIN);
	CHECK (th_generate (TH_GEN_RENEWAL, 0.4, 100, TH_FGN, 1, NULL, x) == TH_EDOMAIN);
	CHECK (th_generate (TH_GEN_FBM_SGA, 0.3, 100, TH_FGN, 1, NULL, x) == TH_EDOMAIN);
	CHECK (th_generate (TH_GEN_HOSKING, 0.7, 100, TH_FGN, 1, NULL, NULL) == TH_EINVAL);
	CHECK (th_generate (TH_GEN_HOSKING, 0.7, 0, TH_FGN, 1, NULL, x) == TH_EINVAL);
	CHECK (th_generate ((th_generator) 42, 0.7, 100, TH_FGN, 1, NULL, x) == TH_EINVAL);
	CHECK (th_generate (TH_GEN_HOSKING, 0.7, 100, (th_signal) 7, 1, NULL, x) == TH_EINVAL);
	CHECK (th_generate (TH_GEN_CHOLESKY, 0.7, 4097, TH_FGN, 1, NULL, x) == TH_EINVAL);
	go = th_gen_default_options ();
	go.arfima_phi = 1.0;
	CHECK (th_generate (TH_GEN_ARFIMA, 0.7, 100, TH_FGN, 1, &go, x) == TH_EINVAL);
	go = th_gen_default_options ();
	go.arfima_theta = -1.0;
	CHECK (th_generate (TH_GEN_ARFIMA, 0.7, 100, TH_FGN, 1, &go, x) == TH_EINVAL);
	CHECK (th_generate (TH_GEN_ARFIMA, 1.0, 100, TH_FGN, 1, NULL, x) == TH_EDOMAIN);
	go = th_gen_default_options ();
	go.levels = 12;
	CHECK (th_generate (TH_GEN_FBM_SGA, 0.7, 100, TH_FGN, 1, &go, x) == TH_EINVAL);
	go.levels = -1;
	CHECK (th_generate (TH_GEN_FBM_SGA, 0.7, 100, TH_FGN, 1, &go, x) == TH_EINVAL);
	CHECK (th_generate (TH_GEN_3SPG, 0.7, 100, TH_FGN, 1, &go, x) == TH_EINVAL);
	check_auto_levels ();
	go = th_gen_default_options ();
	go.msc_lags = 0;
	CHECK (th_generate (TH_GEN_MSC, 0.7, 100, TH_FGN, 1, &go, x) == TH_EINVAL);
	go = th_gen_default_options ();
	go.msc_window_log2 = -1;
	CHECK (th_generate (TH_GEN_MSC, 0.7, 100, TH_FGN, 1, &go, x) == TH_EINVAL);
	CHECK (th_generate (TH_GEN_MSC, 1.0, 100, TH_FGN, 1, NULL, x) == TH_EDOMAIN);

	CHECK (th_estimate (TH_EST_DFA, x, 10, TH_FGN, NULL, &r) == TH_ESHORT);
	CHECK (isnan (r.h));
	CHECK (th_estimate (TH_EST_DFA, NULL, N, TH_FGN, NULL, &r) == TH_EINVAL);
	CHECK (th_estimate (TH_EST_DFA, x, N, TH_FGN, NULL, NULL) == TH_EINVAL);
	CHECK (th_estimate ((th_estimator) 0, x, N, TH_FGN, NULL, &r) == TH_EINVAL);
	th_est_options eo = th_est_default_options ();
	eo.moment = 0;
	CHECK (th_estimate (TH_EST_AMT, x, N, TH_FGN, &eo, &r) == TH_EINVAL);
	eo = th_est_default_options ();
	eo.scale_max_log2 = 20;
	CHECK (th_estimate (TH_EST_VT, x, N, TH_FGN, &eo, &r) == TH_ESHORT);
	double keep = x[17];
	x[17] = NAN;
	CHECK (th_estimate (TH_EST_VT, x, N, TH_FGN, NULL, &r) == TH_EINVAL);
	x[17] = keep;
	/* EBP on a short anti-persistent series cannot find enough crossings */
	CHECK (th_generate (TH_GEN_DAVIES_HARTE, 0.3, 4096, TH_FGN, 3, NULL, x) == TH_OK);
	CHECK (th_estimate (TH_EST_EBP, x, 4096, TH_FGN, NULL, &r) == TH_EFAILED);

	/* a constant series ends no program, and has no EBP estimate */
	{
		static double same[512];
		int e;
		size_t i;
		for (i=0; i<512; i++)
			same[i] = 3.0;
		for (e=TH_EST_RS; e<=TH_EST_MLE; e++) {
			th_status st = th_estimate ((th_estimator) e, same, 512, TH_FGN, NULL, &r);
			CHECK (st == TH_OK || st == TH_EFAILED);
			CHECK (st == TH_OK || isnan (r.h));
			CHECK (st != TH_OK || isfinite (r.h));
		}
		CHECK (th_estimate (TH_EST_EBP, same, 512, TH_FGN, NULL, &r) == TH_EFAILED);
	}

	eo = th_est_default_options ();
	eo.bandwidth_exponent = 1.0;
	CHECK (th_estimate (TH_EST_LOCAL_WHITTLE, x, N, TH_FGN, &eo, &r) == TH_EINVAL);
	CHECK (th_estimate (TH_EST_GPH, x, N, TH_FGN, &eo, &r) == TH_EINVAL);
	/* fewer than 8 frequencies in the local band */
	eo.bandwidth_exponent = 0.3;
	CHECK (th_estimate (TH_EST_LOCAL_WHITTLE, x, 512, TH_FGN, &eo, &r) == TH_EFAILED);
	CHECK (th_estimate (TH_EST_GPH, x, 512, TH_FGN, &eo, &r) == TH_EFAILED);
	eo = th_est_default_options ();
	eo.wavelet_moments = 5;
	CHECK (th_estimate (TH_EST_WAVELET, x, N, TH_FGN, &eo, &r) == TH_EINVAL);
	eo = th_est_default_options ();
	eo.scale_max_log2 = 25;
	CHECK (th_estimate (TH_EST_WAVELET, x, N, TH_FGN, &eo, &r) == TH_ESHORT);

	CHECK (strcmp (th_status_message (TH_ESHORT), "series too short for the method or its options") == 0);

	fflush (stdout);
	dup2 (saved, fileno (stdout));
	CHECK (ftell (cap) == 0);
	fclose (cap);

	CHECK_DONE ();
}
