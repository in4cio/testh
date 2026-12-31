/*
 * Running out of memory: every function of testh.h that allocates returns
 * TH_ENOMEM, whichever of its allocations fails, frees what it had got, and
 * gives its usual result on the next call.
 */
#include "check.h"
#include "testh.h"
#include "failing_malloc.h"
#include "io.h"
#include "proc.h"
#include "util.h"

#undef malloc
#undef calloc
#undef realloc
#undef free

#include <math.h>
#include <stdio.h>

#define N 512

/* CHECK with a message that says which case failed */
#define CHECKF(cond, ...) do { if (!(cond)) { \
	fprintf (stderr, "%s:%d: check failed: %s: ", __FILE__, __LINE__, #cond); \
	fprintf (stderr, __VA_ARGS__); fputc ('\n', stderr); \
	check_failures++; } } while (0)

static long calls;   /* allocations since the last Arm */
static long fail_at; /* the one to refuse, 0 for none */
static long live;    /* blocks allocated and not yet freed */

static int Refuse (void)
{
	return ++calls == fail_at;
}

void *failing_malloc (size_t size)
{
	void *p = Refuse () ? NULL : malloc (size);
	live += p != NULL;
	return p;
}

void *failing_calloc (size_t n, size_t size)
{
	void *p = Refuse () ? NULL : calloc (n, size);
	live += p != NULL;
	return p;
}

void *failing_realloc (void *p, size_t size)
{
	void *q = Refuse () ? NULL : realloc (p, size);
	live += p == NULL && q != NULL;
	return q;
}

void failing_free (void *p)
{
	live -= p != NULL;
	free (p);
}

static void Arm (long k)
{
	calls = 0;
	fail_at = k;
}

static double x[N], out[N], ref[N];

/* fails allocation 1, 2, ... until the call needs fewer than that */
static void Generate (th_generator g, th_signal s)
{
	th_gen_options o = th_gen_default_options ();
	long k, i;
	o.renewal_sources = 20;
	o.arfima_phi = 0.5;
	Arm (0);
	CHECKF (th_generate (g, 0.7, N, s, 3, &o, ref) == TH_OK, "%s",
		th_generator_name (g));
	const long needed = calls;
	CHECKF (needed > 0, "%s allocates nothing", th_generator_name (g));
	for (k=1; k<=needed; k++) {
		Arm (k);
		th_status st = th_generate (g, 0.7, N, s, 3, &o, out);
		CHECKF (st == TH_ENOMEM, "%s, allocation %ld of %ld: %s",
			th_generator_name (g), k, needed, th_status_message (st));
		CHECKF (live == 0, "%s, allocation %ld: %ld blocks leaked",
			th_generator_name (g), k, live);
	}
	Arm (0);
	CHECKF (th_generate (g, 0.7, N, s, 3, &o, out) == TH_OK, "%s after",
		th_generator_name (g));
	for (i=0; i<N; i++)
		if (out[i] != ref[i])
			break;
	CHECKF (i == N, "%s: value %ld changed", th_generator_name (g), i);
}

static void Estimate (th_estimator e, th_signal s, int points)
{
	th_result r;
	th_loglog ll = { 0 };
	long k;
	Arm (0);
	const th_status usual = th_estimate_loglog (e, x, N, s, NULL, &r,
		points ? &ll : NULL);
	const long needed = calls;
	const double h = r.h;
	th_loglog_free (&ll);
	/* the crossing tree needs longer series than this one */
	CHECKF (usual == TH_OK || e == TH_EST_EBP, "%s", th_estimator_name (e));
	for (k=1; k<=needed; k++) {
		Arm (k);
		th_status st = th_estimate_loglog (e, x, N, s, NULL, &r,
			points ? &ll : NULL);
		CHECKF (st == TH_ENOMEM && isnan (r.h), "%s, allocation %ld of %ld: %s",
			th_estimator_name (e), k, needed, th_status_message (st));
		CHECKF (live == 0 && ll.x == NULL, "%s, allocation %ld: %ld blocks leaked",
			th_estimator_name (e), k, live);
	}
	Arm (0);
	CHECKF (th_estimate_loglog (e, x, N, s, NULL, &r, NULL) == usual &&
		(r.h == h || (isnan (r.h) && isnan (h))), "%s after",
		th_estimator_name (e));
	CHECKF (live == 0, "%s: %ld blocks leaked", th_estimator_name (e), live);
}

static void Stream (th_generator g)
{
	th_gen_options o = th_stream_default_options ();
	th_stream *s = NULL;
	long k;
	Arm (0);
	CHECKF (th_stream_open (&s, g, 0.7, TH_FGN, 3, &o) == TH_OK, "stream %s",
		th_generator_name (g));
	const long needed = calls;
	th_stream_close (s);
	for (k=1; k<=needed; k++) {
		s = NULL;
		Arm (k);
		CHECKF (th_stream_open (&s, g, 0.7, TH_FGN, 3, &o) == TH_ENOMEM &&
			s == NULL, "stream %s, allocation %ld", th_generator_name (g), k);
		CHECKF (live == 0, "stream %s, allocation %ld: %ld blocks leaked",
			th_generator_name (g), k, live);
	}
	Arm (0);
}

/* the parts of the process interface that testh.h does not use */
static void Process (void)
{
	double times[N];
	long k, i, needed = 1;
	for (i=0; i<N; i++)
		times[i] = 0.5 * i;
	TestHVerbosity = TestH_NONE;
	for (k=0; k<=needed; k++) {
		Arm (k);
		util_MemClearFailed ();
		proc_Process *pr = proc_CreateProcess ("p", x, times, N, TestH_fGn);
		proc_ScalesConfig *conf = proc_CreateScalesConfig (TestH_INC, 4, 8, 2);
		if (pr != NULL && conf != NULL) {
			proc_CreateScalesTime (pr, conf);
			proc_DeleteScales (pr);
			proc_Aggregate (pr, 16);
			CHECKF (proc_CheckPoints (pr->points) == OK, "allocation %ld", k);
		}
		if (k == 0)
			needed = calls;
		CHECKF (util_MemHasFailed () == (k > 0), "allocation %ld of %ld", k, needed);
		if (conf != NULL)
			util_MemFree (conf->scales);
		util_MemFree (conf);
		proc_DeleteProcess (pr);
		CHECKF (live == 0, "allocation %ld: %ld blocks leaked", k, live);
	}
}

int main (void)
{
	int g, e, s;
	for (s=TH_FGN; s<=TH_FBM; s++) {
		for (g=0; th_generator_name ((th_generator) g) != NULL; g++) {
			Generate ((th_generator) g, (th_signal) s);
			if (s == TH_FGN && th_generator_can_stream ((th_generator) g))
				Stream ((th_generator) g);
		}
		Arm (0);
		CHECKF (th_generate (TH_GEN_DAVIES_HARTE, 0.7, N, (th_signal) s, 1, NULL,
			x) == TH_OK, "series");
		for (e=1; th_estimator_name ((th_estimator) e) != NULL; e++) {
			Estimate ((th_estimator) e, (th_signal) s, 0);
			Estimate ((th_estimator) e, (th_signal) s, 1);
		}
	}
	Process ();
	CHECK_DONE ();
}
