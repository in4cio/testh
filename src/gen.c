/*
 * Generators of self-similar processes for the process interface. They return
 * NULL when memory runs out, and end the program on invalid arguments. sig
 * says whether the points are the noise (fGn) or the path (fBm). The random
 * numbers come from the global generator of rng.h: call rng_Seed first for a
 * reproducible process.
 */
#include "seq.h"
#include "io.h"
#include "util.h"
#include "gen.h"
#include "dist.h"
#include "stat.h"
#include "rng.h"
#include "io.h"
#include "func.h"
#include "gauss.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

/* Prints the name of generator g. */
void gen_PrintHeader (
	gen g)
{
	if (TestHVerbosity > TestH_NONE && TestHPrintPlain == OFF && 
		gen_CheckGen (g) != ERR) {
		io_PrintSep ();
		char g1[50], g2[10];

		switch (g) {
			case TestH_EG:
				strcpy (g1, "ExternGen");
				strcpy (g2, "EG");
				break;
			case TestH_RF:
				strcpy (g1, "ReadFile");
				strcpy (g2, "RF");
				break;
			case TestH_RFM:
				strcpy (g1, "ReadFileMatrix");
				strcpy (g2, "RFM");
				break;
			case TestH_RFT:
				strcpy (g1, "ReadFileTime");
				strcpy (g2, "RFT");
				break;
			case TestH_RFTA:
				strcpy (g1, "ReadFileTimeAgg");
				strcpy (g2, "RFTA");
				break;
			case TestH_Gaussian:				
				strcpy (g1, "Gaussian");
				strcpy (g2, "Gauss");
				break;
			case TestH_AR:				
				strcpy (g1, "AggRenewal");
				strcpy (g2, "AR");
				break;
			case TestH_fBmSGA:
				strcpy (g1, "fBmSequentialGenerationAlgorithm");
				strcpy (g2, "fBm-SGA");
				break;
			case TestH_3SPG:
				strcpy (g1, "SimpleSelfSimilarProcessGenerator");
				strcpy (g2, "3SPG");
				break;
			case TestH_Hosk:
				strcpy (g1, "Hosking");
				strcpy (g2, "Hosk");
				break;
			case TestH_Pax:
				strcpy (g1, "Paxson");
				strcpy (g2, "Pax");
				break;
			case TestH_DavHart:
				strcpy (g1, "DaviesHarte");
				strcpy (g2, "DavHart");
				break;

			default:
				strcpy (g1, "undefined");
				strcpy (g2, "undefined");
				break;
		}

		fprintf (stdout, "%sGENERATOR%s: %s -- %s\n",
			CGRAY_BLUE, CRESET, g1, g2);
	}
}

/* OK if g is one of the generators of gen.h, ERR otherwise. */
int gen_CheckGen (
	gen g)
{
	int i, f;
	for (i=TestH_RFTA, f=0; i<=TestH_DavHart; i++) {
		if (g == i) {
			f = 1;
			break;
		}
	}
	if (!f)
		return ERR;
	return OK;
}

/* gen_GenProc: number of on/off sources, shortest period, levels */
#define RENEWAL 10000
#define Xm 		(double) 1.0
#define S 		16

/* Noise from generator g with the parameters defined above: RENEWAL sources, S
 * levels. The generators that read a file return NULL. */
proc_Process* gen_GenProc (
	gen 	g,
	int 	n,
	double 	h) 
{
	if (gen_CheckGen (g) == ERR || n <= 0 || io_CheckH (h) == ERR)
		io_PrintErr (ERR, "invalid parameters in"
			" gen_GenProc");

	switch (g) {
		case TestH_Gaussian:
			return gen_Gaussian (n, TestH_fGn);
			break;
		case TestH_AR:
			return gen_AggRenewal (n, h, RENEWAL, Xm, TestH_fGn);
			break;
		case TestH_fBmSGA:
			return gen_fBmSequentialGenerationAlgorithm (n, h, S, TestH_fGn);
			break;
		case TestH_3SPG:
			return gen_SimpleSelfSimilarProcessGenerator (n, h, S, TestH_fGn);
			break;
		case TestH_Hosk:
			return gen_Hosking (n, h, TestH_fGn);
			break;
		case TestH_Pax:
			return gen_Paxson (n, h, TestH_fGn);
			break;
		case TestH_DavHart:
			return gen_DaviesHart (n, h, TestH_fGn);
			break;
		
		default:
			return NULL;
			break;
	}
}

/* N points from a function of the caller, gen_func. The process is marked as noise
 * whatever sig is. */
proc_Process* gen_ExternGen (
	int 	N,
	char 	*name,
	double 	(*gen_func) (void),
	tosig 	sig)
{
	if (N <= 0 || gen_func == NULL || 
		(sig != TestH_fGn && sig != TestH_fBm))
		  io_PrintErr (ERR, "invalid parameters in"
			  " gen_ExternGen");

	clock_t c;
	util_TimeIt (&c);
	gen_PrintHeader (TestH_EG);

	int p;
	double *pts = (double*) util_MemMalloc (N * sizeof (double));
	if (pts == NULL)
		return NULL;
	for (p=0; p<N; p++)
		pts[p] = gen_func ();
	proc_Process *pr = proc_CreateProcess (name, pts, NULL, 
		N, TestH_fGn);
	util_MemFree (pts);
	util_TimeWr (&c);
	return pr;
}

/* The numbers in a text file, separated by any other characters; see
 * io_FileGetNum for the format. */
proc_Process* gen_ReadFile (
	const char 	*path,
	const char 	*name,
	tosig 		sig)
{
	if (path == NULL || strlen (path) <= 0 ||
		(sig != TestH_fGn && sig != TestH_fBm))
		  io_PrintErr (ERR, "invalid parameters in"
			  " gen_ReadFile");

	clock_t c;
	util_TimeIt (&c);
	gen_PrintHeader (TestH_RF);

	FILE *f = io_FileOpen (path, "r");
	int s = 0;
	double d, *points, *grown;

	points = NULL;
	for (;;) {
		if (io_FileGetNum (f, &d, TestH_RF) == EOF)
			break;
		grown = (double*) util_MemRealloc (points, (s + 1) * sizeof (double));
		if (grown == NULL) {
			util_MemFree (points);
			io_FileClose (path, f);
			return NULL;
		}
		points = grown;
		points[s++] = d;
	}
	  
	io_FileClose (path, f);

	if (points == NULL)
		io_PrintErr (ERR, "invalid file %s (empty) in"
			" gen_ReadFile", path);

	proc_Process *pr = proc_CreateProcess (name, points, NULL, s, sig);

	long int mem = sizeof (points) * s;
	util_MemWr (mem);
	util_MemFree (points);
	util_TimeWr (&c);	
	return pr;
}

/* One process for each column of a text file of numbers, as an array of as many
 * structures as columns. The file has one line per point. */
proc_Process* gen_ReadFileMatrix (
	const char *path,
	const char *name,
	tosig sig)
{
	if (path == NULL || strlen (path) <= 0 ||
		(sig != TestH_fGn && sig != TestH_fBm))
		  io_PrintErr (ERR, "invalid parameters in"
			  " gen_ReadFileMatrix");

	clock_t c;
	util_TimeIt (&c);
	gen_PrintHeader (TestH_RFM);

	FILE *f = io_FileOpen (path, "r");
	int i, j, k;
	int fl, co = 0, l = 0;
	double d, dummy, *points = NULL;
	proc_Process *procs = NULL, *column;

	co = io_FileColumns (f);
	rewind (f);
	l = io_FileLines (f);
	if (co == 0 || l == 0)
		io_PrintErr (ERR, "invalid file %s (empty) in"
			" gen_ReadFileColumns", path);

	procs = (proc_Process*) util_MemMalloc (co * sizeof (proc_Process));
	points = (double*) util_MemMalloc (l * sizeof(double));
	if (procs == NULL || points == NULL) {
		util_MemFree (procs);
		util_MemFree (points);
		io_FileClose (path, f);
		return NULL;
	}

	/* one pass over the file for each column */
	for (i=0; i<co; i++) {
		rewind (f);
		for (j=0; j<l; j++) {
			for (k=0; k<=i; k++)
				fl = io_FileGetNum (f, &d, TestH_RFM);
			for (k=i+1; k<co; k++)
				fl = io_FileGetNum (f, &dummy, TestH_RFM);

			if (fl == EOF)
				break;
			points[j] = d;
		}

		column = proc_CreateProcess (name, points, NULL, l, sig);
		if (column == NULL) {
			while (i-- > 0) {
				proc_DeletePoints (procs[i].points);
				util_MemFree (procs[i].points);
				util_MemFree (procs[i].name);
			}
			util_MemFree (procs);
			util_MemFree (points);
			io_FileClose (path, f);
			return NULL;
		}
		/* the array holds the structures themselves */
		procs[i] = *column;
		util_MemFree (column);
	}

	io_FileClose (path, f);

	long int mem = sizeof (points) * l + sizeof (proc_Process) * co;
	util_MemWr (mem);
	util_MemFree (points);
	util_TimeWr (&c);	
	return procs;
}

/* Reads pairs of a time, multiplied by mult, and a value. */
static proc_Process* gen_ReadFileTimeAux (
	const char 	*path,
	const char 	*name,
	tosig 		sig,
	int  		mult)
{
	FILE 	*f = io_FileOpen (path, "r");
	int 	s1 = 0, s2 = 0;
	double 	d, *times, *points, *grown;
	int 	failed = 0;
	
	times = points = NULL;
	for (;;) {
		if (io_FileGetNum (f, &d, TestH_RFT) == EOF)
			break;
		grown = (double*) util_MemRealloc (times, (s1 + 1) * sizeof (double));
		if (grown == NULL) {
			failed = 1;
			break;
		}
		times = grown;
		times[s1++] = d * mult;

		if (io_FileGetNum (f, &d, TestH_RFT) == EOF)
			break;
		grown = (double*) util_MemRealloc (points, (s2 + 1) * sizeof (double));
		if (grown == NULL) {
			failed = 1;
			break;
		}
		points = grown;
		points[s2++] = d;
	}
	fclose (f);
	if (failed) {
		util_MemFree (points);
		util_MemFree (times);
		return NULL;
	}

	proc_Process *pr = NULL;
	if (points != NULL && times != NULL && s1 == s2)
		pr = proc_CreateProcess (name, points, times, s1, sig);
	else
		io_PrintErr (ERR, "invalid file %s in"
			" gen_readFileTime", path);

	long int mem = sizeof (points) * s1 +
				sizeof (times) * s2;
	util_MemWr (mem);
	util_MemFree (points);
	util_MemFree (times);
	return pr;
}

/* A process with times, from a text file with a time and a value on each line.
 * Times are multiplied by mult, to change their unit. */
proc_Process* gen_ReadFileTime (
	const char 	*path,
	const char 	*name,
	tosig 		sig,
	int 		mult)
{
	if (path == NULL || name == NULL || 
		strlen (path) <= 0 || strlen (name) <= 0 ||
		(sig != TestH_fGn && sig != TestH_fBm) || mult <= 0)
		  io_PrintErr (ERR, "invalid parameters in"
			  " gen_ReadFileTime");

	clock_t c;
	util_TimeIt (&c);
	gen_PrintHeader (TestH_RFT);

	proc_Process *pr = gen_ReadFileTimeAux (path, name, sig, mult);
	
	util_TimeWr (&c);
	return pr;
}

/* White noise: independent normal values, H = 0.5. */
proc_Process* gen_Gaussian (
	int 	N,
	tosig 	sig)
{
	if (N <= 0 ||
		(sig != TestH_fGn && sig != TestH_fBm))
		  io_PrintErr (ERR, "invalid parameters in"
			  " gen_Gaussian");

	clock_t c;
	util_TimeIt (&c);
	gen_PrintHeader (TestH_Gaussian);
	
	int p;
	double *points = (double*) util_MemMalloc (N * sizeof (double));
	if (points == NULL)
		return NULL;
	for (p=0; p<N; p++)
		points[p] = dist_GaussBoxMuller ();

	proc_Process *pr = proc_CreateProcess ("Gaussian", points, NULL, N,
		TestH_fGn);

	if (pr != NULL && sig == TestH_fBm)
		proc_FractionalBrownianMotion (pr);

	long int mem = sizeof (points) * N;
	util_MemWr (mem);
	util_MemFree (points);
	util_TimeWr (&c);
	return pr;
}

proc_Process* gen_AggRenewal (
	int 	N,
	double 	h,
	int 	ren,
	int 	xm,
	tosig 	sig)
{
	/*
	 * Superposition of ren on/off sources with Pareto(xm, alpha) on and off
	 * periods (Willinger et al., 1997). With 1 < alpha < 2 the aggregate is
	 * asymptotically self-similar with H = (3 - alpha) / 2, so
	 * alpha = 3 - 2H and only 0.5 < H < 1 is possible. Each source starts on
	 * or off with probability 1/2; durations are rounded down to whole time
	 * steps (at least 1). The aggregate is normalised to zero mean and unit
	 * variance.
	 */
	if (N <= 0 || ren <= 0 || xm <= 0 ||
		(sig != TestH_fGn && sig != TestH_fBm) ||
		io_CheckH (h) == ERR || h <= 0.5)
		  io_PrintErr (ERR, "invalid parameters in"
			  " gen_AggRenewal (needs 0.5 < H < 1)");

	clock_t c;
	util_TimeIt (&c);
	gen_PrintHeader (TestH_AR);

	const double alpha = 3.0 - 2.0 * h;
	int 	s;
	long 	t, d, end;
	double 	*agg = (double*) util_MemCalloc (N, sizeof (double));
	if (agg == NULL)
		return NULL;

	/* fill each source's on periods directly: O(N ren), since every source is
	 * on for about half of the N steps */
	for (s=0; s<ren; s++) {
		int on = rng_Uniform () < 0.5;
		for (t=0; t<N; ) {
			double len = dist_ParetoInv (xm, alpha);
			d = len >= (double) N ? N : (long) len;
			if (d < 1)
				d = 1;
			end = t + d < N ? t + d : N;
			if (on)
				for (; t<end; t++)
					agg[t] += 1.0;
			else
				t = end;
			on = !on;
		}
	}

	proc_Process *pr = proc_CreateProcess ("AggRenewal", agg, NULL, N,
		TestH_fGn);

	if (pr != NULL) {
		proc_Normalize (pr);
		if (sig == TestH_fBm)
			proc_FractionalBrownianMotion (pr);
	}

	util_MemWr ((long) (sizeof (double) * N));
	util_MemFree (agg);
	util_TimeWr (&c);
	return pr;
}

/* The sources of normal values that the sequential generators call; ctx is not
 * used here. */
static double gen_Polar (void *ctx)
{
	(void) ctx;
	return dist_GaussPolar ();
}

static double gen_BoxMuller (void *ctx)
{
	(void) ctx;
	return dist_GaussBoxMuller ();
}

/* fBm-SGA (Inacio et al., 2012) with scale_no levels, a power of two; the
 * algorithm is in seq.c. */
proc_Process* gen_fBmSequentialGenerationAlgorithm (
	int 	N,
	double 	h,
	int 	scale_no,
	tosig 	sig)
{
	/* the persistence probabilities 2^(2H-2) and the variance recursion
	 * are only valid for persistent processes, H >= 0.5 (Inacio et al.,
	 * 2012); for H < 0.5 the output becomes NaN */
	if (N <= 0 || !io_CheckPowerOfTwo (scale_no) ||
		scale_no > SEQ_MAX_LEVELS ||
		(sig != TestH_fGn && sig != TestH_fBm) ||
		io_CheckH (h) == ERR || h < 0.5)
		  io_PrintErr (ERR, "invalid parameters in"
			  " gen_fBmSequentialGenerationAlgorithm (needs 0.5 <= H < 1)");

	clock_t c;
	util_TimeIt (&c);
	gen_PrintHeader (TestH_fBmSGA);
   
	int 	i;
	seq_Sga g;
	double 	*points = (double*) util_MemMalloc (N * sizeof (double));
	if (points == NULL)
		return NULL;

	seq_SgaInit (&g, h, scale_no);
	if (TestHVerbosity > TestH_MEDIUM && TestHPrintPlain == OFF) {
		fprintf (stdout, "\n\t    Persistence Probabilities\n");
		fprintf (stdout, "\tscale\t  prob\t\t  expv\n");
		for (i=0; i<scale_no; i++)
			fprintf (stdout, " %10llu\t%.10lf\t%.10lf\n",
				2ULL << i, g.prob[i], g.expv[i]);
	}
	seq_SgaFill (&g, gen_Polar, NULL, points, N);
	if (sig == TestH_fBm)
		for (i=1; i<N; i++)
			points[i] += points[i-1];

	proc_Process *pr = proc_CreateProcess ("fBmSequentialGenerationAlgorithm", 
		points, NULL, N, sig);
	util_MemWr ((long) (sizeof (double) * N + sizeof (g)));
	util_MemFree (points);
	util_TimeWr (&c);
	return pr;
}

/* 3SPG (Inacio et al., 2009) with scale_no levels; the algorithm is in seq.c. */
proc_Process* gen_SimpleSelfSimilarProcessGenerator (
	int 	N,
	double	h,
	int 	scale_no,
	tosig 	sig)
{
	if (N <= 0 || (sig != TestH_fGn && sig != TestH_fBm) || 
		scale_no < 2 || scale_no > SEQ_MAX_LEVELS ||
		io_CheckH (h) == ERR)
		io_PrintErr (ERR, "invalid parameters in" 
			" gen_SimpleSelfSimilarProcessGenerator");

	clock_t c;
	util_TimeIt (&c);
	gen_PrintHeader (TestH_3SPG);

	int 	i;
	seq_3spg g;
	double 	*points = (double*) util_MemMalloc (N * sizeof (double));
	if (points == NULL)
		return NULL;

	seq_3spgInit (&g, h, scale_no);
	seq_3spgFill (&g, gen_BoxMuller, NULL, points, N);
	if (sig == TestH_fBm)
		for (i=1; i<N; i++)
			points[i] += points[i-1];

	proc_Process *pr = proc_CreateProcess ("SimpleSelfSimilarProcessGenerator", 
		points, NULL, N, sig);
	util_MemWr ((long) (sizeof (double) * N + sizeof (g)));
	util_MemFree (points);
	util_TimeWr (&c);
	return pr;
}

/* Exact fGn with the Durbin-Levinson recursion (Hosking, 1984): each value is
 * normal given all the previous ones. phi holds the coefficients of the best
 * linear predictor and v its error variance. O(N^2) time. */
proc_Process* gen_Hosking (
	int 	N,
	double 	h,
	tosig 	sig)
{

	if (N <= 0 || (sig != TestH_fGn && sig != TestH_fBm) || 
		io_CheckH (h) == ERR)
		io_PrintErr (ERR, "invalid parameters in" 
			" gen_Hosking");

	clock_t c;
	util_TimeIt (&c);
	gen_PrintHeader (TestH_Hosk);

	int 	p;
	long 	i, j;
	double 	v, point;

	double *phi = (double *) util_MemMalloc (N * sizeof(double));
	double *psi = (double *) util_MemMalloc (N * sizeof(double));
	double *cov = (double *) util_MemMalloc (N * sizeof(double));
	double *points = (double*) util_MemMalloc (N * sizeof(double));
	if (phi == NULL || psi == NULL || cov == NULL || points == NULL) {
		util_MemFree (phi);
		util_MemFree (psi);
		util_MemFree (cov);
		util_MemFree (points);
		return NULL;
	}

	v = 1;
	phi[0] = 0;
	for (i=0; i<N; i++)
		cov[i] = stat_Covariance (i, h);
	/* points holds the fGn the recursion needs; the fBm, if asked for, is
	 * accumulated separately at the end */
	points[0] = dist_GaussBoxMuller ();
	for(p=1; p<N; p++){
		phi[p-1] = cov[p];
		for (j=0; j<p-1; j++) {
			psi[j] = phi[j];
			phi[p-1] -= psi[j]*cov[p-j-1];
		}
		phi[p-1] /= v;
		for (j=0; j<p-1; j++)
			phi[j] = psi[j] - phi[p-1]*psi[p-j-2];
		v *= (1 - phi[p-1] * phi[p-1]);

		point = 0;
		for (j=0; j<p; j++) 
			point += phi[j] * points[p-j-1];
		point += sqrt (v) * dist_GaussBoxMuller ();
		points[p] = point;
	}
	if (sig == TestH_fBm)
		for (p=1; p<N; p++)
			points[p] += points[p-1];

	proc_Process *pr = proc_CreateProcess ("Hosking", points, NULL, N, sig);

	long int mem = sizeof (phi) * N +
				sizeof (psi) * N +
				sizeof (cov) * N +
				sizeof (points) * N;
	util_MemWr (mem);
	util_MemFree (phi);
	util_MemFree (psi);
	util_MemFree (cov);
	util_MemFree (points);
	util_TimeWr (&c);
	return pr;
}


/* in-place radix-2 transform of xr + i xi, whose length n is a power of two */
static void Paxson_FastFourierTransform (
	double 	*xr,
	double 	*xi,
	int 	n)
{
	int 	i, ip, j, k, li, length;
	double	theta;
	double 	w_re, w_im, u_re, u_im, t_re, t_im;
	double 	tmp, tmpr, tmpi;

	/* Decimation in time (DIT) algorithm */
	j = 0;
	for (i=0; i<n-1; i++) {
		if (i < j) {
			tmp   = xr[i];
			xr[i] = xr[j];
			xr[j] = tmp;
			tmp   = xi[i];
			xi[i] = xi[j];
			xi[j] = tmp;
		}
		k = n / 2;
		while (k <= j) {
			j -= k;
			k /= 2;
		}
		j += k;
	}

	/* Actual FFT */
	for (li=1; li<n; li *= 2) {
		length = 2 * li;
		theta  = PI / li;
		u_re = 1.0; u_im = 0.0;
		if (li == 1) {
			w_re = -1.0;
			w_im =  0.0;
		}
		else if (li == 2) {
			w_re =  0.0;
			w_im =  1.0;
		}
		else {
			w_re = cos (theta);
			w_im = sin (theta);
		}
		for (j=0; j<li; j++) {
			for (i=j; i<n; i += length) {
				ip = i + li;
				/* step 1 */
				t_re = xr[ip]*u_re - xi[ip]*u_im;
				t_im = xr[ip]*u_im + xi[ip]*u_re;
				/* step 2 */
				xr[ip] = xr[i] - t_re;
				xi[ip] = xi[i] - t_im;
				/* step 3 */
				xr[i] += t_re;
				xi[i] += t_im;
			}
			tmpr = u_re*w_re - u_im*w_im;
			tmpi = u_im*w_re + u_re*w_im;
			u_re = tmpr;
			u_im = tmpi;
		}
	}
}

/* Paxson's approximation of the infinite sum in the spectral density of fGn,
 * with his correction (Paxson, 1997). */
static double Paxson_fGn_BEstAdj (
	double lambda, 
	double H) 
{
	int 	k;
	double 	d, prime, sum1, sum2, result;
	double 	a[5], b[5]; /* index 0 never used ! */

	d = -2.0 * H - 1.0;
	prime = -2.0 * H;

	for(k=1; k<5; k++) {
		a[k] = 2.0 * k * PI + lambda;
		b[k] = 2.0 * k * PI - lambda;
	}
	sum1 = 0.0;
	for(k=1; k<4; k++) {
		sum1 += pow (a[k], d);
		sum1 += pow (b[k], d);
	}
	sum2 = 0.0;
	for(k=3; k<5; k++) {
		sum2 += pow (a[k], prime);
		sum2 += pow (b[k], prime);
	}
	result = sum1 + (sum2 / (8.0 * PI * H));
	return (1.0002 - 0.000134 * lambda) *
			(result - pow(2, -7.65 * H - 7.4));
}

/* The density at n frequencies, pi i / n for i = 1 ... n, in pow_spec[1..n]. */
static void Paxson_fGn_Spectrum (
	double 	*pow_spec, 
	int 	n, 
	double 	H) 
{
	int 	 i;
	double lambda, fact1, a, b, c, g;

	/* the result of lgamma will always be positive: */
	g = lgamma (2.0 * H + 1.0);
	fact1 = 2.0 * sin (PI * H) * exp(g);

	for(i=1; i<n+1; i++) {
		lambda = (PI * i) / n;
		a = fact1 * (1.0 - cos (lambda));
		b = pow (lambda, -2.0 * H - 1.0);
		c = Paxson_fGn_BEstAdj (lambda, H);
		pow_spec[i] = a * (b + c);
	}
}

proc_Process* gen_Paxson (
	int 	N,
	double 	h,
	tosig 	sig)
{
	/*
	 * Approximate fGn by spectral synthesis (Paxson, 1997). Paxson's
	 * approximation of the fGn spectral density f is sampled at the Fourier
	 * frequencies of M, the smallest power of two >= N; each coefficient gets
	 * a complex Gaussian with variance f, the vector is made Hermitian (the
	 * Nyquist term real), and its FFT gives a real series of length M whose
	 * first N values are returned. The series is divided by its theoretical
	 * standard deviation, 4 sum_{0<k<M/2} f_k + f_{M/2}, so it has unit
	 * variance like the exact generators.
	 */
	if (N <= 0 || (sig != TestH_fGn && sig != TestH_fBm) ||
		io_CheckH (h) == ERR)
	    io_PrintErr (ERR, "invalid parameters in"
	    	" gen_Paxson");

	clock_t c;
	util_TimeIt (&c);
	gen_PrintHeader (TestH_Pax);

	long 	p, M = 2, halfn;
	double 	aux, var;

	while (M < N)
		M *= 2;
	halfn = M / 2;

	double *pow_spec = (double*) util_MemMalloc ((halfn+1) * sizeof (double));
	double *points 	 = (double*) util_MemMalloc (N * sizeof (double));
	double *re = (double*) util_MemMalloc (M * sizeof (double));
	double *im = (double*) util_MemMalloc (M * sizeof (double));
	if (pow_spec == NULL || points == NULL || re == NULL || im == NULL) {
		util_MemFree (pow_spec);
		util_MemFree (points);
		util_MemFree (re);
		util_MemFree (im);
		return NULL;
	}

	/* approximate spectral density at lambda_k = 2 pi k / M, k = 1..M/2 */
	Paxson_fGn_Spectrum (pow_spec, (int) halfn, h);

	re[0] = 0;
	im[0] = 0;
	for(p=1; p<halfn; p++) {
		aux = sqrt (pow_spec[p]);
		re[p] = aux * dist_GaussBoxMuller ();
		im[p] = aux * dist_GaussBoxMuller ();
	}
	/* the Nyquist coefficient must be real for the output to be real */
	re[halfn] = sqrt (pow_spec[halfn]) * dist_GaussBoxMuller ();
	im[halfn] = 0;
	for(p=halfn+1; p<M; p++) {
		re[p] =  re[M-p];
		im[p] = -im[M-p];
	}

	/* the real part of the transform of re + i im is the sample path */
	Paxson_FastFourierTransform (re, im, (int) M);

	var = pow_spec[halfn];
	for (p=1; p<halfn; p++)
		var += 4.0 * pow_spec[p];
	aux = 1.0 / sqrt (var);

	points[0] = re[0] * aux;
	for(p=1; p<N; p++) {
		points[p] = re[p] * aux;
		if (sig == TestH_fBm)
			points[p] += points[p-1];
	}

	proc_Process *pr = proc_CreateProcess ("Paxson", points, NULL, N, sig);

	long int mem = sizeof (double) * ((halfn+1) + N + 2 * M);
	util_MemWr (mem);
	util_MemFree (pow_spec);
	util_MemFree (points);
	util_MemFree (re);
	util_MemFree (im);
	util_TimeWr (&c);
	return pr;
}


proc_Process* gen_DaviesHart (
	int 	N,
	double 	H,
	tosig 	sig)
{
	/*
	 * Exact fGn by circulant embedding (Davies and Harte, 1987; Wood and
	 * Chan, 1994). The N x N Toeplitz covariance of unit-variance fGn is
	 * embedded in an M x M circulant with M the smallest power of two
	 * >= 2(N - 1), whose eigenvalues are the FFT of its first row. A complex
	 * Gaussian vector scaled by sqrt(eigenvalue / M) is transformed back, and
	 * its first N real values are exact fGn, up to rounding. The eigenvalues
	 * of this embedding are non-negative for fGn for every H in (0, 1) (Perrin
	 * et al., 2002). Rounding can still make some of them negative, because
	 * stat_Covariance subtracts nearly equal numbers at large lags, which
	 * matters for long series with large H. In that case the eigenvalues are
	 * computed again from gauss_FgnCovariance, which is accurate at every lag.
	 * The first computation is kept so that every series that it can generate
	 * stays the same for a given seed. An eigenvalue that is negative beyond
	 * rounding after the second one is reported as an error.
	 */
	if (N <= 0 || (sig != TestH_fGn && sig != TestH_fBm) ||
		io_CheckH (H) == ERR)
		io_PrintErr (ERR, "invalid parameters in"
			" gen_DaviesHart");

	clock_t c;
	util_TimeIt (&c);
	gen_PrintHeader (TestH_DavHart);

	long i, M = 1, half;

	while (M < 2 * ((long) N - 1))
		M *= 2;
	if (M < 2)
		M = 2;
	half = M / 2;

	func_complexNumber *w   = util_MemCalloc (M, sizeof (func_complexNumber));
	func_complexNumber *tmp = util_MemCalloc (M, sizeof (func_complexNumber));
	double *points = (double*) util_MemMalloc (N * sizeof (double));
	if (w == NULL || tmp == NULL || points == NULL) {
		util_MemFree (w);
		util_MemFree (tmp);
		util_MemFree (points);
		return NULL;
	}

	double lmin, lmax;
	int accurate;
	for (accurate=0; accurate<2; accurate++) {
		/* first row of the circulant: gamma(0..M/2), then mirrored */
		for (i=0; i<=half; i++) {
			w[i].real = accurate ? gauss_FgnCovariance ((size_t) i, H) :
				stat_Covariance ((int) i, H);
			w[i].imag = 0.0;
		}
		for (i=half+1; i<M; i++)
			w[i] = w[M - i];

		func_FastFourierTransform (w, (int) M, tmp);

		lmin = lmax = 0.0;
		for (i=0; i<M; i++) {
			if (w[i].real > lmax)
				lmax = w[i].real;
			if (w[i].real < lmin)
				lmin = w[i].real;
		}
		if (lmin >= -1e-10 * lmax)
			break;
	}
	if (accurate == 2) {
		io_PrintError (ERR, "negative eigenvalue %g in"
			" gen_DaviesHart (H = %g, N = %d)", lmin, H, N);
		util_MemFree (w);
		util_MemFree (tmp);
		util_MemFree (points);
		return NULL;
	}
	for (i=0; i<M; i++)
		if (w[i].real < 0.0)
			w[i].real = 0.0;

	/* Hermitian-symmetric complex Gaussian vector with variances lambda / M */
	double l0 = w[0].real, lh = w[half].real;
	w[0].real = sqrt (l0 / M) * dist_GaussPolar ();
	w[0].imag = 0.0;
	w[half].real = sqrt (lh / M) * dist_GaussPolar ();
	w[half].imag = 0.0;
	for (i=1; i<half; i++) {
		double s = sqrt (w[i].real / (2.0 * M));
		w[i].real = s * dist_GaussPolar ();
		w[i].imag = s * dist_GaussPolar ();
		w[M - i].real =  w[i].real;
		w[M - i].imag = -w[i].imag;
	}

	func_FastFourierTransform (w, (int) M, tmp);

	for (i=0; i<N; i++)
		points[i] = w[i].real;
	if (sig == TestH_fBm)
		for (i=1; i<N; i++)
			points[i] += points[i-1];

	proc_Process *pr = proc_CreateProcess ("DaviesHarte", points, NULL, N, sig);

	long int mem = sizeof (double) * N + 2 * sizeof (func_complexNumber) * M;
	util_MemWr (mem);
	util_MemFree (points);
	util_MemFree (w);
	util_MemFree (tmp);
	util_TimeWr (&c);
	return pr;
}
