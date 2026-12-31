
#include "io.h"
#include "util.h"
#include "est.h"
#include "loglog.h"
#include "reg.h"
#include "dist.h"
#include "stat.h"
#include "func.h"

#include <stdlib.h>
#include <string.h>
#include <float.h>
#include <math.h>

#define TESTH_MAX 256

/* file the log-log points go to when TestHEstWrToFile is ON */
static char TestHEstFile[TESTH_MAX] = {'\0'};

/*
 * Every est_XxxFit below is the estimator est_Xxx of est.h with one more
 * argument: the points of the log-log fit, for the array interface (NULL to
 * leave them out). They return NAN when there is no estimate or when memory
 * runs out (see util_MemHasFailed).
 */

/* prints the header of estimator e, and starts its output file; res == ON if
 * the points will be printed, mom is the moment of TestH_AMT */
static void est_Init (
	proc_Process *pr,
	est e,
	int res,
	int mom)
{
	char e1[50], e2[50];

	switch (e) {
		case TestH_RS:
			strcpy (e1, "RescaledRangeStatistics");
			strcpy (e2, "RS");
			break;
		case TestH_VT:
			strcpy (e1, "VarianceTime");
			strcpy (e2, "VT");
			break;
		case TestH_AMT:
			sprintf (e1, "AbsoluteMomentsTime %d", mom);
			strcpy (e2, "AMT");
			break;
		case TestH_EBP:				
			strcpy (e1, "EmbeddedBranchingProcess");
			strcpy (e2, "EBP");
			break;
		case TestH_HEAF:				
			strcpy (e1, "AutocorrelationFunction");
			strcpy (e2, "HEAF");
			break;
		case TestH_HIG:				
			strcpy (e1, "Higuchi");
			strcpy (e2, "HIG");
			break;
		case TestH_DFA:				
			strcpy (e1, "DetrendedFluctuationAnalysis");
			strcpy (e2, "DFA");
			break;
		case TestH_PER:				
			strcpy (e1, "Periodogram");
			strcpy (e2, "PER");
			break;

		default:
			strcpy (e1, "undefined");
			strcpy (e2, "undefined");
			break;
	}

	if (TestHEstWrToFile == ON) {
		snprintf (TestHEstFile, TESTH_MAX, "%s.%s", pr->name, e2);
		io_FileClean (TestHEstFile);
	}

	if (TestHVerbosity > TestH_NONE && TestHPrintPlain == OFF) {
		proc_PrintHeader (pr);
		fprintf (stdout, "%sESTIMATOR%s: %s -- %s\n",
			CGRAY_BLUE, CRESET, e1, e2);
		if (TestHEstWrToFile == ON && TestHPrintPlain == OFF)
			fprintf (stdout, " - EstWrToFile: ON\n");
		fprintf (stdout, "\n");
		if (res == ON && TestHVerbosity > TestH_MEDIUM && TestHPrintPlain == OFF)
			fprintf (stdout, "  scale\t\t ln(scale)\t ln(%s)\n", e2);
	}
}

/* prints one point of the fit, (log m, lest), and writes it to the file */
static void est_PrintResult (
	int 	m,
	double 	lest)
{
	if (TestHVerbosity > TestH_MEDIUM) {
		if (TestHPrintPlain == OFF)
			fprintf (stdout, " %5d\t\t", m);
		fprintf (stdout, "%6.2lf\t\t%6.2lf\n", log (m), lest);
	}
	if (TestHEstWrToFile == ON)
		io_FileWr (TestHEstFile, "a", log (m), lest);
}

static void est_WriteFit (
	const double 	*x,
	const double 	*y,
	int 			low,
	int 			top)
{
	/* the points used in the fit, as est_PrintResult writes them for R/S,
	 * VT and AMT, and R^2 at the highest verbosity */
	int i;
	if (TestHEstWrToFile == ON)
		for (i=low; i<top; i++)
			io_FileWr (TestHEstFile, "a", x[i], y[i]);
	if (TestHVerbosity > TestH_MEDIUM && TestHPrintPlain == OFF && top > low)
		reg_CoefficientOfDetermination ((double*) y + low, (double*) x + low,
			top - low);
}

/* prints the estimate h and the fractal dimension 2 - h; m is the slope and
 * mom the moment, for TestH_AMT */
static void est_PrintH (
	est 	e,
	double 	h,
	double 	m,
	int 	mom)
{
	if (TestHVerbosity > TestH_NONE && TestHEstPrintH == ON) {
		if (TestHPrintPlain == ON)
			fprintf (stdout, "\t%lf\n", h);
		else {
			fprintf (stdout, "   d:\t\t\t\t= %lf\n", 2 - h);
			switch (e) {
				case TestH_RS:
					fprintf (stdout, "   H:\t\t\t\t= %.6lf\n", h); 
					break;
				case TestH_AMT:
					fprintf (stdout, "   H: 1.0 + %.2lf / %d\t\t= %.6lf\n", 
						m, mom, h);
					break;
				default:
					break;
			}
		}
	}
}


/*
 * Mean of R/S over the blocks of one scale, or NAN if it is undefined for
 * all of them. pt->points holds the block means. Within a block, R is the
 * range of the partial sums of the deviations from the block mean, and S the
 * standard deviation of the block (divisor: the block length).
 */
static double est_RescaledRangeStatisticsAux (
	proc_Points *fodp, // the noise itself
	proc_Points *pt)   // its block means at this scale
{
	if (proc_CheckPoints (pt) == ERR || proc_CheckPoints (fodp) == ERR)
		io_PrintErr (ERR, "invalid proc_Points structure(s) in"
			" est_RescaledRangeStatisticsAux");

	int i, j, l, c, used = 0;
	const int blocks = (int) pt->size, scale = (int) pt->scale;
	const int size = (int) fodp->size;
	long double ds, min, max;
	long double ssum, rs_tot;

	for (i=0, rs_tot=0.0; i<blocks; i++) {
		/* R/S is undefined on a block of constant values (S = 0), such as an
		 * idle period in network traffic: leave the block out of the mean */
		long first = (long) scale * i, last = first + scale;
		if (last > size)
			last = size;
		while (last - 1 > first && fodp->points[last-1] == fodp->points[first])
			last--;
		if (last - 1 <= first)
			continue;
		max = -DBL_MAX; min = DBL_MAX;
		ssum = 0.0;
		c = 0;
		/* ds is the partial sum up to the j-th value of the block; the last
		 * one, over the whole block, also gives the sum of squares */
		for (j=0; j<scale; j++) {
			ds = 0.0;
			for (l=scale*i; l<=scale*i+j && l<size; l++) {
				ds += fodp->points[l] - pt->points[i];
				if (j == scale - 1) {
					c++;
					ssum += (fodp->points[l] * fodp->points[l]);
				}
			}
			if (ds < min) min = ds;
			if (ds > max) max = ds;
		}
		if (min == DBL_MAX)
			min = 0.0;
		if (max == -DBL_MAX)
			max = 0.0;
		long double stdDev = (long double) sqrt (ssum / (long double) c - 
			pt->points[i] * pt->points[i]);
		/* rounding can also leave no variance in an almost constant block */
		if (!(stdDev > 0.0))
			continue;
		rs_tot += (max - min) / stdDev;
		used++;
	}

	return used > 0 ? (double) (rs_tot / used) : NAN;
}

/* R/S: the slope of log E[R/S] against the log of the block size is H. */
double est_RescaledRangeStatisticsFit (
	proc_Process *pr,
	th_loglog 	 *ll)
{
	if (proc_CheckProcess (pr) == ERR)
		io_PrintErr (ERR, "invalid proc_Process structure in"
			" est_RescaledRangeStatistics");
	
	clock_t c;
	util_TimeIt (&c);
	
	int s, k = 0;
	double *y, *x;
	proc_Scales *scales;
	proc_Points *points;

	scales = pr->scales;
	x = (double*) util_MemMalloc (scales->conf->no * sizeof (double));
	y = (double*) util_MemMalloc (scales->conf->no * sizeof (double));
	if (x == NULL || y == NULL) {
		util_MemFree (x);
		util_MemFree (y);
		return NAN;
	}

	est_Init (pr, TestH_RS, ON, -1);

	for (s=0; s < (int) scales->conf->no; s++) {
		points = &scales->scales[s];
		
		/* a scale at which every block is constant has no point */
		double rs = log (est_RescaledRangeStatisticsAux (pr->points, points));
		if (!isfinite (rs))
			continue;
		x[k] = log (points->scale);
		y[k] = rs;
		est_PrintResult (points->scale, y[k]);
		k++;
	}

	if (k < 3) {
		io_PrintError (ERR, "too few scales with non-constant blocks in"
			" est_RescaledRangeStatistics");
		util_MemFree (x);
		util_MemFree (y);
		util_TimeWr (&c);
		return NAN;
	}

	reg_Linear *l = reg_LeastSquareMeans (y, x, k, ON);
	if (l == NULL) {
		util_MemFree (x);
		util_MemFree (y);
		return NAN;
	}
	double Rsquared = reg_CoefficientOfDetermination (y, x, k);
	dist_F (Rsquared, k);
	loglog_Fill (ll, x, y, NULL, k, 0, k, l->m, l->b);

	double H = l->m;
	est_PrintH (TestH_RS, H, -1, -1);

	long int mem = sizeof (x) * scales->conf->no +
				sizeof (y) * scales->conf->no;
	util_MemWr (mem);
	util_MemFree (l);
	util_MemFree (x);
	util_MemFree (y);
	util_TimeWr (&c);
	return H;
}


/*
 * Absolute moments: the mean of |X^(m) - mean|^mom over the blocks of size m
 * decays as m^(mom (H - 1)), so H = 1 + slope / mom. mom = 2 is the
 * variance-time method. The caller has checked pr and printed the header.
 */
static double est_AbsoluteMomentsTimeAux (
	proc_Process *pr,
	int 		 mom,
	th_loglog 	 *ll)
{
	clock_t c;
	util_TimeIt (&c);

	int s;
	double *x, *y;
	proc_Scales *scales; 

	scales = pr->scales;
	x = (double*) util_MemMalloc (scales->conf->no * sizeof (double));
	y = (double*) util_MemMalloc (scales->conf->no * sizeof (double));
	if (x == NULL || y == NULL) {
		util_MemFree (x);
		util_MemFree (y);
		return NAN;
	}

	for (s=0; s < (int) scales->conf->no; s++) {
		stat_AbsoluteMomentsTime (&scales->scales[s], mom);
		y[s] = log (scales->scales[s].amt);
		x[s] = log (scales->scales[s].scale);
		est_PrintResult (scales->scales[s].scale, y[s]);
	}

	reg_Linear *l = reg_LeastSquareMeans (y, x, scales->conf->no, ON);
	if (l == NULL) {
		util_MemFree (x);
		util_MemFree (y);
		return NAN;
	}
	double Rsquared = reg_CoefficientOfDetermination (y, x, scales->conf->no);
	dist_F (Rsquared, scales->conf->no);
	loglog_Fill (ll, x, y, NULL, scales->conf->no, 0, scales->conf->no,
		l->m, l->b);

	// H = 1 + beta / mom
	double H = 1.0 + l->m / mom;
	est_PrintH (TestH_AMT, H, l->m, mom);

	long int mem = sizeof (x) * scales->conf->no +
				sizeof (y) * scales->conf->no;
	util_MemWr (mem);
	util_MemFree (l);
	util_MemFree (x);
	util_MemFree (y);
	util_TimeWr (&c);
	return H;
}


double est_VarianceTimeFit (
	proc_Process *pr,
	th_loglog 	 *ll)
{
	if (proc_CheckProcess (pr) == ERR)
		io_PrintErr (ERR, "invalid proc_Process structure in"
			" est_VarianceTime");

	est_Init (pr, TestH_VT, ON, -1);

	return est_AbsoluteMomentsTimeAux (pr, 2, ll);
}

double est_AbsoluteMomentsTimeFit (
	proc_Process *pr,
	int 		 mom,
	th_loglog 	 *ll)
{
	if (proc_CheckProcess (pr) == ERR || mom <= 0)
		io_PrintErr (ERR, "invalid parameters in"
			" est_AbsoluteMomentsTime");

	est_Init (pr, TestH_AMT, ON, mom);

	return est_AbsoluteMomentsTimeAux (pr, mom, ll);
}


double est_EmbeddedBranchingProcess (
	proc_Process 	*pr,
	int 			K)
{
	/*
	 * Embedded branching process / crossing tree estimator (Jones and Shen,
	 * 2004). Work on the fBm path B. For a base size delta and levels
	 * k = 0..K-1, a level-k crossing ends when B first moves a distance
	 * delta 2^k away from the grid point where the previous one ended. Each
	 * level-k crossing contains on average 2^(1/H) level-(k-1) crossings, so
	 * with N_k the number of level-k crossings,
	 *     H = log 2 / log (sum N_{k-1} / sum N_k)
	 * over the levels used. delta is the standard deviation of the
	 * increments. A sampled path overshoots the grid at small sizes, which
	 * biases the ratio down (for Brownian motion the level ratios are 2.9,
	 * 3.1, 3.3, 3.6, 3.7 for sizes 2 to 16 delta, against 4 in theory), so
	 * only crossings of size >= 16 delta enter the numerator, and levels with
	 * fewer than 10 crossings are left out of the denominator. The estimator
	 * therefore needs long series, especially for small H.
	 */
	if (pr == NULL || pr->points == NULL ||
		proc_CheckPoints (pr->points) == ERR || K < 6)
		io_PrintErr (ERR, "invalid parameters in"
			" est_EmbeddedBranchingProcess");

	clock_t c;
	util_TimeIt (&c);
	est_Init (pr, TestH_EBP, OFF, -1);

	proc_Points *pts = pr->points;
	long n = (long) pts->size, t;
	int k;
	double *path = (double*) util_MemMalloc (n * sizeof (double));
	long *crossings = (long*) util_MemCalloc (K, sizeof (long));
	if (path == NULL || crossings == NULL) {
		util_MemFree (path);
		util_MemFree (crossings);
		return NAN;
	}
	double inc_sd = 0.0, inc_mean = 0.0;

	if (pts->typeOfSignal == TestH_fGn) {
		path[0] = pts->points[0];
		for (t=1; t<n; t++)
			path[t] = path[t-1] + pts->points[t];
		for (t=0; t<n; t++)
			inc_mean += pts->points[t];
		inc_mean /= n;
		for (t=0; t<n; t++)
			inc_sd += (pts->points[t] - inc_mean) * (pts->points[t] - inc_mean);
		inc_sd = sqrt (inc_sd / n);
	} else {
		for (t=0; t<n; t++)
			path[t] = pts->points[t];
		for (t=1; t<n; t++)
			inc_mean += path[t] - path[t-1];
		inc_mean /= (n - 1);
		for (t=1; t<n; t++) {
			double d = path[t] - path[t-1] - inc_mean;
			inc_sd += d * d;
		}
		inc_sd = sqrt (inc_sd / (n - 1));
	}

	if (!(inc_sd > 0.0)) {
		io_PrintError (ERR, "constant series in"
			" est_EmbeddedBranchingProcess");
		util_MemFree (path);
		util_MemFree (crossings);
		return NAN;
	}

	for (k=0; k<K; k++) {
		double d = inc_sd * ldexp (1.0, k);
		double g = path[0];
		for (t=1; t<n; t++) {
			double dist = path[t] - g;
			if (fabs (dist) >= d) {
				long steps = (long) floor (fabs (dist) / d);
				crossings[k] += steps;
				g += (dist > 0 ? 1.0 : -1.0) * steps * d;
			}
		}
		if (TestHVerbosity > TestH_MEDIUM && TestHPrintPlain == OFF)
			fprintf (stdout, " level %2d\tsize %10.4lf\tcrossings %ld\n",
				k, d, crossings[k]);
	}

	double num = 0.0, den = 0.0;
	for (k=5; k<K; k++) {
		if (crossings[k] < 10)
			break;
		num += (double) crossings[k-1];
		den += (double) crossings[k];
	}

	double H = NAN;
	if (den > 0.0 && num > den)
		H = log (2.0) / log (num / den);
	else
		io_PrintError (ERR, "too few crossings in"
			" est_EmbeddedBranchingProcess");

	if (TestHVerbosity > TestH_NONE && TestHEstPrintH == ON)
		fprintf (stdout, "   H: log 2 / log (%.4lf)\t= %.6lf\n",
			den > 0.0 ? num / den : NAN, H);

	util_MemWr ((long) (sizeof (double) * n + sizeof (long) * K));
	util_MemFree (path);
	util_MemFree (crossings);
	util_TimeWr (&c);
	return H;
}




/*
 * Autocorrelation method (Kettani and Gubner, 2006). The lag-1
 * autocorrelation of fGn is r = 2^(2H-1) - 1, so H = (1 + log2 (1 + r)) / 2.
 */
double est_AutocorrelationFunction (
	proc_Process 	*pr)
{
	if (proc_CheckProcess (pr) == ERR)
		io_PrintErr (ERR, "invalid proc_Process structure in"
			" est_AutocorrelationFunction");

	clock_t c;
	util_TimeIt (&c);

	est_Init (pr, TestH_HEAF, OFF, -1);

	proc_Points *points = pr->points;
	const int size = (int) points->size;
	int i;
	double gamma_0 = 0.0, gamma_1 = 0.0;	/* autocovariance at lags 0, 1 */

	stat_Mean (points);
	for (i=0; i<size; i++)
		gamma_0 += (points->points[i] - points->mean) *
			(points->points[i] - points->mean);
	gamma_0 = gamma_0 / points->size;
	for (i=0; i<size-1; i++)
		gamma_1 += (points->points[i] - points->mean) *
			(points->points[i + 1] - points->mean);
	gamma_1 = gamma_1 / points->size;

	double H = 0.5 + (1 / (2 * log (2))) * log (1 + (gamma_1 / gamma_0));

	if (TestHVerbosity > TestH_NONE && TestHEstPrintH == ON)
		fprintf (stdout, "   H:\t\t\t\t= %.6lf\n", H);

	util_TimeWr (&c);
	return H;
}


/*
 * The window sizes est_Higuchi uses: 50 steps, equal on a log scale, from 1
 * to largest, rounded down, without the size 1 and without repeats. Writes
 * them to sizes unless it is NULL, and returns how many there are.
 */
static int est_HiguchiSizes (
	int 	largest,
	double 	*sizes)
{
	const int steps = 50;
	const double delta = log10 (largest) / steps;
	double exponent = 0.0;
	int i, size, prev = -1, count = 0;

	for (i=1; i<=steps; i++) {
		exponent += delta;
		size = i == steps ? largest : (int) pow (10, exponent);
		if (size != prev && size > 1) {
			if (sizes != NULL)
				sizes[count] = size;
			prev = size;
			count++;
		}
	}
	return count;
}

double est_HiguchiFit (
	proc_Process 	*pr,
	th_loglog 		*ll)
{
	/*
	 * Length of the curve (Higuchi, 1988). For each window size m, the path
	 * is sampled every m points from each of the m possible starts, and L(m)
	 * is the normalised length of the resulting curve, averaged over the
	 * starts. For a path with Hurst parameter H, L(m) ~ m^(H-2), so H is 2
	 * plus the slope of log L(m) against log m. The sizes go up to N / 5 and
	 * the line is fitted to those between 50% and 60% of the way up the list,
	 * both empirical choices of the original implementation.
	 */
	if (proc_CheckProcess (pr) == ERR)
		io_PrintErr (ERR, "invalid proc_Process structure in"
			" est_Higuchi");

	clock_t c;
	util_TimeIt (&c);

	est_Init (pr, TestH_HIG, OFF, -1);

	proc_Points *points = pr->points;
	const int size = (int) points->size;
	const int largest = size / 5;
	const int n = est_HiguchiSizes (largest, NULL);
	int i, j, s;

	double *path = (double*) util_MemMalloc ((points->size + 1) * sizeof (double));
	double *x = (double*) util_MemMalloc ((n + 1) * sizeof (double));
	double *y = (double*) util_MemMalloc ((n + 1) * sizeof (double));
	if (path == NULL || x == NULL || y == NULL) {
		util_MemFree (path);
		util_MemFree (x);
		util_MemFree (y);
		return NAN;
	}

	/* path[i] is the sum of the first i values */
	path[0] = 0.0;
	for (i=1; i<=size; i++)
		path[i] = path[i-1] + points->points[i-1];

	est_HiguchiSizes (largest, x);
	for (s=0; s<n; s++) {
		const int m = (int) x[s];
		const int k = (size - m) / m;
		double total = 0.0;
		for (i=1; i<=m; i++) {
			double length = 0.0;
			for (j=1; j<=k; j++)
				length += fabs (path[i + j*m] - path[i + (j-1)*m]);
			total += length / k;
		}
		y[s] = log (total * ((points->size - 1) / pow (m, 3)));
	}
	for (s=0; s<n; s++)
		x[s] = log (x[s]);

	/* the part of the list the line is fitted to */
	const int low = n / 2 - 1, top = 6 * n / 10 - 1;
	reg_Linear r = reg_LeastSquareMeansLimited (x, y, low, top, OFF);
	/* reg_LeastSquareMeansLimited returns the slope in b */
	loglog_Fill (ll, x, y, NULL, n, low, top, r.b, r.m);
	est_WriteFit (x, y, low, top);
	const double H = 2 + r.b;

	if (TestHVerbosity > TestH_NONE && TestHEstPrintH == ON)
		fprintf (stdout, "   H:\t\t\t\t= %.6lf\n", H);

	util_MemWr ((long) (sizeof (double) * (points->size + 2 * n + 3)));
	util_MemFree (path);
	util_MemFree (x);
	util_MemFree (y);
	util_TimeWr (&c);
	return H;
}


double est_DetrendedFluctuationAnalysisFit (
    proc_Process    *pr,
    th_loglog       *ll)
{
    /*
     * First-order DFA (Peng et al., 1994). The profile Y is the cumulative
     * sum of x minus its mean. For each window size s, Y is cut into
     * floor(N / s) non-overlapping windows, a least-squares line is removed
     * from each, and F(s) is the root mean square of the residuals. For fGn,
     * F(s) ~ s^H, so H is the slope of log F(s) against log s. Window sizes
     * are spaced by 2^(1/8) between 4 and N / 4.
     */
    if (proc_CheckProcess (pr) == ERR)
        io_PrintErr (ERR, "invalid proc_Process structure in"
            " est_DetrendedFluctuationAnalysis");

    clock_t c;
    util_TimeIt (&c);

    est_Init (pr, TestH_DFA, OFF, -1);

    proc_Points *points = pr->points;
    long n = (long) points->size, j, w;
    const long minWindow = 4, maxWindow = n / 4;

    if (maxWindow < 2 * minWindow)
        io_PrintErr (ERR, "series too short (%ld points) in"
            " est_DetrendedFluctuationAnalysis", n);

    double *profile = (double *) util_MemMalloc (n * sizeof (double));
    stat_Mean (points);

    int maxSizes = (int) (8.0 * log2 ((double) maxWindow / minWindow)) + 2;
    double *logS = (double *) util_MemMalloc (maxSizes * sizeof (double));
    double *logF = (double *) util_MemMalloc (maxSizes * sizeof (double));
    int k, nSizes = 0;
    if (profile == NULL || logS == NULL || logF == NULL) {
        util_MemFree (profile);
        util_MemFree (logS);
        util_MemFree (logF);
        return NAN;
    }
    func_CumulativeSums (points->points, profile, points->mean, (int) n);
    long prev = 0;

    for (k=0; k<maxSizes; k++) {
        long sz = (long) floor (minWindow * pow (2.0, k / 8.0) + 0.5);
        if (sz > maxWindow)
            break;
        if (sz == prev)
            continue;
        prev = sz;

        /* the fit is on t = 0..sz-1 in every window, so its sums are fixed */
        double tMean = (sz - 1) / 2.0, tVar = 0.0;
        for (j=0; j<sz; j++)
            tVar += (j - tMean) * (j - tMean);

        long windows = n / sz;
        double sumSq = 0.0;
        for (w=0; w<windows; w++) {
            const double *y = profile + w * sz;
            double yMean = 0.0, cov = 0.0;
            for (j=0; j<sz; j++)
                yMean += y[j];
            yMean /= sz;
            for (j=0; j<sz; j++)
                cov += (j - tMean) * (y[j] - yMean);
            double slope = cov / tVar;
            for (j=0; j<sz; j++) {
                double r = y[j] - yMean - slope * (j - tMean);
                sumSq += r * r;
            }
        }
        logS[nSizes] = log ((double) sz);
        logF[nSizes] = 0.5 * log (sumSq / (windows * sz));
        if (TestHVerbosity > TestH_MEDIUM && TestHPrintPlain == OFF)
            fprintf (stdout, " %5ld\t\t%6.3lf\t\t%6.3lf\n",
                sz, logS[nSizes], logF[nSizes]);
        nSizes++;
    }

    reg_Linear r = reg_LeastSquareMeansLimited (logS, logF, 0, nSizes, OFF);
    loglog_Fill (ll, logS, logF, NULL, nSizes, 0, nSizes, r.b, r.m);
    est_WriteFit (logS, logF, 0, nSizes);
    double H = r.b;  /* reg_LeastSquareMeansLimited returns the slope in b */

    if (TestHVerbosity > TestH_NONE && TestHEstPrintH == ON)
        fprintf (stdout, "   H:\t\t\t\t= %.6lf\n", H);

    util_MemWr ((long) (sizeof (double) * (n + 2 * maxSizes)));
    util_MemFree (profile);
    util_MemFree (logS);
    util_MemFree (logF);
    util_TimeWr (&c);
    return H;
}




double est_PeriodogramFit (
	proc_Process 	*pr,
	th_loglog 		*ll)
{
	/*
	 * Periodogram method. Near frequency 0 the spectral density of fGn
	 * behaves as |lambda|^(1-2H), so H = (1 - slope) / 2 for the line fitted
	 * to the log of the periodogram against the log of the frequency. The
	 * line uses the lowest 2% of the N frequencies. The FFT needs a series
	 * whose length is a power of two.
	 */
	if (proc_CheckProcess (pr) == ERR)
		io_PrintErr (ERR, "invalid proc_Process structure in"
			" est_Periodogram");

	clock_t c;
	util_TimeIt (&c);

	est_Init (pr, TestH_PER, OFF, -1);

	proc_Points *points = pr->points;
	const int size = (int) points->size;
	/* how many ordinates are computed and reported */
	const int limit = size / (int) pr->scales->conf->no;
	const int top = (int) (size * 0.02);
	int i;

	func_complexNumber *z = util_MemCalloc (size, sizeof (func_complexNumber));
	func_complexNumber *tmp = util_MemCalloc (size, sizeof (func_complexNumber));
	double *x = util_MemCalloc (size / 2, sizeof (double));
	double *y = util_MemCalloc (size / 2, sizeof (double));
	if (z == NULL || tmp == NULL || x == NULL || y == NULL) {
		util_MemFree (z);
		util_MemFree (tmp);
		util_MemFree (x);
		util_MemFree (y);
		return NAN;
	}

	for (i=0; i<size; i++)
		z[i].real = points->points[i];
	func_FastFourierTransform (z, size, tmp);

	for (i=0; i<limit; i++) {
		/* ordinate i + 1: the zero frequency only holds the mean */
		double I = (pow (z[i+1].real, 2) + pow (z[i+1].imag, 2)) / (PI2 * points->size);
		x[i] = log ((PI / points->size) * (i + 1));
		y[i] = log (I != 0.0 ? I : 0.0001);
	}

	reg_Linear r = reg_LeastSquareMeansLimited (x, y, 0, top, OFF);
	/* reg_LeastSquareMeansLimited returns the slope in b */
	loglog_Fill (ll, x, y, NULL, limit, 0, top, r.b, r.m);
	est_WriteFit (x, y, 0, top);
	const double H = (1 - r.b) / 2;

	if (TestHVerbosity > TestH_NONE && TestHEstPrintH == ON)
		fprintf (stdout, "   H:\t\t\t\t= %.6lf\n", H);

	util_MemWr ((long) (2 * size * sizeof (func_complexNumber) +
		size * sizeof (double)));
	util_MemFree (z);
	util_MemFree (tmp);
	util_MemFree (x);
	util_MemFree (y);
	util_TimeWr (&c);
	return H;
}


/* The public estimators: the same, without the points of the fit. */

double est_RescaledRangeStatistics (proc_Process *pr)
{
	return est_RescaledRangeStatisticsFit (pr, NULL);
}

double est_VarianceTime (proc_Process *pr)
{
	return est_VarianceTimeFit (pr, NULL);
}

double est_Higuchi (proc_Process *pr)
{
	return est_HiguchiFit (pr, NULL);
}

double est_DetrendedFluctuationAnalysis (proc_Process *pr)
{
	return est_DetrendedFluctuationAnalysisFit (pr, NULL);
}

double est_Periodogram (proc_Process *pr)
{
	return est_PeriodogramFit (pr, NULL);
}

double est_AbsoluteMomentsTime (proc_Process *pr, int mom)
{
	return est_AbsoluteMomentsTimeFit (pr, mom, NULL);
}
