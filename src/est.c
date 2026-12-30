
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

static char TestHEstFile[TESTH_MAX] = {'\0'}; 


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
		memset (TestHEstFile, '\0', TESTH_MAX);
		strncpy (TestHEstFile, pr->name, strlen (pr->name));
		strncat (TestHEstFile, ".", 1);
		strncat (TestHEstFile, e2, strlen (e2));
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


static double est_RescaledRangeStatisticsAux (
	proc_Points *fodp, // original points, first order differences process 
	proc_Points *pt)   // scale points
{    
	if (proc_CheckPoints (pt) == ERR || proc_CheckPoints (fodp) == ERR)
		io_PrintErr (ERR, "invalid proc_Points structure(s) in"
			" est_RescaledRangeStatisticsAux");

	int i, j, l, c, used = 0;
	long double ds, min, max;
	long double ssum, rs_tot;

	for (i=0, rs_tot=0.0; i<pt->size; i++) {
		/* R/S is undefined on a block of constant values (S = 0), such as an
		 * idle period in network traffic: leave the block out of the mean */
		long first = (long) pt->scale * i, last = first + pt->scale;
		if (last > (long) fodp->size)
			last = (long) fodp->size;
		while (last - 1 > first && fodp->points[last-1] == fodp->points[first])
			last--;
		if (last - 1 <= first)
			continue;
		max = -DBL_MAX; min = DBL_MAX;
		ssum = 0.0;
		c = 0;
		for (j=0; j<pt->scale; j++) {
			ds = 0.0;
			for (l=pt->scale*i; l<=pt->scale*i+j && l<fodp->size; l++) {
				ds += fodp->points[l] - pt->points[i];
				if (j == pt->scale - 1) {
					c++;
					ssum += (fodp->points[l] * fodp->points[l]);
				}
			}
			// if (j == pt->scale-1 && abs (ds) != 0.0)
			// 	fprintf (stdout, "\t%d %d %d %Lf\n", l, pt->scale, j, ds);
			// fprintf (stdout, " %lf\n", ssum);
				// ssum = 0.0 many times on the normalized process of
				// the aggregation of renewal processes
				// below NaN is obtained because sqrt (0.0)
			if (ds < min) min = ds;
			if (ds > max) max = ds;
		}
		if (min == DBL_MAX)
			min = 0.0;
		if (max == -DBL_MAX)
			max = 0.0;
		long double stdDev = (long double) sqrt (ssum / (long double) c - 
			pt->points[i] * pt->points[i]);
			// stdDev == 0.0 ? 1.0 : stdDev;
		/* rounding can also leave no variance in an almost constant block */
		if (!(stdDev > 0.0))
			continue;
		rs_tot += (max - min) / stdDev;
		used++;
		/* fprintf (stdout, "\t%d %Lf %Lf %d %Lf %lf %Lf\n", 
			i, rs_tot, stdDev, c, ssum, pt->points[i] * pt->points[i],
			ssum / (long double) c - pt->points[i] * pt->points[i]); */
	}

	return used > 0 ? (double) (rs_tot / used) : NAN;
}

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

	est_Init (pr, TestH_RS, ON, -1);

	for (s=0; s<scales->conf->no; s++) {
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
	
	// stat_AbsoluteMomentsTime (pr->points, mom);
	// double y_o = log (pr->points->amt);

	for (s=0; s<scales->conf->no; s++) {
		stat_AbsoluteMomentsTime (&scales->scales[s], mom);
		y[s] = log (scales->scales[s].amt);
		x[s] = log (scales->scales[s].scale);
		est_PrintResult (scales->scales[s].scale, y[s]);
		// fprintf (stdout, " %lf\n", (y[s] - y_o) / (2 * x[s]) + 1);
	}

	reg_Linear *l = reg_LeastSquareMeans (y, x, scales->conf->no, ON);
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

	if (!(inc_sd > 0.0))
		io_PrintErr (ERR, "constant series in"
			" est_EmbeddedBranchingProcess");

	long *crossings = (long*) util_MemCalloc (K, sizeof (long));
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




double est_AutocorrelationFunction (
	proc_Process 	*pr)
{
	if (proc_CheckProcess (pr) == ERR)
		io_PrintErr (ERR, "invalid proc_Process structure in"
			" est_AutocorrelationFunction");
	
	clock_t c;
	util_TimeIt (&c);

	est_Init (pr, TestH_HEAF, OFF, -1);
	
	//proc_Scales *scales = pr->scales;
	proc_Points *points = pr->points;

    int i = 0; // general purpose
    int k = 0; // general purpose

    double gamma_0 = 0.0;
    double gamma_1 = 0.0;
    double H = 0.0;


    stat_Mean(points);

    k = 0;
    for(i = 0; i < (points->size - k); i++){
        gamma_0 += (points->points[i] - points->mean) * (points->points[i + k] - points->mean);
    }
    gamma_0 = gamma_0 / points->size;

    k =1 ;
    for(i = 0; i < (points->size - k); i++){
        gamma_1 += (points->points[i] - points->mean) * (points->points[i + k] - points->mean);
    }
    gamma_1 = gamma_1 / points->size;

    H = 0.5 + (1 / (2 * log(2)) ) * log(1 + (gamma_1 / gamma_0));

    if (TestHVerbosity > TestH_NONE && TestHEstPrintH == ON)
        fprintf (stdout, "   H:\t\t\t\t= %.6lf\n", H);

    
	long int mem = sizeof (double);
	util_MemWr (mem);
	//util_MemFree (l);
	util_TimeWr (&c);
	//return H;
	return H;

}


double est_HiguchiFit (
    proc_Process    *pr,
    th_loglog       *ll)
{
    if (proc_CheckProcess (pr) == ERR)
        io_PrintErr (ERR, "invalid proc_Process structure in"
            " est_Higuchi");
    
    clock_t c;
    util_TimeIt (&c);

    est_Init (pr, TestH_HIG, OFF, -1);
 
    //proc_Scales *scales;
    proc_Points *points = pr->points;

    int i = 0;
    int j = 0;
    int h = 0;
    int k = 0;
    int acc = 0; 
    int val = 0; 
    int logBins = 0;
    int mlarge = 0;
    int n = 0; 
    int m = 0;
    int cutMin = 0;
    int cutMax = 0;

    double aux = 0.0; 
    double aux1 = 0.0; 
    double logMin = 0.0; 
    double logMax = 0.0; 
    double delta = 0.0; 
    double accDelta = 0;

    double *sequence = (double *) calloc(points->size + 1, sizeof(double));
    double *M; 
    double *curveLength;
    double **temp_lenght;
    int M_last;

    int sizeM = 0;
    int sizeCurveLength = 0;
    int sizeTemp_lenght = 0;

    reg_Linear r;


    for(i = 1; i <= points->size; i++){
        aux = 0.0;
        for(j = 1; j <= i; j++){
            aux += points->points[j-1];
        }
        sequence[i] = aux;
    }

    mlarge = floor(points->size / 5); //5 is an empirical value!

    logMin = log10(1);
    logMax = log10(mlarge);
    logBins = 50; //empirical value
    delta = (logMax - logMin) / logBins;
    accDelta = 0;
    val = 0;
    j = -1;
    acc = 0;

    for (i = 1; i <= logBins; ++i) {
        accDelta += delta;
        val = (int)((pow(10, logMin + accDelta)));
        if (i == logBins) val = mlarge;
        if (j != val && val > 1) {
            j = val;
            acc++;
        }
    }
    n = acc;

    M = (double *) util_MemCalloc(n + 1, sizeof(double));
    sizeM = n + 1;

    j = -1;
    accDelta = 0;
    acc = 1;

    for (i = 1; i <= logBins; ++i){
        accDelta += delta;
        val = (int)((pow(10, logMin + accDelta)));
        if (i==logBins) val = mlarge;

        if (j != val && val > 1) {
            j = val;
            M[acc] = val;
            acc++;
        }
    }

    cutMin = ceil(n / 2);
    cutMax = floor(6 * n / 10);

    curveLength = (double *) util_MemCalloc(n + 1, sizeof(double));
    sizeCurveLength = n + 1;

    m = M[1];
    k = floor((points->size - m) / m);
    m = M[n];
    M_last = m;

    temp_lenght = util_MemMalloc( (m + 2) * sizeof(double *));

    for (i = 0; i <= m + 1; i++) {
        temp_lenght[i] = util_MemMalloc( (k + 2) * sizeof(double));
        sizeTemp_lenght += (k + 2);
    }

    for (h = 1; h <= n; h++) {
        m = M[h];
        k = floor((points->size - m) / m);
        aux = 0;
        for (i = 1; i <= m; i++) {
            aux1 = 0;
            for (j = 1; j <= k; j++){
                temp_lenght[i][j] = fabs(sequence[i + j * m] - sequence[i + (j - 1) * m]);
                aux1 += temp_lenght[i][j];
            }
            aux1 /= k;
            aux += aux1;
        }
        curveLength[h] = aux * ((points->size - 1) / pow(m, 3));
    }


    for (i = 1; i <= n; i++) {
        M[i] = log(M[i]);
        curveLength[i] = log(curveLength[i]);
    }

    r = reg_LeastSquareMeansLimited(M, curveLength, cutMin, cutMax, OFF);
    /* the arrays start at index 1; r.b is the slope and r.m the intercept */
    loglog_Fill (ll, M + 1, curveLength + 1, NULL, n, cutMin - 1, cutMax - 1,
        r.b, r.m);
    est_WriteFit (M, curveLength, cutMin, cutMax);

    if (TestHVerbosity > TestH_NONE && TestHEstPrintH == ON)
        fprintf (stdout, "   H:\t\t\t\t= %.6lf\n", 2 + r.b);





    long int mem = sizeof (sequence) * points->size + 
    			sizeof (M) * sizeM +
    			sizeof (curveLength) * sizeCurveLength +
    			sizeof (temp_lenght) * sizeTemp_lenght;
    util_MemWr (mem);
    util_TimeWr (&c);
 
    free(sequence);
    free(M); 
    free(curveLength);
    for (i = 0; i <= M_last + 1; i++)
        free(temp_lenght[i]);
    free(temp_lenght);
    
    return 2 + r.b;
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
    func_CumulativeSums (points->points, profile, points->mean, (int) n);

    int maxSizes = (int) (8.0 * log2 ((double) maxWindow / minWindow)) + 2;
    double *logS = (double *) util_MemMalloc (maxSizes * sizeof (double));
    double *logF = (double *) util_MemMalloc (maxSizes * sizeof (double));
    int k, nSizes = 0;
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
	if (proc_CheckProcess (pr) == ERR)
		io_PrintErr (ERR, "invalid proc_Process structure in"
			" est_RescaledRangeStatistics");
	
	clock_t c;
	util_TimeIt (&c);

	est_Init (pr, TestH_PER, OFF, -1);

	proc_Scales *scales = pr->scales;
	proc_Points *points = pr->points;

    int i = 0;

    double *x;
    double *y;

    int limit = (int) points->size / scales->conf->no; 


    func_complexNumber *complexVec = util_MemCalloc (points->size, sizeof(func_complexNumber));
    func_complexNumber *tmpComplexVec =  util_MemCalloc (points->size, sizeof(func_complexNumber));

    x =  util_MemCalloc((points->size / 2), sizeof(double));
    y =  util_MemCalloc((points->size / 2), sizeof(double));


    for (i = 0; i < points->size; i++) {
    	complexVec[i].real = points->points[i];
    }

    func_FastFourierTransform(complexVec, points->size, tmpComplexVec);

    for (i = 0; i < limit + 1; i++) {
        complexVec[i].real = pow(complexVec[i].real, 2);
        complexVec[i].imag = pow(complexVec[i].imag, 2);

        complexVec[i].real =  (complexVec[i].real + complexVec[i].imag) / (PI2 * points->size); 
    }

    for (i = 0; i < limit; i++) {
        x[i] = log((PI / points->size) * (i + 1));
    }

    for (i = 0; i < limit; i++) {
        if (complexVec[i + 1].real != 0.0) 
        	y[i] = log(complexVec[i + 1].real);
        else 
        	y[i] = log(0.0001);
    }

    int top = (int) points->size * 0.02;
    reg_Linear r = reg_LeastSquareMeansLimited(x, y, 0, top, OFF);
    loglog_Fill (ll, x, y, NULL, limit, 0, top, r.b, r.m);
    est_WriteFit (x, y, 0, top);


    if (TestHVerbosity > TestH_NONE && TestHEstPrintH == ON)
        fprintf (stdout, "   H:\t\t\t\t= %.6lf\n", (1 - r.b) / 2);


	long int mem = sizeof (complexVec) * points->size +
				sizeof (tmpComplexVec) * points->size +
				sizeof (x) * (points->size / 2) +
				sizeof (y) * (points->size / 2);
	util_MemWr (mem);

	util_MemFree(complexVec);
	util_MemFree(tmpComplexVec);			
    util_MemFree(x);
    util_MemFree(y);

	util_TimeWr (&c);
	return ((1 - r.b) / 2);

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
