/*
 * The process interface. A proc_Process holds a series (points, and optionally
 * their times) and, once proc_CreateScales has run, the series aggregated at
 * each scale of a proc_ScalesConfig. Everything is copied, so the caller keeps
 * its own arrays; the configuration is not copied, and must outlive the scales.
 *
 * Invalid arguments end the program (io_PrintErr). When memory runs out, the
 * functions that return a pointer return NULL, and the others leave the process
 * as it was.
 */
#include "proc.h"
#include "io.h"
#include "util.h"
#include "reg.h"
#include "stat.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static char* proc_TypeOfScale (tos typeOfScale);

/* A process named n ("N/A" if NULL) with the s points p and their times t, or
 * without times if t is NULL. */
proc_Process* proc_CreateProcess (
	const char 	*n,
	double 		*p,
	double 		*t,
	int 		s,
	tosig 		sig)
{
	if (p == NULL || s <= 0 || 
		(sig != TestH_fGn && sig != TestH_fBm))
		io_PrintErr (ERR, "invalid parameters in"
			" proc_CreateProcess");

	const char *label = n != NULL ? n : "N/A";
	size_t len = strlen (label) + 1;
	proc_Process *pr = (proc_Process*) util_MemMalloc (sizeof (proc_Process));
	if (pr == NULL)
		return NULL;
	pr->points = proc_CreatePoints (p, t, s, 1, sig);
	pr->scales = NULL;
	pr->scales_on = OFF;
	pr->name = (char*) util_MemMalloc (len);
	if (pr->points == NULL || pr->name == NULL) {
		proc_DeleteProcess (pr);
		return NULL;
	}
	memcpy (pr->name, label, len);
	return pr;
}

/* A copy of the s points p, and of their times t unless t is NULL. m is the scale
 * they are at: 1 for the series itself. */
proc_Points* proc_CreatePoints (
	double 	*p,
	double 	*t,
	int 	s,
	int 	m,
	tosig 	sig)
{
	if (p == NULL || s < 0 || m < 0)
		io_PrintErr (ERR, "invalid parameters in"
			" proc_CreatePoints");

	int i;
	proc_Points *pt = (proc_Points*) util_MemMalloc (sizeof (proc_Points));
	if (pt == NULL)
		return NULL;
	pt->size = s;
	pt->scale = m;
	pt->typeOfSignal = sig;
	pt->points = (double*) util_MemMalloc (s * sizeof (double));
	pt->times = NULL;
	if (t != NULL)
		pt->times = (double*) util_MemMalloc (s * sizeof (double));
	if (pt->points == NULL || (t != NULL && pt->times == NULL)) {
		proc_DeletePoints (pt);
		util_MemFree (pt);
		return NULL;
	}

	for (i=0; i<s; i++)
		pt->points[i] = p[i];
	if (t != NULL)
		for (i=0; i<s; i++)
			pt->times[i] = t[i];
	return pt;
}


/* The scales to aggregate at: min, min + mov, ... up to max for TestH_INC, and
 * mov^min, mov^(min+1), ..., mov^max for TestH_POW. TestH_RAND is not
 * implemented: all its scales equal min. The variable arguments are not used. */
proc_ScalesConfig* proc_CreateScalesConfig (
	tos scl,
	int min,
	int max,
	int mov,
	...)
{
	if (scl != TestH_INC && 
		scl != TestH_RAND && 
		scl != TestH_POW)
		io_PrintErr (ERR, "invalid scale type in"
			" proc_CreateScalesConfig");
	if (min <= 0 || max <= 0 || mov <= 0)
		io_PrintErr (ERR, "invalid parameters in"
			" proc_CreateScalesConfig");

	int i;
	long long int s;
	proc_ScalesConfig *conf = (proc_ScalesConfig*) util_MemMalloc (
		sizeof (proc_ScalesConfig));
	if (conf == NULL)
		return NULL;

	conf->min = min;
	conf->max = max;
	conf->mov = mov;
	conf->typeOfScale = scl;
	if (scl == TestH_INC)
		conf->no = (max - min) / mov + 1;
	else
		conf->no = max - min + 1;
	conf->scales = (int*) util_MemCalloc (conf->no, sizeof (int));
	if (conf->scales == NULL) {
		util_MemFree (conf);
		return NULL;
	}

	io_PrintSep ();        
	if (TestHVerbosity > TestH_LOW && TestHPrintPlain == OFF) {
		fprintf (stdout, " - %d scales, min: %d, max: %d",
			conf->no, min, max);
		if (scl == TestH_INC)
			fprintf (stdout, ", increment: %d\n", mov);
		else if (conf->typeOfScale == TestH_RAND)
			fprintf (stdout, "\n");
		else if (conf->typeOfScale == TestH_POW)
			fprintf (stdout, ", exp base: %d\n", mov);
		fprintf (stdout, "CreateScalesConfig -- %s\n", 
			proc_TypeOfScale (conf->typeOfScale));
		fprintf (stdout, "\n [");
	}

	for (i=0, s=min; i < (int) conf->no; i++) {
		if (scl == TestH_POW)
			s = pow (mov, min + i);

		conf->scales[i] = s;
		if (TestHVerbosity > TestH_LOW && TestHPrintPlain == OFF) {
			fprintf (stdout, " %lld", s);
			if (i != (int) conf->no - 1)
				fprintf (stdout, ",");
		}

		if (scl == TestH_INC)
			s += mov;
	}
	if (TestHVerbosity > TestH_LOW && TestHPrintPlain == OFF)
		fprintf (stdout, "]\n");

	if (proc_CheckScalesConfig (conf) == ERR)
		io_PrintErr (ERR, "invalid parameters in"
			" proc_CreateScalesConfig");
	return conf;
}

/*
 * Attaches conf->no empty scales to pr. Returns NULL when memory runs out;
 * whatever was attached by then is removed by proc_DeleteScales.
 */
static proc_Scales* proc_AllocScales (
	proc_Process 		*pr,
	proc_ScalesConfig 	*conf)
{
	unsigned int i;
	proc_Scales *scales = (proc_Scales*) util_MemMalloc (sizeof (proc_Scales));
	if (scales == NULL)
		return NULL;
	scales->conf = conf;
	scales->scales = (proc_Points*) util_MemMalloc (conf->no * 
		sizeof (proc_Points));
	if (scales->scales == NULL) {
		util_MemFree (scales);
		return NULL;
	}
	for (i=0; i<conf->no; i++) {
		scales->scales[i].size = 0;
		scales->scales[i].scale = conf->scales[i];
		scales->scales[i].typeOfSignal = TestH_fGn;
		scales->scales[i].points = NULL;
		scales->scales[i].times = NULL;
	}
	pr->scales = scales;
	pr->scales_on = ON;
	return scales;
}

/*
 * Aggregates a process with time stamps: each scale is a window length in
 * the unit of pr->points->times, and each window with at least one point
 * gives the sum (agg == ON) or the mean (agg == OFF) of the points in it.
 * When memory runs out, pr is left without scales.
 */
static void proc_CreateScalesTimeAux (
	proc_Process 		*pr,
	proc_ScalesConfig 	*conf,
	int 				agg)
{
	int 			i, p, t, tfirst, tlast, tstep;
	long long int 	size;
	double 			ts, res = 0.0, *grown;
	int 			*scales_sam = NULL;
	double 			*scales_tot = NULL;
	proc_Scales 	*scales = NULL;

	scales = proc_AllocScales (pr, conf);
	scales_sam = (int*)    util_MemCalloc (conf->no, sizeof (int));
	scales_tot = (double*) util_MemCalloc (conf->no, sizeof (double));
	if (scales == NULL || scales_sam == NULL || scales_tot == NULL)
		goto failed;

	tfirst = floor (pr->points->times[0]);
	tlast  = ceil  (pr->points->times[pr->points->size-1]);
	for (i=0; i < (int) conf->no; i++) {
		tstep = conf->scales[i];
		p = 0;
		for (t=tfirst; ; t+=tstep) {
			if (t > tlast)
				break;
			for (;;) {
				if (p >= (int) pr->points->size)
					break;
				ts = pr->points->times[p];
				p++;
				if (ts > t + tstep)
					break;
				scales_tot[i] += pr->points->points[p-1];
				scales_sam[i]++;
			}
			p--;

			if (scales_sam[i] > 0) {
				size = scales->scales[i].size;
				if (agg == OFF)
					res = (double) scales_tot[i] / (double) scales_sam[i];
				else if (agg == ON)
					res = (double) scales_tot[i];
				grown = (double*) util_MemRealloc (
					scales->scales[i].points, (size+1) * sizeof (double));
				if (grown == NULL)
					goto failed;
				scales->scales[i].points = grown;
				scales->scales[i].points[size] = res;
				scales->scales[i].size++;
				scales_tot[i] = 0.0;
				scales_sam[i] = 0;
			}
		}
	}
	long int mem = proc_SizeOfProcess (pr)
				+ sizeof (scales_sam) * conf->no
				+ sizeof (scales_tot) * conf->no;
	util_MemWr (mem);
	util_MemFree (scales_tot);
	util_MemFree (scales_sam);
	return;

failed:
	util_MemFree (scales_tot);
	util_MemFree (scales_sam);
	proc_DeleteScales (pr);
}

/* Aggregates a process that has times: the points at a scale m are the means of
 * the points in consecutive windows of m units of time. */
void proc_CreateScalesTime (
	proc_Process 		*pr,
	proc_ScalesConfig 	*conf)
{
	if (pr == NULL)
		io_PrintErr (ERR, "invalid parameters in"
			" proc_CreateScalesTime");
	if (proc_CheckPoints (pr->points) == ERR ||
		pr->scales_on == ON || 
		pr->points->times == NULL)
		io_PrintErr (ERR, "invalid parameters for process %s in"
			" proc_CreateScalesTime", pr->name);
	if (proc_CheckScalesConfig (conf) == ERR)
		io_PrintErr (ERR, "invalid scale type for process %s in"
			" proc_CreateScalesTime", pr->name);

	proc_PrintHeader (pr);
	proc_PrintHeaderScales (conf);

	clock_t c;
	util_TimeIt (&c);

	proc_CreateScalesTimeAux (pr, conf, OFF);

	util_TimeWr (&c);
}

/* Aggregates a process: the points at scale m are the means of consecutive
 * blocks of m points. The last block may be shorter. */
void proc_CreateScales (
	proc_Process *pr,
	proc_ScalesConfig *conf)
{
	if (pr == NULL)
		io_PrintErr (ERR, "invalid parameters in"
			" proc_CreateScales");
	if (proc_CheckPoints (pr->points) == ERR ||
		pr->scales_on == ON)
		io_PrintErr (ERR, "invalid parameters for process %s in"
			" proc_CreateScales", pr->name);
	if (proc_CheckScalesConfig (conf) == ERR)
		io_PrintErr (ERR, "invalid scale type for process %s in"
			" proc_CreateScales", pr->name);

	proc_PrintHeader (pr);
	proc_PrintHeaderScales (conf);

	clock_t c;
	util_TimeIt (&c);

	int i, p, complete = 0;
	long long int size;
	double res;
	int *scales_sam = NULL;
	double *scales_tot = NULL;
	proc_Scales *scales = NULL;

	scales = proc_AllocScales (pr, conf);
	scales_sam = (int*)    util_MemCalloc (conf->no, sizeof (int));
	scales_tot = (double*) util_MemCalloc (conf->no, sizeof (double));
	if (scales == NULL || scales_sam == NULL || scales_tot == NULL)
		goto done;

	for (i=0; i < (int) conf->no; i++) {
		size = (int) ceil ((double) pr->points->size / conf->scales[i]);
		scales->scales[i].points = (double*) util_MemCalloc (size, 
			sizeof (double));
		if (scales->scales[i].points == NULL)
			goto done;
	}

	for (p=0; p < (int) pr->points->size; p++) {
		for (i=0; i < (int) conf->no; i++) {
			scales_tot[i] += pr->points->points[p];
			scales_sam[i]++;
			if (scales_sam[i] == conf->scales[i] || 
				p == (int) pr->points->size - 1) {
				
				size = scales->scales[i].size;
				res = (double) scales_tot[i] / (double) scales_sam[i];
				scales->scales[i].points[size] = res;
				scales->scales[i].size++;
				scales_tot[i] = 0.0;
				scales_sam[i] = 0;
			}
		}
	}
	complete = 1;
	util_MemWr ((long) (proc_SizeOfProcess (pr)
				+ sizeof (scales_sam) * conf->no
				+ sizeof (scales_tot) * conf->no));

done:
	if (!complete)
		proc_DeleteScales (pr);
	util_MemFree (scales_tot);
	util_MemFree (scales_sam);
	util_TimeWr (&c);
}

/* Replaces the points of a process that has times by their sums over windows of m
 * units of time, and drops the times. For packet sizes, this gives the traffic
 * per window. */
void proc_Aggregate (
	proc_Process *pr,
	int 		 m)
{
	if (pr == NULL || m <= 0)
		io_PrintErr (ERR, "invalid parameters in"
			" proc_CreateScales");
	if (proc_CheckPoints (pr->points) == ERR ||
		pr->scales_on == ON)
		io_PrintErr (ERR, "invalid parameters for process %s in"
			" proc_CreateScales", pr->name);

	clock_t c;
	util_TimeIt (&c);

	int scale = pr->points->scale;
	tosig sig = pr->points->typeOfSignal;
	verb bak = TestHVerbosity;
	
	TestHVerbosity = TestH_NONE;
	proc_ScalesConfig *conf = proc_CreateScalesConfig (TestH_INC, m, m, 1);
	TestHVerbosity = bak;
	if (conf == NULL)
		return;
	proc_CreateScalesTimeAux (pr, conf, ON);

	/* out of memory leaves the process as it was */
	if (pr->scales_on == ON) {
		proc_Points *agg = proc_CreatePoints (pr->scales->scales[0].points,
			NULL, pr->scales->scales[0].size, scale, sig);
		if (agg != NULL) {
			proc_DeletePoints (pr->points);
			util_MemFree (pr->points);
			pr->points = agg;
		}
		proc_DeleteScales (pr);
	}
	util_MemFree (conf->scales);
	util_MemFree (conf);

	util_TimeWr (&c);
}

/* Gives the points mean 0 and standard deviation 1, and marks them as noise. */
void proc_Normalize (
	proc_Process *pr)
{
	if (pr == NULL || proc_CheckPoints (pr->points) == ERR)
		io_PrintErr (ERR, "invalid proc_Process structure in"
			" proc_NormalizeProcess");
	proc_Points *pts = pr->points;
	stat_Mean (pts);
	stat_StdDeviation (pts);
	int p;
	for (p=0; p < (int) pts->size; p++) {
		pts->points[p] = (pts->points[p] - pts->mean) 
			/ pts->stdDev;
	}
	pr->points->typeOfSignal = TestH_fGn;
}

/* Replaces a path (fBm) by its increments (fGn). The first point stays, as if the
 * path started at 0. */
void proc_FractionalGaussianNoise (
	proc_Process *pr)
{
	if (pr == NULL || proc_CheckPoints (pr->points) == ERR || 
		pr->points->typeOfSignal != TestH_fBm)
		io_PrintErr (ERR, "invalid proc_Process structure in"
			" proc_FractionalGaussianNoise");
	proc_Points *pts = pr->points;
	int p;
	for (p=pts->size-1; p>0; p--)
		pts->points[p] -= pts->points[p - 1];
	pts->typeOfSignal = TestH_fGn;
}

/* Replaces noise (fGn) by its partial sums (fBm). */
void proc_FractionalBrownianMotion (
	proc_Process *pr)
{
	if (pr == NULL || proc_CheckPoints (pr->points) == ERR || 
		pr->points->typeOfSignal != TestH_fGn)
		io_PrintErr (ERR, "invalid proc_Process structure in"
			" proc_FractionalBrownianMotion");
	proc_Points *pts = pr->points;
	int p;
	for (p=1; p < (int) pts->size; p++)
		pts->points[p] += pts->points[p - 1];
	pts->typeOfSignal = TestH_fBm;
}

void proc_DeleteProcess ( 
	proc_Process *pr)
{
	/* frees everything proc_CreateProcess and proc_CreateScales allocated,
	 * except the proc_ScalesConfig, which the caller owns and may share */
	if (pr != NULL) {
		proc_DeletePoints (pr->points);
		util_MemFree (pr->points);
		proc_DeleteScales (pr);
		util_MemFree (pr->name);
		util_MemFree (pr);
	}
}

/* Removes the scales, so that proc_CreateScales can run again. */
void proc_DeleteScales ( 
	proc_Process *pr)
{
	if (pr != NULL &&
		pr->scales_on == ON && pr->scales != NULL) {
		if (pr->scales->conf != NULL) {
			int s;
			for (s=0; s < (int) pr->scales->conf->no; s++)
				proc_DeletePoints (&pr->scales->scales[s]);
		}
		util_MemFree (pr->scales->scales);
		util_MemFree (pr->scales);
		pr->scales_on = OFF;
		pr->scales = NULL;
	}
}

/* Frees the arrays of pt, but not pt itself. */
void proc_DeletePoints (
	proc_Points *pt)
{
	if (pt != NULL) {
		if (pt->points != NULL)
			util_MemFree (pt->points);
		if (pt->times != NULL)
			util_MemFree (pt->times);
		pt = NULL;
	}
}

/* The proc_CheckXxx functions return OK for a structure that the estimators can
 * use, and ERR otherwise. This one needs scales. */
int proc_CheckProcess ( 
	proc_Process *pr)
{
	if (proc_CheckPoints (pr->points) == ERR)
		return ERR;
	if (proc_CheckScales (pr->scales) == ERR)
		return ERR;
	return OK;
}

int proc_CheckScalesConfig (
	proc_ScalesConfig *conf)
{
	if (conf == NULL)
		return ERR;
	if (conf->typeOfScale != TestH_INC && conf->typeOfScale != TestH_POW &&
		conf->typeOfScale != TestH_RAND)
		return ERR;
	if (conf->min <= 0 || conf->max <= 0 || conf->min > conf->max || 
		conf->mov <= 0)
		return ERR;
	int i;
	for (i=0; i < (int) conf->no; i++)
		if (conf->scales[i] < 1)
			return ERR;
	if (conf->typeOfScale == TestH_INC &&
		(conf->max - conf->min) / conf->mov + 1 < 1)
		return ERR;
	if (conf->typeOfScale == TestH_POW &&
		(conf->max - conf->min + 1 < 2 || conf->min < 1 || conf->mov < 2))
		return ERR;


	return OK;
}

int proc_CheckScales ( 
	proc_Scales *sl)
{
	if (sl == NULL || sl->scales == NULL)
		return ERR;
	if (proc_CheckScalesConfig (sl->conf) == ERR)
		return ERR;
	int s;
	for (s=0; s < (int) sl->conf->no; s++)
		if (proc_CheckPoints (&sl->scales[s]) == ERR)
			return ERR;
	return OK;
}

int proc_CheckPoints (
	proc_Points *pt)
{
	if (pt == NULL)
		return ERR;
	if (pt->points == NULL ||
		pt->size <= 0 || pt->scale <= 0 ||
		(pt->typeOfSignal != TestH_fGn && pt->typeOfSignal != TestH_fBm))
		return ERR;
	return OK;
}

/* Printing. All of it goes to the standard output and depends on the verbosity
 * flags of io.h. This one shows the fields of the structures. */
void proc_PrintProcessStruct (
	proc_Process *pr)
{
	proc_PrintHeader (pr);
	if (TestHVerbosity > TestH_LOW && TestHPrintPlain == OFF) {
		fprintf (stdout, "\n proc_Process ");
		TESTH_printVar (pr);
		if (pr == NULL)
			fprintf (stdout, " = NULL\n");
		else {
			fprintf (stdout, " {\n");
			fprintf (stdout, " \tname = \"%s\"\n", pr->name);
			if (pr->points == NULL) 
				fprintf (stdout, " \tproc_Points *points = NULL\n");
			else {
				fprintf (stdout, " \tproc_Points points {\n");
				if (pr->points->points == NULL)
					fprintf (stdout, " \t\tdouble *points = NULL\n");
				else
					fprintf (stdout, " \t\tdouble *points != NULL\n");
				if (pr->points->times == NULL)
					fprintf (stdout, " \t\tdouble *times = NULL\n");
				else
					fprintf (stdout, " \t\tdouble *times != NULL\n");
				if (pr->points->size <= 0)
					fprintf (stdout, " \t\tint size = undefined\n");
				else
					fprintf (stdout, " \t\tint size = %lld\n", 
						pr->points->size);
				if (pr->points->scale <= 0)
					fprintf (stdout, " \t\tint scale = undefined\n");
				else
					fprintf (stdout, " \t\tint scale = %d\n", 
						pr->points->scale);
				if (pr->points->typeOfSignal != TestH_fGn && 
					pr->points->typeOfSignal != TestH_fBm)
					fprintf (stdout, " \t\ttosig typeOfSignal = undefined\n");
				else if (pr->points->typeOfSignal == TestH_fGn)
					fprintf (stdout, " \t\ttosig typeOfSignal = TestH_fGn\n");
				else if (pr->points->typeOfSignal == TestH_fBm)
					fprintf (stdout, " \t\ttosig typeOfSignal = TestH_fBm\n");
				fprintf (stdout, " \t}\n");
			}
			if (pr->scales == NULL) 
				fprintf (stdout, " \tproc_Scales *scales = NULL\n");
			else {
				fprintf (stdout, " \tproc_Scales scales {\n");

				if (pr->scales->scales == NULL)
					fprintf (stdout, " \t\tproc_Points *scales = NULL\n");
				else
					fprintf (stdout, " \t\tproc_Points *scales != NULL\n");
				if (pr->scales->conf == NULL)
					fprintf (stdout, " \t\tproc_ScalesConfig *conf = NULL\n");
				else {
					fprintf (stdout, " \t\tproc_ScalesConfig *conf {\n");

					fprintf (stdout, "\t\t\ttos typeOfScale = %s\n", 
						proc_TypeOfScale (pr->scales->conf->typeOfScale));
					if (pr->scales->conf->scales == NULL)
						fprintf (stdout, " \t\t\tint *scales = NULL\n");
					else
						fprintf (stdout, " \t\t\tint *scales != NULL\n");
					if (pr->scales->conf->no <= 0)
						fprintf (stdout, " \t\t\tint no = undefined\n");
					else
						fprintf (stdout, " \t\t\tint no = %d\n", 
							pr->scales->conf->no);
					if (pr->scales->conf->min <= 0)
						fprintf (stdout, " \t\t\tint min = undefined\n");
					else
						fprintf (stdout, " \t\t\tint min = %d\n", 
							pr->scales->conf->min);
					if (pr->scales->conf->max <= 0)
						fprintf (stdout, " \t\t\tint max = undefined\n");
					else
						fprintf (stdout, " \t\t\tint max = %d\n", 
							pr->scales->conf->max);
					if (pr->scales->conf->mov <= 0)
						fprintf (stdout, " \t\t\tint mov = undefined\n");
					else
						fprintf (stdout, " \t\t\tint mov = %d\n", 
							pr->scales->conf->mov);
					fprintf (stdout, " \t\t}\n");
				}
				fprintf (stdout, " \t}\n");
			}
			fprintf (stdout, " }\n");
		}
		fprintf (stdout, "\n");
	}
}

/* Name, size and type of the process, and its scales if it has them. */
void proc_PrintHeader (
	proc_Process *pr)
{
	if (TestHVerbosity > TestH_NONE &&
		TestHPrintPlain == OFF && TestHPrintHeader == ON) {
		if (pr == NULL || proc_CheckPoints (pr->points) == ERR)
			return;

		io_PrintSep ();        
		fprintf (stdout, "PROCESS: %s\n - %lld points",
			pr->name, pr->points->size);
		if (pr->points->typeOfSignal == TestH_fGn)
			fprintf (stdout, ", fGn\n");
		else if (pr->points->typeOfSignal == TestH_fBm)
			fprintf (stdout, ", fBm\n");
		else
			fprintf (stdout, "\n");
		if (pr->scales_on == ON)
			proc_PrintHeaderScales (pr->scales->conf);
	}
}

/* The header and the number of points at each scale. */
void proc_PrintProcess (
	proc_Process *pr)
{
	proc_PrintHeader (pr);
	if (TestHVerbosity > TestH_NONE && pr->scales_on == ON) {
		int s;
		fprintf (stdout, "\n");
		if (TestHPrintPlain == OFF)
			fprintf (stdout, "\t scale\t\t points\n");
		for (s=0; s < (int) pr->scales->conf->no; s++) {
			fprintf (stdout, " %12d\t%15lld\n",
				pr->scales->scales[s].scale, pr->scales->scales[s].size);
		}
		fprintf (stdout, "\n");
	}
}

/* The points at every scale, one column per scale. */
void proc_PrintScales (
	proc_Process *pr)
{
	proc_PrintHeader (pr);
	if (TestHVerbosity > TestH_NONE) {
		proc_Scales *scales = pr->scales;
		if (proc_CheckScales (scales) == ERR)
			return;
		proc_ScalesConfig *conf = scales->conf;
		if (proc_CheckScalesConfig (conf) == ERR)
			return;

		int p, s;
		fprintf (stdout, "\n");
		if (TestHPrintPlain == OFF) {
			for (s=0; s < (int) conf->no; s++)
				fprintf (stdout, "%12d    ", conf->scales[s]);
			fprintf (stdout, "\n");
			for (s=0; s < (int) conf->no; s++)
				fprintf (stdout, "%12lld    ", scales->scales[s].size);
			fprintf (stdout, "\n");
		}
		for (p=0; p < (int) scales->scales[0].size; p++) {
			fprintf (stdout, " ");
			for (s=0; s < (int) scales->conf->no; s++)
				if (p < (int) scales->scales[s].size)
					fprintf (stdout, "%15.8lf ", scales->scales[s].points[p]);
			fprintf (stdout, "\n");
		}
		fprintf (stdout, "\n");
	}
}

/* The points, one per line, with their times if they have them. */
void proc_PrintPoints (
	proc_Points *pt)
{
	if (TestHVerbosity > TestH_NONE) {
		if (proc_CheckPoints (pt) == ERR)
			return;
		int p;
		fprintf (stdout, "\n");
		if (TestHPrintPlain == OFF) {
			fprintf (stdout, "\tindex");
			if (pt->times != NULL) {
				fprintf (stdout, "\t\t   times\t     points\n");
			} else
				fprintf (stdout, "\t\t points\n");
		}
		for (p=0; p < (int) pt->size; p++) {
			fprintf (stdout, "  %10d", p+1);
			if (pt->times != NULL)
				fprintf (stdout, " %20.4lf", pt->times[p]);
			fprintf (stdout, " %20.6lf\n", pt->points[p]);

		}
		fprintf (stdout, "\n");
	}
}

/* The type, range and list of the scales. */
void proc_PrintHeaderScales (
	proc_ScalesConfig *conf)
{
	if (TestHVerbosity > TestH_NONE && TestHPrintPlain == OFF) {
		fprintf (stdout, "TypeOfScale: %s\n", 
			proc_TypeOfScale (conf->typeOfScale));
		fprintf (stdout, " - %d scales, min: %d, max: %d", 
			conf->no, conf->min, conf->max);
		if (conf->typeOfScale == TestH_INC)
			fprintf (stdout, ", increment: %d\n", conf->mov);
		else if (conf->typeOfScale == TestH_RAND)
			fprintf (stdout, "\n");
		else if (conf->typeOfScale == TestH_POW)
			fprintf (stdout, ", exp base: %d\n", conf->mov);
		int i;
		fprintf (stdout, "\n [");
		for (i=0; i < (int) conf->no; i++) {
			fprintf (stdout, " %d", conf->scales[i]);
			if (i != (int) conf->no - 1)
				fprintf (stdout, ",");
		}
		fprintf (stdout, "]\n\n");
	}
}

/* Name of a type of scale. */
static char* proc_TypeOfScale (
	tos scl)
{
	if (scl == TestH_INC)
		return "TestH_INC"; //  - incremental scaling";
	else if (scl == TestH_RAND)
		return "TestH_RAND"; // - random scaling";
	else if (scl == TestH_POW)
		return "TestH_POW"; // - power scaling";
	else
		return "undefined";
}

/* Bytes taken by the points of the process and of its scales. */
long int proc_SizeOfProcess (
	proc_Process *pr)
{
	long int sum = 0;
	if (pr != NULL) {
		if (pr->points != NULL) {
			sum += sizeof (pr->points->points) * 
				pr->points->size;
			if (pr->points->times != NULL)
				sum += sizeof (pr->points->times) * 
					pr->points->size;
		}
		if (pr->scales != NULL && pr->scales->conf != NULL) {
			int s;
			for (s=0; s < (int) pr->scales->conf->no; s++)
				sum += sizeof (pr->scales->scales[s].points) * 
					pr->scales->scales[s].size;
		}
	}
	return sum;
}
