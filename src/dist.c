/*
 * Probability distributions: densities (PDF), distribution functions (CDF)
 * and random values (Inv, by inversion of the CDF, and the two normal
 * generators).
 */
#include "normal.h"
#include "stat.h"
#include "dist.h"
#include "rng.h"
#include "stat.h"
#include "util.h"
#include "io.h"

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <float.h>
#include <limits.h>

/* OK if d is one of the distributions of dist.h, ERR otherwise. */
int dist_CheckDist (
	dist d)
{
	int i, f;
	for (i=TestH_Gauss, f=0; i<=TestH_Exp; i++) {
		if (d == i) {
			f = 1;
			break;
		}
	}
	if (!f)
		return ERR;
	return OK;
}

/* Density of d at x, with standard parameters: uniform on (0, 1), normal with
 * mean 0 and variance 1, Pareto with minimum 1 and shape 1, exponential with
 * rate 1. dist_CDFProb uses the same ones. */
double dist_PDFProb (
	dist 	d,
	double 	x)
{
	switch (d) {
		case TestH_Unif:
			return dist_UnifPDF (0.0, 1.0);
			break;
		case TestH_Gauss:
			return dist_GaussPDF (x, 0.0, 1.0);
			break;
		case TestH_Pareto:
			return dist_ParetoPDF (x, 1.0, 1.0);
			break;
		case TestH_Exp:
			return dist_ExponentialPDF (x, 1.0);
			break;
		default:
			return 0.0;
			break;
	}
}

/* Distribution function of d at x. */
double dist_CDFProb (
	dist 	d,
	double 	x)
{
	switch (d) {
		case TestH_Unif:
			return dist_UnifCDF (x, 0.0, 1.0);
			break;
		case TestH_Gauss:
			return dist_GaussCDF (x, 0.0, 1.0);
			break;
		case TestH_Pareto:
			return dist_ParetoCDF (x, 1.0, 1.0);
			break;
		case TestH_Exp:
			return dist_ExponentialCDF (x, 1.0);
			break;
		default:
			return 0.0;
			break;
	}
}

/* Uniform on (a, b); the density is the same everywhere inside. */
double dist_UnifPDF (
	double a,
	double b)
{
	return 1.0 / (b - a);
}

/* Normal with mean mu and standard deviation sigma. */
double dist_GaussPDF (
	double x,
	double mu,
	double sigma)
{
	double y = 1 / (sigma*sqrt (2*PI)) * 
		pow (NEPER, -((x-mu)*(x-mu)) / (2*sigma*sigma));
	return y;
}

/* Pareto with minimum xm and shape alpha. */
double dist_ParetoPDF (
	double x,
	double xm,
	double alpha)
{
	if (x < xm)
		return 0.0;
	return (alpha*pow (xm, alpha)) / pow (x, alpha+1);
}

/* Exponential with rate lambda. */
double dist_ExponentialPDF (
	double x,
	double lambda)
{
	if (x < 0.0)
		return 0.0;
	return lambda * pow (NEPER, -lambda*x);
}

/* The distribution functions, with the same parameters as the densities. */
double dist_UnifCDF (
	double x,
	double a,
	double b)
{
	if (x < a)
		return a;
	else if (x > b)
		return b;
	return (x - a) / (b - a);
}
double dist_GaussCDF (
	double x,
	double mu,
	double sigma)
{
	return (1 + erf ((x - mu) / sqrt (2*sigma*sigma))) / 2;
}
double dist_ParetoCDF (
	double x,
	double xm,
	double alpha)
{
	if (x < 1.0)
		return 0.0;
	return 1.0 - (pow (xm, alpha) / pow (x, alpha));  
}
double dist_ExponentialCDF (
	double x,
	double lambda)
{
	if (x < 0.0)
		return 0.0;
	return 1.0 - pow (NEPER, -lambda*x); 
}

/* A random value uniform on [a, b). */
double dist_UnifInv (
	double a,
	double b)
{
	return (b - a) 
		* rng_Uniform () 
		+ a;
}

/* Normal values from the generator state s (Box and Muller, 1958). Each pair of
 * uniform values gives two normal ones; the second waits in the cache c. */
double normal_BoxMuller (normal_Cache *c, uint64_t s[4])
{
	c->on = !c->on;
	if (c->on) {
		c->u1 = rng_UniformFrom (s);
		c->u2 = rng_UniformFrom (s);
	}
	return c->on
		? sqrt (-2.0 * log (c->u1)) * sin (2.0 * PI * c->u2)
		: sqrt (-2.0 * log (c->u1)) * cos (2.0 * PI * c->u2);
}

/* The same with the polar method of Marsaglia, which needs no trigonometric
 * functions but rejects about a fifth of the pairs. */
double normal_Polar (normal_Cache *c, uint64_t s[4])
{
	c->on = !c->on;
	if (c->on) {
		do {
			c->u1 = 2 * rng_UniformFrom (s) - 1;
			c->u2 = 2 * rng_UniformFrom (s) - 1;
			c->w = c->u1 * c->u1 + c->u2 * c->u2;
		} while (c->w >= 1.0 || c->w == 0.0);
	}
	return c->on
		? c->u1 * sqrt (-2 * log (c->w) / c->w)
		: c->u2 * sqrt (-2 * log (c->w) / c->w);
}

/* The two methods on the global generator of rng.h. A new seed discards the
 * value left in the cache, so a seed always gives the same sequence. */
double dist_GaussBoxMuller (void)
{
	static normal_Cache c;
	static unsigned long gen = 0;
	uint64_t *s = rng_GlobalState ();
	if (gen != rng_SeedGeneration ()) {
		gen = rng_SeedGeneration ();
		c.on = 0;
	}
	return normal_BoxMuller (&c, s);
}

double dist_GaussPolar (void)
{
	static normal_Cache c;
	static unsigned long gen = 0;
	uint64_t *s = rng_GlobalState ();
	if (gen != rng_SeedGeneration ()) {
		gen = rng_SeedGeneration ();
		c.on = 0;
	}
	return normal_Polar (&c, s);
}

/* A random Pareto value with minimum xm and shape alpha. */
double dist_ParetoInv (
	double xm,
	double alpha)
{
	return xm / pow (1.0 - rng_Uniform (), 1.0 / alpha);
}

/* A random exponential value with rate lambda. */
double dist_ExponentialInv (
	double lambda)
{
	return -log (1 - rng_Uniform ()) / lambda;
}

/* The empirical distribution function of a sorted sample of the size of pt:
 * 1/n, 2/n, ..., 1. The caller frees it; NULL when memory runs out. */
double* dist_CDFIncremental (
	proc_Points *pt)
{
	if (pt == NULL ||
		proc_CheckPoints (pt) == ERR)
		io_PrintErr (ERR, "invalid parameters in"
			" dist_CDF");
	int p;
	double *y = (double*) util_MemMalloc (pt->size * sizeof (double));
	if (y == NULL)
		return NULL;
	for (p=0; p < (int) pt->size; p++)
		y[p] = (double) (p + 1) / pt->size;
	return y;
}

/* Histogram of pt with b buckets of equal width. Writes the bucket centres to x
 * and half the width to *buck, and adds the points to y, which must hold zeros:
 * with pdf == ON, y[j] is the number of points in bucket j; otherwise it is the
 * proportion of points in the buckets up to and including j. */
void dist_Buckets (
	proc_Points *pt,
	int 		b,
	double 		*x,
	double 		*y,
	double 		*buck,
	int 		pdf)
{
	if (pt == NULL || b <= 0 || x == NULL || y == NULL ||
		proc_CheckPoints (pt) == ERR)
		io_PrintErr (ERR, "invalid parameters in"
			" dist_CDFBuckets");
	int p, j;
	double min, max;

	min = DBL_MAX;
	max = -DBL_MAX;
	for (p=0; p < (int) pt->size; p++) {
		if (pt->points[p] < min)
			min = pt->points[p];
		if (pt->points[p] > max)
			max = pt->points[p];
	}
	
	*buck = (max - min) / b;
	x[0] = min + *buck / 2;

	for (j=1; j<b; j++)
		x[j] = x[j-1] + *buck;
	*buck /= 2;

	for (p=0; p < (int) pt->size; p++)
		for (j=0; j<b; j++)
			if (pt->points[p] < x[j] + *buck) {
				y[j] += 1.0;
				if (pdf == ON)
					break;
			}
	if (pdf != ON)
		for (j=0; j<b; j++)
			y[j] /= pt->size;
}

/* F statistic of a regression with one variable on pt points, from its R^2; at
 * the highest verbosity it is also printed. */
double dist_F (
	double Rsq,
	int    pt)
{
	double F = Rsq / ((1.0 - Rsq) / (double) (pt - 2));
	if (TestHVerbosity > TestH_MEDIUM && TestHPrintPlain == OFF)
		fprintf (stdout, "   F: %.2lf / (%.2lf / %d)  \t= %.6lf\n\n", 
			Rsq, 1 - Rsq, pt - 2, F);
	return F;
}
