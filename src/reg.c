/*
 * Least-squares lines and their coefficient of determination. Beware of the
 * fields of reg_Linear: reg_LeastSquareMeans returns the slope in m and the
 * intercept in b, and reg_LeastSquareMeansLimited the other way round.
 */
#include "io.h"
#include "util.h"
#include "reg.h"

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* The value at x of a line from reg_LeastSquareMeans. */
double reg_LinearModel (
	reg_Linear 	*l,
	double 		x)
{
	if (l == NULL)
		io_PrintErr (ERR, "invalid reg_Linear pointer (NULL) in"
			" reg_LinearModel");
	// y = mx + b
	return l->m * x + l->b;
}

/* R^2 of the least-squares line of y on x, 1 - (residual sum of squares) /
 * (total sum of squares); at the highest verbosity it is also printed. NAN
 * when memory runs out. */
double reg_CoefficientOfDetermination (
	double 	*y,
	double 	*x,
	int 	n)
{
	if (n <= 0 || x == NULL || y == NULL)
		io_PrintErr (ERR, "invalid parameters in"
			" reg_CoefficientOfDetermination");

	int i;
	double aux, y_mean, y_tot, SSres, SStot;

	y_tot = SSres = SStot = 0.0;
	reg_Linear *linear = reg_LeastSquareMeans (y, x, n, OFF);
	if (linear == NULL)
		return NAN;

	for (i=0; i<n; i++) {
		y_tot += y[i]; 
	}
	y_mean = y_tot / n;
	for (i=0; i<n; i++) {
		SStot += (y[i] - y_mean) * (y[i] - y_mean);
		aux = y[i] - reg_LinearModel (linear, x[i]);
		SSres += aux * aux;
	}
	util_MemFree (linear);
	double Rsquared = 1.0 - (SSres / SStot);
	if (TestHVerbosity > TestH_MEDIUM && TestHPrintPlain == OFF)
		fprintf (stdout, " R^2: 1.0 - (%.2lf / %.2lf)\t= %.6lf\n",
			SSres, SStot, Rsquared);
	return Rsquared;
}

/* Least-squares line of y on x, with the slope in m and the intercept in b.
 * The caller frees it; NULL when memory runs out. */
reg_Linear* reg_LeastSquareMeans (
	double 	*y,
	double 	*x,
	int 	n,
	int 	print)
{
	if (n <= 0 || x == NULL || y == NULL)
		io_PrintErr (ERR, "invalid parameters in"
			" reg_LeastSquareMethod");
	
	int i;
	double sx, sxx, sy, sxy;
	
	sx = sxx = sy = sxy = 0.0;

	for (i=0; i<n; i++) {
		sx  += x[i];	
		sxx += x[i] * x[i];
		sy  += y[i];
		sxy += x[i] * y[i];
	}

	sx 	/= (double) n;
	sxx /= (double) n;
	sy 	/= (double) n;
	sxy	/= (double) n;

	reg_Linear *r = (reg_Linear*) util_MemMalloc (sizeof (reg_Linear));
	if (r == NULL)
		return NULL;

	r->m = (sxy - sx * sy) / (sxx - sx * sx);
	r->b = sy - r->m * sx;

	if (TestHVerbosity > TestH_MEDIUM && TestHPrintPlain == OFF && print == ON)
		fprintf (stdout, "\n LSM: y = %.2lf * x + %.2lf\n", r->m, r->b);
	return r;
}

/* Least-squares line of y on x over the points low to top - 1. The slope is in
 * b and the intercept in m. */
reg_Linear reg_LeastSquareMeansLimited (
	double 	*x,
	double 	*y,
	int     low,
	int 	top,
	int 	print
	)
{

    reg_Linear r;

	int i;
	double sx, sxx, sy, sxy;
	double xb, yb;

	sx = sxx = sy = sxy = 0.0;
	xb = yb = 0.0;

	for (i=low; i<top; i++) {
        xb +=x[i];
        yb +=y[i];
	}

	xb = xb / (top-low);
    yb = yb / (top-low);

	for (i=low; i<top; i++) {
		sx  += pow(x[i]-xb,2);
		sy  += pow(y[i]-yb,2);
		sxy += (x[i]-xb)*(y[i]-yb);
	}

	r.b = sxy / sx;
	r.m = yb - ((r.b) * xb);

	if (TestHVerbosity > TestH_MEDIUM && TestHPrintPlain == OFF && print == ON)
		fprintf (stdout, "\n LSM: y = %.2lf * x + %.2lf\n", r.m, r.b);
	return r;
}
