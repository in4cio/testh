/*
 * The points and the coefficient of determination of a log-log fit.
 */
#include "loglog.h"

#include <math.h>
#include <stdlib.h>

void loglog_Fill (th_loglog *ll, const double *x, const double *y,
	const double *weight, size_t n, size_t lo, size_t hi, double slope,
	double intercept)
{
	size_t i, k = 0;
	double sw = 0.0, mean = 0.0, res = 0.0, tot = 0.0;

	if (ll == NULL || n == 0)
		return;
	double *px = malloc (n * sizeof (double));
	double *py = malloc (n * sizeof (double));
	double *pw = malloc (n * sizeof (double));
	if (px == NULL || py == NULL || pw == NULL) {
		free (px); free (py); free (pw);
		return;
	}
	for (i=0; i<n; i++) {
		double w = weight ? weight[i] : i >= lo && i < hi ? 1.0 : 0.0;
		if (w == 0.0 && !isfinite (y[i]))
			continue;
		px[k] = x[i];
		py[k] = y[i];
		pw[k++] = w;
		if (w != 0.0) {
			sw += w;
			mean += w * y[i];
		}
	}
	mean /= sw;

	/* R^2 = 1 - SS_res / SS_tot over the points in the fit, weighted */
	for (i=0; i<k; i++)
		if (pw[i] != 0.0) {
			double r = py[i] - (intercept + slope * px[i]);
			double d = py[i] - mean;
			res += pw[i] * r * r;
			tot += pw[i] * d * d;
		}
	ll->n = k;
	ll->x = px;
	ll->y = py;
	ll->weight = pw;
	ll->slope = slope;
	ll->intercept = intercept;
	ll->r2 = tot > 0.0 ? 1.0 - res / tot : NAN;
}

void th_loglog_free (th_loglog *ll)
{
	if (ll == NULL)
		return;
	free (ll->x);
	free (ll->y);
	free (ll->weight);
	ll->n = 0;
	ll->x = ll->y = ll->weight = NULL;
	ll->slope = ll->intercept = ll->r2 = NAN;
}
