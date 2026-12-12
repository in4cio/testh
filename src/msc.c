/*
 * Multiscale conditional (MSC) generator of fractional Gaussian noise.
 *
 * Each value X_t is drawn from the conditional distribution of exact fGn
 * given a small set of linear summaries of the past, each the sum of X
 * over an interval [t - a, t - b):
 *
 *   - the last q values, intervals [t - l, t - l + 1), l = 1..q;
 *   - geometrically growing blocks [t - 2b, t - b), b = q, 2q, 4q, ...,
 *     while 2b <= t and b < window (only complete blocks).
 *
 * The covariance of two interval sums follows from the fBm covariance,
 *   Cov(S[a1,b1), S[a2,b2)) = (V(b1-a2) + V(a1-b2) - V(b1-b2) - V(a1-a2)) / 2,
 * with V(x) = |x|^{2H}, so the conditional mean weights and the conditional
 * variance are the solution of a (q + J) x (q + J) linear system, J about
 * log2(t / q). The weights depend only on the interval offsets, so they are
 * recomputed only when the offsets change: during the first q steps and
 * when t reaches 2^j q, so about q + log2(n / q) times in all. The cost is
 * O(n (q + J)) plus O((q + J)^4) for the solves. Sums over intervals come
 * from a running prefix sum. The output is Gaussian, has unit variance and
 * reproduces the fGn covariance between X_t and every summary exactly.
 */
#include "msc.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "dist.h"

#define MSC_MAXF 96

static double msc_V (double x, double h2)
{
	return x == 0.0 ? 0.0 : pow (fabs (x), h2);
}

/* covariance of the sums over [a1, b1) and [a2, b2) (offsets relative to t) */
static double msc_Cov (double a1, double b1, double a2, double b2, double h2)
{
	return 0.5 * (msc_V (b1 - a2, h2) + msc_V (a1 - b2, h2)
		- msc_V (b1 - b2, h2) - msc_V (a1 - a2, h2));
}

/* Solve G w = g (G symmetric positive definite, k x k) by Cholesky, in
 * place. Returns 0, or -1 if G is not numerically positive definite. */
static int msc_Solve (double *G, double *g, int k)
{
	int i, j, l;
	for (j=0; j<k; j++) {
		double s = G[j * k + j];
		for (l=0; l<j; l++)
			s -= G[j * k + l] * G[j * k + l];
		if (!(s > 1e-14))
			return -1;
		G[j * k + j] = sqrt (s);
		for (i=j+1; i<k; i++) {
			double r = G[i * k + j];
			for (l=0; l<j; l++)
				r -= G[i * k + l] * G[j * k + l];
			G[i * k + j] = r / G[j * k + j];
		}
	}
	for (i=0; i<k; i++) {
		double s = g[i];
		for (l=0; l<i; l++)
			s -= G[i * k + l] * g[l];
		g[i] = s / G[i * k + i];
	}
	for (i=k-1; i>=0; i--) {
		double s = g[i];
		for (l=i+1; l<k; l++)
			s -= G[l * k + i] * g[l];
		g[i] = s / G[i * k + i];
	}
	return 0;
}

int msc_Generate (double h, size_t n, int q, size_t window, double *out)
{
	const double h2 = 2.0 * h;
	double *S = malloc ((n + 1) * sizeof (double));
	double G[MSC_MAXF * MSC_MAXF], g[MSC_MAXF], w[MSC_MAXF], scale[MSC_MAXF];
	size_t lo[MSC_MAXF], hi[MSC_MAXF], plo[MSC_MAXF], phi[MSC_MAXF];
	int k = 0, pk = -1, ku = 0, i, j;
	double sd = 1.0;
	size_t t;

	if (S == NULL)
		return MSC_NOMEM;
	if (q < 1)
		q = 1;
	if (window == 0)
		window = n;
	S[0] = 0.0;

	for (t=0; t<n; t++) {
		/* interval offsets [t - lo, t - hi) of the summaries */
		size_t b;
		k = 0;
		for (b=1; b<=(size_t) q && b<=t; b++, k++) {
			lo[k] = b;
			hi[k] = b - 1;
		}
		for (b=(size_t) q; 2 * b<=t && b<window && k<MSC_MAXF; b*=2, k++) {
			lo[k] = 2 * b;
			hi[k] = b;
		}

		/* recompute the weights only when the offsets change */
		if (k != pk || memcmp (lo, plo, k * sizeof (size_t)) != 0 ||
			memcmp (hi, phi, k * sizeof (size_t)) != 0) {
			int kk = k;
			for (;;) {
				for (i=0; i<kk; i++)
					scale[i] = sqrt (msc_Cov (-(double) lo[i], -(double) hi[i],
						-(double) lo[i], -(double) hi[i], h2));
				for (i=0; i<kk; i++) {
					for (j=0; j<=i; j++) {
						double c = msc_Cov (-(double) lo[i], -(double) hi[i],
							-(double) lo[j], -(double) hi[j], h2)
							/ (scale[i] * scale[j]);
						G[i * kk + j] = G[j * kk + i] = c;
					}
					g[i] = msc_Cov (-(double) lo[i], -(double) hi[i], 0.0, 1.0, h2)
						/ scale[i];
					w[i] = g[i];
				}
				if (msc_Solve (G, w, kk) == 0 || kk == 0)
					break;
				kk--;   /* drop the oldest summary if the system is singular */
			}
			double v = 1.0;
			for (i=0; i<kk; i++) {
				v -= g[i] * w[i];
				w[i] /= scale[i];
			}
			sd = v > 0.0 ? sqrt (v) : 0.0;
			ku = kk;
			pk = k;
			memcpy (plo, lo, k * sizeof (size_t));
			memcpy (phi, hi, k * sizeof (size_t));
		}

		double m = 0.0;
		for (i=0; i<ku; i++)
			m += w[i] * (S[t - hi[i]] - S[t - lo[i]]);
		out[t] = m + sd * dist_GaussPolar ();
		S[t + 1] = S[t] + out[t];
	}
	free (S);
	return MSC_OK;
}
