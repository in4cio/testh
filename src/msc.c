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
 * from a running prefix sum, kept in a ring buffer as far back as the oldest
 * summary reaches, so a window bounds the memory whatever the length. The output is Gaussian, has unit variance and
 * reproduces the fGn covariance between X_t and every summary exactly.
 */
#include "msc.h"

#include <math.h>
#include <stdlib.h>

#include "dist.h"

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

int msc_Init (msc_State *m, double h, size_t n, int q, size_t window)
{
	size_t b, reach;
	if (q < 1)
		q = 1;
	if (window == 0)
		window = n;
	/* the oldest value any summary reaches back to */
	reach = (size_t) q;
	for (b=(size_t) q; b<window && b<=n/2; b*=2)
		reach = 2 * b;
	m->cap = (reach < n ? reach : n) + 1;
	m->S = malloc (m->cap * sizeof (double));
	if (m->S == NULL)
		return MSC_NOMEM;
	m->S[0] = 0.0;
	m->h2 = 2.0 * h;
	m->q = (size_t) q;
	m->window = window;
	m->t = m->change = 0;
	m->pos = 0;
	m->used = 0;
	m->sd = 1.0;
	return MSC_OK;
}

void msc_Release (msc_State *m)
{
	free (m->S);
	m->S = NULL;
}

/* Summaries available at time m->t, their weights, and the next time at
 * which the set changes. */
static void msc_Weights (msc_State *m)
{
	double G[MSC_MAXF * MSC_MAXF], g[MSC_MAXF], scale[MSC_MAXF];
	const double h2 = m->h2;
	double *w = m->w;
	size_t *lo = m->lo, *hi = m->hi;
	uint64_t b;
	int k = 0, i, j;

	/* interval offsets [t - lo, t - hi) of the summaries */
	for (b=1; b<=m->q && b<=m->t; b++, k++) {
		lo[k] = b;
		hi[k] = b - 1;
	}
	for (b=m->q; 2 * b<=m->t && b<m->window && k<MSC_MAXF; b*=2, k++) {
		lo[k] = 2 * b;
		hi[k] = b;
	}
	m->change = m->t < m->q ? m->t + 1 :
		b < m->window && k < MSC_MAXF ? 2 * b : UINT64_MAX;

	for (;;) {
		for (i=0; i<k; i++)
			scale[i] = sqrt (msc_Cov (-(double) lo[i], -(double) hi[i],
				-(double) lo[i], -(double) hi[i], h2));
		for (i=0; i<k; i++) {
			for (j=0; j<=i; j++) {
				double c = msc_Cov (-(double) lo[i], -(double) hi[i],
					-(double) lo[j], -(double) hi[j], h2)
					/ (scale[i] * scale[j]);
				G[i * k + j] = G[j * k + i] = c;
			}
			g[i] = msc_Cov (-(double) lo[i], -(double) hi[i], 0.0, 1.0, h2)
				/ scale[i];
			w[i] = g[i];
		}
		if (msc_Solve (G, w, k) == 0 || k == 0)
			break;
		k--;   /* drop the oldest summary if the system is singular */
	}
	double v = 1.0;
	for (i=0; i<k; i++) {
		v -= g[i] * w[i];
		w[i] /= scale[i];
	}
	m->sd = v > 0.0 ? sqrt (v) : 0.0;
	m->used = k;
}

void msc_Fill (msc_State *m, seq_Normal normal, void *ctx, double *out, size_t n)
{
	double *S = m->S;
	size_t j;
	int i;

	for (j=0; j<n; j++) {
		if (m->t == m->change)
			msc_Weights (m);
		/* S[pos] is the sum of all values before t */
		const size_t pos = m->pos, cap = m->cap;
		double mean = 0.0;
		for (i=0; i<m->used; i++) {
			size_t a = m->hi[i], b = m->lo[i];
			a = pos >= a ? pos - a : pos + cap - a;
			b = pos >= b ? pos - b : pos + cap - b;
			mean += m->w[i] * (S[a] - S[b]);
		}
		out[j] = mean + m->sd * normal (ctx);
		m->pos = pos + 1 < cap ? pos + 1 : 0;
		S[m->pos] = S[pos] + out[j];
		m->t++;
	}
}

static double msc_GlobalNormal (void *ctx)
{
	(void) ctx;
	return dist_GaussPolar ();
}

int msc_Generate (double h, size_t n, int q, size_t window, double *out)
{
	msc_State m;
	if (msc_Init (&m, h, n, q, window) != MSC_OK)
		return MSC_NOMEM;
	msc_Fill (&m, msc_GlobalNormal, NULL, out, n);
	msc_Release (&m);
	return MSC_OK;
}
