/* Multiscale conditional generator (src/msc.c). The moments of the output are
 * calculated without simulation and compared with those of fGn and with
 * reference values; the sample moments of a few series are checked too, for H
 * below and above 1/2. */
#include "check.h"
#include "../src/msc.h"
#include "stat.h"
#include "testh.h"

#include <math.h>
#include <stdlib.h>

#define N (1 << 14)
#define REPS 16

static double acf (const double *x, size_t n, size_t k)
{
	double s = 0.0;
	size_t i;
	for (i=0; i+k<n; i++)
		s += x[i] * x[i + k];
	return s / (double) (n - k);
}

/* A normal generator that returns 1 at one call and 0 at the others. */
typedef struct { size_t call, one; } impulse;

static double Impulse (void *ctx)
{
	impulse *p = ctx;
	return p->call++ == p->one ? 1.0 : 0.0;
}

/* The output is linear in the normals, X = A Z, so its covariance is A A'.
 * Row t of the result is row t of A: column j is the output for the normals
 * that are all 0 except number j. */
static double *Matrix (double h, size_t n, int q, size_t window)
{
	double *A = malloc (n * n * sizeof (double));
	double *col = malloc (n * sizeof (double));
	size_t j, t;
	if (A == NULL || col == NULL)
		exit (EXIT_FAILURE);
	for (j=0; j<n; j++) {
		msc_State m;
		impulse p = { 0, 0 };
		p.one = j;
		if (msc_Init (&m, h, n, q, window) != MSC_OK)
			exit (EXIT_FAILURE);
		msc_Fill (&m, Impulse, &p, col, n);
		msc_Release (&m);
		for (t=0; t<n; t++)
			A[t * n + j] = col[t];
	}
	free (col);
	return A;
}

static double Cov (const double *A, size_t n, size_t s, size_t t)
{
	double c = 0.0;
	size_t j;
	for (j=0; j<n; j++)
		c += A[s * n + j] * A[t * n + j];
	return c;
}

/* variance of X_a + ... + X_{a+m-1} divided by its value for fGn, m^2H */
static double SumRatio (const double *A, size_t n, size_t a, size_t m, double h)
{
	double v = 0.0;
	size_t j, t;
	for (j=0; j<n; j++) {
		double s = 0.0;
		for (t=a; t<a+m; t++)
			s += A[t * n + j];
		v += s * s;
	}
	return v / pow ((double) m, 2.0 * h);
}

/* The reference values come from a separate implementation of the method, with
 * dense matrices in NumPy. */
static void ExactMoments (void)
{
	static const struct { double h, vmin, vmax, s64, last64, s256; } ref[] = {
		{ 0.1, 1.0,      1.003944, 1.334541, 1.093601, 1.521728 },
		{ 0.3, 1.0,      1.000915, 1.152986, 1.024028, 1.205389 },
		{ 0.8, 0.995515, 1.0,      0.935433, 0.994692, 0.908115 }
	};
	enum { M = 256 };
	size_t s, t;
	int i;

	for (i=0; i<3; i++) {
		double h = ref[i].h, vmin = 2.0, vmax = 0.0;
		double *A = Matrix (h, M, 16, 0);
		for (t=0; t<M; t++) {
			double v = Cov (A, M, t, t);
			vmin = v < vmin ? v : vmin;
			vmax = v > vmax ? v : vmax;
			/* the first q + 1 values have exactly the law of fGn, and until
			 * the first block enters the last q covariances are exact */
			for (s = t>16 ? t-16 : 0; t<32 && s<=t; s++)
				CHECK_NEAR (Cov (A, M, s, t), stat_Covariance ((int) (t - s), h), 1e-12);
		}
		CHECK_NEAR (vmin, ref[i].vmin, 1e-6);
		CHECK_NEAR (vmax, ref[i].vmax, 1e-6);
		CHECK_NEAR (SumRatio (A, M, 0, 64, h), ref[i].s64, 1e-6);
		/* sums that begin later are closer to fGn */
		CHECK_NEAR (SumRatio (A, M, M - 64, 64, h), ref[i].last64, 1e-6);
		CHECK_NEAR (SumRatio (A, M, 0, 256, h), ref[i].s256, 1e-6);

		if (h == 0.8) {
			/* the step at which the first block enters */
			double c = 0.0;
			for (s=0; s<16; s++)
				c += Cov (A, M, s, 32);
			CHECK_NEAR (Cov (A, M, 32, 32), 0.995515, 1e-6);
			CHECK_NEAR (Cov (A, M, 31, 32), 0.511924, 1e-6);   /* fGn: 0.515717 */
			CHECK_NEAR (c, 1.761043, 1e-6);                    /* fGn: 2.158803 */
		}
		free (A);
	}

	/* constant weights do not make the process stationary at once */
	double *A = Matrix (0.8, 64, 16, 32);
	CHECK_NEAR (Cov (A, 64, 33, 33), 0.995584, 1e-6);
	free (A);
}

/* The oldest value used: the window if q and the window are powers of two, and
 * up to twice as much otherwise. */
static void Reach (void)
{
	static const struct { int q; size_t window, reach; } ref[] = {
		{ 16, 32, 32 }, { 16, 512, 512 }, { 12, 32, 48 }, { 16, 40, 64 },
		{ 16, 16, 16 }, { 16, 4, 16 }
	};
	size_t i;
	for (i=0; i<sizeof ref / sizeof ref[0]; i++) {
		msc_State m;
		impulse p = { 0, 0 };
		double x[1200];
		size_t k, old = 0;
		CHECK (msc_Init (&m, 0.8, 1200, ref[i].q, ref[i].window) == MSC_OK);
		msc_Fill (&m, Impulse, &p, x, 1200);
		for (k=0; k<(size_t) m.used; k++)
			old = m.lo[k] > old ? m.lo[k] : old;
		msc_Release (&m);
		CHECK (old == ref[i].reach);
	}
}

int main (void)
{
	static const double hs[] = { 0.2, 0.5, 0.8 };
	static const size_t lags[] = { 1, 2, 3, 5, 16, 64 };
	static double x[N];
	int ih, r;
	size_t il;

	for (ih=0; ih<3; ih++) {
		double h = hs[ih], var = 0.0, c[6] = { 0 };
		for (r=0; r<REPS; r++) {
			CHECK (th_generate (TH_GEN_MSC, h, N, TH_FGN, 100 + r, NULL, x) == TH_OK);
			var += acf (x, N, 0) / REPS;
			for (il=0; il<6; il++)
				c[il] += acf (x, N, lags[il]) / REPS;
		}
		/* above H = 0.9 the sample moments of 16 series are too noisy
		 * for a tight check */
		CHECK_NEAR (var, 1.0, 0.03);
		for (il=0; il<6; il++)
			CHECK_NEAR (c[il] / var, stat_Covariance ((int) lags[il], h), 0.03);
	}

	ExactMoments ();
	Reach ();

	/* a short window still gives a valid, finite series */
	th_gen_options o = th_gen_default_options ();
	o.msc_lags = 2;
	o.msc_window_log2 = 6;
	CHECK (th_generate (TH_GEN_MSC, 0.7, 4096, TH_FBM, 3, &o, x) == TH_OK);
	CHECK (isfinite (x[4095]));
	CHECK_DONE ();
}
