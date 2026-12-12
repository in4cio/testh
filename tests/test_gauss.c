/* Internal Gaussian samplers in src/gauss.c. */
#include "check.h"
#include "../src/gauss.h"
#include "rng.h"
#include "stat.h"
#include "testh.h"

#include <stdlib.h>

#define N 300

int main (void)
{
	static double acov[1024], a[N], b[N];
	int k, i;

	/* with the same normals, Durbin-Levinson and Cholesky give the same
	 * series: both write x = L z with L the Cholesky factor */
	for (k=0; k<N; k++)
		acov[k] = stat_Covariance (k, 0.8);
	rng_Seed (1);
	CHECK (gauss_Levinson (acov, N, a) == GAUSS_OK);
	rng_Seed (1);
	CHECK (gauss_Cholesky (acov, N, b) == GAUSS_OK);
	for (i=0; i<N; i++)
		CHECK_NEAR (a[i], b[i], 1e-9);

	/* same for ARFIMA(0, d, 0) with d < 0 */
	gauss_ArfimaAcov (-0.3, N, acov);
	rng_Seed (2);
	CHECK (gauss_Levinson (acov, N, a) == GAUSS_OK);
	rng_Seed (2);
	CHECK (gauss_Cholesky (acov, N, b) == GAUSS_OK);
	for (i=0; i<N; i++)
		CHECK_NEAR (a[i], b[i], 1e-9);

	/* ARFIMA autocovariance: closed form at lag 1 is gamma(0) d / (1 - d) */
	gauss_ArfimaAcov (0.3, 4, acov);
	CHECK_NEAR (acov[0], tgamma (0.4) / (tgamma (0.7) * tgamma (0.7)), 1e-12);
	CHECK_NEAR (acov[1], acov[0] * 0.3 / 0.7, 1e-12);
	gauss_ArfimaAcov (0.0, 4, acov);
	CHECK_NEAR (acov[0], 1.0, 1e-12);
	CHECK_NEAR (acov[3], 0.0, 1e-12);

	/* a covariance that is not positive definite is reported */
	acov[0] = 1.0; acov[1] = 0.9; acov[2] = -0.9;
	CHECK (gauss_Cholesky (acov, 3, a) == GAUSS_NOTPD);
	CHECK (gauss_Levinson (acov, 3, a) == GAUSS_NOTPD);

	/* profile log-likelihood against a dense computation:
	 * -(n/2) log(x' C^-1 x / n) - (1/2) log det C */
	{
		enum { M = 40 };
		static double C[M][M], Lc[M][M], z[M], xx[M];
		int r, c, q;
		for (k=0; k<M; k++)
			acov[k] = stat_Covariance (k, 0.3);
		rng_Seed (5);
		gauss_Levinson (acov, M, xx);
		for (r=0; r<M; r++)
			for (c=0; c<M; c++)
				C[r][c] = acov[abs (r - c)];
		double logdet = 0.0;
		for (r=0; r<M; r++) {
			for (c=0; c<=r; c++) {
				double s = C[r][c];
				for (q=0; q<c; q++)
					s -= Lc[r][q] * Lc[c][q];
				Lc[r][c] = r == c ? sqrt (s) : s / Lc[c][c];
			}
			logdet += 2.0 * log (Lc[r][r]);
		}
		double S = 0.0;
		for (r=0; r<M; r++) {
			double s = xx[r];
			for (q=0; q<r; q++)
				s -= Lc[r][q] * z[q];
			z[r] = s / Lc[r][r];
			S += z[r] * z[r];
		}
		CHECK_NEAR (gauss_ProfileLogLik (acov, xx, M),
			-0.5 * M * log (S / M) - 0.5 * logdet, 1e-9);
	}

	/* exact MLE on exact fGn: within 4 standard errors */
	{
		static double xs[1000];
		double est, se;
		int h10;
		for (h10=2; h10<=8; h10+=3) {
			th_generate (TH_GEN_DAVIES_HARTE, h10 / 10.0, 1000, TH_FGN, h10, NULL, xs);
			CHECK (gauss_FgnMle (xs, 1000, &est, &se) == GAUSS_OK);
			CHECK (se > 0.01 && se < 0.04);
			CHECK_NEAR (est, h10 / 10.0, 4.0 * se);
		}
	}

	CHECK (gauss_EmbedSize (1) == 2);
	CHECK (gauss_EmbedSize (2) == 2);
	CHECK (gauss_EmbedSize (3) == 4);
	CHECK (gauss_EmbedSize (1000) == 2048);

	CHECK_DONE ();
}
