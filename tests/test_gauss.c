/* Internal Gaussian samplers in src/gauss.c. */
#include "check.h"
#include "../src/gauss.h"
#include "rng.h"
#include "stat.h"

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

	CHECK (gauss_EmbedSize (1) == 2);
	CHECK (gauss_EmbedSize (2) == 2);
	CHECK (gauss_EmbedSize (3) == 4);
	CHECK (gauss_EmbedSize (1000) == 2048);

	CHECK_DONE ();
}
