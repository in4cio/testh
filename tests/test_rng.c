#include "check.h"
#include "rng.h"
#include "dist.h"

#define DRAWS 200000

int main (void)
{
	int i;
	double a[16], sum = 0.0, u;

	rng_Seed (42);
	for (i=0; i<16; i++)
		a[i] = rng_Uniform ();
	rng_Seed (42);
	for (i=0; i<16; i++)
		CHECK (rng_Uniform () == a[i]);

	rng_Seed (43);
	CHECK (rng_Uniform () != a[0]);

	/* Gaussian samplers must also restart after a reseed */
	rng_Seed (7);
	double g1 = dist_GaussBoxMuller (), p1 = dist_GaussPolar ();
	(void) dist_GaussBoxMuller ();
	rng_Seed (7);
	CHECK (dist_GaussBoxMuller () == g1);
	CHECK (dist_GaussPolar () == p1);

	rng_Seed (1);
	for (i=0; i<DRAWS; i++) {
		u = rng_Uniform ();
		CHECK (u > 0.0 && u < 1.0);
		sum += u;
	}
	/* mean of U(0,1) has standard error 1/sqrt(12 * DRAWS) ~ 6.5e-4 */
	CHECK_NEAR (sum / DRAWS, 0.5, 0.004);

	CHECK_DONE ();
}
