#include "check.h"
#include "func.h"
#include "dist.h"

int main (void)
{
	double x;
	/* Q(1, x) = exp(-x) and Q(1/2, x) = erfc(sqrt(x)) */
	for (x=0.1; x<30.0; x*=1.7) {
		CHECK_NEAR (func_gammq (1.0, x), exp (-x), 1e-9 + 1e-8 * exp (-x));
		CHECK_NEAR (func_gammq (0.5, x), erfc (sqrt (x)), 1e-9);
	}
	CHECK_NEAR (func_gammq (4.5, 0.0), 1.0, 0.0);
	/* chi-square with 9 degrees of freedom: P(X > 16.919) = 0.05 */
	CHECK_NEAR (func_gammq (4.5, 16.918977604620448 / 2.0), 0.05, 1e-7);

	/* integral of the standard normal density over [-1.96, 1.96] */
	CHECK_NEAR (func_qsimp (TestH_Gauss, -1.959963984540054, 1.959963984540054),
		0.95, 1e-7);
	CHECK_NEAR (func_qsimp (TestH_Exp, 0.0, 1.0), 1.0 - exp (-1.0), 1e-8);

	CHECK_DONE ();
}
