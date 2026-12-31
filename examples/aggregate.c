/*
 * Estimates H on a series averaged over blocks of m values. For exact fGn the
 * estimate does not depend on m. This series, ARFIMA(1, d, 0), also has short
 * memory, which misleads the estimators at m = 1 and fades as m grows.
 */
#include <stdio.h>
#include <stdlib.h>

#include "testh.h"

#define N 65536

int main (void)
{
	static double x[N], y[N];
	const th_estimator est[] = { TH_EST_WHITTLE, TH_EST_WAVELET,
		TH_EST_LOCAL_WHITTLE, TH_EST_DFA };
	th_gen_options o = th_gen_default_options ();
	th_result r;
	size_t i, j, m;
	int e;

	o.arfima_phi = 0.3;
	th_status st = th_generate (TH_GEN_ARFIMA, 0.7, N, TH_FGN, 1, &o, x);
	if (st != TH_OK) {
		fprintf (stderr, "%s\n", th_status_message (st));
		return EXIT_FAILURE;
	}

	printf ("  m  whittle  wavelet  local-whittle    dfa\n");
	for (m=1; m<=64; m*=4) {
		for (i=0; i<N/m; i++) {
			y[i] = 0.0;
			for (j=0; j<m; j++)
				y[i] += x[i*m + j];
			y[i] /= m;
		}
		printf ("%3lu", (unsigned long) m);
		for (e=0; e<4; e++) {
			st = th_estimate (est[e], y, N / m, TH_FGN, NULL, &r);
			if (st != TH_OK)
				return EXIT_FAILURE;
			printf (e == 2 ? "  %13.3f" : e == 3 ? "  %5.3f" : "  %7.3f", r.h);
		}
		printf ("\n");
	}
	return EXIT_SUCCESS;
}
