/*
 * Generates one series with each generator, at H = 0.7, and estimates H with
 * the Whittle estimator, which assumes fGn at every scale, and with local
 * Whittle, which only looks at the low frequencies. The two differ for the
 * generators that follow fGn only over long times.
 */
#include <stdio.h>
#include <stdlib.h>

#include "testh.h"

#define N 2048

int main (void)
{
	static double x[N];
	th_gen_options o = th_gen_default_options ();
	th_result w, l;
	int g;

	o.renewal_sources = 200;	/* fewer than the default, to save time */
	o.arfima_phi = 0.3;			/* ARFIMA(1, d, 0): some short memory */

	printf ("%-14s whittle  local-whittle\n", "generator");
	for (g=0; th_generator_name ((th_generator) g) != NULL; g++) {
		th_status st = th_generate ((th_generator) g, 0.7, N, TH_FGN, 7, &o, x);
		if (st == TH_OK)
			st = th_estimate (TH_EST_WHITTLE, x, N, TH_FGN, NULL, &w);
		if (st == TH_OK)
			st = th_estimate (TH_EST_LOCAL_WHITTLE, x, N, TH_FGN, NULL, &l);
		if (st == TH_OK)
			printf ("%-14s  %6.3f         %6.3f\n",
				th_generator_name ((th_generator) g), w.h, l.h);
		else
			printf ("%-14s  %s\n", th_generator_name ((th_generator) g),
				th_status_message (st));
	}
	return EXIT_SUCCESS;
}
