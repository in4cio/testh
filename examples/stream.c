/*
 * Uses a stream where the length is not known in advance: feeds a queue with
 * noise, 256 values at a time, until the queue first exceeds a level. In each
 * slot the queue receives x and serves 0.94, and it never goes below 0.
 */
#include <stdio.h>
#include <stdlib.h>

#include "testh.h"

int main (void)
{
	const double level = 160.0;
	double x[256], q = 0.0;
	unsigned long slots = 0;
	th_stream *s;
	th_status st = th_stream_open (&s, TH_GEN_MSC, 0.84, TH_FGN, 42, NULL);
	int i;

	if (st != TH_OK) {
		fprintf (stderr, "%s\n", th_status_message (st));
		return EXIT_FAILURE;
	}
	while (q <= level) {
		th_stream_next (s, x, 256);
		for (i=0; i<256 && q<=level; i++, slots++) {
			q += x[i] - 0.94;
			if (q < 0.0)
				q = 0.0;
		}
	}
	th_stream_close (s);
	printf ("The queue first exceeds 160 after %lu slots\n", slots);
	return EXIT_SUCCESS;
}
