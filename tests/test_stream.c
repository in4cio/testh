/* Tests for the streams in testh.h. */
#include "check.h"
#include "testh.h"

#include <string.h>

#define N 70000

static double x[N], y[N], z[N];

/* read n values in pieces of 1, 2, 3, ... */
static void read_pieces (th_stream *s, double *out, size_t n)
{
	size_t i = 0, k = 1;
	while (i < n) {
		size_t m = k < n - i ? k : n - i;
		CHECK (th_stream_next (s, out + i, m) == TH_OK);
		i += m;
		k++;
	}
}

int main (void)
{
	const th_generator gens[] = { TH_GEN_GAUSSIAN, TH_GEN_FBM_SGA, TH_GEN_3SPG, TH_GEN_MSC };
	th_stream *s, *t;
	th_gen_options o;
	size_t i;
	int g, sig, v, count = 0;

	/* a stream gives the values of th_generate, however it is read */
	for (g=0; g<4; g++)
		for (sig=TH_FGN; sig<=TH_FBM; sig++)
			for (v=0; v<3; v++) {
				o = th_stream_default_options ();
				o.msc_window_log2 = 10;
				if (v > 0) o.levels = v == 1 ? 16 : 4;
				if (v == 2) { o.msc_lags = 5; o.msc_window_log2 = 3; }
				CHECK (th_generate (gens[g], 0.8, N, (th_signal) sig, 17, &o, x) == TH_OK);
				CHECK (th_stream_open (&s, gens[g], 0.8, (th_signal) sig, 17, &o) == TH_OK);
				read_pieces (s, y, N);
				th_stream_close (s);
				CHECK (memcmp (x, y, sizeof x) == 0);
			}

	/* streams are independent of each other and of th_generate */
	for (g=0; g<4; g++) {
		CHECK (th_stream_open (&s, gens[g], 0.7, TH_FGN, 1, NULL) == TH_OK);
		CHECK (th_stream_next (s, x, 1001) == TH_OK);
		th_stream_close (s);
		CHECK (th_stream_open (&s, gens[g], 0.7, TH_FGN, 1, NULL) == TH_OK);
		CHECK (th_stream_open (&t, gens[(g + 1) % 4], 0.6, TH_FGN, 2, NULL) == TH_OK);
		for (i=0; i<1001; i+=7) {
			CHECK (th_stream_next (s, y + i, 7) == TH_OK);
			CHECK (th_stream_next (t, z, 3) == TH_OK);
			CHECK (th_generate (gens[g], 0.7, 5, TH_FGN, 3, NULL, z) == TH_OK);
		}
		th_stream_close (s);
		th_stream_close (t);
		CHECK (memcmp (x, y, 1001 * sizeof (double)) == 0);
		/* and th_generate does not depend on open streams */
		CHECK (th_generate (gens[g], 0.7, 5, TH_FGN, 3, NULL, y) == TH_OK);
		CHECK (memcmp (y, z, 5 * sizeof (double)) == 0);
	}

	/* fewer levels, or a window, change nothing until the memory they give is
	 * exceeded */
	o = th_gen_default_options ();
	o.levels = 16;
	CHECK (th_generate (TH_GEN_FBM_SGA, 0.8, N, TH_FGN, 4, &o, x) == TH_OK);
	CHECK (th_stream_open (&s, TH_GEN_FBM_SGA, 0.8, TH_FGN, 4, NULL) == TH_OK);
	CHECK (th_stream_next (s, y, N) == TH_OK);
	th_stream_close (s);
	CHECK (memcmp (x, y, 65536 * sizeof (double)) == 0);
	CHECK (x[65536] != y[65536]);
	o = th_stream_default_options ();
	o.msc_window_log2 = 6;
	CHECK (th_generate (TH_GEN_MSC, 0.8, 1000, TH_FGN, 4, NULL, x) == TH_OK);
	CHECK (th_stream_open (&s, TH_GEN_MSC, 0.8, TH_FGN, 4, &o) == TH_OK);
	CHECK (th_stream_next (s, y, 1000) == TH_OK);
	th_stream_close (s);
	CHECK (memcmp (x, y, 128 * sizeof (double)) == 0);
	CHECK (x[128] != y[128]);

	/* errors */
	for (i=0; i<64; i++)
		count += th_generator_can_stream ((th_generator) i);
	CHECK (count == 4);
	CHECK (th_stream_open (NULL, TH_GEN_MSC, 0.7, TH_FGN, 1, NULL) == TH_EINVAL);
	CHECK (th_stream_open (&s, TH_GEN_DAVIES_HARTE, 0.7, TH_FGN, 1, NULL) == TH_EINVAL);
	CHECK (s == NULL);
	CHECK (th_stream_open (&s, TH_GEN_FBM_SGA, 0.3, TH_FGN, 1, NULL) == TH_EDOMAIN);
	CHECK (th_stream_open (&s, TH_GEN_MSC, 1.0, TH_FGN, 1, NULL) == TH_EDOMAIN);
	CHECK (th_stream_open (&s, TH_GEN_MSC, 0.7, (th_signal) 7, 1, NULL) == TH_EINVAL);
	o = th_gen_default_options ();   /* the whole past */
	CHECK (th_stream_open (&s, TH_GEN_MSC, 0.7, TH_FGN, 1, &o) == TH_EINVAL);
	o = th_stream_default_options ();
	o.levels = 64;
	CHECK (th_stream_open (&s, TH_GEN_FBM_SGA, 0.7, TH_FGN, 1, &o) == TH_EINVAL);
	o.levels = 33;
	CHECK (th_stream_open (&s, TH_GEN_3SPG, 0.7, TH_FGN, 1, &o) == TH_EINVAL);
	/* levels chosen from the length: refused only where levels are used */
	o.levels = 0;
	for (g=0; g<4; g++) {
		th_status want = gens[g] == TH_GEN_FBM_SGA || gens[g] == TH_GEN_3SPG ?
			TH_EINVAL : TH_OK;
		CHECK (th_stream_open (&s, gens[g], 0.7, TH_FGN, 1, &o) == want);
		CHECK ((s != NULL) == (want == TH_OK));
		th_stream_close (s);
	}
	CHECK (th_stream_next (NULL, x, 1) == TH_EINVAL);
	CHECK (th_stream_open (&s, TH_GEN_MSC, 0.7, TH_FGN, 1, NULL) == TH_OK);
	CHECK (th_stream_next (s, NULL, 1) == TH_EINVAL);
	CHECK (th_stream_next (s, NULL, 0) == TH_OK);
	th_stream_close (s);
	th_stream_close (NULL);

	CHECK_DONE ();
}
