/*
 * Streams (testh.h): the sequential generators, a few values at a time.
 * A stream owns its generator state and its random numbers, so it neither
 * disturbs nor is disturbed by other streams, th_generate or rng_Seed.
 */
#include "testh.h"
#include "msc.h"
#include "normal.h"
#include "seq.h"

#include <stdlib.h>

struct th_stream {
	th_generator g;
	th_signal sig;
	double sum;                /* last value of the path */
	uint64_t rng[4];
	normal_Cache cache;
	union {
		seq_Sga sga;
		seq_3spg s3;
		msc_State msc;
	} u;
};

static double stream_Polar (void *ctx)
{
	th_stream *s = ctx;
	return normal_Polar (&s->cache, s->rng);
}

static double stream_BoxMuller (void *ctx)
{
	th_stream *s = ctx;
	return normal_BoxMuller (&s->cache, s->rng);
}

int th_generator_can_stream (th_generator g)
{
	return g == TH_GEN_GAUSSIAN || g == TH_GEN_FBM_SGA || g == TH_GEN_3SPG ||
		g == TH_GEN_MSC;
}

th_gen_options th_stream_default_options (void)
{
	th_gen_options o = th_gen_default_options ();
	o.levels = 32;
	o.msc_window_log2 = 20;
	return o;
}

th_status th_stream_open (th_stream **stream, th_generator g, double h,
	th_signal sig, uint64_t seed, const th_gen_options *opts)
{
	th_gen_options o = opts ? *opts : th_stream_default_options ();

	if (stream == NULL)
		return TH_EINVAL;
	*stream = NULL;
	if (!th_generator_can_stream (g))
		return TH_EINVAL;
	/* the checks of th_generate, for a series of any length */
	th_status st = th_check_generator (g, h, 1, sig, &o);
	if (st != TH_OK)
		return st;
	if (g == TH_GEN_MSC && o.msc_window_log2 == 0)
		return TH_EINVAL;

	th_stream *s = calloc (1, sizeof (th_stream));
	if (s == NULL)
		return TH_ENOMEM;
	s->g = g;
	s->sig = sig;
	rng_SeedState (s->rng, seed);
	if (g == TH_GEN_FBM_SGA)
		seq_SgaInit (&s->u.sga, h, o.levels);
	else if (g == TH_GEN_3SPG)
		seq_3spgInit (&s->u.s3, h, o.levels);
	else if (g == TH_GEN_MSC && msc_Init (&s->u.msc, h, SIZE_MAX, o.msc_lags,
		(size_t) 1 << o.msc_window_log2) != MSC_OK) {
		free (s);
		return TH_ENOMEM;
	}
	*stream = s;
	return TH_OK;
}

th_status th_stream_next (th_stream *s, double *out, size_t n)
{
	size_t i;
	if (s == NULL || (out == NULL && n > 0))
		return TH_EINVAL;
	switch (s->g) {
		case TH_GEN_FBM_SGA: seq_SgaFill (&s->u.sga, stream_Polar, s, out, n); break;
		case TH_GEN_3SPG:    seq_3spgFill (&s->u.s3, stream_BoxMuller, s, out, n); break;
		case TH_GEN_MSC:     msc_Fill (&s->u.msc, stream_Polar, s, out, n); break;
		default:
			for (i=0; i<n; i++)
				out[i] = stream_BoxMuller (s);
	}
	if (s->sig == TH_FBM)
		for (i=0; i<n; i++)
			out[i] = s->sum += out[i];
	return TH_OK;
}

void th_stream_close (th_stream *s)
{
	if (s == NULL)
		return;
	if (s->g == TH_GEN_MSC)
		msc_Release (&s->u.msc);
	free (s);
}
