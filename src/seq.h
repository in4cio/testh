/* Internal: the sequential generators as resumable state machines. Each Fill
 * call writes the next n values of the noise, so splitting a series into
 * several calls does not change it. Not part of the public interface. */
#ifndef TESTH_SEQ_H
#define TESTH_SEQ_H

#include "testh.h"

#include <stddef.h>
#include <stdint.h>

/* most levels fbm-sga and 3spg accept */
#define SEQ_MAX_LEVELS 32

/* The argument checks th_generate and th_stream_open share (api.c). */
th_status th_check_generator (th_generator g, double h, size_t n,
	th_signal sig, const th_gen_options *opts);

/* source of standard normals; ctx is passed through */
typedef double (*seq_Normal) (void *ctx);

/* fBm-SGA (Inacio et al., 2012), 0.5 <= h < 1 */
typedef struct {
	int levels;
	uint64_t p;                    /* index of the next value */
	double prob[SEQ_MAX_LEVELS];   /* persistence probability per level */
	double expv[SEQ_MAX_LEVELS];
	double mean[SEQ_MAX_LEVELS];   /* of a value given the previous one: */
	double sd[SEQ_MAX_LEVELS];     /* mean * past + sd * normal */
	double past[SEQ_MAX_LEVELS];
} seq_Sga;

void seq_SgaInit (seq_Sga *g, double h, int levels);
void seq_SgaFill (seq_Sga *g, seq_Normal normal, void *ctx, double *out, size_t n);

/* 3SPG (Inacio et al., 2009), 0 < h < 1 */
typedef struct {
	int levels;
	uint64_t p;
	double point;
	double mean, sd;               /* of a level value given the previous one */
	double weight[SEQ_MAX_LEVELS];
	double sign[SEQ_MAX_LEVELS];
	double value[SEQ_MAX_LEVELS];
} seq_3spg;

void seq_3spgInit (seq_3spg *g, double h, int levels);
void seq_3spgFill (seq_3spg *g, seq_Normal normal, void *ctx, double *out, size_t n);

#endif
