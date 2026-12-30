/*
 * Sequential generators fBm-SGA and 3SPG, one value at a time from a state
 * of a few numbers per level. gen.c and stream.c run them.
 */
#include "seq.h"

#include <math.h>

/* number of trailing zero bits of p > 0: the level whose value changes */
static int seq_Level (uint64_t p)
{
	int i = 0;
	while (!((p >> i) & 1))
		i++;
	return i;
}

void seq_SgaInit (seq_Sga *g, double h, int levels)
{
	int i;
	unsigned long long scale = 4;

	g->levels = levels;
	g->p = 0;
	g->prob[0] = g->expv[0] = pow (2, 2 * h - 2);
	for (i=1; i<levels; i++) {
		g->prob[i] = (2 * pow (scale, 2 * h - 2) - pow (scale / 2, 2 * h - 2))
				/ (2 * g->expv[i - 1] * g->expv[i - 1])
				+ 0.5;
		g->expv[i] = g->expv[i - 1] * g->prob[i];
		scale = scale * 2;
	}
	for (i=0; i<levels; i++) {
		double proba = g->prob[i];
		g->mean[i] = 2 * proba - 1;
		g->sd[i] = sqrt (proba * (4 - proba * 4));
	}
}

void seq_SgaFill (seq_Sga *g, seq_Normal normal, void *ctx, double *out, size_t n)
{
	const uint64_t period = UINT64_C(1) << g->levels;
	size_t k;
	int i;

	for (k=0; k<n; k++, g->p++) {
		double point;
		if (g->p % period == 0) {
			/* a new tree, independent of the previous one */
			point = normal (ctx);
			for (i=0; i<g->levels; i++)
				g->past[i] = point;
		} else {
			int index = seq_Level (g->p);
			point = (g->sd[index] * normal (ctx)) + (g->past[index] * g->mean[index]);
			for (i=0; i<index; i++)
				g->past[i] = point;
		}
		out[k] = point;
	}
}

void seq_3spgInit (seq_3spg *g, double h, int levels)
{
	double prob = pow (2, 2 * h - 2);
	double prop1 = 1, prop2 = prob;
	int i;

	g->levels = levels;
	g->p = 0;
	g->point = 0.0;
	/* (2p-1)^2 + 4p(1-p) = 1 keeps unit variance */
	g->mean = 2 * prob - 1;
	g->sd = sqrt (2 * prob * (2 - 2 * prob));
	for (i=0; i<levels; i++) {
		g->value[i] = 0;
		g->sign[i] = 0;
		if (i < levels - 1) {
			g->weight[i] = sqrt (prop1 - prop2);
			if (i == levels - 2)
				g->weight[levels - 1] = sqrt (prop2);
			prop1 *= prob;
			prop2 *= prob;
		}
	}
}

/* next value of a level, correlated with its current signed value */
static double seq_3spgRenew (const seq_3spg *g, int i, seq_Normal normal, void *ctx)
{
	double past = g->sign[i] * g->value[i];
	return (g->sd * normal (ctx)) + (past * g->mean);
}

void seq_3spgFill (seq_3spg *g, seq_Normal normal, void *ctx, double *out, size_t n)
{
	const uint64_t period = UINT64_C(1) << g->levels;
	size_t k;
	int i;

	for (k=0; k<n; k++, g->p++) {
		double point = g->point;
		if (g->p % period == 0) {
			point = 0.0;
			for (i=0; i<g->levels; i++) {
				g->value[i] = g->p == 0 ? normal (ctx)
					: seq_3spgRenew (g, i, normal, ctx);
				point += g->value[i] * g->weight[i];
				g->sign[i] = 1;
			}
		} else {
			int index = seq_Level (g->p);
			point -= g->sign[index] * g->weight[index] * g->value[index];
			g->sign[index] *= -1;
			point += g->sign[index] * g->weight[index] * g->value[index];
			for (i=0; i<index; i++) {
				double old = g->sign[i] * g->weight[i] * g->value[i];
				g->value[i] = seq_3spgRenew (g, i, normal, ctx);
				point -= old;
				g->sign[i] = 1;
				point += g->sign[i] * g->weight[i] * g->value[i];
			}
		}
		g->point = point;
		out[k] = point;
	}
}
