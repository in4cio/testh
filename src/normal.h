/* Internal: random numbers from an explicit state, so that several
 * independent sources can be used side by side. Not part of the public
 * interface. rng.h and dist.h work on one global source built on these. */
#ifndef TESTH_NORMAL_H
#define TESTH_NORMAL_H

#include <stdint.h>

/* xoshiro256** (see rng.c); s is the four-word state. Inline because the
 * normal samplers spend much of their time here. */
void rng_SeedState (uint64_t s[4], uint64_t seed);

static inline uint64_t rng_Rotl (uint64_t x, int k)
{
	return (x << k) | (x >> (64 - k));
}

static inline uint64_t rng_Next (uint64_t s[4])
{
	uint64_t result = rng_Rotl (s[1] * 5, 7) * 9;
	uint64_t t = s[1] << 17;
	s[2] ^= s[0];
	s[3] ^= s[1];
	s[1] ^= s[2];
	s[0] ^= s[3];
	s[2] ^= t;
	s[3] = rng_Rotl (s[3], 45);
	return result;
}

static inline double rng_UniformFrom (uint64_t s[4])
{
	/* 53 random bits, shifted by half a step so 0 and 1 are never returned */
	return ((double) (rng_Next (s) >> 11) + 0.5) * (1.0 / 9007199254740992.0);
}

/* state behind rng_Uniform, seeded if it was not yet */
uint64_t *rng_GlobalState (void);

/* second variate of the pair in use (dist.c); start from { 0 } */
typedef struct {
	int on;
	double u1, u2, w;
} normal_Cache;

double normal_BoxMuller (normal_Cache *c, uint64_t s[4]);
double normal_Polar (normal_Cache *c, uint64_t s[4]);

#endif
