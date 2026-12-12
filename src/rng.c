/*
 * Uniform pseudo-random numbers for TestH.
 *
 * The generator is xoshiro256** by David Blackman and Sebastiano Vigna
 * (https://prng.di.unimi.it/), seeded through splitmix64 as its authors
 * recommend. This file is an independent implementation of the published
 * algorithm.
 */

#include "rng.h"

#include <stdlib.h>
#include <time.h>

static uint64_t rng_state[4];
static int rng_seeded = 0;
static unsigned long rng_generation = 0;

static uint64_t rng_Rotl (uint64_t x, int k)
{
	return (x << k) | (x >> (64 - k));
}

static uint64_t rng_SplitMix64 (uint64_t *x)
{
	uint64_t z = (*x += UINT64_C(0x9E3779B97F4A7C15));
	z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
	z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
	return z ^ (z >> 31);
}

void rng_Seed (uint64_t seed)
{
	int i;
	for (i=0; i<4; i++)
		rng_state[i] = rng_SplitMix64 (&seed);
	rng_seeded = 1;
	rng_generation++;
}

unsigned long rng_SeedGeneration (void)
{
	return rng_generation;
}

static void rng_SeedDefault (void)
{
	const char *env = getenv ("TESTH_SEED");
	if (env != NULL && *env != '\0')
		rng_Seed ((uint64_t) strtoull (env, NULL, 10));
	else
		rng_Seed ((uint64_t) time (NULL) ^ (uint64_t) clock ());
}

uint64_t rng_UInt64 (void)
{
	uint64_t result, t;
	if (!rng_seeded)
		rng_SeedDefault ();
	result = rng_Rotl (rng_state[1] * 5, 7) * 9;
	t = rng_state[1] << 17;
	rng_state[2] ^= rng_state[0];
	rng_state[3] ^= rng_state[1];
	rng_state[1] ^= rng_state[2];
	rng_state[0] ^= rng_state[3];
	rng_state[2] ^= t;
	rng_state[3] = rng_Rotl (rng_state[3], 45);
	return result;
}

double rng_Uniform (void)
{
	/* 53 random bits, shifted by half a step so 0 and 1 are never returned */
	return ((double) (rng_UInt64 () >> 11) + 0.5) * (1.0 / 9007199254740992.0);
}

void rng_MT19937_sgenrand (void)
{
	if (!rng_seeded)
		rng_SeedDefault ();
}

double rng_MT19937_genrand (void)
{
	return rng_Uniform ();
}
