/* cldoc:begin-category(rng.h)
* rng.h defines the uniform pseudo-random number generator used by TestH.
*/

#ifndef __TESTH_RNG__
#define __TESTH_RNG__

#include <stdint.h>

/* rng_Seed function.
 * @seed any 64-bit value.
 *
 * rng_Seed sets the state of the generator so that every later draw is
 * reproducible. Without a call to rng_Seed the generator is seeded once from
 * the clock, or from the TESTH_SEED environment variable when it is set.
*/
void rng_Seed (uint64_t seed);

/* rng_Uniform function.
 *
 * rng_Uniform draws from the uniform distribution on the open interval (0, 1)
 * using xoshiro256** (Blackman and Vigna, 2018).
 * @return a double strictly between 0 and 1.
*/
double rng_Uniform (void);

/* rng_UInt64 function.
 *
 * rng_UInt64 returns the next raw 64-bit output of xoshiro256**.
 * @return a uniformly distributed 64-bit integer.
*/
uint64_t rng_UInt64 (void);

/* rng_SeedGeneration function.
 *
 * rng_SeedGeneration counts calls to rng_Seed, so that samplers that cache a
 * second variate (Box-Muller, polar) can discard it after a reseed.
 * @return the number of times the generator has been seeded.
*/
unsigned long rng_SeedGeneration (void);

/* Deprecated aliases kept for code written against TestH up to 2018. */
void rng_MT19937_sgenrand (void);
double rng_MT19937_genrand (void);

#endif /* __TESTH_RNG__ */

/* cldoc:end-category(rng.h) */
