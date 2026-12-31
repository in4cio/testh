/*
 * testh.h -- array-based interface to TestH.
 *
 * Generators write into a buffer the caller owns; estimators read a plain
 * array and fill a th_result. Every function returns a th_status instead of
 * exiting, never prints, and takes an explicit seed, so results are
 * reproducible and the calls are safe to wrap from other languages.
 *
 * The older proc_Process interface (proc.h, gen.h, est.h) remains available.
 * Apart from streams (th_stream), calls into this interface are not
 * thread-safe yet: the library still keeps global RNG and verbosity state.
 */
#ifndef TESTH_H
#define TESTH_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define TESTH_API_VERSION 3

typedef enum {
	TH_OK = 0,
	TH_EINVAL = 1,     /* a NULL pointer, a bad enum value or a bad option */
	TH_EDOMAIN = 2,    /* H outside the range the method supports */
	TH_ESHORT = 3,     /* series too short for the method or its options */
	TH_ENOMEM = 4,     /* allocation failed */
	TH_EFAILED = 5     /* the method ran but could not produce an estimate */
} th_status;

/* Fractional Gaussian noise (increments) or fractional Brownian motion
 * (their cumulative sum). */
typedef enum {
	TH_FGN = 1,
	TH_FBM = 2
} th_signal;

typedef enum {
	TH_GEN_GAUSSIAN = 0,       /* white noise, H = 0.5 (h is ignored) */
	TH_GEN_RENEWAL = 1,        /* aggregated Pareto on/off sources, 0.5 < H < 1,
	                            * O(n * sources) */
	TH_GEN_FBM_SGA = 2,        /* fBm sequential generation algorithm, 0.5 <= H < 1 */
	TH_GEN_3SPG = 3,           /* simple self-similar sequences generator */
	TH_GEN_HOSKING = 4,        /* exact, Durbin-Levinson, O(n^2) */
	TH_GEN_PAXSON = 5,         /* approximate spectral synthesis, O(n log n) */
	TH_GEN_DAVIES_HARTE = 6,   /* exact circulant embedding, O(n log n) */
	TH_GEN_CHOLESKY = 7,       /* exact, dense Cholesky, O(n^3); n <= 4096
	                            * (about 10 s at n = 4096): a reference */
	TH_GEN_ARFIMA = 8,         /* ARFIMA(1, d, 1) with d = h - 1/2 */
	TH_GEN_MSC = 9             /* multiscale conditional (src/msc.c):
	                            * approximate, sequential, any H,
	                            * O(n (q + log n)) */
} th_generator;

typedef enum {
	TH_EST_RS = 1,             /* rescaled range; blocks of constant values are
	                            * left out, and scales with no other block */
	TH_EST_VT = 2,             /* variance-time (aggregated variance) */
	TH_EST_AMT = 3,            /* absolute moments of the aggregated series */
	TH_EST_EBP = 4,            /* embedded branching process / crossing tree */
	TH_EST_HEAF = 5,           /* lag-1 autocorrelation */
	TH_EST_HIGUCHI = 6,        /* Higuchi curve length */
	TH_EST_DFA = 7,            /* first-order detrended fluctuation analysis */
	TH_EST_PERIODOGRAM = 8,    /* log-periodogram slope */
	TH_EST_WHITTLE = 9,        /* Whittle maximum likelihood, fGn model; gives SE */
	TH_EST_LOCAL_WHITTLE = 10, /* Robinson's semiparametric local Whittle; gives SE */
	TH_EST_GPH = 11,           /* Geweke-Porter-Hudak log-periodogram regression; gives SE */
	TH_EST_WAVELET = 12,       /* Abry-Veitch wavelet regression; gives SE */
	TH_EST_MLE = 13            /* exact Gaussian maximum likelihood, fGn model,
	                            * scale profiled, sample mean removed first,
	                            * O(n^2) per likelihood (about 0.4 s at n = 4096);
	                            * gives SE */
} th_estimator;

typedef struct {
	int renewal_sources;       /* TH_GEN_RENEWAL: number of on/off sources */
	int levels;                /* TH_GEN_FBM_SGA (power of two) and TH_GEN_3SPG,
	                            * at most 32; the correlation covers 2^levels
	                            * values. 0 chooses the levels from the length:
	                            * enough to cover the series, at least 16 */
	double arfima_phi;         /* TH_GEN_ARFIMA: AR(1) coefficient, |phi| < 1;
	                            * the burn-in makes phi^steps < 1e-12, with at
	                            * most 10^6 steps (reached for |phi| > 0.99997) */
	double arfima_theta;       /* TH_GEN_ARFIMA: MA(1) coefficient, |theta| < 1 */
	int msc_lags;              /* TH_GEN_MSC: single past values conditioned on, q */
	int msc_window_log2;       /* TH_GEN_MSC: blocks cover the last 2^w values,
	                            * or up to twice as many if q is not a power of
	                            * two; 0 covers the whole past */
} th_gen_options;

typedef struct {
	int scale_min_log2;        /* RS, VT, AMT, periodogram: smallest block 2^min;
	                            * TH_EST_WAVELET: first octave j1 */
	int scale_max_log2;        /* largest block 2^max (last octave j2); 0 picks
	                            * the largest with at least 8 blocks
	                            * (8 wavelet coefficients) */
	int moment;                /* TH_EST_AMT: order of the absolute moment */
	int ebp_levels;            /* TH_EST_EBP: crossing levels to count */
	double bandwidth_exponent; /* TH_EST_LOCAL_WHITTLE, TH_EST_GPH: use the lowest
	                            * n^exponent Fourier frequencies, 0 < e < 1 */
	int wavelet_moments;       /* TH_EST_WAVELET: Daubechies vanishing moments,
	                            * 1..4; default 1 (Haar), see docs/known-defects.md */
} th_est_options;

typedef struct {
	double h;                  /* the estimate; NaN when status is not TH_OK */
	double se;                 /* standard error, NaN where not yet available */
	double r2;                 /* R^2 of the fitted line, NaN for the estimators
	                            * that fit none (see th_loglog) */
} th_result;

/*
 * The line behind an estimate that is read off a slope: the points on
 * logarithmic scales, ready to plot, and the fit y = intercept + slope x.
 *
 *   estimator    x                         y                       H
 *   rs           ln block size             ln mean R/S             slope
 *   vt           ln block size             ln variance             1 + slope/2
 *   amt          ln block size             ln absolute moment q    1 + slope/q
 *   higuchi      ln lag                    ln curve length         2 + slope
 *   dfa          ln window size            ln F                    slope
 *   periodogram  ln frequency (rad) - ln 2 ln periodogram          (1 - slope)/2
 *   gph          -2 ln(2 sin(freq/2))      ln periodogram          slope + 1/2
 *   wavelet      octave j = log2 scale     log2 energy, corrected  (slope + 1)/2
 *
 * The other estimators (ebp, heaf, whittle, local-whittle, mle) fit no line.
 */
typedef struct {
	size_t n;                  /* number of points, 0 if no line was fitted */
	double *x;
	double *y;
	double *weight;            /* regression weights; 0 marks a point that was
	                            * computed but lies outside the fitted range */
	double slope;
	double intercept;
	double r2;                 /* 1 - SS_res / SS_tot over the fitted points
	                            * (weighted); NaN if y is constant */
} th_loglog;

/* Defaults: 1000 sources, levels chosen from the length, phi = theta = 0 (pure
 * fractional noise), MSC with q = 16 and the whole past. */
th_gen_options th_gen_default_options (void);

/* Defaults: blocks 2^2 .. automatic, moment 1, 24 EBP levels. */
th_est_options th_est_default_options (void);

/* Fill out[0..n-1] with a series of the given generator. opts may be NULL. */
th_status th_generate (th_generator g, double h, size_t n, th_signal sig,
	uint64_t seed, const th_gen_options *opts, double *out);

/*
 * Streams: the sequential generators, any number of values at a time and
 * without fixing the length. How the values are split into calls does not
 * matter, and a stream gives the same values as th_generate with the same
 * seed and options. Each stream has its own random numbers: other streams and
 * calls to th_generate do not affect it, and different streams may be used
 * from different threads.
 */
typedef struct th_stream th_stream;

/* 1 for the generators that can stream: TH_GEN_GAUSSIAN, TH_GEN_FBM_SGA,
 * TH_GEN_3SPG and TH_GEN_MSC. The others return TH_EINVAL. */
int th_generator_can_stream (th_generator g);

/*
 * Defaults for a stream: as th_gen_default_options, but with 32 levels and an
 * MSC window of 2^20 values. TH_GEN_FBM_SGA starts afresh, independent of the
 * past, every 2^levels values. TH_GEN_MSC keeps the window in memory (8 MB by
 * default) and converges to a stationary process whose correlation beyond the
 * window decays much faster than that of fGn; a stream cannot cover the whole
 * past, so msc_window_log2 = 0 returns TH_EINVAL. So does levels = 0 for
 * TH_GEN_FBM_SGA and TH_GEN_3SPG, since a stream has no length to choose from.
 */
th_gen_options th_stream_default_options (void);

/* Open a stream in *s (NULL on error). opts may be NULL for the defaults. */
th_status th_stream_open (th_stream **s, th_generator g, double h,
	th_signal sig, uint64_t seed, const th_gen_options *opts);

/* Write the next n values to out[0..n-1]. */
th_status th_stream_next (th_stream *s, double *out, size_t n);

/* Free the stream; NULL is allowed. */
void th_stream_close (th_stream *s);

/* Estimate H from x[0..n-1]. sig says whether x is noise or a path; the
 * estimators that need the other form convert internally. opts may be NULL. */
th_status th_estimate (th_estimator e, const double *x, size_t n,
	th_signal sig, const th_est_options *opts, th_result *res);

/* As th_estimate, and also return the points and the line in *ll. Whatever ll
 * held is overwritten, so free it before using it again. The call allocates
 * the arrays; release them with th_loglog_free. For the estimators that fit no
 * line, and on error, ll is empty: n = 0 and NULL arrays. ll may be NULL. */
th_status th_estimate_loglog (th_estimator e, const double *x, size_t n,
	th_signal sig, const th_est_options *opts, th_result *res, th_loglog *ll);

/* Free the arrays and leave *ll empty. */
void th_loglog_free (th_loglog *ll);

/* Short names, e.g. "davies-harte" or "dfa"; NULL for an unknown value. */
const char *th_generator_name (th_generator g);
const char *th_estimator_name (th_estimator e);

/* Human-readable message for a status. */
const char *th_status_message (th_status s);

#ifdef __cplusplus
}
#endif

#endif /* TESTH_H */
