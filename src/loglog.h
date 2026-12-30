/* Internal: the regression behind a slope-based estimate, and variants of the
 * est.h estimators that report it. Not part of the public interface. */
#ifndef TESTH_LOGLOG_H
#define TESTH_LOGLOG_H

#include "testh.h"
#include "proc.h"

#include <stddef.h>

/*
 * Store in ll the n points (x, y) of a fitted line and compute its R^2.
 * weight holds the regression weights; NULL means weight 1 for points
 * lo..hi-1 and 0 for the others. Points outside the fit whose y is not finite
 * (a zero periodogram ordinate, say) are dropped. ll must be empty; NULL makes
 * the call do nothing. If memory runs out, ll stays empty (ll->x == NULL).
 */
void loglog_Fill (th_loglog *ll, const double *x, const double *y,
	const double *weight, size_t n, size_t lo, size_t hi, double slope,
	double intercept);

/* As the functions without the suffix in est.h; ll may be NULL. */
double est_RescaledRangeStatisticsFit (proc_Process *pr, th_loglog *ll);
double est_VarianceTimeFit (proc_Process *pr, th_loglog *ll);
double est_AbsoluteMomentsTimeFit (proc_Process *pr, int mom, th_loglog *ll);
double est_HiguchiFit (proc_Process *pr, th_loglog *ll);
double est_DetrendedFluctuationAnalysisFit (proc_Process *pr, th_loglog *ll);
double est_PeriodogramFit (proc_Process *pr, th_loglog *ll);

#endif
