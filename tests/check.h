/* Minimal assertion helpers for the TestH test suite (no dependencies). */
#ifndef TESTH_CHECK_H
#define TESTH_CHECK_H

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static int check_failures = 0;

#define CHECK(cond) do { if (!(cond)) { \
	fprintf (stderr, "%s:%d: check failed: %s\n", __FILE__, __LINE__, #cond); \
	check_failures++; } } while (0)

#define CHECK_NEAR(a, b, tol) do { double _a = (a), _b = (b); \
	if (!(fabs (_a - _b) <= (tol))) { \
	fprintf (stderr, "%s:%d: |%s - %s| = |%.6g - %.6g| > %g\n", \
		__FILE__, __LINE__, #a, #b, _a, _b, (double) (tol)); \
	check_failures++; } } while (0)

#define CHECK_DONE() do { \
	if (check_failures) fprintf (stderr, "%d check(s) failed\n", check_failures); \
	return check_failures ? EXIT_FAILURE : EXIT_SUCCESS; } while (0)

#endif
