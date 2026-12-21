/* Section 7 of the paper: generate exact fGn with H = 0.8 and run every
 * estimator on it. The Python version is usage.py; both print the same
 * estimates because the same seed gives the same series. */
#include <stdio.h>
#include <stdlib.h>
#include "testh.h"

int main(void) {
  size_t n = 4096;
  double *x = malloc(n * sizeof(double));
  th_result r;

  th_status st = th_generate(TH_GEN_DAVIES_HARTE, 0.8, n, TH_FGN, 42,
                             NULL, x);
  if (st != TH_OK) {
    fprintf(stderr, "%s\n", th_status_message(st));
    return 1;
  }
  for (int e = TH_EST_RS; e <= TH_EST_MLE; e++)
    if (th_estimate((th_estimator) e, x, n, TH_FGN, NULL, &r) == TH_OK)
      printf("%-14s H = %.3f  SE = %.3f\n", th_estimator_name(e),
             r.h, r.se);
  free(x);
  return 0;
}
