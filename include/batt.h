/* cldoc:begin-category(batt.h) 
* batt.h provides batteries to compare various target hurst parameter values with the ones estimated for a defined generator.
*/

#ifndef __TESTH_BATTERIES__
#define __TESTH_BATTERIES__

#include "proc.h"
#include "gen.h"


/* Prints a table with the mean and standard deviation of the R/S and
 * variance-time estimates over sim processes of n points from generator g, for
 * H = h1, h1 + inc, ..., h2.
*/
void batt_Generator (gen g, int n, int sim, double h1, double h2, double inc, 
	proc_ScalesConfig *conf);

/* Prints the R/S and variance-time estimates of one process, which must not
 * have scales yet.
*/
void batt_Process (proc_Process *pr, proc_ScalesConfig *conf);

#endif /* __TESTH_BATTERIES__ */

/* cldoc:end-category(batt.h) */
