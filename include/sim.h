/* cldoc:begin-category(sim.h) 
* sim.h provides generators which can simulate a certain kind of data.
*/

#ifndef __TESTH_SIMULATORS__
#define __TESTH_SIMULATORS__

#include "proc.h"
#include "gen.h"

/* Simulates n packets on a link of bandwidth B with mean load L. The sizes are
 * drawn from the file pkts, one per line, and the gaps between packets, at
 * least Imin, follow generator g with Hurst parameter h. The points of the
 * result are the sizes and its times the arrival times. NULL when memory runs
 * out.
*/
proc_Process* sim_NetworkTraffic (gen g, int n, double h, 
	int B, double L, int Imin, const char *pkts);


#endif /* __TESTH_SIMULATORS__ */

/* cldoc:end-category(sim.h) */
