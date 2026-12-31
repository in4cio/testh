/*
 * Memory, time, sorting and information about the system.
 */
/* gethostname and getcwd are POSIX, not C11 */
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif

#include "util.h"
#include "io.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdarg.h>
#include <errno.h>
#include <time.h>
#include <ctype.h>
#include <sys/param.h>
#include <unistd.h>


// #ifdef WINDOWS
#if defined(__WIN32) || defined(__WIN64) || defined(__TOS_WIN__) || defined(__WINDOWS__)
	#include <direct.h>
	#define TESTH_GetCwd	_getcwd
	#define TESTH_Username	"USERNAME"
#else
// #elif defined(unix) || defined(__unix__) || defined(__unix)
	#include <unistd.h>
	#define TESTH_GetCwd	getcwd
	#define TESTH_Username	"USER"
#endif

#ifndef HOST_NAME_MAX
	#define HOST_NAME_MAX 255
#endif


/* set when an allocation fails, until util_MemClearFailed */
static int util_memFailed = 0;

/*
 * Memory. A failed allocation returns NULL and is remembered, so that a
 * caller that only gets a number or a NULL process back can tell "out of
 * memory" from other failures. A size of zero is a programming error and,
 * like every invalid argument to the process interface, ends the program.
 */
static void* util_MemCheck (
	void 		*p,
	const char 	*func)
{
	if (p == NULL) {
		util_memFailed = 1;
		io_PrintError (ENOMEM, "allocation failed in %s", func);
	}
	return p;
}

int util_MemHasFailed (void)
{
	return util_memFailed;
}

void util_MemClearFailed (void)
{
	util_memFailed = 0;
}

void* util_MemMalloc (
	size_t num)
{
	if (num == 0)
		io_PrintErr (ERR, "invalid size (0) in"
			" util_MemMalloc");
	return util_MemCheck (malloc (num), "util_MemMalloc");
}

void* util_MemCalloc (
	size_t num,
	size_t size)
{
	if (num == 0 || size == 0)
		io_PrintErr (ERR, "invalid num/size (0) in"
			" util_MemCalloc");
	return util_MemCheck (calloc (num, size), "util_MemCalloc");
}

/* on failure p is still allocated and still the caller's to free */
void* util_MemRealloc (
	void 	*p,
	size_t 	num)
{
	if (num == 0)
		io_PrintErr (ERR, "invalid size (0) in"
				" util_MemRealloc");
	return util_MemCheck (realloc (p, num), "util_MemRealloc");
}

void* util_MemFree (
	void *p)
{
	if (p != NULL) {
		free (p);
	}
	return NULL;
}

/* Bytes to megabytes. */
static double util_MemMB (
	long int B)
{
	return (double) B / (1024 * 1024);
}

/* Prints an amount of memory, if TestHPrintMemCPU is ON. */
void util_MemWr (
	long int B)
{
	if (TestHVerbosity > TestH_NONE &&
		TestHPrintPlain == OFF && TestHPrintMemCPU == ON) {
		if (B < 0)
			io_PrintError (ERR, "negative bytes in"
				" util_MemWr");
		fprintf (stdout, "\n\t  Memory: %5.6lf MB\n",
			util_MemMB (B));
	}
}

/* Stores the CPU time used so far in *c. */
void util_TimeIt (
	clock_t *c)
{
	errno = 0;
	if ((*c = clock ()) == (clock_t) -1 )
		io_PrintError (errno, "clock failed to determine clock time in"
			" util_TimeIt");
}

/* Prints the CPU time since util_TimeIt stored *start, if TestHPrintMemCPU is ON,
 * and invalidates *start. */
void util_TimeWr (
	clock_t *start)
{
	if (TestHVerbosity > TestH_NONE &&
		TestHPrintPlain == OFF && TestHPrintMemCPU == ON) {
		clock_t end;
		util_TimeIt (&end);
		if (*start != (clock_t) -1 && end != (clock_t) -1)
			fprintf (stdout, "\tCPU time: %5.6lf s\n\n",
				((double) (end - *start)) / CLOCKS_PER_SEC);
		else
			io_PrintError (ERR, "invalid clock_t structures (-1) in"
				" util_TimeWr");
		end = (clock_t) -1;
	}
	*start = (clock_t) -1;
}

/* Starts counting again. */
void util_TimeReset (
	clock_t *c) {
	if (c != NULL) {
		*c = (clock_t) -1;
		util_TimeIt (c);
	}
}

/* Copies size elements of v to v2, which has room for them. */
void util_Copy (
	double 	*v,
	double	*v2,
	int 	size)
{	
	if (v == NULL || v2 == NULL || size <= 0) {
		io_PrintError (ERR, "invalid parameters in"
			" util_Copy");
		return;
	}
	memcpy (v2, v, size * sizeof (double));
}

/* Sorts v in increasing order. */
void util_BubbleSort (
	double 	*v, 
	int 	size)
{
	if (v == NULL || size <= 0) {
		io_PrintError (ERR, "invalid parameters in"
			" util_BubbleSort");
		return;
	}

	int i, j;
	double p;
	for (i=0; i<size; i++) {
		for (j=1; j<size-i; j++) {
			if (v[j-1] > v[j]) {
				p = v[j-1];
				v[j-1] = v[j];
				v[j] = p;
			}
		}
	}
}

/* Name of the machine. The caller frees it; NULL if it is not known or memory
 * runs out. */
char* util_GetHostname (void) 
{
	errno = 0;
	char *host = (char*) util_MemCalloc (HOST_NAME_MAX + 1, sizeof (char));
	if (host == NULL)
		return NULL;
	if (gethostname (host, HOST_NAME_MAX) != 0) {
		io_PrintError (errno, "gethostname failed to determine hostname in"
			" util_GetHostname");
		util_MemFree (host);
		return NULL;
	}
	return host;
}

/* Name of the user, from the environment; not to be freed. NULL if it is not
 * known. */
char* util_GetUsername (void) 
{
	errno = 0;
	char *user = NULL;
#ifdef HAVE_UNISTD_H
	user = getlogin ();
#else
	user = getenv (TESTH_Username);
#endif
	if (user == NULL)
		io_PrintError (errno, "Unable to determine username in"
			" util_GetUsername");
	return user;
}

/* The current directory, as util_GetHostname. */
char* util_GetCwd (void) 
{
	errno = 0;
	char *cwd = (char*) util_MemMalloc (MAXPATHLEN * sizeof (char));
	if (cwd == NULL)
		return NULL;
	if (!TESTH_GetCwd (cwd, MAXPATHLEN)) {
		io_PrintError (errno, "getcwd failed to determine current working directory in"
			" util_GetCwd");
		util_MemFree (cwd);
		return NULL;
	}
	cwd[MAXPATHLEN - 1] = '\0';
	return cwd;
}
