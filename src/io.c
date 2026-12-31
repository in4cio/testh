/*
 * Printing, errors, checks of arguments, and text files of numbers.
 */
#include "io.h"
#include "util.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <ctype.h>
#include <stdarg.h>
#include <errno.h>


/* longest number, in characters, that io_FileGetNum keeps in full */
#define IO_NUM_MAX 512

/* What the process interface prints; see io.h for the levels. The array
 * interface (testh.h) sets TestHVerbosity to TestH_NONE during each call. */
verb TestHVerbosity	  = TestH_MEDIUM;
int  TestHPrintPlain  = OFF;
int  TestHPrintSep    = ON;
int  TestHPrintHeader = ON;
int  TestHPrintMemCPU = OFF;
int  TestHEstPrintH   = ON;
int  TestHEstWrToFile = OFF;

/* Printouts */

/* Summary of the process interface. */
void io_PrintTestH (void)
{
	if (TestHVerbosity > TestH_NONE && TestHPrintPlain == OFF) {
		io_PrintSep ();
		fprintf (stdout, 
			" TestH -- API Summary\n\n"
			" - proc.h (process)\n"
			"\t* struct proc_Process\n"
			"\t* struct proc_ScalesConfig\n"
			"\t* enum tosig\n"
				"\t\tTestH_fGn\n"
				"\t\tTestH_fBm\n"
			"\t* enum tos\n"
				"\t\tTestH_INC\n"
				"\t\tTestH_RAND\n"
				"\t\tTestH_POW\n"
			"\tproc_Create{Process/Scales[Time]/Points/ScalesConfig}\n"
			"\tproc_Delete{Process/Scales/Points}\n"
			"\tproc_Print{Process/Scales/Points}\n"
			"\tproc_Check{Process/Scales/Points/ScalesConfig}\n"
			"\tproc_PrintProcessStruct\n"
			"\tproc_SizeOfProcess\n"
			"\tproc_Normalize\n"
			"\tproc_FractionalGaussianNoise\n"
			"\tproc_FractionalBrownianMotion\n"
			" - gen.h (generators)\n"
			"\t* enum gen\n"
				"\t\tTestH_EG\n"
				"\t\tTestH_RF\n"
				"\t\tTestH_RFM\n"
				"\t\tTestH_RFT\n"
				"\t\tTestH_Gauss\n"
				"\t\tTestH_AR\n"
				"\t\tTestH_fBmSGA\n"
				"\t\tTestH_3SPG\n"
				"\t\tTestH_Hosk\n"
			"\tgen_ExternGen\n"
			"\tgen_ReadFile[Time]\n"
			"\tgen_Gaussian\n"
			"\tgen_AggRenewal\n"
			"\tgen_fBmSequentialGenerationAlgorithm\n"
			"\tgen_SimpleSelfSimilarProcessGenerator\n"
			"\tgen_Hosking\n"
			" - est.h (estimators)\n"
			"\t* enum est\n"
				"\t\tTestH_RS\n"
				"\t\tTestH_VT\n"
				"\t\tTestH_AMT\n"
				"\t\tTestH_EBP\n"
			"\test_RescaledRangeStatistics\n"
			"\test_VarianceTime\n"
			"\test_AbsoluteMomentsTime\n"
			"\test_EmbeddedBranchingProcess\n"
			" - batt.h (batteries)\n"
			"\tbatt_Standard\n"
			"\n");
	}
}

/* The usage line params, the program argv, and where it runs. */
void io_PrintInit (
	const char *params,
	const char *argv)
{
	if (TestHVerbosity > TestH_NONE && TestHPrintPlain == OFF) {
		fprintf (stdout, "\n Usage: %s\n\n", params);
		char *host = util_GetHostname (), *cwd = util_GetCwd ();
		const char *user = util_GetUsername (); /* not ours to free */
		fprintf (stdout, "\thost: %s\n", host ? host : "unknown");
		fprintf (stdout, "\tuser: %s\n", user ? user : "unknown");
		fprintf (stdout, "\t cwd: %s\n", cwd ? cwd : "unknown");
		free (host);
		free (cwd);
		fprintf (stdout, "\t bin: %s\n\n", argv);
	}
}

/* The last line of a program. */
void io_PrintDone (void) 
{
	if (TestHVerbosity > TestH_NONE && TestHPrintPlain == OFF)
		fprintf (stdout, "\n\n done!\n\n");
}

/* A line between parts of the output. */
void io_PrintSep (void) 
{
	if (TestHVerbosity > TestH_NONE && 
		TestHPrintSep == ON && TestHPrintPlain == OFF)
		fprintf (stdout, "\n%s- - - - - - - - - - - - - - "
			"- - - - - - - - - - - - - -%s\n\n",
			CGRAY_GRAY, CRESET);
}
void io_PrintError (
	const int err,
	const char *format,
	...)
{
	/* non-fatal: silent when the caller asked for no output */
	if (TestHVerbosity > TestH_NONE) {
		va_list args;
		va_start (args, format);
		fprintf (stderr, "\n[!] %sERROR%s %d: %s\n",
			CRED_ORANGE, CRESET, err, strerror (err));
		fprintf (stderr, "%s:%d: ", __FILE__, __LINE__);
		vfprintf (stderr, format, args);
		va_end (args);
		fprintf (stderr, "\n\n");
	}
}
void io_PrintErr (
	const int err,
	const char *format,
	...)
{
	/* fatal: always printed. Only for invalid arguments and for files that
	 * cannot be read or written, never for lack of memory */
	va_list args;
	va_start (args, format);
	fprintf (stderr, "\n[!] %sERROR%s %d: %s\n",
		CRED_ORANGE, CRESET, err, strerror (err));
	fprintf (stderr, "%s:%d: ", __FILE__, __LINE__);
	vfprintf (stderr, format, args);
	va_end (args);
	fprintf (stderr, "\n\n");
	exit (EXIT_FAILURE);
}

/* OK if h is in [0, 1), ERR otherwise. */
int io_CheckH (
	double h)
{
	return h < 0.0 || h >= 1.0 
		? ERR
		: OK; 
}

/* 1 if num is a power of two, 0 otherwise. */
int io_CheckPowerOfTwo (
	int num)
{
	return (num != 0) && ((num & (num - 1)) == 0);        
}

/* The largest e with b^e <= num, up to rounding. */
int io_PowerOfExp (
	int num,
	int b)
{
	if (num <= 0 || b <= 0)
		io_PrintErr (ERR, "invalid parameters in"
			" io_PowerOfExp");
	return (int) (log (num) / log (b));
}

/* OK if num is a power of b, 0 otherwise. */
int io_CheckPowerOf (
	int num,
	int b)
{
	if (num <= 0 || b <= 0)
		io_PrintErr (ERR, "invalid parameters in"
			" io_CheckPowerOf");
	// return fabs (remainder (log (num), log (b))) == 0.0;
	double d = log (abs (num)) / log (abs (b));

	if ((num > 0 && b > 0) || (num < 0 && b < 0)) {
		if (d == (int) d)
			return OK;
		else
			return 0;
	} else if (num > 0 && b < 0) {
		if ((int) d % 2 == 0)
			return OK;
		else
			return 0;
	} else
		return 0;
}

/* fopen and fclose that end the program when they fail. */
FILE* io_FileOpen (
	const char *path,
	const char *mode)
{
	FILE *f;
	errno = 0;
	if ((f = fopen (path, mode)) == NULL)
		io_PrintErr (errno, "fopen failed opening %s in"
			" io_OpenFile", path);
	return f;
}
void io_FileClose (
	const char 	*path,
	FILE 		*f)
{
	errno = 0;
	if (f != NULL && 
		fclose (f) == EOF)
			io_PrintErr (errno, "fclose failed closing %s in"
				" io_FileClose", path);
}

/* Creates an empty file, or empties the one that is there. */
void io_FileClean (
	const char *path)
{
	FILE *f = io_FileOpen (path, "w");
	io_FileClose (path, f);
}

/* The number of newlines from the position of f to the end. */
int io_FileLines (
	FILE *f)
{
	if (f == NULL)
		io_PrintErr (ERR, "invalid FILE pointer (NULL) in"
			" io_FileLines");
	int l = 0, ch = 0;
	while (EOF != (ch = fgetc(f))) {
		if (ch == '\n')
			l++;
	}
	return l;
}

/* How many numbers the next line of f has, for a file of columns read with
 * io_FileGetNum. */
int io_FileColumns (
	FILE *f)
{
	if (f == NULL)
		io_PrintErr (ERR, "invalid FILE pointer (NULL) in"
			" io_FileColumns");
	int c = 0, fl = 0;
	double d;
	for (;;) {
		fl = io_FileGetNum (f, &d, TestH_RFM); 
		if (fl == OK || fl == TestH_RFM)
			c++;
		if (fl == TestH_RFM)
			break;
	}
	return c;
}

int io_FileGetNum (
	FILE 	*f,
	double 	*p,
	gen 	g)
{
	/*
	 * Reads the next number into p, whatever separates it from the previous
	 * one. A number is digits with at most one decimal separator, a point or
	 * a comma, and a minus sign somewhere before them; there is no exponent.
	 * Only a number followed by another character is recognised, so the last
	 * line of a file must end in a newline. Returns TestH_RFM for the last
	 * number of a line when g is TestH_RFM, OK for any other number, and EOF
	 * when there are no more.
	 */
	if (f == NULL || p == NULL)
		io_PrintErr (ERR, "invalid FILE or double pointer (NULL) in"
			" io_FileGetNum");

	char str[IO_NUM_MAX + 1];
	/* length so far; minus sign seen; separator seen; separator stored */
	int s = 0, minus = 0, point = 0, stored = 0, ch;

	while (EOF != (ch = fgetc (f))) {
		if (ch == '-')
			minus = 1;
		else if ((ch == '.' || ch == ',') && !point) {
			if (s > 0)
				point = 1;
		}
		else if (isdigit (ch)) {
			if (s == 0 && minus)
				str[s++] = '-';
			if (point && !stored && s < IO_NUM_MAX) {
				str[s++] = '.';
				stored = 1;
			}
			if (s < IO_NUM_MAX)
				str[s++] = (char) ch;
		}
		else if (s > 0) {
			str[s] = '\0';
			*p = atof (str);
			return g == TestH_RFM && ch == '\n' ? TestH_RFM : OK;
		}
	}
	return EOF;
}

/* Writes the line "d1 d2" to a file; mode is "a" to append or "w" to start again. */
void io_FileWr (
	const char 		*path,
	const char 		*mode,
	const double 	d1,
	const double 	d2)
{
	FILE *f = io_FileOpen (path, mode);	
	fprintf (f, "%lf %lf\n", d1, d2);
	io_FileClose (path, f);
}
