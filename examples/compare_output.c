/*
 * Compares the output of a program with a file of expected output:
 *
 *   compare_output EXPECTED ACTUAL
 *
 * Both are split into words at spaces and commas. Numbers may differ by 0.002
 * or by one part in 10^5, because mathematical functions are rounded
 * differently on different systems; every other word must be the same. The word
 * * in the expected file matches anything, for running times. Prints the first
 * difference and returns 1 if there is one.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define WORD 256

/* the next word in w; 0 at the end of the file. Counts lines in *line. */
static int Next (FILE *f, char *w, int *line)
{
	int c, n = 0;
	while ((c = fgetc (f)) != EOF) {
		if (strchr (" ,\t\r\n[]", c) != NULL) {
			if (n > 0) {
				ungetc (c, f);
				break;
			}
			if (c == '\n')
				++*line;
		} else if (n < WORD - 1)
			w[n++] = (char) c;
	}
	w[n] = '\0';
	return n > 0;
}

static int Same (const char *a, const char *b)
{
	char *ea, *eb;
	double x, y;
	if (strcmp (a, b) == 0 || strcmp (a, "*") == 0)
		return 1;
	x = strtod (a, &ea);
	y = strtod (b, &eb);
	return ea != a && eb != b && strcmp (ea, eb) == 0 &&
		fabs (x - y) <= fmax (0.002, 1e-5 * fabs (x));
}

int main (int argc, char **argv)
{
	char a[WORD], b[WORD];
	int la = 1, lb = 1, more_a, more_b;
	FILE *fa, *fb;

	if (argc != 3 || (fa = fopen (argv[1], "r")) == NULL ||
		(fb = fopen (argv[2], "r")) == NULL) {
		fprintf (stderr, "usage: compare_output EXPECTED ACTUAL\n");
		return 2;
	}
	do {
		more_a = Next (fa, a, &la);
		more_b = Next (fb, b, &lb);
		if (more_a != more_b || (more_a && !Same (a, b))) {
			printf ("line %d: expected \"%s\", got \"%s\"\n", la, a, b);
			return 1;
		}
	} while (more_a);
	printf ("the output is as expected\n");
	return 0;
}
