
#include "func.h"
#include "io.h"
#include "stat.h"

#include <stdlib.h>
#include <math.h>
#include <float.h>
#include <time.h>


/*
 * Numerical integration and the regularised upper incomplete gamma function.
 * Both are written from the textbook definitions (composite Simpson rule;
 * power series and Lentz continued fraction for Q(a, x)).
 */

#define FUNC_EPS      1.0e-10
#define FUNC_ITMAX    500
#define FUNC_TINY     1.0e-300
#define FUNC_SIMP_MAX 24

double func_qsimp (
	dist 	d,
	double 	a,
	double 	b)
{
	/* Composite Simpson rule, doubling the number of panels until two
	 * successive values agree to a relative 1e-8. */
	int k;
	long i, n = 2;
	double h, s, prev = 0.0;

	for (k=0; k<FUNC_SIMP_MAX; k++, n *= 2) {
		h = (b - a) / n;
		s = dist_PDFProb (d, a) + dist_PDFProb (d, b);
		for (i=1; i<n; i++)
			s += (i % 2 ? 4.0 : 2.0) * dist_PDFProb (d, a + i * h);
		s *= h / 3.0;
		if (k > 3 && fabs (s - prev) <= 1.0e-8 * fabs (s))
			return s;
		prev = s;
	}
	io_PrintError (ERR, "no convergence in"
			" func_qsimp");
	return prev;
}

static double func_GammaPSeries (
	double a,
	double x)
{
	/* P(a, x) = x^a e^-x / Gamma(a+1) * sum_n x^n / ((a+1)...(a+n)) */
	int n;
	double term = 1.0 / a, sum = term;
	for (n=1; n<FUNC_ITMAX; n++) {
		term *= x / (a + n);
		sum += term;
		if (fabs (term) < fabs (sum) * FUNC_EPS)
			break;
	}
	return sum * exp (-x + a * log (x) - lgamma (a));
}

static double func_GammaQFraction (
	double a,
	double x)
{
	/* Q(a, x) through its continued fraction, evaluated with Lentz's method */
	int i;
	double an, b = x + 1.0 - a, c = 1.0 / FUNC_TINY, d = 1.0 / b, h = d, del;
	for (i=1; i<FUNC_ITMAX; i++) {
		an = -i * (i - a);
		b += 2.0;
		d = an * d + b;
		if (fabs (d) < FUNC_TINY) d = FUNC_TINY;
		c = b + an / c;
		if (fabs (c) < FUNC_TINY) c = FUNC_TINY;
		d = 1.0 / d;
		del = d * c;
		h *= del;
		if (fabs (del - 1.0) < FUNC_EPS)
			break;
	}
	return exp (-x + a * log (x) - lgamma (a)) * h;
}

double func_gammq (
	double a,
	double x)
{
	if (x < 0.0 || a <= 0.0)
		io_PrintErr (ERR, "invalid parameters in"
			" func_gammq");
	if (x == 0.0)
		return 1.0;
	if (x < a + 1.0)
		return 1.0 - func_GammaPSeries (a, x);
	return func_GammaQFraction (a, x);
}


/* Greatest common divisor. */
long func_GCDR (long a, long b)
{
	if (a == 0) return b;
	return func_GCDR (b % a, a);
}


/*
 * In-place fast Fourier transform of inputComplex, whose length n is a power
 * of two, with exp (-2 pi i k m / n) and no scaling. Splits the input into its
 * even and odd elements, transforms each half and combines them; the two
 * arrays swap roles at each level. temporaryComplex has room for n elements.
 */
void func_FastFourierTransform (
	func_complexNumber *inputComplex,
	int n,
	func_complexNumber *temporaryComplex)
{
	if(n < 1) return;

    int k,m;

    func_complexNumber staticInputComplex;
    func_complexNumber staticTemporaryComplex;
    func_complexNumber *pointerInputComplex;
    func_complexNumber *pointerTemporaryComplex;

    pointerTemporaryComplex = temporaryComplex;
    pointerInputComplex = temporaryComplex + n / 2;


    for(k=0; k<n/2; k++) {
      pointerTemporaryComplex[k].real = inputComplex[2 * k].real;
      pointerTemporaryComplex[k].imag = inputComplex[2 * k].imag;
      pointerInputComplex[k].real = inputComplex[2 * k + 1].real;
      pointerInputComplex[k].imag = inputComplex[2 * k + 1].imag;
    }
    
    func_FastFourierTransform(pointerTemporaryComplex, n/2, inputComplex);

    func_FastFourierTransform(pointerInputComplex, n/2, inputComplex);

    for(m=0; m<n/2; m++) {
      staticTemporaryComplex.real = cos(2 * PI * m / (double)n);
      staticTemporaryComplex.imag = -sin(2 * PI * m / (double)n);
      staticInputComplex.real = staticTemporaryComplex.real * pointerInputComplex[m].real - staticTemporaryComplex.imag * pointerInputComplex[m].imag;
      staticInputComplex.imag = staticTemporaryComplex.real * pointerInputComplex[m].imag + staticTemporaryComplex.imag * pointerInputComplex[m].real;
      inputComplex[    m    ].real = pointerTemporaryComplex[m].real + staticInputComplex.real;
      inputComplex[    m    ].imag = pointerTemporaryComplex[m].imag + staticInputComplex.imag;
      inputComplex[m + n / 2].real = pointerTemporaryComplex[m].real - staticInputComplex.real;
      inputComplex[m + n / 2].imag = pointerTemporaryComplex[m].imag - staticInputComplex.imag;
    }

  return;
}


/* y[i] is the sum of x[0..i], each less xb. */
void func_CumulativeSums (
	double 	*x,
	double 	*y,
	double 	xb,
	int 	N)
{
	int i;
	for (i=0; i<N; i++) {
		if (i == 0)
			y[i] = x[i] - xb;
		else
			y[i] = y[i-1] + (x[i] - xb);
	}
}
