// Thin nanobind layer over include/testh.h. Argument checking and status
// codes stay in C; this file only moves arrays and maps status to Python
// exceptions. The C core keeps global state (RNG, verbosity), so the GIL
// is held throughout.
#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>
#include <nanobind/stl/pair.h>

#include <cstdlib>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

extern "C" {
#include "testh.h"
}

namespace nb = nanobind;
using Array1D = nb::ndarray<nb::numpy, double, nb::ndim<1>>;
using InArray = nb::ndarray<const double, nb::ndim<1>, nb::c_contig, nb::device::cpu>;

static void check (th_status st)
{
	if (st == TH_OK)
		return;
	std::string msg = th_status_message (st);
	switch (st) {
		case TH_ENOMEM:  throw std::bad_alloc ();
		case TH_EFAILED: throw std::runtime_error (msg);
		default:         throw nb::value_error (msg.c_str ());
	}
}

static Array1D generate (int g, double h, size_t n, int sig, uint64_t seed,
	int renewal_sources, int levels, double phi, double theta, int msc_lags,
	int msc_window_log2)
{
	th_gen_options o = th_gen_default_options ();
	o.renewal_sources = renewal_sources;
	o.levels = levels;
	o.arfima_phi = phi;
	o.arfima_theta = theta;
	o.msc_lags = msc_lags;
	o.msc_window_log2 = msc_window_log2;

	double *out = new double[n > 0 ? n : 1];
	th_status st = th_generate ((th_generator) g, h, n, (th_signal) sig, seed, &o, out);
	if (st != TH_OK) {
		delete[] out;
		check (st);
	}
	nb::capsule owner (out, [] (void *p) noexcept { delete[] (double *) p; });
	return Array1D (out, {n}, owner);
}

static Array1D own (double *p, size_t n)
{
	nb::capsule owner (p, [] (void *q) noexcept { free (q); });
	return Array1D (p, {n}, owner);
}

// (h, se, r2, None or (x, y, weight, slope, intercept, r2))
static nb::tuple estimate (int e, InArray x, int sig,
	int scale_min, int scale_max, int moment, int ebp_levels,
	double bandwidth, int wavelet_moments, bool loglog)
{
	th_est_options o = th_est_default_options ();
	o.scale_min_log2 = scale_min;
	o.scale_max_log2 = scale_max;
	o.moment = moment;
	o.ebp_levels = ebp_levels;
	o.bandwidth_exponent = bandwidth;
	o.wavelet_moments = wavelet_moments;
	th_result r;
	th_loglog ll;
	check (th_estimate_loglog ((th_estimator) e, x.data (), x.shape (0),
		(th_signal) sig, &o, &r, loglog ? &ll : nullptr));
	if (!loglog || ll.n == 0)
		return nb::make_tuple (r.h, r.se, r.r2, nb::none ());
	// the arrays pass to NumPy, which frees them
	return nb::make_tuple (r.h, r.se, r.r2, nb::make_tuple (own (ll.x, ll.n),
		own (ll.y, ll.n), own (ll.weight, ll.n), ll.slope, ll.intercept, ll.r2));
}

static std::vector<std::pair<std::string, int>> generator_ids ()
{
	std::vector<std::pair<std::string, int>> v;
	for (int i=0; i<64; i++)
		if (const char *s = th_generator_name ((th_generator) i))
			v.emplace_back (s, i);
	return v;
}

static std::vector<std::pair<std::string, int>> estimator_ids ()
{
	std::vector<std::pair<std::string, int>> v;
	for (int i=0; i<64; i++)
		if (const char *s = th_estimator_name ((th_estimator) i))
			v.emplace_back (s, i);
	return v;
}

NB_MODULE (_core, m)
{
	th_gen_options g = th_gen_default_options ();
	th_est_options e = th_est_default_options ();

	m.attr ("API_VERSION") = TESTH_API_VERSION;
	m.attr ("FGN") = (int) TH_FGN;
	m.attr ("FBM") = (int) TH_FBM;
	m.attr ("DEFAULT_RENEWAL_SOURCES") = g.renewal_sources;
	m.attr ("DEFAULT_LEVELS") = g.levels;
	m.attr ("DEFAULT_MSC_LAGS") = g.msc_lags;
	m.attr ("DEFAULT_MSC_WINDOW_LOG2") = g.msc_window_log2;
	m.attr ("DEFAULT_SCALE_MIN") = e.scale_min_log2;
	m.attr ("DEFAULT_SCALE_MAX") = e.scale_max_log2;
	m.attr ("DEFAULT_MOMENT") = e.moment;
	m.attr ("DEFAULT_EBP_LEVELS") = e.ebp_levels;
	m.attr ("DEFAULT_BANDWIDTH") = e.bandwidth_exponent;
	m.attr ("DEFAULT_WAVELET_MOMENTS") = e.wavelet_moments;

	m.def ("generate", &generate);
	m.def ("estimate", &estimate);
	m.def ("generator_ids", &generator_ids);
	m.def ("estimator_ids", &estimator_ids);
}
