"""Tests of the Python bindings, with NumPy reference computations."""

import math

import numpy as np
import pytest

import testh


def fgn_acov(h, n):
    k = np.arange(n, dtype=float)
    return 0.5 * (np.abs(k + 1) ** (2 * h) - 2 * k ** (2 * h) + np.abs(k - 1) ** (2 * h))


def toeplitz(c):
    n = len(c)
    i = np.arange(n)
    return c[np.abs(i[:, None] - i[None, :])]


def golden(f, a, b, tol=1e-9):
    g = (math.sqrt(5) - 1) / 2
    c, d = b - g * (b - a), a + g * (b - a)
    while b - a > tol:
        if f(c) < f(d):
            b, d = d, c
            c = b - g * (b - a)
        else:
            a, c = c, d
            d = a + g * (b - a)
    return (a + b) / 2


def periodogram(x):
    n = len(x)
    m = (n - 1) // 2
    I = np.abs(np.fft.fft(x - x.mean())[1 : m + 1]) ** 2 / (2 * np.pi * n)
    lam = 2 * np.pi * np.arange(1, m + 1) / n
    return lam, I


# --- interface -------------------------------------------------------------

def test_names():
    assert "davies-harte" in testh.generators()
    assert "arfima" in testh.generators()
    assert {"whittle", "local-whittle", "gph", "wavelet", "mle"} <= set(testh.estimators())


@pytest.mark.parametrize("method", testh.generators())
def test_generate_reproducible(method):
    a = testh.generate(method, 0.7, 1024, seed=5)
    b = testh.generate(method, 0.7, 1024, seed=5)
    c = testh.generate(method, 0.7, 1024, seed=6)
    assert a.shape == (1024,) and a.dtype == np.float64
    assert np.array_equal(a, b)
    assert not np.array_equal(a, c)
    assert np.all(np.isfinite(a))


@pytest.mark.parametrize("method", ["davies-harte", "hosking", "cholesky", "arfima"])
def test_fbm_is_cumsum(method):
    noise = testh.generate(method, 0.3, 500, seed=9)
    path = testh.generate(method, 0.3, 500, signal="fbm", seed=9)
    np.testing.assert_allclose(path, np.cumsum(noise), rtol=1e-9, atol=1e-9)


def test_random_seed_when_omitted():
    assert not np.array_equal(testh.generate("gaussian", 0.5, 100),
                              testh.generate("gaussian", 0.5, 100))


def test_errors():
    with pytest.raises(ValueError, match="unknown generator"):
        testh.generate("nope", 0.7, 100)
    with pytest.raises(ValueError, match="Hurst"):
        testh.generate("renewal", 0.3, 100)
    with pytest.raises(ValueError):
        testh.generate("cholesky", 0.7, 5000)
    with pytest.raises(ValueError):
        testh.generate("arfima", 0.7, 100, phi=1.0)
    with pytest.raises(ValueError):
        testh.generate("hosking", 0.7, 0)
    with pytest.raises(ValueError, match="seed"):
        testh.generate("hosking", 0.7, 10, seed=-1)
    with pytest.raises(ValueError, match="unknown estimator"):
        testh.estimate("nope", np.zeros(100))
    with pytest.raises(ValueError, match="too short"):
        testh.estimate("dfa", [1.0, 2.0, 3.0])
    with pytest.raises(ValueError, match="one-dimensional"):
        testh.estimate("dfa", np.zeros((10, 10)))
    with pytest.raises(ValueError):
        testh.estimate("dfa", np.full(1000, np.nan))
    with pytest.raises(ValueError):
        testh.estimate("gph", np.ones(1000), bandwidth=1.5)
    with pytest.raises(ValueError, match="signal"):
        testh.estimate("dfa", np.zeros(1000), signal="xyz")


def test_estimate_accepts_lists_and_views():
    x = testh.generate("davies-harte", 0.7, 8192, seed=3)
    a = testh.estimate("dfa", x)
    assert testh.estimate("dfa", list(x)).h == a.h
    y = np.empty(2 * len(x))
    y[::2] = x
    assert testh.estimate("dfa", y[::2]).h == a.h


@pytest.mark.parametrize("method", [m for m in testh.estimators() if m not in ("ebp",)])
def test_every_estimator_recovers_h(method):
    n = 1024 if method == "mle" else 8192
    x = testh.generate("davies-harte", 0.7, n, seed=11)
    r = testh.estimate(method, x)
    assert abs(r.h - 0.7) < 0.1
    assert math.isnan(r.se) == (method not in ("whittle", "local-whittle", "gph", "wavelet", "mle"))
    # differencing the cumulative sum gives x back up to rounding; the
    # optimisers stop at 1e-7
    rp = testh.estimate(method, np.cumsum(x), signal="fbm")
    assert rp.h == pytest.approx(r.h, abs=1e-6)


@pytest.mark.parametrize("method", testh.stream_generators())
@pytest.mark.parametrize("signal", ["fgn", "fbm"])
def test_stream_matches_generate(method, signal):
    opts = dict(signal=signal, seed=5, levels=8, msc_window_log2=6)
    x = testh.generate(method, 0.7, 2000, **opts)
    s = testh.Stream(method, 0.7, **opts)
    other = testh.Stream(method, 0.7, seed=6)
    got = [s.read(700)]
    other.read(33)
    testh.generate(method, 0.7, 11, seed=1)
    got.append([next(s) for _ in range(300)])
    got.append(s.read(0))
    got.append(s.read(1000))
    assert np.array_equal(np.concatenate(got), x)


@pytest.mark.parametrize("method, levels", [("fbm-sga", 32), ("3spg", 17)])
def test_levels_are_chosen_from_the_length(method, levels):
    def gen(n, **opts):
        return testh.generate(method, 0.8, n, seed=3, **opts)

    assert np.array_equal(gen(65536), gen(65536, levels=16))
    assert np.array_equal(gen(65537), gen(65537, levels=levels))
    assert not np.array_equal(gen(65537), gen(65537, levels=16))
    with pytest.raises(ValueError):
        testh.Stream(method, 0.8, levels=0)


def test_stream_iterates_and_checks_arguments():
    assert testh.stream_generators() == ["gaussian", "fbm-sga", "3spg", "msc"]
    first = [v for v, _ in zip(testh.Stream("msc", 0.3, seed=2), range(5))]
    assert first == list(testh.generate("msc", 0.3, 5, seed=2))
    with pytest.raises(ValueError, match="unknown stream generator"):
        testh.Stream("davies-harte", 0.7)
    with pytest.raises(ValueError, match="Hurst"):
        testh.Stream("fbm-sga", 0.3)
    with pytest.raises(ValueError):
        testh.Stream("msc", 0.7, msc_window_log2=0)
    with pytest.raises(ValueError, match="seed"):
        testh.Stream("msc", 0.7, seed=-1)
    with pytest.raises(ValueError):
        testh.Stream("msc", 0.7).read(-1)


TO_H = {
    "rs": lambda b: b,
    "vt": lambda b: 1 + b / 2,
    "amt": lambda b: 1 + b / 3,  # moment=3 below
    "higuchi": lambda b: 2 + b,
    "dfa": lambda b: b,
    "periodogram": lambda b: (1 - b) / 2,
    "gph": lambda b: b + 0.5,
    "wavelet": lambda b: (b + 1) / 2,
}


@pytest.mark.parametrize("method", testh.estimators())
@pytest.mark.parametrize("h", [0.6, 0.8])
def test_loglog_points_reproduce_the_fit(method, h):
    n = {"mle": 512, "ebp": 1 << 16}.get(method, 4096)
    x = testh.generate("davies-harte", h, n, seed=21)
    plain = testh.estimate(method, x, moment=3)
    r = testh.estimate(method, x, moment=3, loglog=True)
    assert r.h == plain.h and plain.loglog is None
    if method not in TO_H:
        assert math.isnan(r.r2) and r.loglog is None
        return
    f = r.loglog
    assert r.r2 == plain.r2 == f.r2
    assert f.x.shape == f.y.shape == f.weight.shape
    used = f.weight > 0
    fx, fy, w = f.x[used], f.y[used], f.weight[used]
    slope, intercept = np.polyfit(fx, fy, 1, w=np.sqrt(w))
    assert f.slope == pytest.approx(slope, abs=1e-8)
    assert f.intercept == pytest.approx(intercept, abs=1e-8)
    assert r.h == pytest.approx(TO_H[method](slope), abs=1e-8)
    res = np.sum(w * (fy - intercept - slope * fx) ** 2)
    tot = np.sum(w * (fy - np.average(fy, weights=w)) ** 2)
    assert r.r2 == pytest.approx(1 - res / tot, abs=1e-8)


def test_loglog_points_match_numpy():
    x = testh.generate("davies-harte", 0.7, 4096, seed=22)
    f = testh.estimate("vt", x, loglog=True).loglog
    sizes = 2 ** np.arange(2, 10)
    np.testing.assert_allclose(f.x, np.log(sizes))
    var = [np.var(x.reshape(-1, s).mean(axis=1)) for s in sizes]
    np.testing.assert_allclose(f.y, np.log(var), rtol=0.05)
    f = testh.estimate("gph", x, loglog=True).loglog
    lam, I = periodogram(x)
    np.testing.assert_allclose(f.x, -2 * np.log(2 * np.sin(lam / 2)), atol=1e-9)
    np.testing.assert_allclose(f.y, np.log(I), atol=1e-6)
    assert np.count_nonzero(f.weight) == int(4096 ** 0.65)


# --- NumPy references ------------------------------------------------------

def test_gph_matches_numpy():
    x = testh.generate("davies-harte", 0.3, 3001, seed=2)
    lam, I = periodogram(x)
    m = int(math.floor(len(x) ** 0.65))
    X = -2 * np.log(2 * np.sin(lam[:m] / 2))
    Xc = X - X.mean()
    slope = Xc @ (np.log(I[:m]) - np.log(I[:m]).mean()) / (Xc @ Xc)
    r = testh.estimate("gph", x)
    assert r.h == pytest.approx(slope + 0.5, abs=1e-9)
    assert r.se == pytest.approx(math.sqrt(math.pi**2 / 6 / (Xc @ Xc)), rel=1e-9)


def test_local_whittle_matches_numpy():
    x = testh.generate("arfima", 0.8, 2000, seed=4)
    lam, I = periodogram(x)
    m = int(math.floor(len(x) ** 0.65))
    lam, I = lam[:m], I[:m]

    def R(h):
        return math.log(np.mean(lam ** (2 * h - 1) * I)) - (2 * h - 1) * np.mean(np.log(lam))

    r = testh.estimate("local-whittle", x)
    assert r.h == pytest.approx(golden(R, 0.0, 1.5), abs=1e-6)
    assert r.se == pytest.approx(1 / (2 * math.sqrt(m)))


def test_mle_maximises_numpy_likelihood():
    x = testh.generate("davies-harte", 0.65, 300, seed=8)
    y = x - x.mean()
    n = len(y)

    def loglik(h):
        C = toeplitz(fgn_acov(h, n))
        sign, logdet = np.linalg.slogdet(C)
        S = y @ np.linalg.solve(C, y)
        return -0.5 * n * math.log(S / n) - 0.5 * logdet

    r = testh.estimate("mle", x)
    best = golden(lambda h: -loglik(h), 0.001, 0.999, tol=1e-7)
    assert r.h == pytest.approx(best, abs=1e-5)
    # observed information by NumPy second difference
    e = 1e-3
    info = -(loglik(best + e) - 2 * loglik(best) + loglik(best - e)) / e**2
    assert r.se == pytest.approx(1 / math.sqrt(info), rel=1e-3)


def test_cholesky_whitens_to_iid_normal():
    n, h = 1500, 0.8
    L = np.linalg.cholesky(toeplitz(fgn_acov(h, n)))
    z = np.linalg.solve(L, testh.generate("cholesky", h, n, seed=12))
    assert abs(z.mean()) < 4 / math.sqrt(n)
    assert abs(z.var() - 1) < 4 * math.sqrt(2 / n)
    assert abs(np.corrcoef(z[:-1], z[1:])[0, 1]) < 4 / math.sqrt(n)


@pytest.mark.parametrize("method", ["davies-harte", "hosking", "cholesky"])
def test_exact_generators_have_fgn_autocovariance(method):
    h, n, reps = 0.75, 64, 1500
    acc = np.zeros(6)
    for s in range(reps):
        x = testh.generate(method, h, n, seed=1000 + s)
        acc += [np.mean(x[: n - k] * x[k:]) for k in range(6)]
    acc /= reps
    np.testing.assert_allclose(acc, fgn_acov(h, 6), atol=0.03)


def test_arfima_autocovariance():
    d, n, reps = 0.3, 64, 1500
    g = np.empty(6)
    g[0] = math.gamma(1 - 2 * d) / math.gamma(1 - d) ** 2
    for k in range(1, 6):
        g[k] = g[k - 1] * (k - 1 + d) / (k - d)
    acc = np.zeros(6)
    for s in range(reps):
        x = testh.generate("arfima", d + 0.5, n, seed=2000 + s)
        acc += [np.mean(x[: n - k] * x[k:]) for k in range(6)]
    acc /= reps
    np.testing.assert_allclose(acc, g, atol=0.05)


def test_msc_matches_fgn_acf():
    h, n = 0.8, 1 << 14
    acf1 = np.mean([np.mean(x[:-1] * x[1:]) for x in
                    (testh.generate("msc", h, n, seed=s) for s in range(8))])
    assert abs(acf1 - (2 ** (2 * h) / 2 - 1)) < 0.03
    x = testh.generate("msc", 0.3, 256, seed=1, msc_lags=2, msc_window_log2=5)
    assert np.all(np.isfinite(x))
    with pytest.raises(ValueError):
        testh.generate("msc", 0.3, 256, msc_lags=0)
