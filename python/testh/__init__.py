"""TestH: generators of self-similar sequences and Hurst parameter estimators.

Python bindings to the TestH C library. Two functions do the work:

>>> import testh
>>> x = testh.generate("davies-harte", h=0.8, n=4096, seed=1)
>>> r = testh.estimate("whittle", x)
>>> round(r.h, 1)
0.8

``testh.generators()`` and ``testh.estimators()`` list the method names.
"""

from __future__ import annotations

import secrets
from typing import NamedTuple, Optional

import numpy as np

from . import _core

__all__ = ["generate", "Stream", "estimate", "generators", "stream_generators",
           "estimators", "Estimate", "LogLog"]
__version__ = "0.9.0"

_GENERATORS = dict(_core.generator_ids())
_ESTIMATORS = dict(_core.estimator_ids())
_SIGNALS = {"fgn": _core.FGN, "fbm": _core.FBM}


class LogLog(NamedTuple):
    """The log-log points behind a slope-based estimate, and the fitted line.

    ``x`` and ``y`` are already on logarithmic scales, so
    ``plt.plot(f.x, f.y, "o")`` with ``plt.plot(f.x, f.intercept + f.slope * f.x)``
    draws the usual diagram. ``weight`` holds the regression weights; it is 0
    for points that were computed but lie outside the fitted range. ``r2`` is
    the (weighted) coefficient of determination over the fitted points.
    """

    x: np.ndarray
    y: np.ndarray
    weight: np.ndarray
    slope: float
    intercept: float
    r2: float


class Estimate(NamedTuple):
    """An estimate of the Hurst parameter.

    ``se`` is the standard error, or NaN for estimators that do not give one
    (only whittle, local-whittle, gph, wavelet and mle do). ``r2`` is the
    coefficient of determination of the fitted line, or NaN for estimators
    that fit none (ebp, heaf, whittle, local-whittle and mle). ``loglog`` is
    the :class:`LogLog` of the fit when it was asked for, otherwise None.
    """

    h: float
    se: float
    r2: float = float("nan")
    loglog: Optional[LogLog] = None


def generators() -> list[str]:
    """Names accepted by :func:`generate`."""
    return list(_GENERATORS)


def stream_generators() -> list[str]:
    """Names accepted by :class:`Stream`."""
    return _core.stream_names()


def estimators() -> list[str]:
    """Names accepted by :func:`estimate`."""
    return list(_ESTIMATORS)


def _lookup(table: dict, name: str, kind: str) -> int:
    try:
        return table[name.lower()]
    except (KeyError, AttributeError):
        raise ValueError(
            f"unknown {kind} {name!r}; choose one of {', '.join(table)}"
        ) from None


def _signal(signal: str) -> int:
    return _lookup(_SIGNALS, signal, "signal")


def _seed(seed: Optional[int]) -> int:
    if seed is None:
        return secrets.randbits(64)
    if not 0 <= seed < 2**64:
        raise ValueError("seed must be in [0, 2**64)")
    return int(seed)


def generate(
    method: str,
    h: float,
    n: int,
    *,
    signal: str = "fgn",
    seed: Optional[int] = None,
    renewal_sources: int = _core.DEFAULT_RENEWAL_SOURCES,
    levels: int = _core.DEFAULT_LEVELS,
    phi: float = 0.0,
    theta: float = 0.0,
    msc_lags: int = _core.DEFAULT_MSC_LAGS,
    msc_window_log2: int = _core.DEFAULT_MSC_WINDOW_LOG2,
) -> np.ndarray:
    """Generate ``n`` points of a self-similar series with Hurst parameter ``h``.

    Parameters
    ----------
    method : one of :func:`generators`, e.g. ``"davies-harte"``.
    h : Hurst parameter in (0, 1). Some methods accept a narrower range
        (``renewal`` and ``fbm-sga`` need h > 0.5) and raise ValueError
        otherwise.
    signal : ``"fgn"`` for the noise, ``"fbm"`` for its cumulative sum.
    seed : 64-bit seed. The same seed always gives the same series. If
        omitted a random seed is drawn.
    renewal_sources : number of on/off sources (``renewal``).
    levels : levels of ``fbm-sga`` (a power of two) and ``3spg``, at most 32.
        The correlation covers 2**levels values. 0 (the default) chooses
        enough levels to cover ``n`` values, and at least 16.
    phi, theta : AR(1) and MA(1) coefficients of ``arfima``; d = h - 1/2.
    msc_lags : number of single past values ``msc`` conditions on (1..64).
    msc_window_log2 : ``msc`` block summaries cover the last 2**w values,
        or up to twice as many if ``msc_lags`` is not a power of two; 0 (the
        default) covers the whole past.
    """
    seed = _seed(seed)
    if n < 1:
        raise ValueError("n must be positive")
    return _core.generate(
        _lookup(_GENERATORS, method, "generator"),
        float(h), int(n), _signal(signal), int(seed),
        int(renewal_sources), int(levels), float(phi), float(theta),
        int(msc_lags), int(msc_window_log2),
    )


class Stream:
    """An endless self-similar series, read a few values at a time.

    >>> import testh
    >>> s = testh.Stream("msc", h=0.8, seed=1)
    >>> s.read(1000).shape          # the next 1000 values, as an array
    (1000,)
    >>> value = next(s)             # the value after those

    A stream gives the same values as :func:`generate` with the same seed and
    options, however it is read. It has its own random numbers, so other
    streams and calls do not affect it. Iterating never ends.

    Parameters
    ----------
    method : one of :func:`stream_generators`.
    h, signal, seed, msc_lags : as in :func:`generate`.
    levels : levels of ``fbm-sga`` (a power of two) and ``3spg``, at most 32.
        ``fbm-sga`` starts afresh, independent of the past, every 2**levels
        values. The default is 32. It cannot be 0, because a stream has no
        length from which to choose the levels.
    msc_window_log2 : ``msc`` looks back over the last 2**w values, which it
        keeps in memory (8 MB for the default, 20). Beyond them its
        correlation decays much faster than that of fGn. It cannot be 0, the whole past.
    """

    def __init__(
        self,
        method: str,
        h: float,
        *,
        signal: str = "fgn",
        seed: Optional[int] = None,
        levels: int = _core.DEFAULT_STREAM_LEVELS,
        msc_lags: int = _core.DEFAULT_MSC_LAGS,
        msc_window_log2: int = _core.DEFAULT_STREAM_MSC_WINDOW_LOG2,
    ) -> None:
        names = {k: v for k, v in _GENERATORS.items() if k in stream_generators()}
        self._stream = _core.Stream(
            _lookup(names, method, "stream generator"), float(h),
            _signal(signal), _seed(seed), int(levels), int(msc_lags),
            int(msc_window_log2),
        )

    def read(self, n: int) -> np.ndarray:
        """The next ``n`` values."""
        if n < 0:
            raise ValueError("n must not be negative")
        return self._stream.read(int(n))

    def __iter__(self) -> "Stream":
        return self

    def __next__(self) -> float:
        return self._stream.next()


def estimate(
    method: str,
    x,
    *,
    signal: str = "fgn",
    scale_min: int = _core.DEFAULT_SCALE_MIN,
    scale_max: int = _core.DEFAULT_SCALE_MAX,
    moment: int = _core.DEFAULT_MOMENT,
    ebp_levels: int = _core.DEFAULT_EBP_LEVELS,
    bandwidth: float = _core.DEFAULT_BANDWIDTH,
    wavelet_moments: int = _core.DEFAULT_WAVELET_MOMENTS,
    loglog: bool = False,
) -> Estimate:
    """Estimate the Hurst parameter of the series ``x``.

    Parameters
    ----------
    method : one of :func:`estimators`, e.g. ``"whittle"``.
    x : one-dimensional array-like of finite values, at least 64 long.
    signal : ``"fgn"`` if ``x`` is the noise, ``"fbm"`` if it is the path.
    scale_min, scale_max : log2 of the smallest and largest aggregation
        block (rs, vt, amt, periodogram) or the first and last octave
        (wavelet). ``scale_max=0`` picks the largest usable one.
    moment : order of the absolute moment (amt).
    ebp_levels : crossing levels (ebp).
    bandwidth : local-whittle and gph use the lowest n**bandwidth Fourier
        frequencies, 0 < bandwidth < 1.
    wavelet_moments : Daubechies vanishing moments, 1 to 4 (wavelet).
    loglog : also return the points of the log-log diagram, in the ``loglog``
        field of the result. It stays None for estimators that fit no line.

    Raises ValueError for invalid input or a series too short for the
    method, and RuntimeError when the method cannot produce an estimate.
    """
    arr = np.ascontiguousarray(x, dtype=np.float64)
    if arr.ndim != 1:
        raise ValueError("x must be one-dimensional")
    h, se, r2, points = _core.estimate(
        _lookup(_ESTIMATORS, method, "estimator"), arr, _signal(signal),
        int(scale_min), int(scale_max), int(moment), int(ebp_levels),
        float(bandwidth), int(wavelet_moments), bool(loglog),
    )
    return Estimate(h, se, r2, None if points is None else LogLog(*points))
