"""Shear-wave speed from a displacement kymograph.

The record D[i, j] is the x-displacement at spatial bin i and time sample j.
A wave leaving depth z0 at constant speed c arrives later by dt = dz / c.
That speed is the slope of arrival time versus depth.

Arrival time is not the sample of largest |D|: the record is a train of
crests, and the largest crest jumps from one cycle to the next. The delay
is measured between neighboring depths, where it is only a few samples, and
those delays are added up into one arrival time per depth.

Input: the kymograph .pkl files written by plotKymograph.py (in this folder).
Each holds one record per dr with xtime, avgDisp, ks, T, Nsamp and spongeWidth,
so the axes and the conversion to physical units come from the run itself:
    z_i = (i + 0.5) * binsize,      binsize = L / (number of rows)
    t_j = j * frameDt,              frameDt = saveFreq * dt   (xtime[1] - xtime[0])
    t [us]    = t * Tc * 1e6,       Tc = units.timeScale(ks) = 1 / (T f)
    c [m/s]   = c * units.velocityScale(ks)

Before fitting, rows within EDGE_EXCLUDE (at least the sponge width) of either end
are dropped, and each row is faded out before the first wave reflected from an
end can reach it: (2 d_end - d) / c, so rows near the focus keep the longest record.

Requires numpy and matplotlib. From the sws2D folder:
    python scripts/postprocessing/calcSWV.py                    all kymograph_*.pkl in this folder
    python scripts/postprocessing/calcSWV.py <file.pkl> ...     specific files
"""

from __future__ import annotations

import sys
import pickle as pkl
import importlib
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from matplotlib import rc 
plt.rcParams["font.family"] = "serif"   
plt.rcParams["mathtext.fontset"] = "stix"
rc('text', usetex=True)

tickFontSize = 14
labelSize    = 17

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT))
from simulation import units

cfg = importlib.import_module("configs.default")

FOCAL_HALF_WIDTH = 4            # rows on each side of the focus left out (push region, 3*arfSigma = 0.125 ~ 4 rows)
EDGE_EXCLUDE = 0.25             # code length dropped at each end (reflections from the clamped ends); at least spongeWidth
CUT_AT_REFLECTION = True        # each row is fitted only up to the time a reflected wave can first reach it
MIN_CUT_SAMPLES = 60            # rows with a shorter clean window are not used (too short to correlate)
TAPER_SAMPLES = 10              # smooth fade-out at the end of each row's window (1/5 period at 50 frames per period)
AMP_FRAC = 0.02
CORR_MIN = 0.5
MIN_FIT_POINTS = 3
CREST_MIN_FRAC = 0.15
CREST_MIN_ROWS = 6
CREST_MIN_R2 = 0.95

" axes of the synthetic self-check: same bins and frame spacing as the default config "
SYNTHETIC_SHAPE = (66, 501)
SYNTHETIC_BINSIZE = 0.03
SYNTHETIC_FRAME_DT = 0.2

ROOT = Path(__file__).resolve().parent


def nd_to_us(t_nd: np.ndarray | float, ks: float) -> np.ndarray | float:
    """Code time to microseconds: t * Tc."""
    tc_us = units.timeScale(ks) * 1e6
    return np.asarray(t_nd, dtype=float) * tc_us if not np.isscalar(t_nd) else float(t_nd) * tc_us


def speed_m_per_s(c_nd: float, ks: float) -> float:
    """Code speed to m/s: c * Lc / Tc."""
    return float(c_nd) * units.velocityScale(ks)


def load_kymographs(path: Path) -> list[dict]:
    """Records saved by plotKymograph.py, one per dr, with their axes."""
    records = pkl.load(open(path, "rb"))
    out = []
    for rec in records:
        data = np.nan_to_num(np.asarray(rec["avgDisp"], dtype=float))
        xtime = np.asarray(rec["xtime"], dtype=float)
        L = float(rec.get("L", cfg.L))      # sample length; older files do not store it
        out.append({
            "dr": rec["dr"], "Nsamp": rec["Nsamp"], "ks": rec["ks"], "T": rec["T"],
            "spongeWidth": rec.get("spongeWidth") or 0.0,
            "data": data,
            "frameDt": float(xtime[1] - xtime[0]),
            "L": L,
            "binsize": L / data.shape[0],
        })
    return out


def correlation_lag(
    near: np.ndarray, far: np.ndarray, max_lag: float
) -> tuple[float, float] | None:
    """Delay of `far` relative to `near`, in samples.

    Both traces are mean-removed and divided by their standard deviation.
    The cross-correlation is

        R[k] = (1/N) sum_j near[j] * far[j - k]

    which is the Pearson correlation at small lags. Positive k means `far`
    is later than `near`. The integer peak is refined by a parabola through
    the peak and its two neighbors. The search is limited to |k| <= max_lag
    so the match cannot jump to another crest.
    """
    near = np.asarray(near, dtype=float)
    far = np.asarray(far, dtype=float)
    near = near - near.mean()
    far = far - far.mean()
    scale_near = float(near.std())
    scale_far = float(far.std())
    if scale_near == 0.0 or scale_far == 0.0:
        return None
    near = near / scale_near
    far = far / scale_far

    corr = np.correlate(near, far, mode="full") / near.size
    # corr[i] corresponds to k = i - (len(far) - 1) in
    # sum_n near[n] * far[n + k]. That k is negative when far is a delayed
    # copy of near. Negate it so the returned lag is positive when far is later.
    lags = (far.size - 1) - np.arange(corr.size)
    window = np.where(np.abs(lags) <= max_lag, corr, -np.inf)
    peak_at = int(np.argmax(window))
    if not np.isfinite(window[peak_at]):
        return None

    if 0 < peak_at < corr.size - 1:
        left, center, right = corr[peak_at - 1], corr[peak_at], corr[peak_at + 1]
        denom = left - 2.0 * center + right
        # delta is in index steps. lags decreases as the index increases,
        # so a positive delta moves the peak toward smaller lag.
        delta = 0.0 if denom == 0.0 else 0.5 * (left - right) / denom
        delta = float(np.clip(delta, -1.0, 1.0))
    else:
        center = corr[peak_at]
        delta = 0.0
    lag = float(lags[peak_at] - delta)
    return lag, float(center)


def half_period_samples(trace: np.ndarray) -> float:
    """Half the dominant period, used as the crest-to-crest lag limit."""
    values = np.asarray(trace, dtype=float)
    values = values - values.mean()
    if np.allclose(values, 0.0):
        return 40.0
    window = np.hanning(values.size)
    spectrum = np.abs(np.fft.rfft(values * window))
    spectrum[0] = 0.0
    peak = int(np.argmax(spectrum))
    if peak <= 0:
        return 40.0
    period = values.size / peak
    return float(np.clip(0.5 * period, 8.0, 100.0))


def linear_fit(
    arrival: np.ndarray, depth: np.ndarray
) -> tuple[float, float, float, float] | None:
    """Ordinary least squares depth = slope * arrival + intercept.

    Returns slope, intercept, standard error of the slope, and R^2.
    The slope is signed: positive when depth increases with arrival time.
    """
    arrival = np.asarray(arrival, dtype=float)
    depth = np.asarray(depth, dtype=float)
    count = arrival.size
    if count < MIN_FIT_POINTS:
        return None
    arrival_mean = float(arrival.mean())
    depth_mean = float(depth.mean())
    ss_arrival = float(np.sum((arrival - arrival_mean) ** 2))
    if ss_arrival <= 0.0:
        return None
    slope = float(np.sum((arrival - arrival_mean) * (depth - depth_mean)) / ss_arrival)
    intercept = depth_mean - slope * arrival_mean
    residual = depth - (slope * arrival + intercept)
    ss_res = float(np.sum(residual ** 2))
    ss_tot = float(np.sum((depth - depth_mean) ** 2))
    variance = ss_res / (count - 2)
    slope_se = float(np.sqrt(variance / ss_arrival))
    r_squared = 1.0 if ss_tot <= 0.0 else 1.0 - ss_res / ss_tot
    return slope, intercept, slope_se, r_squared


def _walk_branch(
    data: np.ndarray,
    indices: np.ndarray,
    ordered_locals: list[int],
    amp_threshold: float,
    frameDt: float,
    binsize: float,
    n_valid: np.ndarray | None = None,
) -> dict | None:
    """Cumulate neighbor delays walking from the focus outward.

    `ordered_locals` is ordered from the row nearest the focus to the far row.
    The walk stops at the first quiet row, the first non-adjacent pair, the
    first pair whose shared clean window is shorter than MIN_CUT_SAMPLES, or
    the first pair whose peak correlation is below CORR_MIN.
    `n_valid[local]` is the number of reflection-free samples of each row;
    a pair is correlated only over the samples clean in both rows.
    """
    if n_valid is None:
        n_valid = np.full(data.shape[0], data.shape[1], dtype=int)
    if len(ordered_locals) < MIN_FIT_POINTS:
        return None

    kept: list[int] = []
    for local in ordered_locals:
        if float(np.max(np.abs(data[local]))) < amp_threshold:
            break
        kept.append(local)
    if len(kept) < MIN_FIT_POINTS:
        return None

    max_lag = half_period_samples(data[kept[0], : n_valid[kept[0]]])
    arrivals = [0.0]
    depths = [float((indices[kept[0]] + 0.5) * binsize)]
    signed_lags: list[float] = []
    correlations: list[float] = []
    used_locals = [kept[0]]

    for left, right in zip(kept, kept[1:]):
        if abs(int(indices[right]) - int(indices[left])) != 1:
            break
        n = int(min(n_valid[left], n_valid[right]))
        if n < MIN_CUT_SAMPLES:
            break
        found = correlation_lag(data[left, :n], data[right, :n], max_lag)
        if found is None:
            break
        lag_samples, peak = found
        if peak < CORR_MIN:
            break
        signed_lags.append(lag_samples)
        correlations.append(peak)
        arrivals.append(arrivals[-1] + abs(lag_samples) * frameDt)
        depths.append(float((indices[right] + 0.5) * binsize))
        used_locals.append(right)

    fit = linear_fit(np.asarray(arrivals), np.asarray(depths))
    if fit is None:
        return None
    slope, intercept, slope_se, r_squared = fit
    lags = np.asarray(signed_lags, dtype=float)
    return {
        "signed_slope": slope,
        "intercept": intercept,
        "speed": abs(slope),
        "speed_se": slope_se,
        "r_squared": r_squared,
        "n_depths": int(len(arrivals)),
        "arrival": np.asarray(arrivals, dtype=float),
        "depth": np.asarray(depths, dtype=float),
        "z_ref": depths[0],
        "reference_local": used_locals[0],
        "locals": used_locals,
        "median_lag_samples": float(np.median(lags)) if lags.size else float("nan"),
        "min_correlation": float(np.min(correlations)) if correlations else float("nan"),
        "outgoing": bool(np.median(lags) > 0.0) if lags.size else False,
    }


def _refine_peak(trace: np.ndarray, j: int) -> float:
    """Sub-sample position of a local maximum by a three-point parabola."""
    if 0 < j < trace.size - 1:
        left, center, right = trace[j - 1], trace[j], trace[j + 1]
        denom = left - 2.0 * center + right
        if denom != 0.0:
            return j + float(np.clip(0.5 * (left - right) / denom, -0.5, 0.5))
    return float(j)


def _local_maxima(trace: np.ndarray, lo: int, hi: int, floor: float) -> list[int]:
    lo = max(1, lo)
    hi = min(trace.size - 2, hi)
    return [
        k
        for k in range(lo, hi + 1)
        if trace[k] >= trace[k - 1] and trace[k] > trace[k + 1] and trace[k] >= floor
    ]


def track_crests(
    data: np.ndarray,
    indices: np.ndarray,
    locals_: list[int],
    expected_lag: float,
    frameDt: float,
    binsize: float,
    n_valid: np.ndarray | None = None,
) -> list[dict]:
    """Follow every strong crest (red) and trough (blue) outward, one row at a time.

    Seeds are the extrema of the row nearest the focus above CREST_MIN_FRAC
    of that row's peak. In the next row the same-sign extremum nearest the
    expected arrival (previous time + the median neighbor lag) continues the
    track, searched in [j - 2, j + 2 * lag + 3] so it cannot jump a half cycle.
    A track ends where it leaves the row's clean window (`n_valid`).
    Each track is fit with the same depth-versus-time line as the branch.
    """
    if len(locals_) < CREST_MIN_ROWS:
        return []
    if n_valid is None:
        n_valid = np.full(data.shape[0], data.shape[1], dtype=int)
    last = np.maximum(n_valid - TAPER_SAMPLES, 2)
    lag = max(1.0, abs(expected_lag))
    reference = data[locals_[0]]
    ref_floor = CREST_MIN_FRAC * float(np.max(np.abs(reference)))
    seeds = [
        (j, sign)
        for sign in (1.0, -1.0)
        for j in _local_maxima(sign * reference, 1, int(last[locals_[0]]), ref_floor)
    ]

    tracks: list[dict] = []
    for j0, sign in seeds:
        rows = [locals_[0]]
        times = [_refine_peak(sign * reference, j0)]
        j = j0
        for local in locals_[1:]:
            trace = sign * data[local]
            floor = CREST_MIN_FRAC * float(np.max(np.abs(data[local])))
            hi = min(int(np.ceil(j + 2.0 * lag + 3.0)), int(last[local]))
            candidates = _local_maxima(trace, j - 2, hi, floor)
            if not candidates:
                break
            target = j + lag
            j = min(candidates, key=lambda k: abs(k - target))
            rows.append(local)
            times.append(_refine_peak(trace, j))
        if len(rows) < CREST_MIN_ROWS:
            continue
        t_nd = np.asarray(times) * frameDt
        z_nd = (indices[rows] + 0.5) * binsize
        fit = linear_fit(t_nd, z_nd)
        if fit is None or fit[3] < CREST_MIN_R2:
            continue
        slope, intercept, slope_se, r_squared = fit
        tracks.append(
            {
                "sign": "red" if sign > 0 else "blue",
                "signed_slope": slope,
                "intercept": intercept,
                "speed": abs(slope),
                "speed_se": slope_se,
                "r_squared": r_squared,
                "n_depths": len(rows),
                "time": t_nd,
                "depth": z_nd,
                "key": tuple(int(round(t)) for t in times[1:4]),
            }
        )

    # Two seeds can merge onto one streak; keep the longer track.
    tracks.sort(key=lambda tr: tr["n_depths"], reverse=True)
    unique: list[dict] = []
    for track in tracks:
        if any(track["sign"] == kept["sign"] and track["key"] == kept["key"] for kept in unique):
            continue
        unique.append(track)
    unique.sort(key=lambda tr: float(tr["time"][0]))
    return unique


def slant_stack_speed(data: np.ndarray, depth: np.ndarray, frameDt: float, binsize: float) -> float | None:
    """Speed that best lines the crests up.

    For a trial speed c the row at depth z is shifted by
    round(|z - z_ref| / (c * frameDt)) samples and the rows are summed.
    Each row is divided by its standard deviation first: amplitudes fall by
    about two orders of magnitude away from the focus, and a raw sum would
    only register the loudest rows. The score is the energy of the sum
    divided by the number of stacked samples. z_ref is depth[0], the row
    nearest the focus; `depth` and `data` are both ordered outward from it.
    """
    if data.shape[0] < MIN_FIT_POINTS:
        return None
    z_ref = float(depth[0])
    span = abs(float(depth[-1]) - z_ref)
    if span <= 0.0:
        return None
    scaled = np.asarray(data, dtype=float).copy()
    scale = scaled.std(axis=1, keepdims=True)
    scale[scale == 0.0] = 1.0
    scaled /= scale
    n_time = scaled.shape[1]
    c_min = span / ((n_time - 10) * frameDt)
    c_max = binsize / (0.5 * frameDt)
    if not np.isfinite(c_min) or c_min >= c_max:
        return None

    def score(speed: float) -> float:
        acc = np.zeros(n_time, dtype=float)
        count = np.zeros(n_time, dtype=float)
        for row, z_value in zip(scaled, depth):
            shift = int(np.round(abs(float(z_value) - z_ref) / (speed * frameDt)))
            if shift < 0 or shift >= n_time:
                return -np.inf
            acc[: n_time - shift] += row[shift:]
            count[: n_time - shift] += 1.0
        valid = count >= data.shape[0]
        n_valid = int(valid.sum())
        if n_valid < 40:
            return -np.inf
        stacked = acc[valid]
        return float(np.dot(stacked, stacked) / n_valid)

    grid = np.linspace(c_min, c_max, 240)
    scores = np.fromiter((score(float(c)) for c in grid), dtype=float, count=grid.size)
    if not np.isfinite(scores).any():
        return None
    best = int(np.argmax(scores))
    lo = grid[max(0, best - 2)]
    hi = grid[min(grid.size - 1, best + 2)]
    fine = np.linspace(lo, hi, 81)
    fine_scores = np.fromiter((score(float(c)) for c in fine), dtype=float, count=fine.size)
    if not np.isfinite(fine_scores).any():
        return float(grid[best])
    return float(fine[int(np.argmax(fine_scores))])


def _ordered_locals(indices: np.ndarray, mask: np.ndarray, near_to_far: str) -> list[int]:
    chosen = [i for i in range(indices.size) if mask[i]]
    reverse = near_to_far == "down"
    chosen.sort(key=lambda i: int(indices[i]), reverse=reverse)
    return chosen


def estimate(
    data: np.ndarray, indices: np.ndarray, frameDt: float, binsize: float, n_valid: np.ndarray | None = None
) -> dict:
    """Fit the downward and upward branches of one kymograph.

    `n_valid[local]` (optional) is the reflection-free length of each row;
    `data` should already be faded to zero after it (see apply_windows).
    """
    rms = np.sqrt(np.mean(data ** 2, axis=1))
    local_focus = int(np.argmax(rms))
    focus_index = int(indices[local_focus])
    focus_at_edge = local_focus == 0 or local_focus == data.shape[0] - 1
    amp_threshold = AMP_FRAC * float(np.max(np.abs(data)))

    branches: dict[str, dict] = {}
    if focus_at_edge:
        direction = "down" if local_focus == data.shape[0] - 1 else "up"
        mask = np.ones(indices.size, dtype=bool)
        ordered = _ordered_locals(indices, mask, direction)
        branch = _walk_branch(data, indices, ordered, amp_threshold, frameDt, binsize, n_valid)
        if branch is not None:
            used = ordered[: branch["n_depths"]]
            branch["slant"] = slant_stack_speed(data[used], branch["depth"], frameDt, binsize)
            branches[direction] = branch
    else:
        outside = np.abs(indices - focus_index) > FOCAL_HALF_WIDTH
        for direction in ("down", "up"):
            ordered = _ordered_locals(indices, outside, direction)
            if direction == "down":
                ordered = [i for i in ordered if indices[i] < focus_index]
            else:
                ordered = [i for i in ordered if indices[i] > focus_index]
            branch = _walk_branch(data, indices, ordered, amp_threshold, frameDt, binsize, n_valid)
            if branch is None:
                continue
            used = ordered[: branch["n_depths"]]
            branch["slant"] = slant_stack_speed(data[used], branch["depth"], frameDt, binsize)
            branches[direction] = branch

    for branch in branches.values():
        crests = track_crests(
            data, indices, branch["locals"], branch["median_lag_samples"], frameDt, binsize, n_valid
        )
        branch["crests"] = crests
        branch["crest_median"] = (
            float(np.median([tr["speed"] for tr in crests])) if crests else None
        )

    return {
        "focus_index": focus_index,
        "focus_z": float((focus_index + 0.5) * binsize),
        "focus_at_edge": focus_at_edge,
        "branches": branches,
    }


def reflection_windows(result: dict, binsize: float, frameDt: float, kept_rows: np.ndarray, n_time: int, L: float) -> np.ndarray | None:
    """Reflection-free length (in samples) of every kept row.

    A front leaving the focus at t = 0 reaches the end on its side (distance
    d_end) and comes back to a row at distance d at t = (2 d_end - d) / c.
    Rows close to the focus therefore stay clean much longer than rows near
    the ends, so each row gets its own window instead of one cut for all.
    The largest branch speed is used: a faster guess cuts earlier, never later.
    """
    speeds = [b["speed"] for b in result["branches"].values() if b["speed"] > 0.0]
    if not speeds:
        return None
    c = max(speeds)
    z0 = result["focus_z"]
    z = (kept_rows + 0.5) * binsize
    d = np.abs(z - z0)
    d_end = np.where(kept_rows < result["focus_index"], z0, L - z0)
    t_back = (2.0 * d_end - d) / c
    return np.clip(np.floor(t_back / frameDt).astype(int), 0, n_time)


def apply_windows(data: np.ndarray, n_valid: np.ndarray) -> np.ndarray:
    """Fade each row to zero over TAPER_SAMPLES before its window end and zero it after."""
    out = np.array(data, dtype=float, copy=True)
    for i, n in enumerate(n_valid):
        n = int(n)
        start = max(0, n - TAPER_SAMPLES)
        if n > start:
            out[i, start:n] *= 0.5 * (1.0 + np.cos(np.pi * np.arange(1, n - start + 1) / (n - start + 1)))
        out[i, n:] = 0.0
    return out


def analyze(record: dict) -> dict:
    """Drop the end rows, fit once, window each row before its first reflection, and fit again."""
    data_all = record["data"] ; binsize = record["binsize"] ; frameDt = record["frameDt"]
    L = record["L"]
    notes = []
    edge = max(EDGE_EXCLUDE, record["spongeWidth"])
    z = (np.arange(data_all.shape[0]) + 0.5) * binsize
    keep = (z > edge) & (z < L - edge)
    indices = np.arange(data_all.shape[0])[keep]
    data = data_all[keep]
    notes.append(f"rows within {edge:.3g} of each end left out ({int((~keep).sum())} rows)")

    result = estimate(data, indices, frameDt, binsize)
    n_valid = None
    fitted = data
    if CUT_AT_REFLECTION and result["branches"]:
        n_valid = reflection_windows(result, binsize, frameDt, indices, data.shape[1], L)
        if n_valid is None or int(n_valid.min()) >= data.shape[1]:
            n_valid = None
            notes.append("no reflection reaches the fitted rows within the record")
        else:
            notes.append(
                f"each row windowed before its first reflection: t = {n_valid.min()*frameDt:.3g}"
                f" (far rows) to {n_valid.max()*frameDt:.3g} (near the focus)"
            )
            fitted = apply_windows(data, n_valid)
            result = estimate(fitted, indices, frameDt, binsize, n_valid)
    return {"result": result, "fitted": fitted, "indices": indices, "n_valid": n_valid, "edge": edge, "notes": notes}


def check_lag_convention() -> None:
    """A pure delay of 3.5 samples must come back positive and accurate."""
    samples = np.arange(400, dtype=float)
    true_lag = 3.5
    near = np.sin(2.0 * np.pi * samples / 40.0)
    far = np.sin(2.0 * np.pi * (samples - true_lag) / 40.0)
    found = correlation_lag(near, far, max_lag=15)
    if found is None:
        raise RuntimeError("lag convention check found no peak")
    lag, peak = found
    if abs(lag - true_lag) > 0.1 or peak < 0.9:
        raise RuntimeError(
            f"lag convention check failed: lag={lag:.3f}, correlation={peak:.3f}, "
            f"expected lag {true_lag}"
        )


def synthetic_kymograph(speed: float = 0.04) -> tuple[np.ndarray, np.ndarray]:
    """Delayed oscillation plus a stationary blob at the focus."""
    n_space, n_time = SYNTHETIC_SHAPE
    indices = np.arange(n_space)
    depth = (indices + 0.5) * SYNTHETIC_BINSIZE
    time = np.arange(n_time) * SYNTHETIC_FRAME_DT
    focus = 32
    data = np.zeros((n_space, n_time), dtype=float)
    for i, z_value in enumerate(depth):
        delayed = time - abs(z_value - depth[focus]) / speed
        envelope = np.exp(-0.5 * ((delayed - 25.0) / 2.0) ** 2)
        data[i] = envelope * np.sin(2.0 * np.pi * (delayed - 25.0) / 8.0)
    blob_time = np.exp(-0.5 * ((time - 6.0) / 1.2) ** 2) * np.sin(2.0 * np.pi * time / 2.5)
    for i in range(focus - 3, focus + 4):
        weight = np.exp(-0.5 * ((i - focus) / 1.2) ** 2)
        data[i] += 8.0 * weight * blob_time
    return data, indices


def synthetic_check() -> None:
    """Recover a known speed before the measured files are read."""
    check_lag_convention()
    true_speed = 0.04
    data, indices = synthetic_kymograph(true_speed)
    result = estimate(data, indices, SYNTHETIC_FRAME_DT, SYNTHETIC_BINSIZE)
    branches = result["branches"]
    if result["focus_at_edge"] or result["focus_index"] != 32:
        raise RuntimeError(
            f"synthetic focus was row {result['focus_index']}, expected interior row 32"
        )
    if set(branches) != {"down", "up"}:
        raise RuntimeError(f"synthetic branches were {sorted(branches)}, expected both sides")
    for name, branch in branches.items():
        rel = abs(branch["speed"] - true_speed) / true_speed
        slant = branch["slant"]
        slant_rel = np.inf if slant is None else abs(slant - true_speed) / true_speed
        print(
            f"synthetic {name}: c={branch['speed']:.5f} "
            f"(true {true_speed:.5f}, rel {rel:.4f}), "
            f"R^2={branch['r_squared']:.4f}, slant={slant}"
        )
        if rel > 0.05 or branch["r_squared"] < 0.98 or slant_rel > 0.08:
            raise RuntimeError(
                f"synthetic {name} speed {branch['speed']:.5f} "
                f"(slant {slant}) did not recover {true_speed}"
            )
        if name == "up" and branch["signed_slope"] <= 0.0:
            raise RuntimeError("upward branch slope was not positive")
        if name == "down" and branch["signed_slope"] >= 0.0:
            raise RuntimeError("downward branch slope was not negative")
        crest_median = branch["crest_median"]
        print(f"synthetic {name}: {len(branch['crests'])} crests, median c={crest_median}")
        if crest_median is None or abs(crest_median - true_speed) / true_speed > 0.05:
            raise RuntimeError(f"synthetic {name} crest tracks did not recover {true_speed}")
    print("synthetic check passed")


def _format_branch(name: str, branch: dict, ks: float) -> str:
    slant = branch["slant"]
    slant_text = "none" if slant is None else f"{slant:.5f} ({speed_m_per_s(slant, ks):.0f} m/s)"
    direction = "outgoing" if branch["outgoing"] else "lags point back toward the focus"
    return (
        f"  {name}: c = {branch['speed']:.5f} +/- {branch['speed_se']:.5f} nd"
        f"  ({speed_m_per_s(branch['speed'], ks):.0f} +/- {speed_m_per_s(branch['speed_se'], ks):.0f} m/s)"
        f"  R^2 = {branch['r_squared']:.4f}"
        f"  N = {branch['n_depths']}"
        f"  median lag = {branch['median_lag_samples']:.2f} samples"
        f"  min corr = {branch['min_correlation']:.3f}"
        f"  slant = {slant_text}"
        f"  [{direction}]"
    )


def print_result(record: dict, analysis: dict) -> None:
    ks = record["ks"] ; result = analysis["result"]
    fMHz = units.frequencyFromKs(ks, record["T"]) / 1e6
    print(f"dr = {record['dr']:g}   f = {fMHz:.3g} MHz   Ks = {ks:.4g}   Nsamp = {record['Nsamp']}   "
          f"shape = {record['data'].shape}   binsize = {record['binsize']:.4g}   frameDt = {record['frameDt']:.4g}")
    for note in analysis["notes"]:
        print(f"  note: {note}")
    edge = " (at edge of fitted rows)" if result["focus_at_edge"] else ""
    print(
        f"  focus row = {result['focus_index']}, z = {result['focus_z']:.3f}{edge}"
    )
    branches = result["branches"]
    if not branches:
        print("  no branch passed the correlation and amplitude cuts")
        return
    for name in ("down", "up"):
        if name in branches:
            print(_format_branch(name, branches[name], ks))
    if "down" in branches and "up" in branches:
        mean_speed = 0.5 * (branches["down"]["speed"] + branches["up"]["speed"])
        print(
            f"  mean: c = {mean_speed:.5f} nd  ({speed_m_per_s(mean_speed, ks):.0f} m/s)"
        )
    for name in ("down", "up"):
        branch = branches.get(name)
        if branch is None:
            continue
        print(f"  {name} crest tracks:")
        if not branch["crests"]:
            print("    none passed the length and R^2 cuts")
            continue
        for track in branch["crests"]:
            print(
                f"    {track['sign']:4s} t0 = {nd_to_us(float(track['time'][0]), ks):6.3f} us"
                f"  c = {track['speed']:.5f} +/- {track['speed_se']:.5f} nd"
                f"  ({speed_m_per_s(track['speed'], ks):.0f} m/s)"
                f"  R^2 = {track['r_squared']:.4f}  N = {track['n_depths']}"
            )
        median = branch["crest_median"]
        print(f"    median: c = {median:.5f} nd  ({speed_m_per_s(median, ks):.0f} m/s)")


def _draw_branch(ax: plt.Axes, data: np.ndarray, branch: dict, frameDt: float, ks: float) -> None:
    """Draw each tracked crest (black) and the correlation fit (green).

    Correlation arrivals are the cumulative neighbor delays, placed on the
    strongest crest of the reference row, with their least-squares line.
    """
    for track in branch.get("crests", []):
        z_track = track["depth"]
        t_track = (z_track - track["intercept"]) / track["signed_slope"]
        ax.plot(nd_to_us(t_track, ks), z_track, color="black", linewidth=1.0, zorder=2)
        ax.plot(nd_to_us(track["time"], ks), z_track, ".", color="black", markersize=2.0, zorder=3)

    slope = branch["signed_slope"]
    if abs(slope) < 1e-8:
        return
    reference = data[branch["reference_local"]]
    anchor_time = int(np.argmax(np.abs(reference))) * frameDt
    t_points = nd_to_us(anchor_time + branch["arrival"], ks)
    ax.plot(t_points, branch["depth"], "o", color="limegreen", markersize=3.0, zorder=4)
    z_line = np.linspace(float(branch["depth"].min()), float(branch["depth"].max()), 80)
    t_line = nd_to_us(anchor_time + (z_line - branch["intercept"]) / slope, ks)
    ax.plot(t_line, z_line, color="limegreen", linewidth=1.6, zorder=4)


def plot_results(panels: list[dict], path: Path, params: str | None = None) -> None:
    fig, axes = plt.subplots(
        len(panels),
        1,
        figsize=(8.2, 4.4 * len(panels)),
        squeeze=False,
        sharex=False,
        layout="constrained",
    )

    for ax, panel in zip(axes[:, 0], panels):
        record = panel["record"] ; analysis = panel["analysis"] ; result = analysis["result"]
        data = record["data"] ; ks = record["ks"] ; frameDt = record["frameDt"] ; L = record["L"]
        time_us = nd_to_us(np.arange(data.shape[1]) * frameDt, ks)
        vlim = float(np.percentile(np.abs(data), 99.5))
        if vlim <= 0.0:
            vlim = 1.0
        image = ax.imshow(
            data,
            aspect="auto",
            origin="lower",
            cmap="RdBu_r",
            vmin=-vlim,
            vmax=vlim,
            extent=[float(time_us[0]), float(time_us[-1]), 0.0, L],
        )
        for branch in result["branches"].values():
            _draw_branch(ax, analysis["fitted"], branch, frameDt, ks)
        if not result["focus_at_edge"]:
            ax.axhline(result["focus_z"], color="0.4", linewidth=0.6, linestyle="--")
        " rows left out at both ends, and the reflection cut "
        ax.axhspan(0.0, analysis["edge"], color="0.85", alpha=0.6, lw=0)
        ax.axhspan(L - analysis["edge"], L, color="0.85", alpha=0.6, lw=0)
        if analysis["n_valid"] is not None:
            z_rows = (analysis["indices"] + 0.5) * record["binsize"]
            t_rows = nd_to_us(analysis["n_valid"] * frameDt, ks)
            for side in (analysis["indices"] < result["focus_index"], analysis["indices"] >= result["focus_index"]):
                ax.plot(t_rows[side], z_rows[side], color="k", linewidth=0.9, linestyle=":")
        ax.set_ylim(0.0, L)
        ax.set_xlim(float(time_us[0]), float(time_us[-1]))
        ax.set_ylabel(r"$\tilde{z}$")
        fMHz = units.frequencyFromKs(ks, record["T"]) / 1e6
        title = rf"$\Delta\ell = {record['dr']:g}$,  $f = {fMHz:.3g}$ MHz,  $N_{{samp}} = {record['Nsamp']}$"
        if params:
            title = params + "\n" + rf"$\Delta\ell = {record['dr']:g}$,  $N_{{samp}} = {record['Nsamp']}$"
        ax.set_title(title + "\n" + _caption(result, ks), fontsize=10)
        colorbar = fig.colorbar(image, ax=ax, fraction=0.046, pad=0.04)
        colorbar.set_label(r"$\langle \tilde{\delta}_x \rangle$")
    axes[-1, 0].set_xlabel(r"$t$ ($\mu$s)")
    fig.suptitle("shear-wave fit (grey: rows left out, dotted: first reflection, later times not fitted)", fontsize=11)
    fig.savefig(path, dpi=160)
    plt.close(fig)


def _caption(result: dict, ks: float) -> str:
    lines = []
    branches = result["branches"]
    for name in ("down", "up"):
        branch = branches.get(name)
        if branch is None:
            continue
        crest_text = ""
        if branch.get("crest_median") is not None:
            crest_text = (
                f";  crests ({len(branch['crests'])}): median {speed_m_per_s(branch['crest_median'], ks):.0f} m/s"
            )
        lines.append(
            f"{name}: xcorr {branch['speed']:.4f} nd"
            f"  ({speed_m_per_s(branch['speed'], ks):.0f} m/s)"
            f"  R$^2$={branch['r_squared']:.3f}{crest_text}"
        )
    if "down" in branches and "up" in branches:
        mean_speed = 0.5 * (branches["down"]["speed"] + branches["up"]["speed"])
        lines.append(f"mean: {mean_speed:.4f} nd  ({speed_m_per_s(mean_speed, ks):.0f} m/s)")
    if not lines:
        return "no fit"
    return "\n".join(lines)


def main() -> None:
    synthetic_check()
    print()
    files = [Path(p) for p in sys.argv[1:]] or sorted(ROOT.glob("pkls/kymograph_*.pkl"))
    if not files:
        raise SystemExit(f"no kymograph_*.pkl files in {ROOT}; run plotKymograph.py first")
    for path in files:
        if not path.is_file():
            print(f"missing file: {path}")
            continue
        print(f"=== {path.name} ===")
        panels = []
        for record in load_kymographs(path):
            analysis = analyze(record)
            print_result(record, analysis)
            print()
            panels.append({"record": record, "analysis": analysis})
        if not panels:
            continue
        figure_path = path.with_name(path.stem + "_swv_fit.png")
        plot_results(panels, figure_path)
        print(f"wrote {figure_path}\n")


if __name__ == "__main__":
    try:
        main()
    except RuntimeError as exc:
        print(f"error: {exc}", file=sys.stderr)
        raise SystemExit(1) from exc

