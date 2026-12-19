"""Cross-check of the assumption ladder, exact bounds, calibration and schedules against the
code of the companion study (version p2-release-r1, https://doi.org/10.5281/zenodo.25218256).

Usage:  python validation/crosscheck_paper2.py PAPER2_CODE_DIR [N_CASES] [SEED]

PAPER2_CODE_DIR is the unpacked ``paper2_code/`` folder of that archive. Only its synthetic
modules in ``py/ladder/`` and the minute-reference helper ``py/paper2/p2_reference.py`` are
imported; every case is generated here (no patient data). The companion code needs SciPy.

Each pair of functions gets the same input; integer results must be equal, and level-3
probabilities must be equal to the last bit (same random generator, same seed). Exits with
status 1 if any result differs.
"""
import os
import sys
from collections import Counter

import numpy as np

P2 = os.path.abspath(sys.argv[1])
N_CASES = int(sys.argv[2]) if len(sys.argv) > 2 else 3000
SEED = int(sys.argv[3]) if len(sys.argv) > 3 else 20261217
sys.path.insert(0, os.path.join(P2, "py", "ladder"))
sys.path.insert(1, os.path.join(P2, "py", "paper2"))

import ladder as p2L                      # noqa: E402  paper 2
import ladder_ext as p2X                  # noqa: E402
import twopass as p2T                     # noqa: E402
import dp_engine as p2D                   # noqa: E402
import l3_ou as p2O                       # noqa: E402
import schedule as p2S                    # noqa: E402
import schedule2 as p2S2                  # noqa: E402
import slack_schedule as p2SL             # noqa: E402
import p2_reference as p2R                # noqa: E402

import iohbounds                          # noqa: E402
from iohbounds import ladder as iL, exact as iE, calibrate as iC, schedules as iS  # noqa: E402
from iohbounds.grid import minute_grid    # noqa: E402

print(f"iohbounds {iohbounds.__version__} from {os.path.dirname(iohbounds.__file__)}")
import scipy  # noqa: E402
print(f"numpy {np.__version__}, scipy {scipy.__version__}; {N_CASES} cases, seed {SEED}")

checks, bad = Counter(), Counter()
examples = {}


def cmp(name, a, b):
    checks[name] += 1
    if a != b:
        bad[name] += 1
        examples.setdefault(name, (a, b))


# --------------------------------------------------------------------------- synthetic cases
def trace(rng):
    """A complete minute trace: AR(1) noise around a level, with a few dips. Integer mmHg."""
    T = int(rng.integers(20, 241))
    level = rng.uniform(62, 100)
    x = np.full(T, level)
    for _ in range(rng.poisson(T / 60) + 1):
        on, dur, depth = rng.integers(0, T), rng.integers(3, 40), rng.uniform(3, 30)
        x[on:on + dur] -= depth
    e = np.zeros(T)
    s = rng.uniform(0.8, 3.0)
    for i in range(1, T):
        e[i] = 0.85 * e[i - 1] + s * rng.normal()
    return np.clip(np.round(x + e), 30, 160)


def mask(x, rng):
    """Turn a trace into a gappy record (several patterns, including edge gaps)."""
    T = x.size
    v = np.full(T, np.nan)
    kind = rng.integers(0, 5)
    if kind == 0:                                   # every k minutes from a random start
        k = int(rng.integers(1, 11))
        s0 = int(rng.integers(0, k))
        v[s0::k] = x[s0::k]
    elif kind == 1:                                 # random dropout
        keep = rng.random(T) < rng.uniform(0.1, 0.9)
        v[keep] = x[keep]
    elif kind == 2:                                 # irregular intervals 1..15 min
        t = int(rng.integers(0, 5))
        while t < T:
            v[t] = x[t]
            t += int(rng.integers(1, 16))
    elif kind == 3:                                 # dense record with one long hole
        v[:] = x
        a = int(rng.integers(0, T))
        v[a:a + int(rng.integers(5, 60))] = np.nan
    else:                                           # sparse, with a trailing gap
        k = int(rng.integers(3, 16))
        v[::k] = x[::k]
        v[T - int(rng.integers(1, max(2, T // 3))):] = np.nan
    if rng.random() < 0.15:                         # some non-integer readings (medians)
        obs = ~np.isnan(v)
        v[obs] = v[obs] + 0.5 * rng.integers(0, 2, obs.sum())
    return v


rng = np.random.default_rng(SEED)
cases = []
for _ in range(N_CASES):
    x = trace(rng)
    v = mask(x, rng)
    cases.append((x, v))
cases.append((np.full(30, 70.0), np.full(30, np.nan)))      # a window with no reading at all

low = lambda z: np.asarray(z) < 65                            # noqa: E731
out = lambda z: (np.asarray(z) < 65) | (np.asarray(z) > 100)  # noqa: E731
R_GRID = [0.5, 1, 1.5, 2, 2.5, 3, 4, 6, 8, 10, 1e6]
RD_PATH = [(2, 0), (2, 2), (2.5, 2), (2.5, 4), (3, 4), (4, 6), (8, 8), (1e6, 1e6)]

# --------------------------------------------------------------------------- per-case checks
for i, (x, v) in enumerate(cases):
    has_obs = bool(np.any(~np.isnan(v)))
    for c in (0, 1, 2, 5, 10):
        cmp("level1_bounds", iL.level1_bounds(v, carry=c), p2L.level1_bounds(v, carry=c))
    for r in R_GRID:
        cmp("level2_bounds", iL.level2_bounds(v, r), p2L.level2_bounds(v, r))
    for th in (60.0, 70.0):
        cmp("level2_bounds (other theta)", iL.level2_bounds(v, 3, theta=th), p2L.level2_bounds(v, 3, theta=th))
    for r, d in RD_PATH:
        cmp("level2_bounds_delta", iL.level2_bounds_delta(v, r, d), p2X.level2_bounds_delta(v, r, d))
    for r, d in ((1, 0), (2, 0), (3, 2), (4, 4)):
        cmp("twopass_bounds", iE.twopass_bounds(v, r, d), p2T.twopass_bounds(v, r, d))
        cmp("hybrid_bounds", iE.hybrid_bounds(v, r, d), p2T.hybrid_bounds(v, r, d))
    if i % 3 == 0 and v.size <= 180:
        vi = np.where(np.isnan(v), np.nan, np.clip(np.round(v), 30, 160))
        for r in (1, 2, 3, 4):
            for name, f in (("monotone", low), ("two-sided", out)):
                a = iE.dp_bounds(vi, r, f=f, lo=30, hi=160)
                b = p2D.dp_bounds(vi, r, f)
                b = None if b[0] >= p2D.INF else b
                cmp(f"dp_bounds ({name})", a, b)
                cmp(f"interval_bounds ({name})", iE.interval_bounds(vi, r, f=f, lo=30, hi=160),
                    p2D.interval_bounds(vi, r, f))
    if i % 10 == 0:
        if has_obs:
            for sigma in (1.5, 3.0):
                seed = 1000 + i
                a = iL.level3_prob(v, sigma, n_sim=200, rng=np.random.default_rng(seed))
                b = p2L.level3_prob(v, sigma, n_sim=200, rng=np.random.default_rng(seed))
                cmp("level3_prob (random walk)", a, b)
            mu = float(np.nanmedian(v))
            a = iL.level3_prob_ou(v, 0.9, 2.0, n_sim=200, rng=np.random.default_rng(7 + i))
            b = p2O.ou_prob(v, mu, 0.9, 2.0, 200, np.random.default_rng(7 + i))
            cmp("level3_prob_ou", a, b)
        else:
            try:
                iL.level3_prob(v, 2.0, n_sim=10, rng=np.random.default_rng(0))
                cmp("level3 refuses an empty window", "no error", "ValueError")
            except ValueError:
                cmp("level3 refuses an empty window", "ValueError", "ValueError")
    # schedules on the complete trace
    if i % 2 == 0:
        for r_p in (2.5, 3, 4, 6):
            for d_max in (5, 10):
                a = iS.margin_schedule(x, r_p, max_gap=d_max)
                b = p2S.adaptive(x, r_p, 1, d_max)
                cmp("margin_schedule = schedule.adaptive", np.array_equal(a, b, equal_nan=True), True)
            for dp in (0.0, 4.0):
                a = iS.margin_schedule(x, r_p, delta_p=dp, max_gap=5)
                b = p2S2.record(x, ("adapt", (r_p, dp)), 0.0, np.random.default_rng(0))
                cmp("margin_schedule = schedule2.record", np.array_equal(a, b, equal_nan=True), True)
            a = iS.margin_schedule(x, r_p, max_gap=5, noise=4.0, rng=np.random.default_rng(i))
            b = p2S.adaptive(x, r_p, 1, 5, 4.0, np.random.default_rng(i))
            cmp("margin_schedule with noise", np.array_equal(a, b, equal_nan=True), True)
            a = iS.margin_schedule(x, r_p, max_gap=5, slack=True)
            b = p2SL.record_slack(x, r_p, None, use_remaining=False)
            cmp("margin_schedule slack = record_slack (no look-ahead)", np.array_equal(a, b, equal_nan=True), True)

# --------------------------------------------------------------------------- decisions
for hmin in range(0, 30):
    for hmax in range(hmin, 40):
        cmp("decide", iL.decide(hmin, hmax), p2L.decide(hmin, hmax))
for p in np.linspace(0, 1, 101):
    for lam in (0.5, 0.6, 0.8, 0.9, 0.95, 0.99, 1.0):
        cmp("decide_prob", iL.decide_prob(p, lam), p2L.decide_prob(p, lam))

# --------------------------------------------------------------------------- AR(1) fit
for k in range(50):
    refs = [trace(rng) for _ in range(int(rng.integers(5, 40)))]
    cmp("fit_ar1", iL.fit_ar1(refs), p2O.fit_ar1(refs))

# --------------------------------------------------------------------------- conformal risk control
for k in range(2000):
    n = int(rng.integers(5, 2000))
    m = int(rng.integers(2, 15))
    base = rng.random((n, 1)) < rng.uniform(0, 0.5)
    cut = rng.integers(0, m + 1, size=(n, 1))
    loss = (base & (np.arange(m)[None, :] < cut)).astype(float)      # non-increasing along the grid
    grid = np.sort(rng.uniform(0.5, 20, m))
    alpha = float(rng.choice([0.01, 0.02, 0.05, 0.1, 0.2]))
    a = iC.crc_choose(loss, grid, alpha)
    b = p2L.crc_choose(loss, grid, alpha)
    cmp("crc_choose", a, None if b is None else float(b))
    j = p2X.crc_path(loss, alpha)
    cmp("crc_choose = crc_path index", a, None if j is None else float(grid[j]))

# --------------------------------------------------------------------------- minute grid
# iohbounds.minute_grid against paper 2's reference minutes (p2_reference: median of the
# valid samples of a minute; a minute with fewer than 50% valid rows is missing).
grid_same = grid_diff = grid_diff_explained = 0
for k in range(600):
    T = int(rng.integers(10, 120))
    ws = 60 * int(rng.integers(0, 50))
    times, vals = [], []
    for m in range(T):
        if m == 0 or rng.random() < 0.6:
            nm = int(rng.integers(1, 5))
            sec = np.sort(rng.choice(60, nm, replace=False))
            for s in sec:
                times.append(ws + 60 * m + int(s))
                vals.append(float(rng.integers(40, 120)))
    vals = np.array(vals)
    with_invalid = k % 2 == 1
    if with_invalid:                                  # some out-of-range values
        bad_i = rng.random(vals.size) < 0.2
        bad_i[np.array(times) < ws + 60] = False      # keep the first minute valid
        vals[bad_i] = rng.choice([5.0, 250.0], bad_i.sum())
    times = np.array(times, float)
    g1 = minute_grid(iohbounds.make_readings(times, vals, source="art"), ws, ws + 60 * T)
    ref = p2R.minute_reference((times * 1000).astype(np.int64), vals)
    w = p2R.window(ref, ws, ws + 60 * T)
    g2 = p2R.window_values(ref, *w)
    if not with_invalid:
        cmp("minute_grid = p2_reference (valid readings only)", np.array_equal(g1, g2, equal_nan=True), True)
        continue
    if g1.size == g2.size and np.array_equal(g1, g2, equal_nan=True):
        grid_same += 1
        continue
    grid_diff += 1
    if g1.size != g2.size:
        continue
    # every differing minute must be one where paper 2's 50% rule removed the minute
    m_of = np.floor((times - ws) / 60).astype(int)
    ok = True
    for m in np.flatnonzero(~((g1 == g2) | (np.isnan(g1) & np.isnan(g2)))):
        rows = vals[m_of == m]
        n_valid = int(np.sum((rows >= 20) & (rows <= 200)))
        if not (np.isnan(g2[m]) and n_valid > 0 and 2 * n_valid < rows.size):
            ok = False
    grid_diff_explained += int(ok)

# --------------------------------------------------------------------------- report
width = max(len(k) for k in checks)
print(f"\n{'function pair':{width}s}  {'checks':>8s}  {'differences':>11s}")
for k in checks:
    print(f"{k:{width}s}  {checks[k]:8d}  {bad[k]:11d}")
print(f"\nminute grids with out-of-range values: {grid_same} of 300 identical; {grid_diff} differ, of which "
      f"{grid_diff_explained} only in minutes where fewer than half of the rows were valid "
      f"(paper 2 leaves such a minute empty, iohbounds takes the median of its valid readings)")
total = sum(v for k, v in bad.items()) + (grid_diff - grid_diff_explained)
print(f"\nTOTAL: {sum(checks.values())} checks, {total} differences")
for k, (a, b) in examples.items():
    print(f"  first difference in {k}: iohbounds {a!r} vs paper 2 {b!r}")
sys.exit(1 if total else 0)
