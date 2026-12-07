#!/usr/bin/env python3
"""Frequency-domain checks behind two statements of the three-phase paper.

Usage (from the repository root):
    python3 scripts/paper1/r1_frequency_domain_checks.py

The windowed estimator of the paper is not used here.  The records are
synthetic periodic steady states (20 kHz, 50 Hz, 40 cycles) of three-wire
loads fed by the unbalanced voltage of Section IV-B, and the harmonic phasors
are obtained with the DFT of the whole record.

1) Section II-A-4.  Series delta and parallel wye families: numerical rank of
   the Jacobian of the line-current harmonics with respect to the parameters
   for one, two, and three frequency components, and nonlinear least-squares
   fit of the periodic steady-state response to records with noise (200
   realizations).
2) Section IV-B.  Least-squares fit of the harmonic admittances of the delta
   parallel RLC circuit to records with a delay of the current channels.

Requires NumPy and SciPy.
"""
import itertools

import numpy as np
from scipy.optimize import least_squares

FS, F0, CYCLES, HMAX = 20000.0, 50.0, 40, 13
REALIZATIONS = 200
CHANNELS = ("vab", "vbc", "vca", "ia", "ib", "ic")
# (amplitude in V, harmonic order, phase in rad) of the line-to-line voltages
VAB = [(100, 1, 0.00), (8, 5, 0.40), (4, 7, -1.00)]
VBC = [(92, 1, -2.18), (6, 5, -0.75), (3, 7, 1.15)]

DELTA_PAR, DELTA_SER, WYE_SER, WYE_PAR = ("delta", "par"), ("delta", "ser"), ("wye", "ser"), ("wye", "par")
NAME = {DELTA_PAR: "delta parallel", DELTA_SER: "delta series", WYE_SER: "wye series", WYE_PAR: "wye parallel"}


def title(text):
    print("\n" + text + "\n" + "=" * len(text))


# ------------------------------------------------------------------ circuit

def admittances(kind, terms, p, w):
    """Admittances of the three branches, shape (3, len(w)).  p: term -> (3,)."""
    w = np.asarray(w, float)[None, :]
    if kind == "par":
        y = np.zeros((3, w.size), complex)
        if "R" in terms:
            y += (1.0 / p["R"])[:, None]
        if "L" in terms:
            y += (1.0 / p["L"])[:, None] / (1j * w)
        if "C" in terms:
            y += 1j * w * p["C"][:, None]
        return y
    z = np.zeros((3, w.size), complex)
    if "R" in terms:
        z += p["R"][:, None]
    if "L" in terms:
        z += 1j * w * p["L"][:, None]
    if "C" in terms:
        z += 1.0 / (1j * w * p["C"][:, None])
    return 1.0 / z


def line_currents(connection, y, vab, vbc, vca):
    """Phasors of the three line currents of a delta or of a wye without neutral."""
    if connection == "delta":
        iab, ibc, ica = y[0] * vab, y[1] * vbc, y[2] * vca
        return np.array([iab - ica, ibc - iab, ica - ibc])
    va, vb, vc = (vab - vca) / 3, (vbc - vab) / 3, (vca - vbc) / 3
    vn = (y[0] * va + y[1] * vb + y[2] * vc) / (y[0] + y[1] + y[2])
    return np.array([y[0] * (va - vn), y[1] * (vb - vn), y[2] * (vc - vn)])


def synthesize(model, p, vab=VAB, vbc=VBC, snr=np.inf, seed=1, delay=0.0):
    """Record of a linear load in exact periodic steady state.

    model = (connection, branch form, terms).  delay: delay of the current
    channels in seconds.  snr: white noise added to the six channels (dB).
    """
    n = int(round(CYCLES * FS / F0))
    t = np.arange(n) / FS
    truth = {k: np.asarray(v, float) for k, v in p.items()}
    wave = lambda comp: sum(a * np.cos(2 * np.pi * F0 * h * t + ph) for a, h, ph in comp)
    rec = {"vab": wave(vab), "vbc": wave(vbc)}
    rec["vca"] = -rec["vab"] - rec["vbc"]
    currents = np.zeros((3, n))
    for order in sorted({h for _, h, _ in list(vab) + list(vbc)}):
        w = np.array([2 * np.pi * F0 * order])
        fa = sum(a * np.exp(1j * ph) for a, h, ph in vab if h == order)
        fb = sum(a * np.exp(1j * ph) for a, h, ph in vbc if h == order)
        lines = line_currents(model[0], admittances(model[1], model[2], truth, w), fa, fb, -(fa + fb))
        for k in range(3):
            currents[k] += np.real(lines[k][0] * np.exp(1j * w[0] * (t - delay)))
    rec["ia"], rec["ib"], rec["ic"] = currents
    if np.isfinite(snr):
        rng = np.random.default_rng(seed)
        for c in CHANNELS:
            rec[c] = rec[c] + np.sqrt(np.mean(rec[c] ** 2)) * 10 ** (-snr / 20) * rng.standard_normal(n)
    return rec, truth


def phasors(x, cycles=CYCLES):
    """Harmonic phasors 1..HMAX of a record that contains an integer number of cycles."""
    return np.fft.rfft(x)[cycles * np.arange(1, HMAX + 1)] * 2.0 / len(x)


def spectrum(rec):
    return {c: phasors(rec[c]) for c in CHANNELS}


def predicted(model, p, spec):
    """Line-current phasors (3, HMAX) predicted from the measured voltage phasors."""
    w = 2 * np.pi * F0 * np.arange(1, HMAX + 1)
    vca = -(spec["vab"] + spec["vbc"]) if model[0] == "delta" else spec["vca"]
    return line_currents(model[0], admittances(model[1], model[2], p, w), spec["vab"], spec["vbc"], vca)


def stack(z):
    return np.concatenate([z.real.ravel(), z.imag.ravel()])


def max_error(p, truth):
    """Maximum relative error over R, L, C and their inverses (the metric of the paper)."""
    e = []
    for term, value in truth.items():
        q = p[term] / value
        e += list(np.abs(q - 1.0)) + list(np.abs(1.0 / q - 1.0))
    return max(e)


# ------------------------------------------------------------------ fits

def fit_delta_parallel(spec, terms):
    """Delta parallel family: linear in G, Gamma = 1/L, and C."""
    measured = np.array([spec["ia"], spec["ib"], spec["ic"]])
    columns = []
    for term in terms:
        for branch in range(3):
            unit = {u: np.full(3, np.inf if u in "RL" else 0.0) for u in terms}
            unit[term] = unit[term].copy()
            unit[term][branch] = 1.0
            columns.append(stack(predicted(DELTA_PAR + (terms,), unit, spec)))
    a = np.column_stack(columns)
    scale = np.sqrt(np.mean(a ** 2, axis=0))
    theta = np.linalg.lstsq(a / scale, stack(measured), rcond=None)[0] / scale
    p = {term: (theta[3 * k:3 * k + 3] if term == "C" else 1.0 / theta[3 * k:3 * k + 3])
         for k, term in enumerate(terms)}
    residual = np.linalg.norm(a @ theta - stack(measured)) / np.linalg.norm(stack(measured))
    return p, residual


def starting_points(spec, model):
    """Grid of physical starting points for the families that are nonlinear in the parameters."""
    connection, kind, terms = model
    w0 = 2 * np.pi * F0
    v = np.abs(spec["vab"][0]) / (np.sqrt(3) if connection == "wye" else 1.0)
    i = max(np.abs(spec[c][0]) for c in ("ia", "ib", "ic")) / (np.sqrt(3) if connection == "delta" else 1.0)
    z0 = v / i
    grid = {"R": [z0 * k for k in ((0.2, 1.0, 4.0) if kind == "ser" else (0.5, 2.0, 8.0))],
            "L": [z0 / w0 * k for k in ((0.05, 0.3, 1.5) if kind == "ser" else (0.5, 3.0, 15.0))],
            "C": [1.0 / (w0 * z0) * k for k in ((1.0, 6.0, 40.0) if kind == "ser" else (0.05, 0.3, 1.5))]}
    for combination in itertools.product(*[grid[term] for term in terms]):
        yield np.repeat(np.array(combination), 3)


def fit_nonlinear(spec, model, start=None):
    """Nonlinear least squares on the logarithms of the parameters (positive values).

    Without a starting point, the fit is repeated from a grid of physical
    values and the solution of lowest cost is kept.
    """
    terms = model[2]
    measured = np.array([spec["ia"], spec["ib"], spec["ic"]])
    unpack = lambda x: {term: np.exp(np.clip(x[3 * k:3 * k + 3], -60.0, 60.0)) for k, term in enumerate(terms)}

    def residuals(x):
        with np.errstate(all="ignore"):
            r = stack(predicted(model, unpack(x), spec) - measured)
        return np.where(np.isfinite(r), r, 1e6 * np.abs(measured).max())

    best = None
    for point in ([start] if start is not None else starting_points(spec, model)):
        sol = least_squares(residuals, np.log(point), method="lm", max_nfev=600, xtol=1e-14, ftol=1e-14, gtol=1e-14)
        if best is None or sol.cost < best.cost:
            best = sol
        if best.cost < 1e-20 * np.sum(np.abs(measured) ** 2):
            break
    scale = np.sqrt(np.mean(best.jac ** 2, axis=0))
    sv = np.linalg.svd(best.jac / scale, compute_uv=False)
    residual = np.linalg.norm(residuals(best.x)) / np.linalg.norm(stack(measured))
    return unpack(best.x), residual, sv[0] / sv[-1]


def jacobian_rank(model, p, components_ab, components_bc):
    """Numerical rank of the Jacobian of the line-current harmonics with respect to log(parameters)."""
    terms = model[2]
    orders = sorted({h for _, h, _ in list(components_ab) + list(components_bc)})
    x0 = np.log(np.concatenate([np.asarray(p[term], float) for term in terms]))

    def output(x):
        q = {term: np.exp(x[3 * k:3 * k + 3]) for k, term in enumerate(terms)}
        out = []
        for order in orders:
            w = np.array([2 * np.pi * F0 * order])
            fa = sum(a * np.exp(1j * ph) for a, h, ph in components_ab if h == order)
            fb = sum(a * np.exp(1j * ph) for a, h, ph in components_bc if h == order)
            lines = line_currents(model[0], admittances(model[1], terms, q, w), fa, fb, -(fa + fb))
            out += [lines[0][0].real, lines[0][0].imag, lines[1][0].real, lines[1][0].imag]
        return np.array(out)

    jac = np.column_stack([(output(x0 + d) - output(x0 - d)) / 2e-6 for d in 1e-6 * np.eye(x0.size)])
    sv = np.linalg.svd(jac / np.linalg.norm(jac, axis=0), compute_uv=False)
    return int(np.sum(sv > 1e-7 * sv[0])), x0.size, sv[0] / sv[-1]


# ------------------------------------------------------------------ 1) Section II-A-4

LOADS = [
    (DELTA_SER + ("RL",), {"R": [8.0, 12.0, 5.0], "L": [0.020, 0.045, 0.012]}),
    (DELTA_SER + ("RLC",), {"R": [8.0, 12.0, 5.0], "L": [0.020, 0.045, 0.012], "C": [200e-6, 120e-6, 330e-6]}),
    (WYE_PAR + ("RL",), {"R": [20.0, 30.0, 15.0], "L": [0.080, 0.120, 0.045]}),
    (WYE_PAR + ("RLC",), {"R": [20.0, 30.0, 15.0], "L": [0.080, 0.120, 0.045], "C": [80e-6, 120e-6, 60e-6]}),
]


def label(model):
    return "%s %s" % (NAME[model[:2]], model[2])


def section_1():
    title("1) Series delta and parallel wye families (Section II-A-4)")
    print("Rank of the Jacobian of the line-current harmonics with respect to the parameters,")
    print("for K frequency components of the voltage (fundamental; fifth added; seventh added).")
    for model, p in LOADS:
        cells = []
        for k in (1, 2, 3):
            rank, n, cond = jacobian_rank(model, p, VAB[:k], VBC[:k])
            cells.append("K=%d: rank %d of %d%s" % (k, rank, n, "" if rank < n else " (kappa %.0f)" % cond))
        print("   %-20s %s" % (label(model), ";  ".join(cells)))
    print("\nNonlinear least-squares fit of the periodic steady-state response, 40 cycles.")
    print("Maximum parameter error.  Without noise: one record.  With noise: %d realizations; the first" % REALIZATIONS)
    print("one is fitted from a grid of starting points and the others start from its solution.")
    print("%-20s %-4s | %9s %9s %9s | %s" % ("family", "SNR", "median", "95th pct.", "maximum", "realizations within 0.2 %"))
    for model, p in LOADS:
        rec, truth = synthesize(model, p)
        fitted, _, cond = fit_nonlinear(spectrum(rec), model)
        print("%-20s %-4s | %9.2e %9s %9s | kappa %.0f" % (label(model), "inf", max_error(fitted, truth), "", "", cond))
        for snr in (60, 40):
            errors, start = [], None
            for seed in range(1, REALIZATIONS + 1):
                rec, truth = synthesize(model, p, snr=snr, seed=seed)
                fitted, _, _ = fit_nonlinear(spectrum(rec), model, start)
                if start is None:
                    start = np.concatenate([fitted[term] for term in model[2]])
                errors.append(max_error(fitted, truth))
            errors = np.array(errors)
            print("%-20s %-4g | %9.2e %9.2e %9.2e | %d of %d" % (
                label(model), snr, np.median(errors), np.percentile(errors, 95), errors.max(),
                int(np.sum(errors <= 2e-3)), REALIZATIONS))


# ------------------------------------------------------------------ 2) Section IV-B

def section_2():
    title("2) Delay of the current channels and fit of the harmonic admittances (Section IV-B)")
    print("Delta parallel RLC load of the degradation study, without noise.  The parameters are")
    print("obtained by linear least squares from the harmonic phasors of the delayed record.")
    model = DELTA_PAR + ("RLC",)
    p = {"R": [20, 30, 15], "L": [0.08, 0.12, 0.06], "C": [80e-6, 120e-6, 60e-6]}
    print("%-10s | %10s %10s | %s" % ("delay (us)", "max error", "residual", "error per microsecond"))
    for delay in (1, 2, 5, 7, 10, 20, 50):
        rec, truth = synthesize(model, p, delay=delay * 1e-6)
        fitted, residual = fit_delta_parallel(spectrum(rec), model[2])
        e = max_error(fitted, truth)
        print("%-10g | %10.2e %10.2e | %.3f %%" % (delay, e, residual, 100 * e / delay))


if __name__ == "__main__":
    np.set_printoptions(linewidth=200)
    section_1()
    section_2()
