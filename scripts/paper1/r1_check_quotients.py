#!/usr/bin/env python3
"""Symbolic check of the geometric quotients of the three-phase paper.

Usage (from the repository root):
    python3 scripts/paper1/r1_check_quotients.py

1) Wye series RL quotients, Eq. (18).  The model blade is built from the
   KVL equations (15)-(16) and its coefficients s_ijkl are compared with the
   signs of the original submission, in which five signs were wrong.  The
   revised manuscript prints the signs derived here.  The numerical example
   of the wye case of Section IV-A is then evaluated with the osculating
   blade, with both sets of signs.
2) Delta parallel G-Gamma quotients, Eq. (12): confirmed.

The expanded coefficients printed in the online material are checked by
r1_check_expanded_coefficients.py.  Requires SymPy (mpmath is installed
with it).
"""
from itertools import combinations

import sympy as sp


def minors(M):
    """Coefficients s_ijkl of the 4-blade spanned by the columns of M (6x4)."""
    return {"".join(str(i + 1) for i in rows): sp.Matrix(M)[list(rows), :].det()
            for rows in combinations(range(6), 4)}


def title(txt):
    print("\n" + txt + "\n" + "-" * len(txt))


# ---------------------------------------------------------------- 1) wye
title("1) Wye series RL, Eq. (18)")
Ra, Rb, Rc, La, Lb, Lc = sp.symbols("R_a R_b R_c L_a L_b L_c")
# z = (ia, ib, ia', ib', vab, vbc); KVL of Eqs. (15)-(16)
M_wye = sp.Matrix([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1],
                   [Ra, -Rb, La, -Lb],
                   [Rc, Rb + Rc, Lc, Lb + Lc]])
s = minors(M_wye)
original = {"R_a": (+1, "2345"), "R_b": (+1, "1345"), "R_c": (+1, "2346"),
            "L_a": (-1, "1245"), "L_b": (+1, "1235"), "L_c": (+1, "1246")}
print("Minors of the model subspace (s_1234 = %s):" % s["1234"])
derived = {}
for name, (sign_original, idx) in original.items():
    value = sp.simplify(s[idx] / s["1234"])
    sign_ok = +1 if sp.simplify(value - sp.Symbol(name)) == 0 else -1
    derived[name] = (sign_ok, idx)
    print("  s_%s/s_1234 = %-6s -> %s = %ss_%s/s_1234   (original submission: %s)  %s" % (
        idx, value, name, "+" if sign_ok > 0 else "-", idx,
        "+" if sign_original > 0 else "-",
        "matches" if sign_ok == sign_original else "WRONG SIGN"))

# Numerical example of the paper (wye case of Section IV-A), osculating trajectory
t = sp.symbols("t")
w = 100 * sp.pi
ia = 120 * sp.cos(w * t) + 10 * sp.cos(5 * w * t)
ib = 240 * sp.cos(w * t - 2 * sp.pi / 3) + 10 * sp.cos(5 * w * t - 10 * sp.pi / 3)
truth = {Ra: sp.Rational(1, 2), Rb: 0, Rc: 7, La: sp.Rational(3, 1000),
         Lb: sp.Rational(7, 1000), Lc: 0}
dia, dib = sp.diff(ia, t), sp.diff(ib, t)
vab = (Ra * ia + La * dia - Rb * ib - Lb * dib).subs(truth)
vbc = (Rb * ib + Lb * dib + Rc * (ia + ib) + Lc * (dia + dib)).subs(truth)
z = sp.Matrix([ia, ib, dia, dib, vab, vbc])
osc = sp.Matrix.hstack(*[sp.diff(z, t, k) for k in (1, 2, 3, 4)])
f_osc = sp.lambdify(t, osc, "mpmath")
print("\nExample of the paper (R = 0.5, 0, 7 ohm; L = 3, 7, 0 mH), osculating blade z'^z''^z'''^z'''':")
for tk in (0.0013, 0.0071, 0.0164):
    Mk = sp.Matrix(f_osc(tk))
    sk = {k: Mk[[int(c) - 1 for c in k], :].det() for k in
          ("1234", "2345", "1345", "2346", "1245", "1235", "1246")}
    orig = [sign * sk[idx] / sk["1234"] for sign, idx in original.values()]
    corr = [sign * sk[idx] / sk["1234"] for sign, idx in derived.values()]
    fmt = lambda v: "(" + ", ".join("%+.4g" % float(x) for x in v) + ")"
    print("  t = %.4f s  original   (Ra,Rb,Rc,La,Lb,Lc) = %s" % (tk, fmt(orig)))
    print("               corrected                     = %s" % fmt(corr))
    # Substitution into the voltage equations (Eqs. 15-16)
    vals = dict(zip((Ra, Rb, Rc, La, Lb, Lc), corr))
    num = {t: tk}
    res_ab = (vab - (Ra * ia + La * dia - Rb * ib - Lb * dib).subs(vals)).subs(num)
    res_bc = (vbc - (Rb * ib + Lb * dib + Rc * (ia + ib) + Lc * (dia + dib)).subs(vals)).subs(num)
    vals_o = dict(zip((Ra, Rb, Rc, La, Lb, Lc), orig))
    res_ab_o = (vab - (Ra * ia + La * dia - Rb * ib - Lb * dib).subs(vals_o)).subs(num)
    print("               KVL residual, corrected: %.1e V, %.1e V;  original (v_ab): %.1f V of %.1f V" % (
        abs(float(res_ab)), abs(float(res_bc)), abs(float(res_ab_o)), abs(float(vab.subs(num)))))

# ---------------------------------------------------------------- 2) delta
title("2) Delta parallel G-Gamma, Eq. (12)")
Gab, Gbc, Gca, Tab, Tbc, Tca = sp.symbols("G_ab G_bc G_ca Gamma_ab Gamma_bc Gamma_ca")
# y = (vab, vbc, qab, qbc, ia, ib); KCL of Eqs. (9)-(10)
M_delta = sp.Matrix([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1],
                     [Gab + Gca, Gca, Tab + Tca, Tca],
                     [-Gab, Gbc, -Tab, Tbc]])
sd = minors(M_delta)
for name, idx in (("G_ab", "2346"), ("G_bc", "1346"), ("G_ca", "1345"),
                  ("Gamma_ab", "1246"), ("Gamma_bc", "1236"), ("Gamma_ca", "1235")):
    value = sp.simplify(sd[idx] / sd["1234"])
    print("  s_%s/s_1234 = %-9s (printed: +%s)  %s" % (
        idx, value, name, "matches" if sp.simplify(value - sp.Symbol(name)) == 0 else "DOES NOT MATCH"))
