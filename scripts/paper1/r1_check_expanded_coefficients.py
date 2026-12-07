#!/usr/bin/env python3
"""Symbolic check of the expanded s_I coefficients of the online material.

Usage (from the repository root):
    python3 scripts/paper1/r1_check_expanded_coefficients.py [website/extended.html]

The extended derivations print seven coefficients for the delta parallel
family and seven for the wye series family as polynomials in the terminal
signals and their derivatives.  Each printed expression is parsed from the
LaTeX source of the page and compared with the corresponding 4x4 minor of
the osculating matrix [z', z'', z''', z''''], where

    z = (v_ab, v_bc, q_ab, q_bc, i_a, i_b)    for the delta parallel family
    z = (i_a, i_b, i_a', i_b', v_ab, v_bc)    for the wye series family

A prime denotes a time derivative and q' = v.  Requires SymPy.
"""
import os
import re
import sys

import sympy as sp

here = os.path.dirname(os.path.abspath(__file__))
default = os.path.join(here, "..", "..", "website", "extended.html")
source = open(sys.argv[1] if len(sys.argv) > 1 else default, encoding="utf-8").read()

symbols = {}


def S(name):
    """Symbol of a signal and its derivative order, e.g. vab3 for v_ab'''."""
    if name not in symbols:
        symbols[name] = sp.Symbol(name)
    return symbols[name]


def to_python(tex):
    """Translate one printed polynomial from LaTeX into a SymPy string."""
    t = tex.replace("\\left", "").replace("\\right", "")
    t = re.sub(r"\\\\(\[[^\]]*\])?", " ", t)       # line breaks of the display
    t = t.replace("&", " ")
    t = re.sub(r"\{([iv])('*)_\{([a-c]{1,2})\}\}",
               lambda m: " %s%s%d " % (m.group(1), m.group(3), len(m.group(2))), t)
    t = t.replace("^2", "**2")
    assert "{" not in t and "}" not in t and "\\" not in t, t[:200]
    t = re.sub(r"\s+", " ", t).strip()
    t = re.sub(r"(?<=[0-9a-z\)])\s+(?=[a-z\(])", "*", t)   # implicit products
    return re.sub(r"\)\(", ")*(", t)


def parse_block(block):
    """Dictionary {index: expression} of one aligned display."""
    out = {}
    parts = re.split(r"s_\{(\d{4})\}\s*&?\s*=", block)
    for k in range(1, len(parts), 2):
        text = to_python(parts[k + 1])
        names = set(re.findall(r"[iv][a-c]{1,2}\d", text))
        out[parts[k]] = sp.sympify(text, locals={n: S(n) for n in names})
    return out


def osculating(rows):
    """6x4 matrix [z', z'', z''', z'''']; each row is (signal, order in z')."""
    return sp.Matrix([[S("%s%d" % (name, order + j)) for j in range(4)]
                      for name, order in rows])


blocks = re.findall(r"\\begin\{aligned\}(.*?)\\end\{aligned\}", source, flags=re.S)
blocks = [b for b in blocks if re.search(r"s_\{1234\}\s*&?\s*=", b) and "''''" in b]
assert len(blocks) == 2, "expected two displays of expanded coefficients, found %d" % len(blocks)
delta, wye = (parse_block(b) for b in blocks)

M_delta = osculating([("vab", 1), ("vbc", 1), ("vab", 0), ("vbc", 0), ("ia", 1), ("ib", 1)])
M_wye = osculating([("ia", 1), ("ib", 1), ("ia", 2), ("ib", 2), ("vab", 1), ("vbc", 1)])

failed = 0
for family, coefficients, M in (("Delta parallel", delta, M_delta), ("Wye series", wye, M_wye)):
    print("%s family: %d expanded coefficients" % (family, len(coefficients)))
    for index, expression in sorted(coefficients.items()):
        minor = M[[int(c) - 1 for c in index], :].det()
        if sp.expand(expression - minor) == 0:
            verdict = "equal to the minor"
        elif sp.expand(expression + minor) == 0:
            verdict = "equal to minus the minor"
            failed += 1
        else:
            verdict = "DOES NOT MATCH"
            failed += 1
        print("   s_%s  %s" % (index, verdict))
print("All expanded coefficients are the osculating minors." if failed == 0
      else "%d coefficients do not match." % failed)
sys.exit(1 if failed else 0)
