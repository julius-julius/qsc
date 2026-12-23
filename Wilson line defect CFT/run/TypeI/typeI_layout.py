# Date: 2026-12-23
# typeI_layout.py
# The two forms of a solution of Type I, the stored one and that of the program, and the
# conversion between them.
#
# Paper: A. Hegedus, J. Julius, N. S. Sokolova,
#   "Quantum Spectral Curve for Generic States of the Wilson Line Defect CFT in N=4 Super-Yang-Mills",
#   arXiv:2612.37661.
# See run/README.md for use.
"""typeI_layout.py -- the stored form of a solution, the form of the program, and the conversion.

A solution is Delta together with the coefficients of the four functions P_a.

The stored form, called the bank vector, has the length 2 cutP - 1 with cutP = 2 N0:
    {g, Delta, c[1,k] k = 2..cutP-4, c[2,k] k = 2..cutP-2, c[3,k] k = 2..cutP, c[4,k] k = 2..cutP},  k even,
    P_a = A_a sqrt(u) g^(-mt_a) x^(-mt_a) (1 + sum_k c[a,k] x^(-k)),
    mt = (3+R1+R2, 2+R2, -R2, -1-R1-R2).
The gauge is fixed by two exact zeros, c[3, 2+2R2] = 0 and c[4, 4+2R1+2R2] = 0.

The program takes the coefficients
    c_{a,n} = A_a g^(-mt_a) c[a, 2n],  c[a,0] = 1,  n = 0..N0,
as real parts for a = 1, 2 and as imaginary parts for a = 3, 4, since A_3 and A_4 are imaginary for real Delta; it
multiplies the rows 3 and 4 by I itself.  With D = Delta (not Delta - Delta0) and S0 the label S:
    A_1 = A_2 = 1,
    A_3 = -I (-2D+2R2+S0)(2D+2R2-S0+4)(2D+2R2+S0+6)(-2(D+1)+2R2-S0) / (32 (R1+1)(R2+1)(R1+2R2+3)),
    A_4 = -I (-2D+2R1+2R2-S0)(-2D+2R1+2R2+S0+2)(2D+2R1+2R2-S0+6)(2D+2R1+2R2+S0+8)
          / (32 (R1+1)(R1+R2+2)(R1+2R2+3)).
The program computes c_{a,0} itself, so that the value passed for it plays no role.  It has three unknowns without a
place in the bank vector, c[1,cutP-2], c[1,cutP] and c[2,cutP]; they are passed as 0 when only the bank vector is known.

Numbers go to the program as decimal strings: g with `prec` digits after the point, Delta - Delta0 and the
coefficients with a given number of significant digits, an exact zero as "0".  All arithmetic is decimal or exact;
no number passes through a machine float.
"""
from __future__ import print_function

import re
from collections import namedtuple
from decimal import Decimal, Context, ROUND_HALF_EVEN
from fractions import Fraction

import mma_text as M

TypeIState = namedtuple("TypeIState", "Delta0 S0 R1 R2 T sol name")

_STATE_RE = re.compile(r"Delta0(?P<D>\d+(?:by\d+)?)_S(?P<S>\d+)_R1(?P<R1>\d+)_R2(?P<R2>\d+)_twist(?P<T>\d+)"
                       r"_sol(?P<sol>\d+)")


def state_from_name(name):
    """The state of a name or path that contains a State ID: 'Delta05by2_S1_..' gives Delta0 = 5/2.  Returns
    TypeIState(Delta0 (Fraction), S0, R1, R2, T, sol, name); ValueError when no State ID is found."""
    m = _STATE_RE.search(name)
    if m is None:
        raise ValueError("not a state name: %r" % name)
    d = m.group("D")
    if "by" in d:
        p, q = d.split("by")
        d0 = Fraction(int(p), int(q))
    else:
        d0 = Fraction(int(d))
    return TypeIState(d0, int(m.group("S")), int(m.group("R1")), int(m.group("R2")), int(m.group("T")),
                      int(m.group("sol")), m.group(0))


def as_state(state):
    if isinstance(state, TypeIState):
        return state
    return state_from_name(str(state))


def mtilde(state):
    s = as_state(state)
    return (3 + s.R1 + s.R2, 2 + s.R2, -s.R2, -1 - s.R1 - s.R2)


def bank_gauge_slots(state):
    """The gauge zeros of the bank vector as pairs (a, k): c[3, 2+2R2] and c[4, 4+2R1+2R2]."""
    s = as_state(state)
    return ((3, 2 + 2 * s.R2), (4, 4 + 2 * s.R1 + 2 * s.R2))


def engine_gauge_slots(state):
    """The zeros (a, n) = (3, 1+R1), (4, 2+R1+R2) of the gauge with the row-3 zero at n = 1+R1, which engine_to_bank
    reports in its info.  The two builds of the public program have the row-3 zero at n = 1+R2."""
    s = as_state(state)
    return ((3, 1 + s.R1), (4, 2 + s.R1 + s.R2))


def cut_from_length(length):
    if length % 2 != 1:
        raise ValueError("bank vector length %d is not odd" % length)
    return (length + 1) // 2


def row_kmax(a, cutP):
    return {1: cutP - 4, 2: cutP - 2, 3: cutP, 4: cutP}[a]


def layout(state, cutP):
    """The slots of the bank vector of cutP, one dict per entry: index (from 0), mma_index (from 1), kind ('g',
    'Delta' or 'c'), a, k (the power), n = k/2 (the index of the program), gauge_fixed, fixed_value."""
    s = as_state(state)
    gauge = set(bank_gauge_slots(s))
    out = [dict(index=0, mma_index=1, kind="g", a=None, k=None, n=None, gauge_fixed=False, fixed_value=None),
           dict(index=1, mma_index=2, kind="Delta", a=None, k=None, n=None, gauge_fixed=False, fixed_value=None)]
    for a in (1, 2, 3, 4):
        for k in range(2, row_kmax(a, cutP) + 1, 2):
            gf = (a, k) in gauge
            out.append(dict(index=len(out), mma_index=len(out) + 1, kind="c", a=a, k=k, n=k // 2,
                            gauge_fixed=gf, fixed_value=(0 if gf else None)))
    if len(out) != 2 * cutP - 1:
        raise AssertionError("layout length %d != 2*cutP-1" % len(out))
    return out


def _ctx(digits):
    return Context(prec=digits, rounding=ROUND_HALF_EVEN, Emax=999999999, Emin=-999999999)


def to_pair(x, digits=400):
    """A parsed number (Fraction, MReal, MComplex, Decimal, string or pair) as the pair (re, im) of Decimals."""
    if isinstance(x, (tuple, list)) and len(x) == 2:
        return (Decimal(x[0]), Decimal(x[1]))
    if isinstance(x, str):
        return (Decimal(x), Decimal(0))
    if isinstance(x, Decimal):
        return (x, Decimal(0))
    if isinstance(x, M.MComplex):
        return (M.dec(x.re, digits), M.dec(x.im, digits))
    return (M.dec(x, digits), Decimal(0))


def _cmul(c, x, y):
    return (c.subtract(c.multiply(x[0], y[0]), c.multiply(x[1], y[1])),
            c.add(c.multiply(x[0], y[1]), c.multiply(x[1], y[0])))


def _cdiv(c, x, y):
    den = c.add(c.multiply(y[0], y[0]), c.multiply(y[1], y[1]))
    re_ = c.add(c.multiply(x[0], y[0]), c.multiply(x[1], y[1]))
    im_ = c.subtract(c.multiply(x[1], y[0]), c.multiply(x[0], y[1]))
    return (c.divide(re_, den), c.divide(im_, den))


def amplitudes(Delta, state, digits=400):
    """(A_1, A_2, A_3, A_4) as pairs (re, im) of Decimals; Delta is the full dimension, a number or a pair."""
    s = as_state(state)
    c = _ctx(digits)
    D = to_pair(Delta, digits)
    S0, R1, R2 = Decimal(s.S0), Decimal(s.R1), Decimal(s.R2)
    two = Decimal(2)

    def lin(alpha, beta):
        return (c.add(c.multiply(Decimal(alpha), D[0]), beta), c.multiply(Decimal(alpha), D[1]))

    def prod(fs):
        r = (Decimal(1), Decimal(0))
        for f in fs:
            r = _cmul(c, r, f)
        return r

    n3 = prod([lin(-2, 2 * R2 + S0), lin(2, 2 * R2 - S0 + 4), lin(2, 2 * R2 + S0 + 6),
               lin(-2, -two + 2 * R2 - S0)])
    d3 = Decimal(32 * (s.R1 + 1) * (s.R2 + 1) * (s.R1 + 2 * s.R2 + 3))
    n4 = prod([lin(-2, 2 * R1 + 2 * R2 - S0), lin(-2, 2 * R1 + 2 * R2 + S0 + 2), lin(2, 2 * R1 + 2 * R2 - S0 + 6),
               lin(2, 2 * R1 + 2 * R2 + S0 + 8)])
    d4 = Decimal(32 * (s.R1 + 1) * (s.R1 + s.R2 + 2) * (s.R1 + 2 * s.R2 + 3))
    a3 = (c.divide(n3[1], d3), c.divide(n3[0].copy_negate(), d3))
    a4 = (c.divide(n4[1], d4), c.divide(n4[0].copy_negate(), d4))
    one = (Decimal(1), Decimal(0))
    return (one, one, a3, a4)


def cform(x, sig):
    """The decimal string of x rounded to `sig` significant digits: plain for 1e-5 <= |x| < 1e6, d.ddd..e<exp>
    otherwise, and '0' for zero."""
    x = Decimal(x)
    if x == 0:
        return "0"
    r = _ctx(sig).plus(x)
    sign, digits, exp = r.as_tuple()
    ds = "".join(str(d) for d in digits)
    e10 = exp + len(ds) - 1
    neg = "-" if sign else ""
    if -5 <= e10 <= 5:
        if e10 < 0:
            body = "0." + "0" * (-e10 - 1) + ds
        else:
            if len(ds) <= e10 + 1:
                ds = ds + "0" * (e10 + 1 - len(ds))
            body = ds[:e10 + 1] + "." + ds[e10 + 1:]
        return neg + body
    return neg + ds[0] + "." + ds[1:] + "e" + str(e10)


def g_string(g, prec):
    """The coupling as a decimal string with `prec` digits after the point."""
    g = Fraction(g) if not isinstance(g, Decimal) else Fraction(g)
    c = _ctx(prec + 60)
    q = c.divide(Decimal(g.numerator), Decimal(g.denominator))
    return format(c.quantize(q, Decimal(1).scaleb(-prec)), "f")


def bank_rows(vec, state):
    """Split a bank vector into (g, Delta, {a: {k: value}}); the parsed values are returned as they are."""
    cutP = cut_from_length(len(vec))
    lay = layout(state, cutP)
    rows = {1: {}, 2: {}, 3: {}, 4: {}}
    for slot in lay[2:]:
        rows[slot["a"]][slot["k"]] = vec[slot["index"]]
    return vec[0], vec[1], rows


def bank_to_engine(vec, state, N0, prec, digits=None, g=None, return_info=False):
    """Bank vector -> (Delta - Delta0, [c1], [c2], [c3], [c4]) as the strings of the program, n = 0..N0.  A slot
    that the bank vector lacks, or an exact zero in it, gives "0"; slots beyond N0 are dropped (listed in the info).
    digits: the significant digits of every string (None: prec + 10; or a function of the label ('gamma',) | ('c',
    a, n)). g: the exact coupling used in g^(-mt_a) (None: the entry vec[0]).  With return_info also a dict of what
    was done."""
    s = as_state(state)
    gv, Dv, rows = bank_rows(vec, s)
    cutP = cut_from_length(len(vec))
    if digits is None:
        digits = prec + 10
    dig = digits if callable(digits) else (lambda label, _d=digits: _d)
    work = max(prec + 40, 2 * (prec + 10)) + 50
    c = _ctx(work)
    if g is None:
        gdec = M.dec(gv, work)
    else:
        gf = Fraction(g)
        gdec = c.divide(Decimal(gf.numerator), Decimal(gf.denominator))
    D = to_pair(Dv, work)
    amps = amplitudes(D, s, work)
    mt = mtilde(s)
    gamma = c.subtract(D[0], Decimal(s.Delta0.numerator) / Decimal(s.Delta0.denominator))
    gamma_str = M_cform_or_zero(gamma, dig(("gamma",)))
    out, dropped, padded = [], [], []
    for a in (1, 2, 3, 4):
        factor = _cmul(c, amps[a - 1], (c.power(gdec, -mt[a - 1]), Decimal(0)))
        lst = []
        for n in range(0, N0 + 1):
            k = 2 * n
            if n == 0:
                val = (Decimal(1), Decimal(0))
            elif k in rows[a]:
                raw = rows[a][k]
                if isinstance(raw, Fraction) and raw == 0:
                    lst.append("0")
                    continue
                val = to_pair(raw, work)
            else:
                padded.append((a, n))
                lst.append("0")
                continue
            prod = _cmul(c, factor, val)
            part = prod[0] if a in (1, 2) else prod[1]
            lst.append(M_cform_or_zero(part, dig(("c", a, n))))
        for k in sorted(rows[a]):
            if k // 2 > N0:
                dropped.append((a, k))
        out.append(lst)
    if not return_info:
        return (gamma_str, out[0], out[1], out[2], out[3])
    info = dict(cutP=cutP, N0=N0, bank_N0=cutP // 2, padded=padded, dropped=dropped,
                Delta_im=str(D[1]), amplitudes=[(str(x[0]), str(x[1])) for x in amps], digits_default=(
                    digits if not callable(digits) else "per-entry"))
    return (gamma_str, out[0], out[1], out[2], out[3]), info


def M_cform_or_zero(x, sig):
    return "0" if x == 0 else cform(x, sig)


def engine_to_bank(gamma, clists, state, g, prec, cutP=None):
    """The result of the program -> (bank vector, info).  gamma: Delta - Delta0 as a number or (re, im); clists: the
    four lists of (re, im) strings, n = 0..N0; g: the exact coupling; cutP: 2 N0 by default.  The real part of
    c_{a,n} / (A_a g^(-mt_a)) is kept.  info reports per row max|Im| / max|Re|, the values of the three unknowns
    without a place in the vector ('extra') and the values found at the gauge slots, which are not forced to zero."""
    s = as_state(state)
    work = 2 * (prec + 10) + 50
    c = _ctx(work)
    out_ctx = _ctx(prec + 10)
    gf = Fraction(g)
    gdec = c.divide(Decimal(gf.numerator), Decimal(gf.denominator))
    gam = to_pair(gamma, work)
    Delta = c.add(gam[0], Decimal(s.Delta0.numerator) / Decimal(s.Delta0.denominator))
    amps = amplitudes((Delta, Decimal(0)), s, work)
    mt = mtilde(s)
    N0 = len(clists[0]) - 1
    if cutP is None:
        cutP = 2 * N0
    lay = layout(s, cutP)
    bank = {}
    ratios = {}
    extra = []
    for a in (1, 2, 3, 4):
        factor = _cmul(c, amps[a - 1], (c.power(gdec, -mt[a - 1]), Decimal(0)))
        max_re, max_im = Decimal(0), Decimal(0)
        for n in range(1, N0 + 1):
            v = to_pair(clists[a - 1][n], work)
            q = _cdiv(c, v, factor) if (v[0] != 0 or v[1] != 0) else (Decimal(0), Decimal(0))
            max_re = max(max_re, abs(q[0]))
            max_im = max(max_im, abs(q[1]))
            if 2 * n > row_kmax(a, cutP):
                extra.append(dict(a=a, n=n, value=str(out_ctx.plus(q[0]))))
            else:
                bank[(a, 2 * n)] = q[0]
        ratios[a] = "%.3e" % (max_im / max_re) if max_re != 0 else "n/a"
    vec = []
    for slot in lay:
        if slot["kind"] == "g":
            vec.append(gf)
        elif slot["kind"] == "Delta":
            vec.append(out_ctx.plus(Delta))
        else:
            vec.append(out_ctx.plus(bank.get((slot["a"], slot["k"]), Decimal(0))))
    legacy = {}
    for (a, k) in bank_gauge_slots(s):
        if k <= row_kmax(a, cutP):
            legacy["c[%d,%d]" % (a, k)] = str(bank.get((a, k), Decimal(0)))
    info = dict(cutP=cutP, N0=N0, extra=extra, gamma_im=str(gam[1]), im_over_re_by_row=ratios,
                legacy_gauge_values=legacy, engine_gauge_slots=[list(x) for x in engine_gauge_slots(s)])
    return vec, info


def load_bank(path, gs=None):
    """Read a file of solutions in the Mathematica Save layout: dict(saved = [g..], params = {g: vector}, error,
    digits, values = {g: ..}).  gs: the couplings to read (None: all)."""
    if gs is None:
        d = M.parse_file(path, heads={"saved", "params", "error", "digits", "values"})
    else:
        lhs = {"saved"}
        for g in gs:
            gf = Fraction(g)
            txt = "%d/%d" % (gf.numerator, gf.denominator) if gf.denominator != 1 else str(gf.numerator)
            for h in ("params", "error", "digits", "values"):
                lhs.add("%s[%s]" % (h, txt))
        d = M.parse_file(path, lhs=lhs)
    res = dict(saved=d.get("saved", []), params={}, error={}, digits={}, values={})
    for k, v in d.items():
        if isinstance(k, tuple) and k[0] in ("params", "error", "digits", "values") and len(k) == 2:
            res[k[0]][k[1]] = v
    return res


def bank_cut(values_entry):
    """cutP of an entry values[g] = {{cutP, ..}, ..} of such a file."""
    return int(values_entry[0][0])
