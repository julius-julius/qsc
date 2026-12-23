# Date: 2026-12-23
# typeII_layout.py
# The vector in which the scripts store a solution of Type II, and its conversion to and from the
# numbers that the program TypeII_core.cpp reads and prints.
#
# Paper: A. Hegedus, J. Julius, N. S. Sokolova,
#   "Quantum Spectral Curve for Generic States of the Wilson Line Defect CFT in N=4 Super-Yang-Mills",
#   arXiv:2612.37661.
# See run/README.md for use.
"""typeII_layout -- the stored vector of a Type II solution and its conversion to and from the numbers of the program.

THE STORED VECTOR ("bank vector") of a solution with cutP = N0 coefficients in each function P_a has 4 cutP + 2 entries,
    {g, Delta, c[1,1..cutP], c[2,1..cutP], c[3,1..cutP], c[4,1..cutP]}.
Every power k = 1..cutP is present, because the functions P_a of a Type II state have no definite parity:
    P_a = sqrt(u) (g x)^(-mt_a) A_a (1 + Sum_{k=1..cutP} c[a,k] x^(-k)),   mt = (3+R1+R2, 2+R2, -R2, -1-R1-R2).

THE PROGRAM takes and prints gamma = Delta - Delta0 and
    c_{a,n} = A_a(Delta) g^(-mt_a) c[a,n],   c[a,0] = 1,   n = 0..N0.
The rows a = 1, 2 are passed as real parts and the rows a = 3, 4 as imaginary parts (the program multiplies them by i).
The amplitudes are A_1 = A_2 = 1 and, with D = Delta and S = S0 (the name of the label S in the code),
    A_3 = -i (4+2D+2R2-S)(-2(1+D)+2R2-S)(-2D+2R2+S)(6+2D+2R2+S) / (32 (1+R1)(1+R2)(3+R1+2R2)),
    A_4 = -i (-2D+2R1+2R2-S)(6+2D+2R1+2R2-S)(2-2D+2R1+2R2+S)(8+2D+2R1+2R2+S) / (32 (1+R1)(2+R1+R2)(3+R1+2R2)).
The program recomputes c_{a,0} from Delta, so the value passed at n = 0 has no effect.  The conversion takes the
amplitudes at Re(Delta) (DELTA_MODE = "real"; "complex" takes them at the complex Delta of the stored vector), and it
reports every part that it drops, the imaginary part of Delta included.

THE GAUGE.  Four coefficients vanish, in the stored vector and in the program:
    c[3, 2+2R2] = c[4, 1+R1] = c[4, 3+R1+2R2] = c[4, 4+2R1+2R2] = 0.
Both directions of the conversion refuse a vector in which they are not exact zeros (GaugeError).

STRINGS.  Numbers are passed with prec + 10 significant digits, the coupling with prec digits after the decimal point,
and an exact zero as "0".

A state is named by its State ID, Delta0<D>_S<S>_R1<R1>_R2<R2>_twist<T>_sol<sol>, with <D> = 5by2 for Delta0 = 5/2.
load_bank reads solutions from a text file in the format of the Mathematica function Save.
"""
from __future__ import print_function

import re
from collections import namedtuple
from decimal import Decimal, Context, ROUND_HALF_EVEN
from fractions import Fraction

import mma_text as M

TypeIIState = namedtuple("TypeIIState", "Delta0 S0 R1 R2 T sol name")
TypeIState = TypeIIState

_STATE_RE = re.compile(r"Delta0(?P<D>\d+(?:by\d+)?)_S(?P<S>\d+)_R1(?P<R1>\d+)_R2(?P<R2>\d+)_twist(?P<T>\d+)"
                       r"_sol(?P<sol>\d+)")


def state_from_name(name):
    """The state named in a string or a path that contains a State ID, as a TypeIIState:
    "Delta05by2_S1_R11_R20_twist2_sol1" gives Delta0 = Fraction(5, 2), S0 = 1, R1 = 1, R2 = 0, T = 2, sol = 1. Raises
    ValueError when the string contains none."""
    m = _STATE_RE.search(name)
    if m is None:
        raise ValueError("not a state name: %r" % name)
    d = m.group("D")
    if "by" in d:
        p, q = d.split("by")
        d0 = Fraction(int(p), int(q))
    else:
        d0 = Fraction(int(d))
    return TypeIIState(d0, int(m.group("S")), int(m.group("R1")), int(m.group("R2")), int(m.group("T")),
                      int(m.group("sol")), m.group(0))


def as_state(state):
    if isinstance(state, TypeIIState):
        return state
    return state_from_name(str(state))


def mtilde(state):
    s = as_state(state)
    return (3 + s.R1 + s.R2, 2 + s.R2, -s.R2, -1 - s.R1 - s.R2)


def ell(state):
    """The label l = Delta0 - (R1 + R2 + S0/2 + 1) of the state, a Fraction; l = 0 is the shortening condition."""
    s = as_state(state)
    return s.Delta0 - (s.R1 + s.R2 + Fraction(s.S0, 2) + 1)


def s4_rule(state):
    """The sign s4 = (-1)^(S0+1) in the gluing of Q_4, the last argument of the program: +1 for odd S0, -1 for even
    S0."""
    return 1 if as_state(state).S0 % 2 == 1 else -1


def gauge_zeros(state):
    """The pairs (a, k) of the four coefficients c[a,k] that vanish in the gauge of the module docstring; k is also
    the index n of the program."""
    s = as_state(state)
    return ((3, 2 + 2 * s.R2), (4, 1 + s.R1), (4, 3 + s.R1 + 2 * s.R2), (4, 4 + 2 * s.R1 + 2 * s.R2))


def bank_gauge_slots(state):
    """The gauge zeros of a stored vector: gauge_zeros(state)."""
    return gauge_zeros(state)


def engine_gauge_slots(state):
    """The coefficients that the program sets to zero: gauge_zeros(state), with n = k."""
    return gauge_zeros(state)


class GaugeError(ValueError):
    """A stored vector, a start or a result of the program whose gauge coefficients are not exact zeros; the scripts
    turn it into exit code 7."""


def _is_zero_value(x):
    """True for an exact zero: a number 0, a string or parsed number whose digits are all zero, or a pair with both
    parts zero."""
    if isinstance(x, bool):
        return False
    if isinstance(x, (int, Fraction)):
        return x == 0
    if isinstance(x, Decimal):
        return x == 0
    if isinstance(x, str):
        try:
            p = to_pair(x)
        except (ValueError, ArithmeticError):
            return False
        return p[0] == 0 and p[1] == 0
    if isinstance(x, (tuple, list)) and len(x) == 2:
        return Decimal(x[0]) == 0 and Decimal(x[1]) == 0
    if isinstance(x, M.MComplex):
        return M.dec(x.re, 60) == 0 and M.dec(x.im, 60) == 0
    if isinstance(x, M.MReal):
        return x.value == 0
    return False


def bank_gauge_violations(vec, state):
    """The gauge coefficients of a stored vector that are not zero, as a list of (a, k, printed value)."""
    s = as_state(state)
    lay = layout(s, cut_from_length(len(vec)))
    bad = []
    for slot in lay[2:]:
        if slot["gauge_fixed"] and not _is_zero_value(vec[slot["index"]]):
            try:
                shown = M.to_mma(vec[slot["index"]])[:40]
            except Exception:
                shown = repr(vec[slot["index"]])[:40]
            bad.append((slot["a"], slot["k"], shown))
    return bad


def cut_from_length(length):
    """cutP of a stored vector with `length` entries, which must be 4 cutP + 2 (ValueError otherwise)."""
    if length < 6 or (length - 2) % 4 != 0:
        raise ValueError("bank vector length %d is not 4 cutP + 2" % length)
    return (length - 2) // 4


def row_kmax(a, cutP):
    """The highest power k in row a of a stored vector: cutP in every row."""
    return int(cutP)


def layout(state, cutP):
    """The entries of a stored vector with cut cutP, in order, as dicts with the keys index (from 0), mma_index (from
    1), kind ("g", "Delta" or "c"), a, k, n (= k, the index in the program), gauge_fixed and fixed_value."""
    s = as_state(state)
    gauge = set(bank_gauge_slots(s))
    out = [dict(index=0, mma_index=1, kind="g", a=None, k=None, n=None, gauge_fixed=False, fixed_value=None),
           dict(index=1, mma_index=2, kind="Delta", a=None, k=None, n=None, gauge_fixed=False, fixed_value=None)]
    for a in (1, 2, 3, 4):
        for k in range(1, row_kmax(a, cutP) + 1):
            gf = (a, k) in gauge
            out.append(dict(index=len(out), mma_index=len(out) + 1, kind="c", a=a, k=k, n=k,
                            gauge_fixed=gf, fixed_value=(0 if gf else None)))
    if len(out) != 4 * int(cutP) + 2:
        raise AssertionError("layout length %d != 4*cutP+2" % len(out))
    return out


def _ctx(digits):
    return Context(prec=digits, rounding=ROUND_HALF_EVEN, Emax=999999999, Emin=-999999999)


def to_pair(x, digits=400):
    """A parsed number, a Decimal, a decimal string or a pair, as the pair (real part, imaginary part) of Decimals."""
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
    """The amplitudes (A_1, A_2, A_3, A_4) of the module docstring at Delta (a number or a pair (re, im)), as four
    pairs (re, im) of Decimals computed with `digits` digits."""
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
    """x as a decimal string with sig significant digits: plain for 1e-5 <= |x| < 1e6, d.ddd...e<exponent> otherwise,
    "0" for zero."""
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
    """The coupling as the program reads it: g with prec digits after the decimal point."""
    g = Fraction(g) if not isinstance(g, Decimal) else Fraction(g)
    c = _ctx(prec + 60)
    q = c.divide(Decimal(g.numerator), Decimal(g.denominator))
    return format(c.quantize(q, Decimal(1).scaleb(-prec)), "f")


def bank_rows(vec, state):
    """Split a stored vector into (g, Delta, {a: {k: value}}), the values as they are."""
    cutP = cut_from_length(len(vec))
    lay = layout(state, cutP)
    rows = {1: {}, 2: {}, 3: {}, 4: {}}
    for slot in lay[2:]:
        rows[slot["a"]][slot["k"]] = vec[slot["index"]]
    return vec[0], vec[1], rows


DELTA_MODES = ("real", "complex")
DELTA_MODE = "real"


def _rel(x, y):
    """x / y for x, y >= 0 as a short string ("0" when x = 0, "inf" when y = 0 < x)."""
    if x == 0:
        return "0"
    if y == 0:
        return "inf"
    return "%.3e" % (x / y)


def bank_to_engine(vec, state, N0, prec, digits=None, g=None, return_info=False, delta_mode=None, check_gauge=True):
    """Stored vector -> the strings (gamma, [c1], [c2], [c3], [c4]) of the program, n = 0..N0; entries that the vector
    does not hold are "0", entries beyond N0 are dropped. digits: significant digits (default prec + 10; an int or a
    function of the entry); g: the exact coupling (default vec[0]); delta_mode: one of DELTA_MODES; check_gauge:
    GaugeError unless the gauge zeros hold. With return_info also a dict: the padded and dropped entries, Im(Delta),
    the amplitudes and the relative size of the dropped parts."""
    s = as_state(state)
    mode = delta_mode or DELTA_MODE
    if mode not in DELTA_MODES:
        raise ValueError("delta_mode %r not in %s" % (mode, DELTA_MODES))
    if check_gauge:
        bad = bank_gauge_violations(vec, s)
        if bad:
            raise GaugeError("the bank vector violates the row-4 gauge zeros %s: %s (an older gauge? only banks in the "
                             "engine's gauge are starts) [TII-L3]"
                             % (["c[%d,%d]" % x for x in gauge_zeros(s)], ["c[%d,%d] = %s" % x for x in bad]))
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
    Damp = D if mode == "complex" else (D[0], Decimal(0))
    amps = amplitudes(Damp, s, work)
    mt = mtilde(s)
    gamma = c.subtract(D[0], c.divide(Decimal(s.Delta0.numerator), Decimal(s.Delta0.denominator)))
    gamma_str = M_cform_or_zero(gamma, dig(("gamma",)))
    out, dropped, padded = [], [], []
    resid, bank_ratio = {}, {}
    for a in (1, 2, 3, 4):
        factor = _cmul(c, amps[a - 1], (c.power(gdec, -mt[a - 1]), Decimal(0)))
        lst = []
        kept, lost, bre, bim = Decimal(0), Decimal(0), Decimal(0), Decimal(0)
        for n in range(0, N0 + 1):
            k = n
            if n == 0:
                val = (Decimal(1), Decimal(0))
            elif k in rows[a]:
                raw = rows[a][k]
                if isinstance(raw, Fraction) and raw == 0:
                    lst.append("0")
                    continue
                val = to_pair(raw, work)
                bre, bim = max(bre, abs(val[0])), max(bim, abs(val[1]))
            else:
                padded.append((a, n))
                lst.append("0")
                continue
            prod = _cmul(c, factor, val)
            part, other = (prod[0], prod[1]) if a in (1, 2) else (prod[1], prod[0])
            if n >= 1:
                kept, lost = max(kept, abs(part)), max(lost, abs(other))
            lst.append(M_cform_or_zero(part, dig(("c", a, n))))
        for k in sorted(rows[a]):
            if k > N0:
                dropped.append((a, k))
        resid[a] = _rel(lost, kept)
        bank_ratio[a] = _rel(bim, bre)
        out.append(lst)
    if not return_info:
        return (gamma_str, out[0], out[1], out[2], out[3])
    info = dict(cutP=cutP, N0=N0, bank_N0=cutP, padded=padded, dropped=dropped, Delta_im=str(D[1]), delta_mode=mode,
                amplitudes=[(str(x[0]), str(x[1])) for x in amps], residual=resid, bank_im_over_re=bank_ratio,
                digits_default=(digits if not callable(digits) else "per-entry"))
    return (gamma_str, out[0], out[1], out[2], out[3]), info


def M_cform_or_zero(x, sig):
    return "0" if x == 0 else cform(x, sig)


def engine_to_bank(gamma, clists, state, g, prec, cutP=None, check_gauge=True):
    """Result of the program -> stored vector. gamma: (re, im) strings or a number; clists: four lists of (re, im)
    strings, n = 0..N0; g: the exact coupling; cutP: default N0, a smaller one truncates; check_gauge: GaugeError
    unless the gauge zeros hold. Returns (vec, info): vec[0] = Fraction(g), the other entries real Decimals with prec
    + 10 digits; info: the truncated entries, Im(gamma) and per row the largest imaginary over the largest real
    part."""
    s = as_state(state)
    work = 2 * (prec + 10) + 50
    c = _ctx(work)
    out_ctx = _ctx(prec + 10)
    gf = Fraction(g)
    gdec = c.divide(Decimal(gf.numerator), Decimal(gf.denominator))
    gam = to_pair(gamma, work)
    Delta = c.add(gam[0], c.divide(Decimal(s.Delta0.numerator), Decimal(s.Delta0.denominator)))
    amps = amplitudes((Delta, Decimal(0)), s, work)
    mt = mtilde(s)
    N0 = len(clists[0]) - 1
    if cutP is None:
        cutP = N0
    lay = layout(s, cutP)
    gauge = set(gauge_zeros(s))
    bank, ratios, beyond, viol = {}, {}, [], []
    for a in (1, 2, 3, 4):
        factor = _cmul(c, amps[a - 1], (c.power(gdec, -mt[a - 1]), Decimal(0)))
        max_re, max_im = Decimal(0), Decimal(0)
        for n in range(1, N0 + 1):
            v = to_pair(clists[a - 1][n], work)
            if (a, n) in gauge and (v[0] != 0 or v[1] != 0):
                viol.append("c_{%d,%d} = %s + %s I" % (a, n, clists[a - 1][n][0], clists[a - 1][n][1]))
            q = _cdiv(c, v, factor) if (v[0] != 0 or v[1] != 0) else (Decimal(0), Decimal(0))
            max_re = max(max_re, abs(q[0]))
            max_im = max(max_im, abs(q[1]))
            if n > cutP:
                beyond.append(dict(a=a, n=n, value=str(out_ctx.plus(q[0]))))
            else:
                bank[(a, n)] = q[0]
        ratios[a] = "%.3e" % (max_im / max_re) if max_re != 0 else "n/a"
    if check_gauge and viol:
        raise GaugeError("the engine result violates the row-4 gauge zeros %s: %s [TII-L3]"
                         % (["c_{%d,%d}" % x for x in gauge_zeros(s)], viol))
    vec = []
    for slot in lay:
        if slot["kind"] == "g":
            vec.append(gf)
        elif slot["kind"] == "Delta":
            vec.append(out_ctx.plus(Delta))
        else:
            vec.append(Decimal(0) if slot["gauge_fixed"] else out_ctx.plus(bank.get((slot["a"], slot["k"]), Decimal(0))))
    info = dict(cutP=cutP, N0=N0, extra=[], beyond=beyond, gamma_im=str(gam[1]), im_over_re_by_row=ratios,
                gauge_zeros=["c[%d,%d]" % x for x in gauge_zeros(s)], gauge_violations=viol)
    return vec, info


def load_bank(path, gs=None):
    """Read a text bank (the format of the Mathematica function Save): dict(saved = [g, ...], params = {g: stored
    vector}, error, digits, values = {g: entry}). gs: optional couplings (Fractions or "p/q") to which the entries per
    g are restricted."""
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
    """cutP of an entry values[g] = {{cutP, nPoints}, {cutQai, QaiShift}, {log10 of the finite-difference step,
    precision}}."""
    return int(values_entry[0][0])
