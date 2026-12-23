# Date: 2026-12-23
# typeI_seed.py
# The starting values of a call: from the perturbative data at weak coupling, and by extrapolation
# from the solutions at other couplings.
#
# Paper: A. Hegedus, J. Julius, N. S. Sokolova,
#   "Quantum Spectral Curve for Generic States of the Wilson Line Defect CFT in N=4 Super-Yang-Mills",
#   arXiv:2612.37661.
# See run/README.md for use.
"""typeI_seed.py -- how the starting values of Delta and of the coefficients of P_a are built.

THE PERTURBATIVE DATA (data/perturbative/TypeI/perturbative_data_<state>.mx, read only) give the coefficients cg[a,k,m]
and \\[CapitalDelta]F[n] of
  c[a,k](g) = g^e_a Sum_{m >= m0(a,k), m = m0 mod 2} cg[a,k,m] g^m,      Delta(g) = Delta0 + Sum_{n even} DF[n] g^n,
  e = (2R1+2R2 - 2 [l = 0], 2R2, -2R2, -2R1-2R2),  l = Delta0 - (R1+R2+S0/2+1),
  m0(a,k) = k - 2(T - s_a),  s = (2, 1, -1, -2),  T the twist of the State ID,
with c[a,k] and its gauge zeros as in typeI_layout.py.  The series of one coefficient c[a,k] is called its tower.  Some
entries of the file depend linearly on coefficients that perturbation theory to this order leaves unknown.

THREE WAYS TO BUILD A START at a coupling g0:
  FromPert         the towers and Delta at g0, unknown coefficients set to zero;
  InterpolateWeak  through the nearest stored solutions: in each coefficient the known orders of the tower are kept
                   exactly, and as many of its lowest unknown orders are fitted as there are solutions;
  InterpolateIn    through the nearest stored solutions: each coefficient is divided by its leading power of g,
                   extrapolated by the Lagrange polynomial in g^2, and multiplied by that power at g0.
best_start chooses between them, by the number E0 = |E|^2 of a call without iterations where two starts compete.

THE CLASS Vec holds a solution or a start: g, N0, Delta and c[a,k] for k = 2..2 N0 in all four rows.  Vec.bank is the
stored form of typeI_layout.py; Vec.extra are the three coefficients c[1,cutP-2], c[1,cutP], c[2,cutP] with cutP = 2 N0,
which the program has and the stored form has not.
"""
from __future__ import print_function

import hashlib
import os
import sys
from decimal import Decimal
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import mma_text as M
import typeI_layout as L

DF = "\\[CapitalDelta]F"
SHIFT = {1: 2, 2: 1, 3: -1, 4: -2}


def _ctx(digits):
    return L._ctx(digits)


def fdec(f, digits):
    """Fraction -> Decimal with `digits` significant digits, exact for an integer."""
    f = Fraction(f)
    if f.denominator == 1:
        return Decimal(f.numerator)
    return _ctx(digits).divide(Decimal(f.numerator), Decimal(f.denominator))


def frac_str(g):
    g = Fraction(g)
    return str(g.numerator) if g.denominator == 1 else "%d/%d" % (g.numerator, g.denominator)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


class Grading(object):
    """The powers of g of a state, without the values of its perturbative data: the exponents e_a, the starts
    m0(a,k) of the towers and the nominal leading powers.  tw_old = True uses T + S0/2 in place of T, as a control."""

    def __init__(self, state, tw_old=False, ell=None):
        self.state = L.as_state(state)
        s = self.state
        if s.Delta0.denominator != 1:
            raise ValueError("half-integer Delta0 %s: not a bosonic Type I state" % s.Delta0)
        self.ell = (s.Delta0 - (s.R1 + s.R2 + Fraction(s.S0, 2) + 1)) if ell is None else Fraction(ell)
        self.tw_old = bool(tw_old)
        self.tw = s.T + (Fraction(s.S0, 2) if tw_old else 0)
        if Fraction(self.tw).denominator != 1:
            raise ValueError("twist label %s is not an integer" % self.tw)
        self.tw = int(self.tw)
        R1, R2 = s.R1, s.R2
        self.e = {1: 2 * R1 + 2 * R2 - (2 if self.ell == 0 else 0), 2: 2 * R2, 3: -2 * R2, 4: -2 * R1 - 2 * R2}
        self.gauge_zeros = set(L.bank_gauge_slots(s))

    def m0(self, a, k):
        return k - 2 * (self.tw - SHIFT[a])

    def nominal_power(self, a, k):
        """e_a + m0(a,k), the power of g of the lowest term of the tower of c[a,k]."""
        return self.e[a] + self.m0(a, k)

    def leading_power(self, a, k):
        return self.nominal_power(a, k)

    def known(self, a, k):
        return {}


class Seed(Grading):
    """The perturbative data of a state, read from its file and checked against the State ID.  Attributes: path,
    sha256, state, ell, nexpn, DeltaF {n: Decimal}, cg {(a,k): {m: Decimal}}, gauge_zeros, symbolic (the entries
    that depend on unknown coefficients), hi_order {(a,k): highest known m}, kmax {a: highest k}."""

    def __init__(self, path, tw_old=False, state=None):
        st = L.as_state(state or os.path.basename(path))
        d = M.parse_file(path)
        self.path = os.path.abspath(path)
        self.sha256 = sha256_file(path)
        R1 = int(d["R1"]) if "R1" in d else None
        R2 = int(d["R2"]) if "R2" in d else None
        ell_file = Fraction(d["long"]) if "long" in d else None
        D0 = d.get((DF, Fraction(0)))
        problems = []
        if (R1 is not None and R1 != st.R1) or (R2 is not None and R2 != st.R2):
            problems.append("R1, R2 = %s, %s in the file, %s, %s in the name" % (R1, R2, st.R1, st.R2))
        self.R_in_file = R1 is not None and R2 is not None
        if D0 is None or Fraction(D0) != st.Delta0:
            problems.append("DF[0] = %s in the file, Delta0 = %s in the name" % (D0, st.Delta0))
        ell_name = st.Delta0 - (st.R1 + st.R2 + Fraction(st.S0, 2) + 1)
        if ell_file is not None and ell_file != ell_name:
            problems.append("long = %s in the file, %s from the name" % (ell_file, ell_name))
        if problems:
            raise ValueError("seed %s inconsistent with its name: %s" % (path, "; ".join(problems)))
        Grading.__init__(self, st, tw_old=tw_old, ell=ell_name)
        self.ell_in_file = ell_file
        self.nexpn = int(d["nexpn"]) if "nexpn" in d else None
        zeros = set()
        for key, val in d.items():
            if isinstance(key, tuple) and len(key) == 3 and key[0] == "cg" and key[1] == ("tw_",):
                a, k = key[2]
                if isinstance(a, Fraction) and isinstance(k, Fraction) and val == Fraction(0):
                    zeros.add((int(a), int(k)))
        self.file_gauge_zeros = sorted(zeros)
        if not set(L.bank_gauge_slots(st)) <= zeros:
            raise ValueError("seed %s: gauge zeros %s do not contain the name's c[3,2+2R2], c[4,4+2R1+2R2] = %s"
                             % (path, sorted(zeros), list(L.bank_gauge_slots(st))))
        self.gauge_zeros = set(self.gauge_zeros) | zeros
        self.DeltaF = {0: Decimal(int(st.Delta0))}
        self.cg = {}
        self.symbolic = {}
        self.imag_dropped = {}
        for rule in d["Sl"]:
            lhs, rhs = rule.args
            h = lhs.head_name() if isinstance(lhs, M.Expr) else None
            if h == "cg" and len(lhs.args) == 3:
                a, k, m = (int(x) for x in lhs.args)
                refs = []
                self.cg.setdefault((a, k), {})[m] = _eval_unknowns_zero(rhs, refs)
                imag = [r for r in refs if r[0] == "imag-dropped"]
                refs = [r for r in refs if r[0] != "imag-dropped"]
                if imag:
                    self.imag_dropped[(a, k, m)] = max(float(r[1]) for r in imag)
                if refs:
                    self.symbolic[(a, k, m)] = refs
            elif h == DF and len(lhs.args) == 1:
                refs = []
                self.DeltaF[int(lhs.args[0])] = _eval_unknowns_zero(rhs, refs)
                if refs:
                    self.symbolic[("DF", int(lhs.args[0]))] = refs
        self.hi_order = {s: max(v) for s, v in self.cg.items()}
        self.kmax = {a: max([k for (aa, k) in self.cg if aa == a] or [0]) for a in (1, 2, 3, 4)}
        self.Delta_orders = sorted(self.DeltaF)

    def known(self, a, k):
        return self.cg.get((a, k), {})

    def leading_power(self, a, k):
        """e_a + the lowest known order m >= m0 with a coefficient that is not zero; the nominal power when there is
        none."""
        kn = self.known(a, k)
        ms = sorted(m for m, v in kn.items() if v != 0 and m >= self.m0(a, k))
        return self.e[a] + ms[0] if ms else self.nominal_power(a, k)

    def grading_check(self):
        """Counts how many towers begin at m0, above it, and below it; terms below m0 would be left out by
        from_pert."""
        eq = above = below = 0
        below_list = []
        for (a, k), kn in sorted(self.cg.items()):
            lo = min(kn)
            if lo == self.m0(a, k):
                eq += 1
            elif lo > self.m0(a, k):
                above += 1
            else:
                below += 1
                below_list.append((a, k, lo, self.m0(a, k)))
        return dict(tw=self.tw, tw_old=self.tw_old, slots=len(self.cg), lowest_eq_m0=eq, lowest_above_m0=above,
                    lowest_below_m0=below, below=below_list[:10])

    def summary(self):
        return dict(path=self.path, sha256=self.sha256, state=self.state.name, R1=self.state.R1, R2=self.state.R2,
                    ell=str(self.ell), ell_in_file=(str(self.ell_in_file) if self.ell_in_file is not None else None),
                    nexpn=self.nexpn, tw=self.tw, tw_old=self.tw_old, Delta_orders=self.Delta_orders,
                    n_slots=len(self.cg), kmax=self.kmax, gauge_zeros=sorted(self.gauge_zeros),
                    n_symbolic=len(self.symbolic), R_in_file=self.R_in_file,
                    n_imag_dropped=len(self.imag_dropped),
                    max_imag_rel=(max(self.imag_dropped.values()) if self.imag_dropped else None),
                    file_gauge_zeros=self.file_gauge_zeros,
                    hi_order={"%d,%d" % s: m for s, m in sorted(self.hi_order.items())})


def _eval_unknowns_zero(e, refs):
    """The value of an entry with every unknown coefficient cg[..] set to zero; the unknown ones are appended to
    refs. A relative imaginary part below 1e-30 is dropped and noted in refs; a larger one is a ValueError."""
    if isinstance(e, (Fraction, M.MReal)):
        return M.dec(e, 400)
    if isinstance(e, M.MComplex):
        re_, im_ = M.dec(M.real_part(e), 400), M.dec(M.imag_part(e), 400)
        if im_ != 0 and (re_ == 0 or abs(im_) > Decimal("1e-30") * abs(re_)):
            raise ValueError("complex seed coefficient %s" % M.to_mma(e)[:80])
        if im_ != 0:
            refs.append(("imag-dropped", "%.1e" % (abs(im_) / abs(re_))))
        return re_
    if isinstance(e, M.Expr):
        h = e.head_name()
        if h == "cg":
            refs.append(tuple(int(x) for x in e.args))
            return Decimal(0)
        cx = _ctx(900)
        if h == "Plus":
            tot = Decimal(0)
            for x in e.args:
                tot = cx.add(tot, _eval_unknowns_zero(x, refs))
            return tot
        if h == "Times":
            tot = Decimal(1)
            for x in e.args:
                tot = cx.multiply(tot, _eval_unknowns_zero(x, refs))
            return tot
    raise ValueError("unsupported seed expression %r" % (e,))


def seed_path(state, data_dir=None):
    st = L.as_state(state)
    base = data_dir or os.path.join(os.path.dirname(os.path.dirname(HERE)), "data", "perturbative", "TypeI")
    return os.path.join(base, "perturbative_data_%s.mx" % st.name)


def load_seed(state_or_path, tw_old=False, data_dir=None):
    """The Seed of a file path, or of a State ID (looked up in data/perturbative/TypeI or in data_dir)."""
    p = str(state_or_path)
    if not os.path.exists(p):
        p = seed_path(p, data_dir)
    return Seed(p, tw_old=tw_old)


def engine_slots(N0):
    """All (a, k) of the program at N0: k = 2..2 N0 in every row."""
    return [(a, k) for a in (1, 2, 3, 4) for k in range(2, 2 * N0 + 1, 2)]


def extra_slots(N0):
    """The three (a, k) at N0 that the program has and the bank vector has not."""
    return [(1, 2 * N0 - 2), (1, 2 * N0), (2, 2 * N0)]


class Vec(object):
    """A start or a solution, in the normalisation of the bank vector, on all coefficients of the program (see the
    module docstring).  `carried` is the set of the coefficients that hold information, as opposed to padding by
    zero."""

    def __init__(self, state, g, N0, Delta, c, carried=None):
        self.state = L.as_state(state)
        self.g = Fraction(g)
        self.N0 = int(N0)
        self.Delta = Decimal(Delta)
        self.c = dict(c)
        self.carried = set(self.c) if carried is None else set(carried)
        for s in engine_slots(self.N0):
            self.c.setdefault(s, Decimal(0))

    @classmethod
    def from_bank(cls, state, vec, extra=None, g=None):
        """From a bank vector and, if given, the three extra coefficients {(a,k) or 'a,k': value}; N0 = cutP/2."""
        s = L.as_state(state)
        cutP = L.cut_from_length(len(vec))
        lay = L.layout(s, cutP)
        gg = Fraction(g) if g is not None else _as_fraction_g(vec[0])
        c, carried = {}, set()
        for slot in lay[2:]:
            v = vec[slot["index"]]
            c[(slot["a"], slot["k"])] = _as_dec(v)
            carried.add((slot["a"], slot["k"]))
        for key, v in (extra or {}).items():
            a, k = _slot_key(key)
            c[(a, k)] = _as_dec(v)
            carried.add((a, k))
        return cls(s, gg, cutP // 2, _as_dec(vec[1]), c, carried)

    @property
    def cutP(self):
        return 2 * self.N0

    @property
    def bank(self):
        """The bank vector [g, Delta, c[1,2..cutP-4], c[2,2..cutP-2], c[3,2..cutP], c[4,2..cutP]]."""
        out = []
        for slot in L.layout(self.state, self.cutP):
            if slot["kind"] == "g":
                out.append(self.g)
            elif slot["kind"] == "Delta":
                out.append(self.Delta)
            else:
                out.append(self.c.get((slot["a"], slot["k"]), Decimal(0)))
        return out

    @property
    def extra(self):
        return {s: self.c.get(s, Decimal(0)) for s in extra_slots(self.N0)}

    def resized(self, N0):
        """A copy at another N0, padded by zeros or truncated; padded coefficients are not `carried`."""
        c = {s: v for s, v in self.c.items() if s[1] <= 2 * N0}
        carried = set(s for s in self.carried if s[1] <= 2 * N0)
        return Vec(self.state, self.g, N0, self.Delta, c, carried)

    def copy(self):
        return Vec(self.state, self.g, self.N0, self.Delta, dict(self.c), set(self.carried))

    def to_json(self):
        return dict(state=self.state.name, g=frac_str(self.g), N0=self.N0, Delta=_dstr(self.Delta),
                    bank=[frac_str(self.g), _dstr(self.Delta)] + [_dstr(x) for x in self.bank[2:]],
                    extra={"%d,%d" % s: _dstr(v) for s, v in sorted(self.extra.items())},
                    carried_extra=sorted("%d,%d" % s for s in extra_slots(self.N0) if s in self.carried))

    @classmethod
    def from_json(cls, obj, state=None):
        st = state or obj["state"]
        carried_x = set(_slot_key(x) for x in obj.get("carried_extra", obj.get("extra", {}).keys()))
        ex = {k: v for k, v in obj.get("extra", {}).items() if _slot_key(k) in carried_x}
        return cls.from_bank(st, obj["bank"], ex, g=obj["g"])

    def to_engine(self, prec):
        """(Delta - Delta0, [c1, c2, c3, c4]) as strings for the program, with prec + 10 significant digits."""
        s = self.state
        res, info = L.bank_to_engine(self.bank, s, self.N0, prec, g=self.g, return_info=True)
        gam, rows = res[0], [list(res[1]), list(res[2]), list(res[3]), list(res[4])]
        work = max(prec + 40, 2 * (prec + 10)) + 50
        cx = _ctx(work)
        gdec = cx.divide(Decimal(self.g.numerator), Decimal(self.g.denominator))
        amps = L.amplitudes((self.Delta, Decimal(0)), s, work)
        mt = L.mtilde(s)
        for (a, k) in extra_slots(self.N0):
            v = self.c.get((a, k), Decimal(0))
            n = k // 2
            if v == 0:
                rows[a - 1][n] = "0"
                continue
            factor = L._cmul(cx, amps[a - 1], (cx.power(gdec, -mt[a - 1]), Decimal(0)))
            prod = L._cmul(cx, factor, (v, Decimal(0)))
            part = prod[0] if a in (1, 2) else prod[1]
            rows[a - 1][n] = L.M_cform_or_zero(part, prec + 10)
        return gam, rows

    @classmethod
    def from_engine(cls, state, record, prec):
        """From the record of a call (typeI_point.py): (Vec, info of typeI_layout.engine_to_bank)."""
        s = L.as_state(state)
        vec, info = L.engine_to_bank((record["gamma"], record.get("gamma_im", "0")), record["c"], s,
                                     Fraction(record["g"]), prec)
        extra = {(e["a"], 2 * e["n"]): Decimal(e["value"]) for e in info["extra"]}
        return cls.from_bank(s, vec, extra, g=Fraction(record["g"])), info

    def regauge_row3(self):
        """From the stored gauge, c[3,2+2R2] = 0, to the gauge c[3,2+2R1] = 0, by P_3 -> P_3 + beta P_2: c[3,k] += t
        c[2,k-2-2R2] with c[2,0] = 1 and t = -c[3,2+2R1] / c[2,2(R1-R2)].  Returns (Vec, t).  The map exists for R1
        > R2; it is the identity for R1 = R2 and a ValueError for R1 < R2."""
        s = self.state
        if s.R1 < s.R2:
            raise ValueError("no row-3 gauge map for R1 < R2")
        if s.R1 == s.R2:
            return self.copy(), Decimal(0)
        cx = _ctx(600)
        return self._shift_row3(cx.divide(-self.c[(3, 2 + 2 * s.R1)], self._c2(2 * (s.R1 - s.R2))), 2 + 2 * s.R1)

    def unregauge_row3(self):
        """The inverse of regauge_row3: t' = -c[3,2+2R2].  Returns (Vec, t')."""
        s = self.state
        if s.R1 == s.R2:
            return self.copy(), Decimal(0)
        return self._shift_row3(-self.c[(3, 2 + 2 * s.R2)], 2 + 2 * s.R2)

    def _c2(self, j):
        return Decimal(1) if j == 0 else self.c.get((2, j), Decimal(0))

    def _shift_row3(self, t, zero_k):
        """c[3,k] += t c[2,k-2-2R2]; the coefficient c[3,zero_k], zero up to the rounding of t, is set to an exact
        0."""
        s = self.state
        new = self.copy()
        cx = _ctx(600)
        for (a, k) in engine_slots(self.N0):
            if a != 3:
                continue
            j = k - 2 - 2 * s.R2
            if j >= 0:
                new.c[(3, k)] = cx.add(self.c[(3, k)], cx.multiply(t, self._c2(j)))
                if (3, k) in self.carried or j == 0:
                    new.carried.add((3, k))
        new.c[(3, zero_k)] = Decimal(0)
        return new, t


def _slot_key(key):
    if isinstance(key, tuple):
        return (int(key[0]), int(key[1]))
    a, k = str(key).split(",")
    return (int(a), int(k))


def _as_dec(v):
    if isinstance(v, Decimal):
        return v
    if isinstance(v, str):
        return Decimal(v) if "/" not in v else fdec(Fraction(v), 400)
    if isinstance(v, (M.MReal, M.MComplex)):
        return M.dec(M.real_part(v), 400)
    if isinstance(v, (Fraction, int)):
        return fdec(Fraction(v), 400)
    raise TypeError("not a number: %r" % (v,))


def _as_fraction_g(v):
    if isinstance(v, Fraction):
        return v
    if isinstance(v, str):
        return Fraction(v)
    return Fraction(M.dec(M.real_part(v), 400))


def _dstr(d):
    d = Decimal(d)
    if d == 0:
        return "0"
    sign, digits, exp = d.as_tuple()
    ds = "".join(str(x) for x in digits)
    e10 = exp + len(ds) - 1
    return ("-" if sign else "") + ds[0] + ("." + ds[1:] if len(ds) > 1 else "") + "e" + str(e10)


def _relabel(seed, tw_old):
    """The same data graded with T (tw_old False) or with T + S0/2 (tw_old True)."""
    if tw_old is None or bool(tw_old) == seed.tw_old:
        return seed
    import copy
    s2 = copy.copy(seed)
    Grading.__init__(s2, seed.state, tw_old=tw_old, ell=seed.ell)
    s2.gauge_zeros = set(seed.gauge_zeros)
    return s2


def _pert_value(seed, a, k, g, cx):
    """g^e_a Sum_{known m >= m0} cg[a,k,m] g^m at the exact coupling g."""
    tot = Decimal(0)
    m0 = seed.m0(a, k)
    for m, v in sorted(seed.known(a, k).items()):
        if m < m0 or v == 0:
            continue
        tot = cx.add(tot, cx.multiply(v, fdec(Fraction(g) ** (seed.e[a] + m), cx.prec)))
    return tot


def _pert_Delta(seed, g, cx):
    tot = Decimal(0)
    for i, v in sorted(seed.DeltaF.items()):
        tot = cx.add(tot, cx.multiply(v, fdec(Fraction(g) ** i, cx.prec)))
    return tot


def from_pert(seed, g, N0, prec, tw_old=None):
    """The start FromPert at the exact coupling g and at N0: every coefficient is the sum of the known terms of its
    tower, Delta = Sum DF[n] g^n, the gauge zeros are exact.  prec: the working precision of the program (40 digits
    are added). tw_old: None = the grading of the data.  Returns a Vec with the attribute .route."""
    sd = _relabel(seed, tw_old)
    g = Fraction(g)
    cx = _ctx(prec + 40)
    c, carried = {}, set()
    for (a, k) in engine_slots(N0):
        if (a, k) in sd.gauge_zeros:
            c[(a, k)] = Decimal(0)
            continue
        c[(a, k)] = _pert_value(sd, a, k, g, cx)
        if sd.known(a, k):
            carried.add((a, k))
    v = Vec(sd.state, g, N0, _pert_Delta(sd, g, cx), c, carried)
    v.route = dict(route="FromPert", order=0, tw=sd.tw, seed_sha256=getattr(sd, "sha256", None))
    return v


def pool(db, g0, order, same_N0=True, N0=None, exclude=(), max_error=None):
    """The `order` solutions nearest to g0, by |g - g0| and then by the smaller g.  db: a list of Vec or an object
    with a method vecs().  same_N0: only solutions at N0 (by default the N0 of the nearest one).  exclude: couplings
    left out. max_error: only solutions with .error below it."""
    vecs = list(db.vecs() if hasattr(db, "vecs") else db)
    ex = set(Fraction(x) for x in exclude)
    vecs = [v for v in vecs if v.g not in ex]
    if max_error is not None:
        vecs = [v for v in vecs if getattr(v, "error", None) is not None and Decimal(v.error) < Decimal(max_error)]
    key = lambda v: (abs(v.g - Fraction(g0)), v.g)
    vecs.sort(key=key)
    if same_N0 and vecs:
        n0 = vecs[0].N0 if N0 is None else int(N0)
        vecs = [v for v in vecs if v.N0 == n0]
    return vecs[:max(0, int(order))]


def _lagrange_weights(xs, x0):
    """The exact Lagrange weights w_i(x0) of the nodes xs (Fractions)."""
    ws = []
    for i, xi in enumerate(xs):
        w = Fraction(1)
        for j, xj in enumerate(xs):
            if j != i:
                if xj == xi:
                    raise ValueError("duplicate node %s in the extrapolation pool" % xi)
                w *= (x0 - xj) / (xi - xj)
        ws.append(w)
    return ws


def _slot_lagrange(pts, vals, g0, p, variable, cx):
    """Sum_i w_i (g0/g_i)^p v_i: the Lagrange polynomial in g^2 (or g) of v/g^p, times g0^p."""
    g0 = Fraction(g0)
    xs = [(v.g * v.g if variable == "g2" else v.g) for v in pts]
    x0 = g0 * g0 if variable == "g2" else g0
    ws = _lagrange_weights(xs, x0)
    tot = Decimal(0)
    for w, v, y in zip(ws, pts, vals):
        W = w * (g0 / v.g) ** p if p else w
        tot = cx.add(tot, cx.multiply(fdec(W, cx.prec), y))
    return tot


def _sign_changes(vals):
    sg = set((y > 0) - (y < 0) for y in vals if y != 0)
    return len(sg) > 1


def _in_slot(pts, slot, g0, grading, variable, rescale, cx, notes):
    """One coefficient of InterpolateIn; returns (value, whether any solution carries it)."""
    a, k = slot
    car = [v for v in pts if slot in v.carried]
    if not car:
        notes["zero_slots"].append("%d,%d" % slot)
        return Decimal(0), False
    vals = [v.c[slot] for v in car]
    p = 0
    if rescale and grading is not None:
        p = grading.leading_power(a, k)
        if _sign_changes(vals):
            p = grading.nominal_power(a, k)
            notes["nominal_by_sign"].append("%d,%d" % slot)
    if len(car) < len(pts):
        near = car[0]
        notes["nearest_fill"].append("%d,%d" % slot)
        return _slot_lagrange([near], [near.c[slot]], g0, p, variable, cx), True
    return _slot_lagrange(car, vals, g0, p, variable, cx), True


def interpolate_in(pool_vecs, g0, order, prec, variable="g2", rescale=True, grading=None, N0=None):
    """The start InterpolateIn at g0 through the `order` nearest solutions of pool_vecs, with exact Lagrange weights
    in g^2 (variable 'g2') or g.  The power divided out is grading.leading_power, or the nominal one when the values
    change sign; none for Delta and with rescale False.  A coefficient not carried by all solutions takes the value
    of the nearest one that carries it, rescaled; one carried by none is 0.  Returns a Vec with .route."""
    pts = sorted(pool_vecs, key=lambda v: (abs(v.g - Fraction(g0)), v.g))[:max(1, int(order))]
    if not pts:
        raise ValueError("interpolate_in: empty pool")
    N0 = pts[0].N0 if N0 is None else int(N0)
    st = pts[0].state
    zeros = grading.gauge_zeros if grading is not None else set(L.bank_gauge_slots(st))
    cx = _ctx(prec + 40)
    notes = dict(zero_slots=[], nominal_by_sign=[], nearest_fill=[])
    c, carried = {}, set()
    for slot in engine_slots(N0):
        if slot in zeros:
            c[slot] = Decimal(0)
            continue
        c[slot], ok = _in_slot(pts, slot, g0, grading, variable, rescale, cx, notes)
        if ok:
            carried.add(slot)
    D = _slot_lagrange(pts, [v.Delta for v in pts], g0, 0, variable, cx)
    v = Vec(st, g0, N0, D, c, carried)
    v.route = dict(route="InterpolateIn", order=len(pts), variable=variable, rescale=bool(rescale),
                   points=[frac_str(x.g) for x in pts], pool_N0=sorted(set(x.N0 for x in pts)),
                   tw=(grading.tw if grading is not None else None), **notes)
    return v


def _solve_exact(A, b):
    """The exact Gauss-Jordan solution of the square system A u = b of Fractions."""
    n = len(A)
    Mx = [list(A[i]) + [b[i]] for i in range(n)]
    for col in range(n):
        piv = next((r for r in range(col, n) if Mx[r][col] != 0), None)
        if piv is None:
            raise ZeroDivisionError("singular InterpolateWeak system")
        Mx[col], Mx[piv] = Mx[piv], Mx[col]
        pv = Mx[col][col]
        Mx[col] = [x / pv for x in Mx[col]]
        for r in range(n):
            if r != col and Mx[r][col] != 0:
                f = Mx[r][col]
                Mx[r] = [x - f * y for x, y in zip(Mx[r], Mx[col])]
    return [Mx[i][n] for i in range(n)]


def _lsq_exact(A, b):
    """Least squares by the exact normal equations; the exact solution when A is square."""
    if len(A) == len(A[0]):
        return _solve_exact(A, b)
    At = list(zip(*A))
    N = [[sum(x * y for x, y in zip(r1, r2)) for r2 in At] for r1 in At]
    rhs = [sum(x * y for x, y in zip(r1, b)) for r1 in At]
    return _solve_exact(N, rhs)


def _weak_tower(known, m_start, e, carriers_g, carriers_v, g0, nunk, cx):
    """One tower at g0: the known terms are kept, and the nunk lowest unknown orders m >= m_start (in steps of 2)
    are fitted to the values carriers_v at carriers_g.  Returns (value, [fitted orders])."""
    kn = {m: Fraction(v) for m, v in known.items() if m >= m_start}
    unk, m = [], m_start
    while len(unk) < nunk:
        if m not in kn:
            unk.append(m)
        m += 2
    A = [[gi ** (e + mj) for mj in unk] for gi in carriers_g]
    b = [Fraction(vi) - sum((cv * gi ** (e + mm) for mm, cv in kn.items()), Fraction(0))
         for gi, vi in zip(carriers_g, carriers_v)]
    u = _lsq_exact(A, b) if unk else []
    g0 = Fraction(g0)
    val = sum((cv * g0 ** (e + mm) for mm, cv in kn.items()), Fraction(0))
    val += sum((uj * g0 ** (e + mj) for uj, mj in zip(u, unk)), Fraction(0))
    return fdec(val, cx.prec), unk


def _cg_refs(sd, key):
    """The unknown coefficients on which the entry `key` of the perturbative data depends; [] for a number."""
    return [r for r in sd.symbolic.get(key, []) if r and r[0] != "imag-dropped"]


def _numeric_known(sd, known, keyfun):
    """`known` without the entries that depend on unknown coefficients; their orders are then fitted."""
    return {m: v for m, v in known.items() if not _cg_refs(sd, keyfun(m))}


def interpolate_weak(seed, pool_vecs, g0, order, prec, N0=None, tw_old=None, symbolic_fixed=False):
    """The start InterpolateWeak at g0 through the min(order, #pool) nearest solutions of pool_vecs.  In each tower,
    and in Delta, the numerical entries of the perturbative data are kept; the lowest orders that are absent or
    depend on unknown coefficients are fitted, one per solution that carries the coefficient.  symbolic_fixed = True
    keeps the entries with unknown coefficients at their FromPert value.  A coefficient without perturbative data is
    built as in interpolate_in; an empty pool gives from_pert.  Returns a Vec with .route."""
    sd = _relabel(seed, tw_old)
    pts = sorted(pool_vecs, key=lambda v: (abs(v.g - Fraction(g0)), v.g))[:max(0, int(order))]
    if not pts:
        v = from_pert(sd, g0, N0 if N0 is not None else 10, prec)
        v.route["note"] = "InterpolateWeak with an empty pool -> FromPert"
        return v
    N0 = pts[0].N0 if N0 is None else int(N0)
    cx = _ctx(prec + 40)
    notes = dict(zero_slots=[], nominal_by_sign=[], nearest_fill=[], fallback_in=[])
    c, carried = {}, set()
    n_sym = 0
    for slot in engine_slots(N0):
        a, k = slot
        if slot in sd.gauge_zeros:
            c[slot] = Decimal(0)
            continue
        if not sd.known(a, k):
            notes["fallback_in"].append("%d,%d" % slot)
            c[slot], ok = _in_slot(pts, slot, g0, sd, "g2", True, cx, notes)
            if ok:
                carried.add(slot)
            continue
        car = [v for v in pts if slot in v.carried]
        known = sd.known(a, k)
        if not symbolic_fixed and car:
            known = _numeric_known(sd, known, lambda m, a=a, k=k: (a, k, m))
            n_sym += len(sd.known(a, k)) - len(known)
        val, _unk = _weak_tower(known, sd.m0(a, k), sd.e[a], [v.g for v in car], [v.c[slot] for v in car],
                                g0, len(car), cx)
        c[slot] = val
        carried.add(slot)
    knownD = sd.DeltaF if symbolic_fixed else _numeric_known(sd, sd.DeltaF, lambda i: ("DF", i))
    D, unkD = _weak_tower(knownD, 0, 0, [v.g for v in pts], [v.Delta for v in pts], g0, len(pts), cx)
    v = Vec(sd.state, g0, N0, D, c, carried)
    v.route = dict(route="InterpolateWeak", order=len(pts), points=[frac_str(x.g) for x in pts], tw=sd.tw,
                   Delta_unknowns=unkD, seed_sha256=getattr(sd, "sha256", None),
                   symbolic_fixed=bool(symbolic_fixed), symbolic_unknowns=n_sym, **notes)
    return v


def start_quality(rec, vec=None):
    """How good a start is, from the record of a call.  E0 = |E|^2 of a call with maxiter 0 is the measure that the
    driver compares; it depends on the coupling and the state.  glue_corr = |dev_glue[0]| / max(|sin(pi gamma)|,
    1e-3) is reported beside it, with gamma = Delta - Delta0: the deviation dev_glue of the gluing is itself
    suppressed by |sin(pi gamma)|."""
    out = dict(E0=None, glue=None, glue_corr=None, sin_pi_gamma=None)
    d = rec.get("diagnostics") or {}
    if rec.get("iterations") == 0 and d.get("E_norm2") is not None:
        out["E0"] = abs(Decimal(d["E_norm2"]))
    if rec.get("dev_glue"):
        out["glue"] = abs(Decimal(rec["dev_glue"][0]))
        if vec is not None:
            gam = float(vec.Delta - Decimal(int(vec.state.Delta0)))
        else:
            gam = float(Decimal(rec.get("gamma", "0")))
        import math
        sp = abs(math.sin(math.pi * gam))
        out["sin_pi_gamma"] = Decimal(repr(sp))
        out["glue_corr"] = out["glue"] / max(Decimal(repr(sp)), Decimal("1e-3"))
    return out


def choose_route(g0, N0, pool_vecs, inter_order, pert_max):
    """The rule by the number of solutions at N0 (the pool): none and g0 < pert_max -> FromPert; fewer than
    inter_order and g0 < pert_max -> InterpolateWeak; otherwise InterpolateIn.  With an empty pool at g0 >=
    pert_max: InterpolateIn through the solutions at lower N0, or FromPert when there are none.  best_start replaces
    the rule for 1 <= #pool < inter_order."""
    same = [v for v in pool_vecs if v.N0 == N0]
    g0 = Fraction(g0)
    if not same and g0 < pert_max:
        return "FromPert", same
    if len(same) < inter_order and g0 < pert_max:
        return "InterpolateWeak", same
    if same:
        return "InterpolateIn", same
    others = [v for v in pool_vecs if v.N0 < N0]
    if others:
        return "InterpolateIn-mixed", others
    return "FromPert-above-pert-max", []


def build_start(route, seed, pool_same, g0, N0, order, prec, variable="g2", tw_old=None, weak_fixed=False):
    """The start of the given route at g0 and N0; weak_fixed is symbolic_fixed of interpolate_weak."""
    if route.startswith("FromPert"):
        v = from_pert(seed, g0, N0, prec, tw_old=tw_old)
        v.route["route"] = route
        return v
    if route == "InterpolateWeak":
        return interpolate_weak(seed, pool_same, g0, order, prec, N0=N0, tw_old=tw_old, symbolic_fixed=weak_fixed)
    grading = _relabel(seed, tw_old) if seed is not None else None
    v = interpolate_in(pool_same, g0, order, prec, variable=variable, grading=grading, N0=N0)
    v.route["route"] = route
    return v


THIN_ROUTES = ("weak", "in", "probe")


def _thin_start(seed, same, g0, N0, prec, inter_order, rule_route, thin_route, probe, variable, tw_old, log,
                weak_fixed):
    """The start for a thin pool, 1 <= #pool < inter_order.  thin_route "probe": InterpolateWeak and InterpolateIn
    are both built through all solutions of the pool, probe(vec, thin=True) makes a call without iterations for
    each, and the smaller E0 starts (equal or no E0: InterpolateWeak).  "weak" | "in": that start, no call.  probe
    None (a dry run): InterpolateWeak. Returns (Vec, meta); meta["thin_route"] records the choice and both E0."""
    names = {"weak": "InterpolateWeak", "in": "InterpolateIn"}
    order = len(same)
    head = "THIN POOL g %s N0 %d: same-N0 pool %d < inter-order %d [LC-R38]" % (frac_str(g0), N0, order, inter_order)
    if thin_route in ("weak", "in"):
        v = build_start(names[thin_route], seed, same, g0, N0, order, prec, variable=variable, tw_old=tw_old,
                        weak_fixed=weak_fixed)
        meta = dict(v.route)
        meta["scan"] = None
        meta["start_E0"] = None
        meta["thin_route"] = dict(mode=thin_route, chosen=names[thin_route], pool=order, rule_route=rule_route,
                                  E0_weak=None, E0_in=None, glue_corr_weak=None, glue_corr_in=None, probed=False,
                                  why="--thin-route %s: fixed choice, no probes" % thin_route)
        if log:
            log("%s: --thin-route %s: %s order %d, no probes (the pre-LC-R38 rule: %s)"
                % (head, thin_route, names[thin_route], order, rule_route))
        return v, meta
    cands = {}
    for k in ("weak", "in"):
        if k == "in" and probe is None:
            continue
        v = build_start(names[k], seed, same, g0, N0, order, prec, variable=variable, tw_old=tw_old,
                        weak_fixed=weak_fixed)
        q = probe(v, thin=True) if probe is not None else None
        cands[k] = (v, q)
        if log:
            log("  candidate %s order %s%s" % (names[k], v.route.get("order"),
                                                (" E0 %s |glue|/max(|sin pi gamma|,1e-3) %s"
                                                 % (_g(q, "E0"), _g(q, "glue_corr"))) if q else ""))
    e0 = dict((k, (cands[k][1] or {}).get("E0") if k in cands else None) for k in ("weak", "in"))
    if e0["weak"] is not None and e0["in"] is not None:
        if e0["in"] < e0["weak"]:
            pick, why = "in", "smaller E0"
        else:
            pick, why = "weak", ("smaller E0" if e0["weak"] < e0["in"] else "equal E0, ties to InterpolateWeak")
    elif e0["weak"] is not None or e0["in"] is not None:
        pick = "weak" if e0["weak"] is not None else "in"
        why = "only the %s probe gave an E0" % pick
    else:
        pick = "weak"
        why = "no probe (dry run)" if probe is None else "neither probe gave an E0: InterpolateWeak by default"
    v = cands[pick][0]
    meta = dict(v.route)
    meta["scan"] = ([dict(route=names[k], order=cands[k][0].route.get("order"), E0=_g(cands[k][1], "E0"),
                          glue=_g(cands[k][1], "glue"), glue_corr=_g(cands[k][1], "glue_corr"))
                     for k in ("weak", "in") if k in cands] if len(cands) > 1 else None)
    meta["start_E0"] = _g(cands[pick][1], "E0")
    meta["thin_route"] = dict(mode="probe", chosen=names[pick], pool=order, rule_route=rule_route,
                              E0_weak=_g(cands["weak"][1], "E0"),
                              E0_in=_g(cands["in"][1], "E0") if "in" in cands else None,
                              glue_corr_weak=_g(cands["weak"][1], "glue_corr"),
                              glue_corr_in=_g(cands["in"][1], "glue_corr") if "in" in cands else None,
                              probed=probe is not None, why=why)
    if log:
        log("%s: InterpolateWeak order %d E0 %s | InterpolateIn order %d E0 %s -> %s (%s; the pre-LC-R38 rule: %s)"
            % (head, order, meta["thin_route"]["E0_weak"], order, meta["thin_route"]["E0_in"], names[pick], why,
               rule_route))
    return v, meta


def best_start(seed, pool_vecs, g0, N0, prec, inter_order=6, pert_max=Fraction(1, 100), scan=None, probe=None,
               variable="g2", tw_old=None, log=None, weak_fixed=False, thin_route="probe"):
    """The start of a point at g0 and N0: (Vec, meta).  A thin pool goes to _thin_start; otherwise the route of
    choose_route at order inter_order.  scan: a list of orders, each of which is built and tested by probe(vec), a
    call without iterations; the smallest E0 starts, the lower order on a tie; scan is ignored for a thin pool."""
    if thin_route not in THIN_ROUTES:
        raise ValueError("best_start: thin_route %r not in %s" % (thin_route, THIN_ROUTES))
    route, same = choose_route(g0, N0, pool_vecs, inter_order, pert_max)
    if (seed is not None and route in ("InterpolateIn", "InterpolateWeak") and same
            and len(same) < inter_order):
        if scan and log:
            log("  --scan %s ignored: thin same-N0 pool %d < inter-order %d [LC-R38]"
                % (",".join(str(o) for o in scan), len(same), inter_order))
        return _thin_start(seed, same, g0, N0, prec, inter_order, route, thin_route, probe, variable, tw_old, log,
                           weak_fixed)
    orders = [inter_order]
    if scan and route in ("InterpolateIn", "InterpolateIn-mixed", "InterpolateWeak"):
        orders = sorted(set(int(o) for o in scan if 1 <= int(o) <= max(1, len(same))))
        orders = orders or [inter_order]
    cands = []
    for o in orders:
        v = build_start(route, seed, same, g0, N0, o, prec, variable=variable, tw_old=tw_old,
                        weak_fixed=weak_fixed)
        q = probe(v) if (probe is not None and len(orders) > 1) else None
        cands.append((v, o, q))
        if log:
            log("  candidate %s order %s%s" % (route, v.route.get("order"), (" E0 %s |glue|/max(|sin pi gamma|,1e-3) %s"
                                                                          % (_g(q, "E0"), _g(q, "glue_corr")))
                                               if q else ""))
    scored = [x for x in cands if x[2] is not None and x[2].get("E0") is not None]
    if scored:
        best = min(scored, key=lambda x: (x[2]["E0"], x[1]))
    else:
        best = cands[0]
    meta = dict(best[0].route)
    meta["scan"] = [dict(order=x[0].route.get("order"), E0=_g(x[2], "E0"), glue=_g(x[2], "glue"),
                         glue_corr=_g(x[2], "glue_corr")) for x in cands] if len(cands) > 1 else None
    meta["start_E0"] = _g(best[2], "E0")
    return best[0], meta


def _g(q, key):
    if not q or q.get(key) is None:
        return None
    return "%.4e" % q[key]
