# Date: 2026-12-23
# mma_text.py
# A reader of Mathematica text files (Save, InputForm) that uses the Python standard library only.
#
# Paper: A. Hegedus, J. Julius, N. S. Sokolova,
#   "Quantum Spectral Curve for Generic States of the Wilson Line Defect CFT in N=4 Super-Yang-Mills",
#   arXiv:2612.37661.
# See run/README.md for use.
"""mma_text.py -- read and write numbers and expressions in the text syntax of Mathematica.

It reads the perturbative data (`Sl = {a[0] -> .., ..}` with a few `=` and `:=` definitions), files of solutions
(`saved = {..}`, `params[g] = {..}`, ..), the output of the program, and the box form of a .nb file.

Numbers never pass through a machine float:
  exact numbers (integers, p/q)                  -> fractions.Fraction
  approximate reals (1.23`300., 1.2`140.15*^-10, 0``139.8, 8.86*10^-5)
                                                 -> MReal(value = the Decimal of the printed digits, prec, acc, machine)
  complex numbers (x + y*I, I*y)                 -> MComplex(re, im)
Sums, products, integer powers and quotients of numbers are carried out: exactly where Decimal allows it, up to 6000
digits, and quotients with 40 digits more than their operands.  A power of ten beyond 10^1000 is kept as a Decimal with
that exponent, and an exact value that would need a larger exponent raises ValueError("exponent out of range").
Everything else stays a tree: Sym(name), Expr(head, args), a list for {..}, a str for a string, Delayed(rhs) for `:=`.

  parse_expr(text)              one expression; comments are skipped
  parse_file(path, heads, lhs)  a dict of the definitions: the key 'name' for `name = ..`, ('name', arg, ..) for
                                `name[arg, ..] = ..`, ('name', (args), (args)) for `name[..][..] = ..`
  iter_statements(text)         the texts of the top-level statements
  to_mma(x)                     the text of a parsed value, the inverse of parse_expr
  boxes_to_text(boxes), nb_cells(path), cell_text(boxes)   the linear text of the cells of a .nb file
  dec(x), real_part(x), imag_part(x), sig_digits(x)
"""
from __future__ import print_function

import re
from decimal import Decimal, Context, ROUND_HALF_EVEN, getcontext
from fractions import Fraction

__all__ = ["MReal", "MComplex", "Sym", "Expr", "Delayed", "ParseError", "parse_expr", "parse_file",
           "iter_statements", "to_mma", "boxes_to_text", "nb_cells", "dec", "real_part", "imag_part",
           "sig_digits", "is_number", "flatten_list"]

_EXACT = Context(prec=6000, Emax=999999999, Emin=-999999999, rounding=ROUND_HALF_EVEN)

# The operators of Decimal round to the default context, 28 digits unless it is changed.  The arithmetic below
# uses explicit contexts; the default is raised so that no operator can cut a number of 200 digits.
getcontext().prec = 2000
getcontext().Emax = 999999999
getcontext().Emin = -999999999

# A diverging iteration can print numbers such as 10^11335470, which must not be expanded into exact integers.
# 10^n is exact for |n| <= EXACT_POW10_MAX and a Decimal beyond; where an exact value is required, an exponent
# beyond MAX_ABS_EXPONENT is an error.  typeI_point.py reads any number beyond that bound as a divergence.
EXACT_POW10_MAX = 1000
MAX_ABS_EXPONENT = 10 ** 5
_DECIMAL_EXP_LIMIT = 9 * 10 ** 8


class ParseError(ValueError):
    pass


class MReal(object):
    """An approximate real number: `value` the exact Decimal of the printed digits with their exponent, `prec` the
    precision mark (`p), `acc` the accuracy mark (``a), `machine` True for a machine number."""
    __slots__ = ("value", "prec", "acc", "machine")

    def __init__(self, value, prec=None, acc=None, machine=False):
        self.value = value
        self.prec = prec
        self.acc = acc
        self.machine = machine

    def __repr__(self):
        m = ""
        if self.prec is not None:
            m = "`%r" % self.prec
        elif self.acc is not None:
            m = "``%r" % self.acc
        elif self.machine:
            m = "`"
        return "MReal(%s%s)" % (self.value, m)

    def __eq__(self, other):
        return (isinstance(other, MReal) and self.value == other.value and self.prec == other.prec
                and self.acc == other.acc and self.machine == other.machine)

    def __ne__(self, other):
        return not self.__eq__(other)

    def __hash__(self):
        return hash(("MReal", self.value, self.prec, self.acc, self.machine))

    def __neg__(self):
        return MReal(self.value.copy_negate(), self.prec, self.acc, self.machine)


class MComplex(object):
    __slots__ = ("re", "im")

    def __init__(self, re_, im_):
        self.re = re_
        self.im = im_

    def __repr__(self):
        return "MComplex(%r, %r)" % (self.re, self.im)

    def __eq__(self, other):
        return isinstance(other, MComplex) and self.re == other.re and self.im == other.im

    def __ne__(self, other):
        return not self.__eq__(other)

    def __hash__(self):
        return hash(("MComplex", self.re, self.im))


class Sym(object):
    __slots__ = ("name",)

    def __init__(self, name):
        self.name = name

    def __repr__(self):
        return "Sym(%s)" % self.name

    def __eq__(self, other):
        return isinstance(other, Sym) and other.name == self.name

    def __ne__(self, other):
        return not self.__eq__(other)

    def __hash__(self):
        return hash(("Sym", self.name))


class Expr(object):
    __slots__ = ("head", "args")

    def __init__(self, head, args):
        self.head = head
        self.args = list(args)

    def __repr__(self):
        return "Expr(%r, %r)" % (self.head, self.args)

    def __eq__(self, other):
        return isinstance(other, Expr) and self.head == other.head and self.args == other.args

    def __ne__(self, other):
        return not self.__eq__(other)

    def __hash__(self):
        return hash(("Expr", repr(self)))

    def head_name(self):
        h = self.head
        while isinstance(h, Expr):
            h = h.head
        return h.name if isinstance(h, Sym) else None


class Delayed(object):
    """The right-hand side of a `:=` definition, kept unevaluated."""
    __slots__ = ("rhs",)

    def __init__(self, rhs):
        self.rhs = rhs

    def __repr__(self):
        return "Delayed(%r)" % (self.rhs,)


I_UNIT = MComplex(Fraction(0), Fraction(1))


def is_number(x):
    return isinstance(x, (Fraction, MReal, MComplex))


def _is_zero_exact(x):
    return isinstance(x, Fraction) and x == 0


def _ndig(d):
    return max(len(d.as_tuple().digits), 1)


def _mdig(x):
    """The digits an MReal carries: its printed digits or its precision mark, whichever is larger."""
    n = _ndig(x.value)
    if x.prec is not None:
        n = max(n, int(x.prec) + 1)
    return n


def _frac_to_dec(f, digits=60):
    """Fraction -> Decimal: exact when the denominator is 2^a 5^b, otherwise rounded to `digits`."""
    if isinstance(f, int):
        f = Fraction(f)
    q = f.denominator
    while q % 2 == 0:
        q //= 2
    while q % 5 == 0:
        q //= 5
    if q == 1:
        return _EXACT.divide(Decimal(f.numerator), Decimal(f.denominator))
    return Context(prec=digits).divide(Decimal(f.numerator), Decimal(f.denominator))


def dec(x, digits=60):
    """A real number (Fraction or MReal) as a Decimal; a Fraction without a finite decimal form is rounded to
    `digits`."""
    if isinstance(x, MReal):
        return x.value
    if isinstance(x, (Fraction, int)):
        return _frac_to_dec(Fraction(x), digits)
    if isinstance(x, Decimal):
        return x
    raise TypeError("not a real number: %r" % (x,))


def real_part(x):
    return x.re if isinstance(x, MComplex) else x


def imag_part(x):
    return x.im if isinstance(x, MComplex) else Fraction(0)


def sig_digits(x):
    """The number of significant digits printed for an MReal (0 for zero)."""
    v = x.value if isinstance(x, MReal) else x
    if v == 0:
        return 0
    return len(v.as_tuple().digits)


def _neg(a):
    if isinstance(a, Fraction):
        return -a
    if isinstance(a, MReal):
        return -a
    if isinstance(a, MComplex):
        return MComplex(_neg(a.re), _neg(a.im))
    return Expr(Sym("Times"), [Fraction(-1), a])


def _real_add(a, b):
    if _is_zero_exact(a):
        return b
    if _is_zero_exact(b):
        return a
    if isinstance(a, Fraction) and isinstance(b, Fraction):
        return a + b
    if isinstance(a, MReal) and a.value == 0 and isinstance(b, MReal):
        return b
    if isinstance(b, MReal) and b.value == 0 and isinstance(a, MReal):
        return a
    nd = max([80] + [_mdig(x) + 40 for x in (a, b) if isinstance(x, MReal)])
    da, db = dec(a, nd), dec(b, nd)
    machine = (isinstance(a, MReal) and a.machine) or (isinstance(b, MReal) and b.machine)
    precs = [p.prec for p in (a, b) if isinstance(p, MReal) and p.prec is not None]
    return MReal(_EXACT.add(da, db), min(precs) if precs else None, None, machine)


def _real_mul(a, b):
    if _is_zero_exact(a) or _is_zero_exact(b):
        return Fraction(0)
    if isinstance(a, Fraction) and isinstance(b, Fraction):
        return a * b
    if a == Fraction(1):
        return b
    if b == Fraction(1):
        return a
    if a == Fraction(-1):
        return _neg(b)
    if b == Fraction(-1):
        return _neg(a)
    if isinstance(a, Fraction):
        a, b = b, a
    machine = a.machine or (isinstance(b, MReal) and b.machine)
    precs = [p.prec for p in (a, b) if isinstance(p, MReal) and p.prec is not None]
    if isinstance(b, Fraction):
        num = _EXACT.multiply(a.value, Decimal(b.numerator))
        den = b.denominator
        if den == 1:
            v = num
        else:
            q = den
            while q % 2 == 0:
                q //= 2
            while q % 5 == 0:
                q //= 5
            if q == 1:
                v = _EXACT.divide(num, Decimal(den))
            else:
                v = Context(prec=_ndig(a.value) + 40).divide(num, Decimal(den))
        return MReal(v, min(precs) if precs else None, None, machine)
    return MReal(_EXACT.multiply(a.value, b.value), min(precs) if precs else None, None, machine)


def _real_div(a, b):
    if isinstance(a, Fraction) and isinstance(b, Fraction):
        return a / b
    if _is_zero_exact(a):
        return Fraction(0)
    if isinstance(b, Fraction):
        return _real_mul(a, 1 / b)
    da = dec(a, max(80, _mdig(b) + 40))
    nd = max(_ndig(da), _ndig(b.value)) + 40
    machine = (isinstance(a, MReal) and a.machine) or b.machine
    return MReal(Context(prec=nd).divide(da, b.value), None, None, machine)


def _add(a, b):
    if isinstance(a, MComplex) or isinstance(b, MComplex):
        ar, ai = real_part(a), imag_part(a)
        br, bi = real_part(b), imag_part(b)
        return _mk_complex(_real_add(ar, br), _real_add(ai, bi))
    return _real_add(a, b)


def _mul(a, b):
    if isinstance(a, MComplex) or isinstance(b, MComplex):
        ar, ai = real_part(a), imag_part(a)
        br, bi = real_part(b), imag_part(b)
        re_ = _real_add(_real_mul(ar, br), _neg(_real_mul(ai, bi)))
        im_ = _real_add(_real_mul(ar, bi), _real_mul(ai, br))
        return _mk_complex(re_, im_)
    return _real_mul(a, b)


def _div(a, b):
    if isinstance(b, MComplex):
        br, bi = b.re, b.im
        den = _real_add(_real_mul(br, br), _real_mul(bi, bi))
        num = _mul(a, MComplex(br, _neg(bi)))
        return _mk_complex(_real_div(real_part(num), den), _real_div(imag_part(num), den))
    if isinstance(a, MComplex):
        return _mk_complex(_real_div(a.re, b), _real_div(a.im, b))
    return _real_div(a, b)


def _pow(a, n):
    """a^n for an integer Fraction n."""
    n = int(n)
    if n == 0:
        return Fraction(1)
    if n < 0:
        return _div(Fraction(1), _pow(a, -n))
    result, base = Fraction(1), a
    while n:
        if n & 1:
            result = _mul(result, base)
        n >>= 1
        if n:
            base = _mul(base, base)
    return result


def _mk_complex(re_, im_):
    if _is_zero_exact(im_):
        return re_
    return MComplex(re_, im_)


def _plus(a, b):
    if is_number(a) and is_number(b):
        return _add(a, b)
    terms = []
    for t in (a, b):
        if isinstance(t, Expr) and t.head == Sym("Plus"):
            terms.extend(t.args)
        else:
            terms.append(t)
    return Expr(Sym("Plus"), terms)


def _times(a, b):
    if is_number(a) and is_number(b):
        return _mul(a, b)
    terms = []
    for t in (a, b):
        if isinstance(t, Expr) and t.head == Sym("Times"):
            terms.extend(t.args)
        else:
            terms.append(t)
    return Expr(Sym("Times"), terms)


def _power(a, b):
    if is_number(a) and isinstance(b, Fraction) and b.denominator == 1:
        n = b.numerator
        if abs(n) > EXACT_POW10_MAX:
            if isinstance(a, Fraction) and a == 10:
                if abs(n) > _DECIMAL_EXP_LIMIT:
                    raise ValueError("exponent out of range")
                return MReal(Decimal((0, (1,), n)), None, None, False)
            if abs(n) > MAX_ABS_EXPONENT:
                raise ValueError("exponent out of range")
        if not (_is_zero_exact(a) and b <= 0):
            return _pow(a, b)
    return Expr(Sym("Power"), [a, b])


def _divide(a, b):
    if is_number(a) and is_number(b):
        return _div(a, b)
    return _times(a, _power(b, Fraction(-1)))


# A single backtick mark takes no sign: in 1.5`-2.1`*^-9 I the minus is the operator.
_TOKEN_RE = re.compile(r"""
 (?P<ws>[ \t\r\n\f]+)
|(?P<comment>\(\*)
|(?P<string>"(?:[^"\\]|\\.)*")
|(?P<number>(?:\d+\.?\d*|\.\d+)(?:``[+-]?\d*\.?\d*|`\d*\.?\d*)?(?:\*\^[+-]?\d+)?)
|(?P<slot>\#\d*)
|(?P<symbol>(?:[A-Za-z$]|\\\[[A-Za-z]+\])(?:[A-Za-z0-9$`]|\\\[[A-Za-z]+\])*(?:_{1,3}(?:[A-Za-z$][A-Za-z0-9$]*)?)?
           |_{1,3}(?:[A-Za-z$][A-Za-z0-9$]*)?)
|(?P<op>:=|:>|->|==|[-+*/^=,;&\[\]{}()])
""", re.X)

_NUM_RE = re.compile(r"^(?P<mant>\d+\.?\d*|\.\d+)(?:(?P<acc>``[+-]?\d*\.?\d*)|(?P<prec>`\d*\.?\d*))?"
                     r"(?:\*\^(?P<exp>[+-]?\d+))?$")


def _skip_comment(text, i):
    """i points at '(*'; returns the index after the matching '*)'; comments may be nested."""
    depth, j, n = 0, i, len(text)
    while j < n:
        if text.startswith("(*", j):
            depth += 1
            j += 2
        elif text.startswith("*)", j):
            depth -= 1
            j += 2
            if depth == 0:
                return j
        else:
            j += 1
    raise ParseError("unterminated comment at %d" % i)


def _tokenize(text):
    toks = []
    i, n = 0, len(text)
    match = _TOKEN_RE.match
    while i < n:
        m = match(text, i)
        if m is None:
            raise ParseError("unexpected character %r at %d: %r" % (text[i], i, text[max(0, i - 30):i + 30]))
        kind = m.lastgroup
        if kind == "ws":
            i = m.end()
            continue
        if kind == "comment":
            i = _skip_comment(text, i)
            continue
        toks.append((kind, m.group(kind)))
        i = m.end()
    toks.append(("end", ""))
    return toks


def _make_number(tok):
    m = _NUM_RE.match(tok)
    if m is None:
        raise ParseError("bad number %r" % tok)
    mant, exp = m.group("mant"), m.group("exp")
    acc_s, prec_s = m.group("acc"), m.group("prec")
    huge = bool(exp) and abs(int(exp)) > MAX_ABS_EXPONENT
    if exp and abs(int(exp)) > _DECIMAL_EXP_LIMIT:
        raise ValueError("exponent out of range: %r" % tok[:40])
    if "." not in mant and acc_s is None and prec_s is None:
        if huge:
            raise ValueError("exponent out of range: %r" % tok[:40])
        v = Fraction(int(mant))
        if exp:
            v *= Fraction(10) ** int(exp)
        return v
    value = Decimal(mant + ("E" + exp if exp else ""))
    prec = acc = None
    machine = False
    if acc_s is not None:
        acc = float(acc_s[2:]) if acc_s[2:] not in ("", "+", "-") else None
    elif prec_s is not None:
        if prec_s[1:] in ("", "+", "-"):
            machine = True
        else:
            prec = float(prec_s[1:])
    else:
        machine = len(value.as_tuple().digits) <= 16
    return MReal(value, prec, acc, machine)


def _unescape(s):
    out, i, n = [], 0, len(s)
    while i < n:
        c = s[i]
        if c == "\\" and i + 1 < n:
            d = s[i + 1]
            if d == '"':
                out.append('"')
                i += 2
                continue
            if d == "\\":
                out.append("\\")
                i += 2
                continue
            if d == "n":
                out.append("\n")
                i += 2
                continue
            if d == "t":
                out.append("\t")
                i += 2
                continue
        out.append(c)
        i += 1
    return "".join(out)


_INFIX_BP = {";": 10, "=": 40, ":=": 40, "&": 90, "->": 120, ":>": 120, "==": 290, "+": 310, "-": 310,
             "*": 400, "/": 400, "^": 590, "[": 670}
_STARTERS = ("number", "symbol", "slot", "string")


class _Parser(object):
    def __init__(self, text):
        self.toks = _tokenize(text)
        self.i = 0

    def peek(self):
        return self.toks[self.i]

    def next(self):
        t = self.toks[self.i]
        self.i += 1
        return t

    def expect(self, op):
        t = self.next()
        if t != ("op", op):
            raise ParseError("expected %r, got %r" % (op, t))

    def _starts_expr(self, t):
        return t[0] in _STARTERS or t in (("op", "("), ("op", "{"))

    def sequence(self, closer):
        items = []
        if self.peek() == ("op", closer):
            self.next()
            return items
        while True:
            items.append(self.expr(0))
            t = self.next()
            if t == ("op", ","):
                continue
            if t == ("op", closer):
                return items
            raise ParseError("expected ',' or %r, got %r" % (closer, t))

    def nud(self):
        kind, s = self.next()
        if kind == "number":
            return _make_number(s)
        if kind == "string":
            return _unescape(s[1:-1])
        if kind == "symbol":
            return I_UNIT if s == "I" else Sym(s)
        if kind == "slot":
            return Expr(Sym("Slot"), [Fraction(int(s[1:]) if len(s) > 1 else 1)])
        if kind == "op":
            if s == "(":
                e = self.expr(0)
                self.expect(")")
                return e
            if s == "{":
                return self.sequence("}")
            if s == "-":
                return _neg(self.expr(480))
            if s == "+":
                return self.expr(480)
        raise ParseError("unexpected token %r" % ((kind, s),))

    def expr(self, rbp):
        left = self.nud()
        while True:
            t = self.peek()
            kind, s = t
            if kind == "op" and s in _INFIX_BP:
                lbp = _INFIX_BP[s]
            elif self._starts_expr(t):
                lbp = 400
                s = "juxt"
            else:
                break
            if lbp <= rbp:
                break
            if s == "juxt":
                left = _times(left, self.expr(400))
                continue
            self.next()
            if s == "[":
                left = Expr(left, self.sequence("]"))
            elif s == "^":
                left = _power(left, self.expr(589))
            elif s == "*":
                left = _times(left, self.expr(400))
            elif s == "/":
                left = _divide(left, self.expr(400))
            elif s == "+":
                left = _plus(left, self.expr(310))
            elif s == "-":
                left = _plus(left, _neg(self.expr(310)))
            elif s == "==":
                left = Expr(Sym("Equal"), [left, self.expr(290)])
            elif s in ("->", ":>"):
                left = Expr(Sym("Rule" if s == "->" else "RuleDelayed"), [left, self.expr(119)])
            elif s == "&":
                left = Expr(Sym("Function"), [left])
            elif s in ("=", ":="):
                left = Expr(Sym("Set" if s == "=" else "SetDelayed"), [left, self.expr(39)])
            elif s == ";":
                nt = self.peek()
                right = self.expr(10) if (self._starts_expr(nt) or nt == ("op", "-")) else Sym("Null")
                left = Expr(Sym("CompoundExpression"), [left, right])
        return left


def _join_continuations(text):
    return text.replace("\\\r\n", "").replace("\\\n", "").replace("\r\n", "\n").replace("\r", "\n")


def parse_expr(text):
    """Parse one Mathematica expression; comments are skipped and lines continued by a backslash are joined."""
    p = _Parser(_join_continuations(text))
    e = p.expr(0)
    if p.peek()[0] != "end":
        raise ParseError("trailing tokens after the expression: %r" % (p.toks[p.i:p.i + 5],))
    return e


_CONT_CHARS = set("+-*/^=,>:@|<")
_SCAN_RE = re.compile(r'\(\*|["\[\]{}()\n]')


def iter_statements(text):
    """Split a text into its top-level statements: a newline ends a statement when all brackets are closed, no
    string or comment is open and the statement does not end with an operator."""
    text = _join_continuations(text)
    n = len(text)
    pos, start, depth = 0, 0, 0
    last = ""
    search = _SCAN_RE.search
    while pos < n:
        m = search(text, pos)
        j = m.start() if m else n
        seg = text[pos:j].rstrip()
        if seg and not seg.isspace():
            last = seg[-1]
        if m is None:
            break
        c = m.group()
        if c == '"':
            k = j + 1
            while k < n and text[k] != '"':
                k += 2 if text[k] == "\\" else 1
            pos = k + 1
            last = '"'
            continue
        if c == "(*":
            pos = _skip_comment(text, j)
            continue
        if c == "\n":
            if depth == 0 and last and last not in _CONT_CHARS:
                stmt = text[start:j].strip()
                if stmt:
                    yield stmt
                start = j + 1
                last = ""
            elif depth == 0 and not last and not text[start:j].strip():
                start = j + 1
            pos = j + 1
            continue
        depth += 1 if c in "[{(" else -1
        last = c
        pos = j + 1
    stmt = text[start:].strip()
    if stmt and last:
        yield stmt


_HEAD_RE = re.compile(r"\s*((?:[A-Za-z$]|\\\[[A-Za-z]+\])(?:[A-Za-z0-9$`]|\\\[[A-Za-z]+\])*)")


def _hashable(a):
    if isinstance(a, (Fraction, str)):
        return a
    if isinstance(a, Sym):
        return a.name
    if isinstance(a, MReal):
        return ("MReal", str(a.value))
    return repr(a)


def _key_of(lhs):
    if isinstance(lhs, Sym):
        return lhs.name
    chain, h = [], lhs
    while isinstance(h, Expr):
        chain.append(h.args)
        h = h.head
    if not isinstance(h, Sym):
        return ("__lhs__", repr(lhs))
    chain.reverse()
    if len(chain) == 1:
        return (h.name,) + tuple(_hashable(a) for a in chain[0])
    return (h.name,) + tuple(tuple(_hashable(a) for a in args) for args in chain)


_LHS_RE = re.compile(r"\s*([^=]*?)\s*:?=(?!=)")


def _norm_lhs(s):
    return re.sub(r"\s+", "", s)


def parse_file(path, heads=None, lhs=None):
    """Read a Save file into {key: value} (keys as in the module docstring).  heads: a set of head names, other
    statements are skipped.  lhs: a set of left-hand sides as text, for example {"saved", "params[7/2000]"}, spaces
    ignored; other statements are skipped.  A statement that assigns nothing goes to the key ('__expr__', i)."""
    with open(path, "rb") as fh:
        text = fh.read().decode("ascii", "replace")
    want = None if lhs is None else set(_norm_lhs(x) for x in lhs)
    out = {}
    for k, stmt in enumerate(iter_statements(text)):
        if heads is not None:
            m = _HEAD_RE.match(stmt)
            if m is None or m.group(1) not in heads:
                continue
        if want is not None:
            m = _LHS_RE.match(stmt[:400])
            if m is None or _norm_lhs(m.group(1)) not in want:
                continue
        e = parse_expr(stmt)
        if isinstance(e, Expr) and e.head in (Sym("Set"), Sym("SetDelayed")):
            lhs, rhs = e.args
            out[_key_of(lhs)] = rhs if e.head == Sym("Set") else Delayed(rhs)
        else:
            out[("__expr__", k)] = e
    return out


def flatten_list(x):
    if isinstance(x, list):
        r = []
        for y in x:
            r.extend(flatten_list(y))
        return r
    return [x]


def _fmt_mark(x):
    if x.prec is not None:
        return "`" + repr(x.prec)
    if x.acc is not None:
        return "``" + repr(x.acc)
    if x.machine:
        return "`"
    return ""


def _fmt_real(x):
    if isinstance(x, Fraction):
        return str(x.numerator) if x.denominator == 1 else "%d/%d" % (x.numerator, x.denominator)
    sign, digits, exp = x.value.as_tuple()
    ds = "".join(str(d) for d in digits) or "0"
    e10 = exp + len(ds) - 1
    mant = ds[0] + "." + ds[1:]
    s = ("-" if sign else "") + mant + _fmt_mark(x)
    if e10 != 0:
        s += "*^" + str(e10)
    return s


def to_mma(x):
    """The text of a parsed value (number, list, string, symbol, expression); the inverse of parse_expr."""
    if isinstance(x, (Fraction, MReal)):
        return _fmt_real(x)
    if isinstance(x, MComplex):
        return "%s + (%s)*I" % (_fmt_real(x.re), _fmt_real(x.im))
    if isinstance(x, list):
        return "{" + ", ".join(to_mma(y) for y in x) + "}"
    if isinstance(x, str):
        return '"' + x.replace("\\", "\\\\").replace('"', '\\"') + '"'
    if isinstance(x, Sym):
        return x.name
    if isinstance(x, Expr):
        h = x.head
        if h == Sym("Rule"):
            return "%s -> %s" % (to_mma(x.args[0]), to_mma(x.args[1]))
        return "%s[%s]" % (to_mma(h), ", ".join(to_mma(a) for a in x.args))
    raise TypeError("cannot format %r" % (x,))


_NAMED_CHARS = {
    "\\[ImaginaryI]": "I", "\\[VeryThinSpace]": " ", "\\[IndentingNewLine]": "\n", "\\[NoBreak]": "",
    "\\[Rule]": "->", "\\[LessEqual]": "<=", "\\[GreaterEqual]": ">=", "\\[Equal]": "==",
    "\\[InvisibleSpace]": "", "\\[InvisibleTimes]": " ",
}


def _box_string(s):
    for k, v in _NAMED_CHARS.items():
        s = s.replace(k, v)
    return s


def boxes_to_text(b):
    """The linear text of a box expression: RowBox joined, TagBox, StyleBox and the like by their first argument,
    GridBox as a nested list, SuperscriptBox as (a)^(b), FractionBox as (a)/(b), SqrtBox as Sqrt[a]."""
    if isinstance(b, str):
        return _box_string(b)
    if isinstance(b, list):
        return "".join(boxes_to_text(x) for x in b)
    if isinstance(b, Expr) and isinstance(b.head, Sym):
        h = b.head.name
        if h == "RowBox":
            return "".join(boxes_to_text(x) for x in b.args[0])
        if h in ("TagBox", "InterpretationBox", "StyleBox", "FormBox", "TooltipBox", "FrameBox", "BoxData",
                 "AdjustmentBox", "ItemBox", "PaneBox"):
            return boxes_to_text(b.args[0])
        if h == "GridBox":
            rows = b.args[0]
            return "{" + ", ".join("{" + ", ".join(boxes_to_text(c) for c in row) + "}" for row in rows) + "}"
        if h == "SuperscriptBox":
            return "(%s)^(%s)" % (boxes_to_text(b.args[0]), boxes_to_text(b.args[1]))
        if h == "SubscriptBox":
            return "Subscript[%s, %s]" % (boxes_to_text(b.args[0]), boxes_to_text(b.args[1]))
        if h == "FractionBox":
            return "(%s)/(%s)" % (boxes_to_text(b.args[0]), boxes_to_text(b.args[1]))
        if h == "SqrtBox":
            return "Sqrt[%s]" % boxes_to_text(b.args[0])
    raise ParseError("cannot linearise box %r" % (b,))


def nb_cells(path):
    """The cells of a .nb file in their order, as (style, boxes, index): boxes is the parsed first argument of the
    Cell, style its second ("Input", "Output", ..)."""
    with open(path, "rb") as fh:
        text = fh.read().decode("ascii", "replace")
    nb = parse_expr(text)
    cells = []

    def walk(x):
        if isinstance(x, list):
            for y in x:
                walk(y)
        elif isinstance(x, Expr):
            if x.head == Sym("Cell"):
                first = x.args[0] if x.args else None
                if isinstance(first, Expr) and first.head == Sym("CellGroupData"):
                    walk(first.args[0])
                    return
                style = x.args[1] if len(x.args) > 1 and isinstance(x.args[1], str) else None
                cells.append((style, first, len(cells)))
            elif x.head == Sym("Notebook"):
                walk(x.args[0])

    walk(nb)
    return cells


def cell_text(boxes):
    """The linear text of the BoxData of a cell, or its string."""
    if isinstance(boxes, Expr) and boxes.head == Sym("BoxData"):
        inner = boxes.args[0]
        if isinstance(inner, list):
            return "\n".join(boxes_to_text(x) for x in inner)
        return boxes_to_text(inner)
    if isinstance(boxes, str):
        return boxes
    return boxes_to_text(boxes)
