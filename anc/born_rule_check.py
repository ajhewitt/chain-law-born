"""Checks for "The Born rule without probabilities" (A. Hewitt, 2026).

All arithmetic is exact (fractions.Fraction). The script checks identities and examples on random
data; it does not test the proofs, and no proof depends on it. Numbers refer to the paper.

Scalars. A rational quaternion a+bi+cj+dk; the rational numbers and Q(i) are inside. Two involutions
are used: conjugation, and x -> j conj(x) j^-1, for which not every value of the form is central.
Numbers a+b sqrt2 have a class of their own.

A  Implied states (Sections 2.2 and 3.4).
     A1  if z is what the exclusion of b leaves of x and u excludes b, then (9) holds, and so (1);
     A2  z satisfies (1) for u and v if and only if v - z q(z)^-1 Phi(z,v) is orthogonal to u, and
         then z is what the exclusion of that vector leaves of v;
     A3  (1) for u and v is (1) for v and u.
B  Amplitudes (Sections 2.2 and 3.3).
     B1  tau does not depend on the vectors chosen for the states between the ends;
     B2  tau of U followed by V is tau_V tau_U, and pi(U) = |tau_U|^2;
     B3  inserting an implied state does not change tau.
C  Returns (Section 3.4).
     C1  the return through e+w and e+w lambda has the amplitude stated there;
     C2  the return of Lemma 10 has the amplitude zeta (cos h)^(2N), for N = 2 and N = 3.
D  Scalars (Section 3.8).
     D1  R_y has the amplitude 1/(1+s), y' is the ray of e - w s^-1, and q(w s^-1) = s^-1;
     D2  the return of Step 1 has the amplitude stated there;
     D3  the values of the form in Step 3.
E  Two observers (proof of Theorem 5): the two values at x and y.
F  Each rule is needed (Section 4), one part for each rule.
G  A second system (Remark 16): the weights 1/10, 4/10 and 1/4, and the implied state.

Run:  python3 -I -B born_rule_check.py            (all checks must pass)
      python3 -I -B born_rule_check.py --mutate   (every altered claim must be detected)
Standard library only.
"""
import random
import sys
from fractions import Fraction as Fr

MUTATE = "--mutate" in sys.argv
results, mutations = [], []


def check(name, cond):
    results.append(bool(cond))
    print(("PASS " if cond else "FAIL ") + name)


def altered(name, holds):
    """An altered claim must fail."""
    mutations.append(not holds)
    print(("detected " if not holds else "MISSED   ") + name)


# ------------------------------------------------------------------ rational quaternions
class H:
    __slots__ = ("c",)

    def __init__(s, *c):
        c = tuple(Fr(x) for x in c)
        s.c = c + (Fr(0),) * (4 - len(c))

    def __add__(s, o): return H(*[a + b for a, b in zip(s.c, o.c)])
    def __sub__(s, o): return H(*[a - b for a, b in zip(s.c, o.c)])

    def __mul__(s, o):
        a, b, c, d = s.c
        e, f, g, h = o.c
        return H(a*e - b*f - c*g - d*h, a*f + b*e + c*h - d*g, a*g - b*h + c*e + d*f, a*h + b*g - c*f + d*e)

    def conj(s): return H(s.c[0], -s.c[1], -s.c[2], -s.c[3])
    def norm(s): return sum(x * x for x in s.c)

    def inv(s):
        n = s.norm()
        return H(*[x / n for x in s.conj().c])

    def __eq__(s, o): return s.c == o.c
    def __bool__(s): return any(s.c)


ONE, ZERO, J = H(1), H(0), H(0, 0, 1)


def conjugation(x): return x.conj()
def twisted(x): return J * x.conj() * J.inv()


class Form:
    """The form Phi(u, v) = sum star(u_i) d_i v_i, linear in v, with star(d_i) = d_i and d_1 = 1."""

    def __init__(s, star, d):
        assert all(star(x) == x for x in d) and d[0] == ONE
        s.star, s.d, s.n = star, d, len(d)

    def phi(s, u, v):
        t = ZERO
        for a, d, b in zip(u, s.d, v):
            t = t + s.star(a) * d * b
        return t

    def q(s, v): return s.phi(v, v)
    def proj(s, v, u): return scale(u, s.q(u).inv() * s.phi(u, v))          # of v on the ray of u
    def left(s, x, b): return minus(x, s.proj(x, b))                         # exclusion of b

    def tau(s, seq):
        """q(u_n)^-1 Phi(u_n, u_{n-1}) ... q(u_1)^-1 Phi(u_1, u_0)"""
        t = ONE
        for a, b in zip(seq, seq[1:]):
            t = s.q(b).inv() * s.phi(b, a) * t
        return t

    def satisfies1(s, u, z, v):
        """equation (1), for vectors of any length"""
        return s.phi(u, z) * s.q(z).inv() * s.phi(z, v) == s.phi(u, v)

    def same(s, u, v): return not any(minus(v, s.proj(v, u)))


def scale(u, l): return tuple(a * l for a in u)
def plus(u, v): return tuple(a + b for a, b in zip(u, v))
def minus(u, v): return tuple(a - b for a, b in zip(u, v))
def unit(i, n): return tuple(ONE if k == i else ZERO for k in range(n))


rnd = random.Random(20261221)
SIZE = {"Q": 1, "Q(i)": 2, "quaternions": 4, "quaternions, second involution": 4}


def number(kind, r=3):
    return H(*[Fr(rnd.randint(-r, r), rnd.randint(1, 2)) for _ in range(SIZE[kind])])


def vector(kind, f):
    while True:
        v = tuple(number(kind) for _ in range(f.n))
        if any(v) and f.q(v):
            return v


FORMS = [("Q", Form(conjugation, [ONE, ONE, H(2)])),
         ("Q(i)", Form(conjugation, [ONE, H(3), ONE, ONE])),
         ("quaternions", Form(conjugation, [ONE, ONE, H(2)])),
         ("quaternions, second involution", Form(twisted, [ONE, H(1, 1), H(3, 0, 0, 1)]))]


# ------------------------------------------------------------------ A, B
def part_a(kind, f, n=150):
    a1 = a2 = a3 = True
    rev = True
    m = yes = 0
    while m < n:
        v, w, t = vector(kind, f), vector(kind, f), vector(kind, f)
        u, z = f.left(t, w), scale(f.left(v, w), nonzero(kind))
        if not (any(u) and any(z) and f.q(u) and f.q(z) and f.phi(u, v)):
            continue
        m += 1
        qu, qz = f.q(u).inv(), f.q(z).inv()
        a1 &= qu * f.phi(u, v) == (qu * f.phi(u, z)) * (qz * f.phi(z, v)) and f.satisfies1(u, z, v)
        rev &= qu * f.phi(u, v) == (qz * f.phi(z, v)) * (qu * f.phi(u, z))
        for y in (z, vector(kind, f)):
            if not (f.phi(u, y) and f.phi(y, v)):
                continue
            r = minus(v, f.proj(v, y))
            holds = f.satisfies1(u, y, v)
            yes += holds
            a2 &= holds == (not f.phi(u, r))
            if holds and any(r) and f.q(r):
                a2 &= f.same(f.left(v, r), y)
            a3 &= holds == f.satisfies1(v, y, u)
    return a1, a2 and yes >= n, a3, rev


def walk(kind, f, e, k):
    """a return at e through k random states"""
    while True:
        s = [e] + [vector(kind, f) for _ in range(k)] + [e]
        if all(f.phi(b, a) for a, b in zip(s, s[1:])):
            return s


def part_b(kind, f, n=100):
    e = unit(0, f.n)
    b1 = b2 = b3 = True
    order = True
    done = 0
    for _ in range(n):
        U, V = walk(kind, f, e, rnd.randint(1, 3)), walk(kind, f, e, rnd.randint(1, 3))
        W = [e] + [scale(x, l) for x, l in ((x, nonzero(kind)) for x in U[1:-1])] + [e]
        tu, tv = f.tau(U), f.tau(V)
        b1 &= f.tau(W) == tu
        b2 &= f.tau(U + V[1:]) == tv * tu
        order &= f.tau(U + V[1:]) == tu * tv
        if f.star is conjugation:
            pi = Fr(1)
            for a, b in zip(U, U[1:]):
                pi *= f.phi(a, b).norm() / (f.q(a).c[0] * f.q(b).c[0])
            b2 &= pi == tu.norm()
        i = rnd.randrange(len(U) - 1)
        x, y = U[i], U[i + 1]
        b = f.left(vector(kind, f), y)
        if any(b) and f.q(b):
            z = f.left(x, b)
            if any(z) and f.q(z):
                b3 &= f.tau(U[:i + 1] + [z] + U[i + 1:]) == tu
                done += 1
    return b1, b2, b3 and done > n // 2, order


def nonzero(kind):
    while True:
        x = number(kind)
        if x:
            return x


# ------------------------------------------------------------------ C, D
def part_c1(kind, f, n=100):
    e = unit(0, f.n)
    ok = rev = True
    m = 0
    while m < n:
        w, l = (ZERO,) + vector(kind, f)[1:], number(kind)
        if not any(w):
            continue
        s, ls = f.q(w), f.star(l)
        x, y, z = ONE + ls * s * l, ONE + ls * s, ONE + s
        if not (x and y and z):
            continue
        m += 1
        got = f.tau([e, plus(e, w), plus(e, scale(w, l)), e])
        ok &= got == x.inv() * y * z.inv()
        rev &= got == z.inv() * y * x.inv()
    return ok, rev


def part_c2(kind, n=60):
    """N = 2: q(w) = 1 and tan 45 = 1. N = 3: q(w) = 3, so that the unit vector is w/sqrt3, with
    tan 30 = 1/sqrt3 and tan 60 = sqrt3."""
    ok = True
    for _ in range(n):
        x = nonzero(kind)
        sign = rnd.choice((1, -1))
        zeta = H(*[sign * c / x.norm() for c in (x * x).c])
        ok &= zeta.norm() == 1
        for N, d, tans in ((2, 1, [1]), (3, 3, [Fr(1, 3), 1])):
            f = Form(conjugation, [ONE, H(d), ONE])
            e, w = unit(0, 3), unit(1, 3)
            up = [plus(e, scale(w, H(t))) for t in tans]
            down = [plus(w, scale(e, zeta * H(t * d))) for t in tans]
            cos2 = Fr(1, 2) if N == 2 else Fr(3, 4)
            ok &= f.tau([e] + up + [w] + down + [e]) == zeta * H(cos2 ** N)
    return ok


def part_d(kind, f, n=100):
    e = unit(0, f.n)
    d1 = d2 = d3 = True
    other = True
    m = 0
    while m < n:
        w0, l, nu, k = (ZERO,) + vector(kind, f)[1:], nonzero(kind), nonzero(kind), rnd.randint(1, 3)
        if not any(w0) or not f.q(w0) or not ONE + f.q(w0):
            continue
        t = f.q(w0)
        w = scale(w0, l)
        s = f.q(w)
        nk = ONE
        for _ in range(k):
            nk = nk * nu
        wk = scale(w0, nk)
        sk = f.q(wk)
        if not (ONE + s and ONE + s.inv() and ONE + sk):
            continue
        m += 1
        y, y1 = plus(e, w), minus(e, scale(w, s.inv()))
        d1 &= f.tau([e, y, e]) == (ONE + s).inv() and not f.phi(y, y1)
        d1 &= f.q(scale(w, s.inv())) == s.inv()
        got = f.tau([e, plus(e, w0), w0, plus(e, wk), e])
        star_k = f.star(nk)
        d2 &= got == (ONE + sk).inv() * star_k * t * (ONE + t).inv()
        other &= got == (ONE + sk).inv() * nk * t * (ONE + t).inv()
        mu = t.inv() * f.star(l)
        u, v = plus(e, scale(w0, mu)), plus(e, w0)
        d3 &= f.phi(u, v) == ONE + l and f.q(u) == ONE + f.star(mu) * t * mu
        d3 &= f.star(mu) * t * mu == l * t.inv() * f.star(l)
    return d1, d2, d3, other


# ------------------------------------------------------------------ numbers a + b sqrt2
class S:
    __slots__ = ("a", "b")

    def __init__(s, a, b=0): s.a, s.b = Fr(a), Fr(b)
    def __add__(s, o): return S(s.a + o.a, s.b + o.b)
    def __sub__(s, o): return S(s.a - o.a, s.b - o.b)
    def __mul__(s, o): return S(s.a * o.a + 2 * s.b * o.b, s.a * o.b + s.b * o.a)
    def norm(s): return s.a * s.a - 2 * s.b * s.b                    # sigma_1 times sigma_2
    def inv(s): return S(s.a / s.norm(), -s.b / s.norm())
    def __eq__(s, o): return (s.a, s.b) == (o.a, o.b)
    def __bool__(s): return bool(s.a or s.b)

    def sign(s, e):
        """sign of a + e b sqrt2, for e = 1 and e = -1"""
        a, b = s.a, e * s.b
        if a >= 0 and b >= 0:
            return int(bool(a or b))
        if a <= 0 and b <= 0:
            return -1
        d = a * a - 2 * b * b
        return (1 if d > 0 else -1) * (1 if a > 0 else -1)


def dot(u, v):
    t = S(0)
    for a, b in zip(u, v):
        t = t + a * b
    return t


def born2(u, v): return dot(u, v) * dot(u, v) * (dot(u, u) * dot(v, v)).inv()


def vector2(n):
    while True:
        v = tuple(S(rnd.randint(-3, 3), rnd.randint(-2, 2)) for _ in range(n))
        if any(v):
            return v


def part_e():
    a, x, y = (S(1), S(0), S(0), S(0)), (S(1), S(1, 1), S(0), S(0)), (S(1), S(1), S(0), S(0))
    d = born2(a, x) - born2(a, y)
    return born2(a, x) == S(4, 2).inv() and born2(a, y) == S(Fr(1, 2)) and d.sign(1) < 0 < d.sign(-1)


# ------------------------------------------------------------------ F, over Q(i)^4 and Q(sqrt2)^4
F4 = Form(conjugation, [ONE] * 4)


def ray(v):
    i = next(c for c in v if c).inv()
    return tuple(c * i for c in v)


A4 = unit(0, 4)


def born4(u, v): return F4.phi(u, v).norm() / (F4.q(u).c[0] * F4.q(v).c[0])


def product4(seq):
    r = Fr(1)
    for u, v in zip(seq, seq[1:]):
        r *= born4(u, v)
    return r


def turns(seq):
    """turns that avoid a: x_{i-1} != x_{i+1}, and none of x_{i-1}, x_i, x_{i+1} is a"""
    return sum(1 for i in range(1, len(seq) - 1) if A4 not in seq[i - 1:i + 2] and seq[i - 1] != seq[i + 1])


def all_turns(seq): return sum(1 for i in range(1, len(seq) - 1) if seq[i - 1] != seq[i + 1])


def state4(): return ray(vector("Q(i)", F4))


def way_to_a(x, avoid=()):
    """a sequence from x to a whose second state is not in avoid"""
    while True:
        c = state4()
        if c not in avoid and c not in (x, A4) and F4.phi(x, c) and F4.phi(c, A4):
            return [x, c, A4]


def part_f1(count, n=300):
    """rule (R2) for the ranking by pi exp(-count), and additivity"""
    ok = True
    kinds = {"none": 0, "a": 0}
    while min(kinds.values()) < n:
        x, b, t = state4(), state4(), state4()
        if kinds["none"] >= n:
            x = A4
        if x == b or not F4.phi(x, b):
            continue
        z, y = F4.left(x, b), F4.left(t, b)
        if not any(y):
            continue
        z, y = ray(z), ray(y)
        if y == z or not F4.phi(x, y):
            continue
        if A4 in (x, y, z):
            if not (F4.phi(A4, x) and F4.phi(y, A4)):
                continue
            P, R = ([A4, x] if x != A4 else [A4]), ([y, A4] if y != A4 else [A4])
            kinds["a"] += 1
        else:
            P, R = way_to_a(z)[::-1] + [x], way_to_a(y, avoid=(x, z))
            kinds["none"] += 1
        one, two = P + R, P + [z] + R
        ok &= product4(one) == product4(two) and count(one) == count(two)
    for _ in range(100):
        U, V = way_to_a(state4()), way_to_a(state4())
        U, V = [A4] + U if F4.phi(A4, U[0]) and U[0] != A4 else [A4, U[1], A4], [A4, V[1], A4]
        ok &= count(U + V[1:]) == count(U) + count(V)
    return ok


def part_f1_fails():
    e1, e2, e3 = unit(0, 4), unit(1, 4), unit(2, 4)
    x, w = plus(e1, e2), e2
    P, Q = [e1, plus(e1, e3), x], [e1, ray(minus(e1, e2)), w, x]
    R, T = [x, w, x, e1], [x, e1]
    value = lambda X, Y: (product4(X + Y[1:]), turns(X + Y[1:]))
    return product4(P) == product4(Q), value(P, R) == value(Q, R), value(P, T) == value(Q, T)


def f3(p): return 3 * p * p - 2 * p ** 3


def part_f2():
    grid = [Fr(k, 60) for k in range(61)]
    e = [unit(i, 4) for i in range(4)]
    x, b, z, y = plus(e[0], e[1]), e[1], e[0], plus(e[0], e[2])
    chain = born4(x, y) == born4(x, z) * born4(z, y) and F4.same(F4.left(x, b), z) and not F4.phi(b, y)
    shape = all(f3(1 - p) == 1 - f3(p) for p in grid) and all(f3(p) < f3(r) for p, r in zip(grid, grid[1:]))
    return shape and chain, f3(born4(x, y)) == f3(born4(x, z)) * f3(born4(z, y))


def part_f3(n=200):
    """on a line through a, one of y and y' has weight at most 1/2 at a"""
    ok = True
    for _ in range(n):
        l = nonzero("Q(i)")
        y, y1 = plus(A4, scale(unit(1, 4), l)), minus(A4, scale(unit(1, 4), l.conj().inv()))
        ok &= not F4.phi(y, y1) and min(born4(A4, y), born4(A4, y1)) <= Fr(1, 2)
        ok &= born4(A4, y) + born4(A4, y1) == 1
    return ok


def order_at_2_plus_i(z):
    """exponent of the prime 2+i in a number of Q(i)"""
    den = z.c[0].denominator * z.c[1].denominator

    def val(x, y):
        k = 0
        while (2 * x + y) % 5 == 0 and (2 * y - x) % 5 == 0:
            x, y, k = (2 * x + y) // 5, (2 * y - x) // 5, k + 1
        return k
    return val(int(z.c[0] * den), int(z.c[1] * den)) - val(den, 0)


def chi(z): return order_at_2_plus_i(z) - order_at_2_plus_i(z.conj())


def part_f4(n=200):
    e1, e2 = unit(0, 4), unit(1, 4)
    U = [e1, plus(e1, scale(e2, H(1, -1))), plus(e1, e2), e1]
    t, r = F4.tau(U), F4.tau(U[::-1])
    ok = chi(t) != 0 and chi(r) == -chi(t) and t.norm() == r.norm() < 1
    for _ in range(n):
        y = state4()
        x, z = nonzero("Q(i)"), nonzero("Q(i)")
        ok &= chi(x * z) == chi(x) + chi(z) and chi(H(rnd.randint(1, 50))) == 0
        if F4.phi(A4, y):
            s = F4.tau([A4, y, A4])
            ok &= s.c[1:] == (0, 0, 0) and s.c[0] > 0
    return ok


def part_f5(n=200):
    ok, m = True, 0
    while m < n:
        x, b, t = vector2(4), vector2(4), vector2(4)
        off = lambda v: tuple(c - d * dot(b, v) * dot(b, b).inv() for c, d in zip(v, b))
        z, y = off(x), off(t)
        if not (any(z) and any(y) and dot(x, y)):
            continue
        m += 1
        ok &= born2(x, y) == born2(x, z) * born2(z, y)
        g = born2(x, y).norm()
        parallel = dot(x, y) * dot(x, y) == dot(x, x) * dot(y, y)
        ok &= 0 < g < 1 or (parallel and g == 1)
    small = True
    a, power = (S(1), S(0), S(0), S(0)), S(1)
    for _ in range(20):
        power = power * S(1, 1)
    for _ in range(20):
        w = (S(0),) + vector2(3)
        if any(w):
            p = born2(a, tuple(c + d * power for c, d in zip(a, w)))
            small &= p.norm() < Fr(1, 10 ** 9) and (S(1) - p).norm() < Fr(1, 10 ** 9)
            small &= p.sign(1) > 0 and p.sign(-1) > 0
    return ok, small


# ------------------------------------------------------------------ G
def tensor(u, v): return tuple(a * b for a in u for b in v)


def part_g(third=Fr(1, 4)):
    f = Form(conjugation, [ONE] * 2)
    p = lambda u, v: f.phi(u, v).norm() / (f.q(u).c[0] * f.q(v).c[0])
    a, u, r = (ONE, ZERO), (ONE, ONE), (ONE, H(3))
    weights = (p(r, a), p(r, u) * p(u, a), p(a, u) ** 2) == (Fr(1, 10), Fr(4, 10), third)
    implied = F4.satisfies1(tensor(a, a), tensor(u, u), tensor(r, a))
    step = [tensor(r, a), tensor(a, a)]
    way = [tensor(r, a), tensor(u, a), tensor(u, u), tensor(a, u), tensor(a, a)]
    none = not f.satisfies1(a, u, r)
    return weights and implied and F4.tau(step) == F4.tau(way) and none


# ------------------------------------------------------------------ run
for kind, f in FORMS:
    a1, a2, a3, _ = part_a(kind, f)
    check(f"A {kind}: A1 to A3 on 150 triples", a1 and a2 and a3)
for kind, f in FORMS:
    b1, b2, b3, _ = part_b(kind, f)
    check(f"B {kind}: B1 to B3 on 100 pairs of returns", b1 and b2 and b3)
for kind, f in FORMS:
    check(f"C1 {kind}: the return through e+w and e+w lambda, 100 cases", part_c1(kind, f)[0])
for kind in ("Q", "Q(i)", "quaternions"):
    check(f"C2 {kind}: Lemma 10 for N = 2 and N = 3, 60 unit scalars", part_c2(kind))
for kind, f in FORMS:
    d1, d2, d3, _ = part_d(kind, f)
    check(f"D {kind}: D1 to D3, 100 cases", d1 and d2 and d3)
check("E  Theorem 5: p(a,x) = 1/(4+2 sqrt2), below 1/2 for one embedding and above it for the other", part_e())
check("F1 (R1): the ranking by pi exp(-k) satisfies (R2), 600 cases, and k is additive on returns", part_f1(turns))
same_product, tie, tie_after = part_f1_fails()
check("F1 (R1): equal products; PR ties with QR for R = (x,w,x,a) and not for R = (x,a)",
      same_product and tie and not tie_after)
shape, multiplicative = part_f2()
check("F2 (R2): 3p^2-2p^3 is increasing, takes 1-p to one minus its value, and breaks the chain law",
      shape and not multiplicative)
check("F3 (R3): on every line one alternative has weight at most 1/2", part_f3())
check("F4 (R4): chi separates a return from its reverse, and is trivial on single returns", part_f4())
f5, small = part_f5()
check("F5 (R5): sigma_1(p) sigma_2(p) obeys the chain law and is below 1 for different states", f5)
check("F5 (R5): both alternatives have values below 10^-9 at y = <e_1 + w(1+sqrt2)^20>", small)
check("G  Remark 16: 1/10 = 4/10 times 1/4, and u x u is implied between r x a and a x a", part_g())

if MUTATE:
    kind, f = FORMS[2]
    altered("(9) with its two factors interchanged", part_a(kind, f)[3])
    altered("tau of U followed by V taken as tau_U tau_V", part_b(kind, f)[3])
    altered("the amplitude in C1 with its factors in the opposite order", part_c1(*FORMS[3])[1])
    altered("nu in place of its image under the involution in Step 1", part_d(kind, f)[3])
    altered("(R2) if all turns are counted, also those that meet a", part_f1(all_turns, 60))
    altered("a tie of P(x,a) and Q(x,a)", tie_after)
    altered("the chain law for 3p^2-2p^3", multiplicative)
    altered("the weight 1/2 for the detour in Remark 16", part_g(Fr(1, 2)))
    altered("sigma_1(p) alone small at y and at y'",
            all((S(Fr(1, 10 ** 6)) - v).sign(1) > 0 for v in
                (lambda p: (p, S(1) - p))(born2((S(1), S(0)), (S(1), S(1, 1) * S(1, 1) * S(1, 1))))))

print()
print(f"{len(results)} checks, {results.count(False)} failed")
if MUTATE:
    print(f"{len(mutations)} altered claims, {mutations.count(False)} missed")
sys.exit(0 if all(results) and all(mutations) else 1)
