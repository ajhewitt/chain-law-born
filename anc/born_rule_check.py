"""Checks for "The Born rule without probabilities" (A. Hewitt, 2026).

All arithmetic is exact (fractions.Fraction). The script checks identities and examples on random
data; it does not test the proofs, and no proof depends on it. Numbers refer to the paper.

Scalars. A rational quaternion a+bi+cj+dk; the rational numbers and Q(i) are inside. Two involutions
are used: conjugation, and x -> j conj(x) j^-1, for which not every value of the form is central.
Numbers a+b sqrt2 have a class of their own.

A  Implied states (Sections 2.2, 4.1, 4.2 and 4.6).
     A1  if u excludes b, then the state that the exclusion of b leaves of v is implied between v and
         u, and (13) holds, and so (1);
     A2  z satisfies (1) for u and v if and only if v - z q(z)^-1 Phi(z,v), which the exclusion of z
         leaves of v, is orthogonal to u; and then the exclusion of that vector leaves z of v;
     A3  (1) for u and v is (1) for v and u;
     A4  for the projections on the rays, (1) is P_y P_z P_x = P_y P_x.
T  Turning a step (Lemma 3.1).
     T1  for s and t orthogonal to e and to each other, r = (s+t) q(s)/(q(s)+q(t)) has the right angle
         (3), <e+r> is implied between <e> and <e+s>, and the chain law (2) holds;
     T2  y = <u> is implied between x and m = <u+t> for t orthogonal to x and y, and
         p(x,m) = p(x,y) p(y,m).
B  Amplitudes (Sections 4.1, 4.4 and 4.6).
     B1  tau does not depend on the vectors chosen for the states between the ends;
     B2  tau of U followed by V is tau_V tau_U, and pi(U) = |tau_U|^2;
     B3  inserting an implied state does not change tau.
C  Which numbers (Corollary 2), over Q, Q(i) and the rational quaternions, in dimension four.
     C1  the amplitude of (a, <e+s>, <e+t>, a) in the proof, and that a return read backwards has the
         conjugate amplitude;
     C2  over Q and Q(i) the amplitudes of any two returns commute, over the quaternions some do not;
         over Q the amplitude of a return is that of its reverse, over Q(i) and the quaternions some
         are not.
N  Nothing has to be cancelled (Section 4.5).
     N1  the six moves in the proof of Lemma 4.4, with (12), and the two inequalities for the angles;
     N2  the three implied states in part (i) of the proof of Lemma 4.5.
D  Scalars (Section 5.4).
     D1  (a,y,a) has the amplitude 1/(1+s), y' is the ray of e - w s^-1, and q(w s^-1) = s^-1;
     D2  the return of Step 1 has the amplitude stated there;
     D3  the values of the form in Step 3.
E  Two observers (Section 5.6): the two values at x and y.
R  The example of Sections 2.2 and 7 with x = (1,1,1) and y = (1,1,-1).
F  Each rule is needed (Section 6): the rankings for (R1), (R4), (R5) and (R6).
G  A second system (Remark 3.3): the weights 1/10, 4/10 and 1/4, and the implied state.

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


def part_c(kind, n=150):
    f, e, value, swapped, turned_round = Form(conjugation, [ONE] * 4), unit(0, 4), True, 0, 0
    for _ in range(n):
        s, t = (ZERO,) + vector(kind, f)[1:], (ZERO,) + vector(kind, f)[1:]
        if ONE + f.phi(t, s):
            U = [e, plus(e, s), plus(e, t), e]
            value &= f.tau(U) == (ONE + f.phi(t, s)) * (ONE + f.q(s)).inv() * (ONE + f.q(t)).inv()
        U, V = walk(kind, f, e, rnd.randint(1, 3)), walk(kind, f, e, rnd.randint(1, 3))
        value &= f.tau(U[::-1]) == f.tau(U).conj()
        swapped += f.tau(U + V[1:]) != f.tau(V + U[1:])
        turned_round += f.tau(U) != f.tau(U[::-1])
    return value, swapped, turned_round


# ------------------------------------------------------------------ T, N
def turned(f, e, s, t):
    """e + r with r = (s+t) q(s)/(q(s)+q(t))"""
    l = f.q(s).c[0] / (f.q(s).c[0] + f.q(t).c[0])
    return plus(e, scale(plus(s, t), H(l)))


def part_t(kind, f, n=100):
    """for forms with real values q and the conjugation as involution"""
    ok, equal = True, True
    p = lambda u, v: f.phi(u, v).norm() / (f.q(u).c[0] * f.q(v).c[0])
    m = 0
    while m < n:
        e, s, t = vector(kind, f), vector(kind, f), vector(kind, f)
        e = scale(e, f.phi(unit(0, f.n), e).inv()) if f.phi(unit(0, f.n), e) else e
        s = f.left(s, e)
        if not (any(s) and f.q(s)):
            continue
        t = f.left(f.left(t, e), s)
        if not (any(t) and f.q(t)):
            continue
        m += 1
        y, z = plus(e, s), turned(f, e, s, t)
        d = minus(z, e)
        ok &= not f.phi(e, s) and not f.phi(e, t) and not f.phi(s, t) and not f.phi(d, minus(s, d))
        ok &= f.satisfies1(y, z, e) and not f.phi(y, f.left(e, z)) and p(e, y) == p(e, z) * p(z, y)
        equal &= p(e, z) == p(e, y)
        x, u = e, y                                             # T2, with t orthogonal to x and u
        t = f.left(f.left(vector(kind, f), x), f.left(u, x))
        if any(t) and f.phi(x, u):
            v = plus(u, t)
            ok &= not f.phi(x, t) and not f.phi(u, t)
            ok &= f.satisfies1(x, u, v) and p(x, v) == p(x, u) * p(u, v)
    return ok, equal


class Gram:
    """vectors with rational coordinates in a basis with a given matrix of inner products"""
    def __init__(s, g): s.g = g
    def __call__(s, u, v): return sum(a * s.g[i][j] * b for i, a in enumerate(u) for j, b in enumerate(v))
    def implied(s, u, z, v): return s(u, z) * s(z, v) == s(z, z) * s(u, v) and s(u, v) != 0

    def positive(s):
        g, n = [list(map(Fr, row)) for row in s.g], len(s.g)
        for k in range(n):
            if g[k][k] <= 0:
                return False
            for i in range(k + 1, n):
                l = g[i][k] / g[k][k]
                g[i] = [a - l * b for a, b in zip(g[i], g[k])]
        return True


def part_n1(n=200, root=True):
    """basis e, d, c, c*, f; sigma^2 = s and mu^2 = 1 + delta are squares of rational numbers"""
    ok, m, tries = True, 0, 0
    while m < n and tries < 100000:
        tries += 1
        sigma, mu = Fr(rnd.randint(1, 12), rnd.randint(1, 8)), 1 + Fr(rnd.randint(1, 12), rnd.randint(1, 8))
        beta, g = Fr(rnd.randint(0, 12), 12), Fr(rnd.randint(-11, 11), 12)
        s, delta = sigma ** 2, mu ** 2 - 1
        F = s * (1 + beta * delta) + beta * delta * (1 - beta)
        cf = sigma * (1 + beta * delta) / (mu if root else 1)
        G = Gram([[1, 0, 0, 0, 0], [0, delta, 0, 0, 0], [0, 0, 1, g, cf], [0, 0, g, 1, sigma], [0, 0, cf, sigma, F]])
        if root and not G.positive():
            continue
        m += 1
        x, z = (1, 0, 0, 0, 0), (1, 1, 0, 0, 0)
        y, h, k = (1, 1, sigma * mu, 0, 0), (1, 0, 0, sigma, 0), (1, beta, 0, 0, 1)
        p = lambda u, v: G(u, v) ** 2 / (G(u, u) * G(v, v))
        ok &= G.implied(x, z, y) and G.implied(x, k, y) and G.implied(k, y, z)
        ok &= G.implied(x, h, k) and G.implied(h, k, z) and G.implied(h, x, z)
        ok &= p(z, y) == p(x, h) == 1 / (1 + s) and p(x, y) == p(x, z) * p(x, h)
        ok &= (1 + delta) * F - s * (1 + beta * delta) ** 2 == (1 - beta) * delta * (s * (1 + beta * delta) + beta * (1 + delta)) >= 0
        ok &= F - s == beta * delta * (s + 1 - beta) >= 0
    return ok and m == n


def part_n2(n=200):
    """unit vectors u, k, v in a real plane from the parametrization of the circle; the third basis
    vector has the length sqrt(rho-1), so that z = k + (0,0,1)"""
    ok = True
    circle = lambda t: ((1 - t * t) / (1 + t * t), 2 * t / (1 + t * t))
    for _ in range(n):
        a, b = Fr(rnd.randint(1, 19), 48), Fr(rnd.randint(1, 19), 48)
        u, k = circle(a), (Fr(1), Fr(0))
        u, v = (u[0], -u[1], 0), circle(b) + (0,)
        k = k + (0,)
        uv = u[0] * v[0] + u[1] * v[1]
        if uv <= 0:
            continue
        rho = u[0] * v[0] / uv
        G = Gram([[1, 0, 0], [0, 1, 0], [0, 0, rho - 1]])
        z = (1, 0, 1)
        ok &= rho > 1 and G.implied(u, z, v) and G.implied(u, k, z) and G.implied(z, k, v)
        ok &= G(k, z) ** 2 / G(z, z) == 1 / rho
    return ok


# ------------------------------------------------------------------ D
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


def born4(u, v): return F4.phi(u, v).norm() / (F4.q(u).c[0] * F4.q(v).c[0])


def state4(): return ray(vector("Q(i)", F4))


def matmul(A, B): return [[sum((x * y for x, y in zip(r, c)), ZERO) for c in zip(*B)] for r in A]


def projection(v):
    """the matrix of the projection on the ray of v, for the standard form"""
    n = F4.q(v).inv()
    return [[a * n * b.conj() for b in v] for a in v]


def part_a4(n=60):
    ok, m, yes = True, 0, 0
    while m < n:
        x, b, t = state4(), state4(), state4()
        z, y = F4.left(x, b), F4.left(t, b)
        if not (any(z) and any(y) and F4.phi(x, y)):
            continue
        m += 1
        for u in (z, state4()):
            Py, Pu, Px = projection(y), projection(u), projection(x)
            holds = F4.satisfies1(y, u, x)
            yes += holds
            ok &= holds == (matmul(Py, matmul(Pu, Px)) == matmul(Py, Px))
    return ok and yes >= n


def part_r():
    """amplitudes, implied states and the probabilities of Aharonov, Bergmann and Lebowitz"""
    f = Form(conjugation, [ONE] * 3)
    e = [unit(i, 3) for i in range(3)]
    r, a = (ONE, ONE, ONE), (ONE, ONE, H(-1))
    third = H(Fr(1, 3))
    amplitude = [f.phi(a, x) * f.phi(x, r) * third for x in e]                 # q(r) = q(a) = 3
    implied = [f.satisfies1(a, x, r) for x in e]
    prob = []
    for x in e:
        yes, no = (f.phi(a, x) * f.phi(x, r)).norm(), f.phi(a, minus(r, f.proj(r, x))).norm()
        prob.append(yes / (yes + no))
    left = f.same(f.left(r, (ZERO, ONE, ONE)), e[0]) and f.same(f.left(r, (ONE, ZERO, ONE)), e[1])
    exclude = not f.phi(a, (ZERO, ONE, ONE)) and not f.phi(a, (ONE, ZERO, ONE))
    ok = amplitude == [third, third, ZERO - third] and implied == [True, True, False]
    return ok and left and exclude and prob == [1, 1, Fr(1, 5)], prob[0] == prob[2]


def f3(p): return 3 * p * p - 2 * p ** 3


def part_f1():
    grid = [Fr(k, 60) for k in range(61)]
    e = [unit(i, 4) for i in range(4)]
    x, b, z, y = plus(e[0], e[1]), e[1], e[0], plus(e[0], e[2])
    chain = born4(x, y) == born4(x, z) * born4(z, y) and F4.same(F4.left(x, b), z) and not F4.phi(b, y)
    shape = all(f3(1 - p) == 1 - f3(p) for p in grid) and all(f3(p) < f3(r) for p, r in zip(grid, grid[1:]))
    return shape and chain, f3(born4(x, y)) == f3(born4(x, z)) * f3(born4(z, y))


def value4(seq):
    """the sum of the two images of the weight of a sequence, a rational number"""
    p = S(1)
    for u, v in zip(seq, seq[1:]):
        p = p * born2(u, v)
    return 2 * p.a


def part_f4(n=200):
    e1, e2 = (S(1), S(0), S(0), S(0)), (S(0), S(1), S(0), S(0))
    to = lambda l: tuple(a + l * b for a, b in zip(e1, e2))
    U, V, W = ([e1, to(l), e1] for l in (S(1, 1), S(1), S(1, -1)))
    values = (value4(U), value4(V), value4(U + W[1:]), value4(V + W[1:]))
    ok = values == (Fr(3, 4), Fr(1, 2), Fr(1, 32), Fr(3, 16))
    for _ in range(n):
        x, y = vector2(4), vector2(4)
        p, parallel = born2(x, y), dot(x, y) * dot(x, y) == dot(x, x) * dot(y, y)
        for e in (1, -1):
            ok &= p.sign(e) >= 0 and ((S(1) - p).sign(e) > 0 or parallel)
            near = born2(x, tuple(a + b * S(Fr(1, 10 ** 6)) for a, b in zip(x, y))) if any(x) else S(1)
            ok &= (near - S(Fr(999, 1000))).sign(e) > 0
    return ok, values[2] > values[3]


def lowest(poly):
    """sign of a polynomial in t for t positive and smaller than every positive rational number"""
    c = next((x for x in poly if x), 0)
    return (c > 0) - (c < 0)


def pmul(p, r):
    out = [Fr(0)] * (len(p) + len(r) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(r):
            out[i + j] += a * b
    return out


def psub(p, r):
    k = max(len(p), len(r))
    return [(p[i] if i < len(p) else 0) - (r[i] if i < len(r) else 0) for i in range(k)]


def part_f5(n=100):
    """vectors with polynomial entries; weights are quotients num/den with den positive"""
    poly = lambda: [Fr(rnd.randint(-3, 3)) for _ in range(rnd.randint(1, 3))]

    def inner(u, v):
        out = [Fr(0)]
        for a, b in zip(u, v):
            out = [x + y for x, y in zip(out + [Fr(0)] * 9, pmul(a, b) + [Fr(0)] * 9)][:9]
        return out
    ok, m = True, 0
    while m < n:
        u, v = [poly() for _ in range(4)], [poly() for _ in range(4)]
        num, den = pmul(inner(u, v), inner(u, v)), pmul(inner(u, u), inner(v, v))
        if not any(num) or not any(den):
            continue
        m += 1
        gap = psub(den, num)
        ok &= lowest(den) > 0 and lowest(num) > 0 and (lowest(gap) > 0 or not any(gap))
    power = [Fr(1)]
    for k in range(1, 40):
        power = pmul(power, pmul([1, 0, 1], [1, 0, 1]))                          # (1+t^2)^(2k)
        ok &= lowest(psub([Fr(2)], power)) > 0                                   # its inverse exceeds 1/2
    return ok


def part_f6(n=200):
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
for kind, f in FORMS[:3]:
    check(f"T {kind}: T1 and T2, 100 cases", part_t(kind, f)[0])
for kind, f in FORMS:
    b1, b2, b3, _ = part_b(kind, f)
    check(f"B {kind}: B1 to B3 on 100 pairs of returns", b1 and b2 and b3)
numbers = {kind: part_c(kind) for kind in ("Q", "Q(i)", "quaternions")}
for kind, (value, swapped, turned_round) in numbers.items():
    check(f"C {kind}: C1; of 150 pairs of returns {swapped} cannot be exchanged, and {turned_round} returns differ "
          "from their reverse", value and (swapped > 0) == (kind == "quaternions") and (turned_round > 0) == (kind != "Q"))
for kind, f in FORMS:
    d1, d2, d3, _ = part_d(kind, f)
    check(f"D {kind}: D1 to D3, 100 cases", d1 and d2 and d3)
check("N1: the six moves of Lemma 4.4 and the two inequalities, 200 cases", part_n1())
check("N2: the implied states in part (i) of Lemma 4.5, 200 cases", part_n2())
check("E  Section 5.6: p(a,x) = 1/(4+2 sqrt2), below 1/2 for one embedding and above it for the other", part_e())
check("A4: P_y P_z P_x = P_y P_x exactly when (1) holds, 60 implied states and 60 others", part_a4())
example, same_probability = part_r()
check("R  Sections 2.2 and 7: amplitudes 1/3, 1/3, -1/3; e_1 and e_2 implied; probabilities 1, 1, 1/5", example)
shape, multiplicative = part_f1()
check("F1 (R1): 3p^2-2p^3 is increasing, takes 1-p to one minus its value, and breaks the chain law",
      shape and not multiplicative)
f4, order_kept = part_f4()
check("F4 (R4): the values 3/4, 1/2, 1/32 and 3/16; both images of p are below 1, and near 1 for near states",
      f4 and not order_kept)
check("F5 (R5): p < 1 for different states over polynomials in t; powers of (1+t^2)^-2 stay above 1/2", part_f5())
f6, small = part_f6()
check("F6 (R6): sigma_1(p) sigma_2(p) obeys the chain law and is below 1 for different states", f6)
check("F6 (R6): both alternatives have values below 10^-9 at y = <e_1 + w(1+sqrt2)^20>", small)
check("G  Remark 3.3: 1/10 = 4/10 times 1/4, and u x u is implied between r x a and a x a", part_g())

if MUTATE:
    kind, f = FORMS[2]
    altered("(13) with its two factors interchanged", part_a(kind, f)[3])
    altered("tau of U followed by V taken as tau_U tau_V", part_b(kind, f)[3])
    altered("any two returns can be exchanged over the quaternions", numbers["quaternions"][1] == 0)
    altered("every return over Q(i) has the amplitude of its reverse", numbers["Q(i)"][2] == 0)
    altered("nu in place of its image under the involution in Step 1", part_d(kind, f)[3])
    altered("(12) with the square root of 1+delta left out", part_n1(root=False))
    altered("a turned step of the same weight as before", part_t(*FORMS[0])[1])
    altered("the order by the sum of the two images kept after a detour W", order_kept)
    altered("equal probabilities for e_1 and e_3 in the example of Section 2.2", same_probability)
    altered("the chain law for 3p^2-2p^3", multiplicative)
    altered("the weight 1/2 for the detour in Remark 3.3", part_g(Fr(1, 2)))
    altered("sigma_1(p) alone small at y and at y'",
            all((S(Fr(1, 10 ** 6)) - v).sign(1) > 0 for v in
                (lambda p: (p, S(1) - p))(born2((S(1), S(0)), (S(1), S(1, 1) * S(1, 1) * S(1, 1))))))

print()
print(f"{len(results)} checks, {results.count(False)} failed")
if MUTATE:
    print(f"{len(mutations)} altered claims, {mutations.count(False)} missed")
sys.exit(0 if all(results) and all(mutations) else 1)
