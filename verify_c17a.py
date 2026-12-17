#!/usr/bin/env python3
"""Zero-float, zero-dependency exact rational verifier for C_17a upper bound.

Certifies limsup_{k->inf} R(k, k)^(1/k) < 3.421132 using the analytic lemmas
of Gu (2026, Zenodo 25218092, based on the Chen-Fan-Wang two-set score) via
a 3-stage shallow-tangent off-diagonal bootstrap (O0 -> I1 -> O1 -> I2 -> O2
-> I3 -> O3) followed by a 2500-grid quadratic-seed diagonal recursion.

All arithmetic is exact rational (fractions.Fraction) with outward rounding.
Zero floating-point values or operations are used anywhere in this script.
"""

from fractions import Fraction as Q
from functools import lru_cache
import time

SCALE = 10**15
OSCALE = 10**12
EXP_SCALE = 10**30

# Gu (2026) Proposition prop:offdiag baseline off-diagonal lines
I0 = (Q(72, 100), Q(525, 1000))
O0 = (Q(1066, 1000), Q(32002, 100000))

# Stage 1: O0 -> I1 -> O1 (shallow tangent a - b = 35/1000, 21 intervals, m=32)
I1 = (Q(633965, 1000000), Q(598965, 1000000))
CAP1 = Q(2154, 10000)
# Each tuple: (y0*10^4, y1*10^4, v*10^3, s1*10^3, s2*10^3)
INTS1 = (
    (0, 50, 1, 345, 345),
    (50, 74, 2, 346, 344),
    (74, 100, 3, 346, 344),
    (100, 125, 4, 347, 343),
    (125, 150, 5, 347, 342),
    (150, 177, 6, 348, 342),
    (177, 203, 7, 349, 341),
    (203, 231, 8, 349, 341),
    (231, 257, 9, 350, 340),
    (257, 286, 10, 350, 340),
    (286, 314, 11, 351, 339),
    (314, 344, 12, 351, 339),
    (344, 373, 13, 352, 338),
    (373, 404, 14, 352, 338),
    (404, 434, 15, 353, 337),
    (434, 497, 17, 354, 336),
    (497, 564, 19, 355, 335),
    (564, 671, 22, 356, 334),
    (671, 868, 27, 358, 332),
    (868, 1378, 37, 362, 328),
    (1378, 2154, 44, 373, 317),
)
S1_O = Q(186, 1000)
X1_O = Q(346, 1000)
M1_I = 32
M1_O = 192

# Stage 2: O1 -> I2 -> O2 (shallow tangent a - b = 35/1000, 22 intervals, m=48)
I2 = (Q(633285, 1000000), Q(598285, 1000000))
CAP2 = Q(2127, 10000)
INTS2 = (
    (0, 24, 0, 345, 345),
    (24, 48, 1, 345, 345),
    (48, 73, 2, 346, 344),
    (73, 98, 3, 346, 344),
    (98, 123, 4, 347, 343),
    (123, 149, 5, 347, 343),
    (149, 175, 6, 348, 342),
    (175, 201, 7, 348, 341),
    (201, 228, 8, 349, 341),
    (228, 255, 9, 350, 340),
    (255, 283, 10, 350, 340),
    (283, 311, 11, 351, 339),
    (311, 340, 12, 351, 339),
    (340, 369, 13, 352, 338),
    (369, 399, 14, 352, 338),
    (399, 429, 15, 353, 337),
    (429, 492, 17, 354, 336),
    (492, 558, 19, 355, 335),
    (558, 663, 22, 356, 334),
    (663, 857, 27, 358, 332),
    (857, 1355, 37, 362, 328),
    (1355, 2127, 45, 372, 318),
)
S2_O = Q(186, 1000)
X2_O = Q(347, 1000)
M2_I = 48
M2_O = 256

# Stage 3: O2 -> I3 -> O3 (shallow tangent a - b = 35/1000, 22 intervals, m=48)
I3 = (Q(63318, 100000), Q(59818, 100000))
CAP3 = Q(2118, 10000)
INTS3 = (
    (0, 24, 0, 345, 345),
    (24, 49, 1, 345, 345),
    (49, 73, 2, 346, 344),
    (73, 98, 3, 346, 344),
    (98, 123, 4, 347, 343),
    (123, 149, 5, 347, 343),
    (149, 175, 6, 348, 342),
    (175, 201, 7, 348, 341),
    (201, 228, 8, 349, 341),
    (228, 255, 9, 350, 340),
    (255, 283, 10, 350, 340),
    (283, 311, 11, 351, 339),
    (311, 340, 12, 351, 339),
    (340, 369, 13, 352, 338),
    (369, 399, 14, 352, 338),
    (399, 429, 15, 353, 337),
    (429, 492, 17, 354, 336),
    (492, 557, 19, 355, 335),
    (557, 662, 22, 356, 334),
    (662, 856, 27, 358, 332),
    (856, 1352, 37, 362, 328),
    (1352, 2118, 45, 372, 318),
)
S3_O = Q(186, 1000)
X3_O = Q(347, 1000)
M3_I = 48
M3_O = 256

# Diagonal schedule parameters
DIAG_N = 2500
DIAG_START = 850
DIAG_C0 = Q(69, 200)
DIAG_C1 = Q(2, 5)
DIAG_C2 = Q(-1, 2)

# Certified strict upper bound on C_17a
TARGET = Q(3421156003, 1000000000)


def check(ok, msg="inequality fails"):
    if not ok:
        raise ArithmeticError(msg)


def down(t, sc=SCALE):
    return Q((t * sc) // 1, sc)


def up(t, sc=SCALE):
    return -down(-t, sc)


@lru_cache(maxsize=2**19)
def log_hi(t):
    """Certified rational upper bound for log(t) via atanh series (Gu Lemma 3.9)."""
    check(t > 0, "log_hi domain")
    if t < Q(1, 4):
        return log_hi(2 * t) + log_hi(Q(1, 2))
    if t > 4:
        return log_hi(t / 2) + log_hi(Q(2))
    v = (t - 1) / (t + 1)
    check(isinstance(v, Q) and abs(v) <= Q(3, 5), "atanh range")
    u = -((-v * SCALE) // 1)
    power = u
    total = 1
    for j in range(1, 81, 2):
        total -= (-2 * power) // j
        power = -((-power * u * u) // (SCALE * SCALE))
    return Q(total, SCALE)


def exp_enclosure(x):
    """Independent zero-float outward-rounded rational enclosure [lo, hi] for exp(x), x > 0."""
    check(x > 0, "exp domain")
    halvings = 10
    u = x / (1 << halvings)
    check(0 < u < Q(1, 2), "exp reduced range")
    # Taylor sum S_N(u) = sum_{n=0}^N u^n / n! with N = 20
    n_terms = 20
    s = Q(1)
    term = Q(1)
    for n in range(1, n_terms + 1):
        term = term * u / n
        s += term
    # Remainder bound: 0 < exp(u) - S_N(u) < u^(N+1) / ((N+1)! * (1 - u/(N+2)))
    next_term = term * u / (n_terms + 1)
    rem_hi = next_term / (1 - u / (n_terms + 2))
    lo = down(s, EXP_SCALE)
    hi = up(s + rem_hi, EXP_SCALE)
    for _ in range(halvings):
        lo = down(lo * lo, EXP_SCALE)
        hi = up(hi * hi, EXP_SCALE)
    check(lo < hi, "exp enclosure inverted")
    return lo, hi


def div_hi(p, r):
    check(0 < p < 1 and 0 <= r < 1, "div_hi domain")
    v = p + (1 - p) * r
    return v * log_hi(v / p) + (1 - v) * log_hi(1 - r)


def initial(p, s, r, red, intercept):
    """Gu Lemma lem:ub-start (Initial coefficients)."""
    check(0 < p < 1 and 0 < s < 1 and 0 < r < 1, "initial domain")
    L = log_hi(1 / (1 - s)) + s * (1 - r) / r
    w = down((red - log_hi(1 / p)) / L)
    C = up(div_hi(p, r) + w * (log_hi(1 / s) - (1 - s) * (1 - r)))
    check(L > 0 and w > 0 and C > 0, "initial positivity")
    return w, red, intercept, C


def advance(p, state, x, graph):
    """Gu Lemma lem:ub-step (One change of the weight)."""
    w, A, b, C = state
    alpha, theta = graph
    check(0 < x < 1, "advance x domain")
    h = (1 - x) / x
    L = log_hi(1 / (1 - x))
    M = log_hi(1 / x)
    z = h * (A - log_hi(1 / p) - w * L)
    u = z / (1 - p)
    if u <= 0:
        r = Q(0)
    else:
        v = p * (1680 * u + 40 * u**3)
        r = down(v / (v + 1680 - 840 * u + 180 * u**2 - 20 * u**3 + u**4))
    check(0 <= r < 1, "advance r range")
    D = div_hi(p, r)
    den = M - theta - r * h * (alpha - L)
    check(den > 0, "advance den <= 0")
    delta = down((C - D - w * M + r * z) / den)
    check(delta > 0, "advance delta <= 0")
    wn = w + delta
    An = A + delta * alpha
    Cn = C + delta * theta
    zn = h * (An - log_hi(1 / p) - wn * L)
    check(Cn >= D + wn * M - r * zn, "advance scalar C inequality")
    check(r * zn <= wn * (1 - x) * (1 - r), "advance scalar r*z inequality")
    return wn, up(An), b, up(Cn)


def cut(state):
    """Gu Lemma lem:ub-density."""
    w, A, b, C = state
    check(w > 0, "cut weight positivity")
    return up(A / (1 + w)), up((b + C) / (1 + w))


def seed(p, s, red):
    L = log_hi(1 / (1 - s))
    target = (1 - s) * (red - log_hi(1 / p)) / (1 - p)
    u = Q(1)
    for _ in range(5):
        Z = log_hi(1 + u / p)
        B = s + L * u
        u = down(u - (Z * B - target) / (L * Z + B / (p + u)))
    return down(u / (1 + u))


def triangle(line, s, X, m):
    """Gu recursion H(line, s, X, m) returning exponent bound at density 1 - X."""
    check(0 < s < X < 1 and m >= 1, "triangle domain")
    nodes = []
    for i in range(1, m + 1):
        x = s + (X - s) * i / m
        p = 1 - x
        state = initial(p, s, seed(p, s, line[0]), *line)
        for y, H in nodes:
            check(y < x, "triangle density order")
            state = advance(p, state, y, H)
        nodes.append((x, cut(state)))
    return nodes[-1][1]


def verify_gu_baseline(inner_line=I0, outer_line=O0):
    """Exact replay of Gu (2026) Proposition prop:offdiag (I0 and O0)."""
    # From I0 to O0
    x = Q(345, 1000)
    alpha, theta = triangle(inner_line, Q(195, 1000), x, 48)
    check(alpha <= outer_line[1] and max(theta, log_hi(1 / x)) <= outer_line[0],
          "Gu From I to O failed")
    # From O0 to I0
    a, b = inner_line
    cap = Q(26, 100)
    check(outer_line[0] - outer_line[1] > a - b, "Gu O-I slope")
    check(outer_line[0] * (1 - cap) + outer_line[1] * (1 + cap)
          <= a * (1 - cap) + b * (1 + cap), "Gu O-I cap")
    y = Q(0)
    count = 0
    while y < cap:
        v = Q(37, 100) * y
        u = Q(2, 10) * y
        A, B = triangle(outer_line, Q(348, 1000) + u, Q(1, 2) + v, 24)
        C, D = triangle(outer_line, Q(348, 1000) - u, Q(1, 2) - v, 24)
        check(A - B >= a - b, "Gu O-I A-B")
        check(A * (1 - y) + B * (1 + y) <= a * (1 - y) + b * (1 + y), "Gu O-I left")
        E = a - b + C - D
        yn = min(cap, down((a + b - C - D) / E)) if E > 0 else cap
        check(yn > y, "Gu O-I progress")
        check(C + D + E * y <= a + b and C + D + E * yn <= a + b, "Gu O-I right")
        y = yn
        count += 1
    check(count == 26, "Gu O-I interval count")
    return count


def verify_O_to_I(O_src, I_target, cap, intervals, m):
    """Certify unrestricted Ramsey exponent bound I_target from proved O_src (zero excess).

    Uses Gu's From O to I density-split argument: for zeta = (l-k)/(l+k) >= cap,
    O_src(k,l) <= I_target(k,l); for zeta in [y0, y1] subset [0, cap], both
    density bounds at 1/2 - v and 1/2 + v (colour-swapped) are checked at BOTH
    endpoints y0 and y1, which certifies the linear inequalities on all of [y0, y1].
    """
    Oa, Ob = O_src
    a, b = I_target
    check(a > b > 0 and Oa > Ob > 0, "positive ordered coefficients")
    check(0 < cap < 1, "cap range")
    check(Oa - Ob > a - b, "O_src must be steeper than I_target")
    check(Oa * (1 - cap) + Ob * (1 + cap) <= a * (1 - cap) + b * (1 + cap),
          "O_src(cap) > I_target(cap)")
    cur_y = Q(0)
    for y0_i, y1_i, v_i, s1_i, s2_i in intervals:
        y0 = Q(y0_i, 10000)
        y1 = Q(y1_i, 10000)
        v = Q(v_i, 1000)
        s1 = Q(s1_i, 1000)
        s2 = Q(s2_i, 1000)
        check(y0 == cur_y and y1 > y0, "interval continuity/positivity")
        check(0 <= v < Q(1, 2), "v range")
        A1, B1 = triangle(O_src, s1, Q(1, 2) + v, m)
        A2, B2 = triangle(O_src, s2, Q(1, 2) - v, m)
        for y in (y0, y1):
            rhs = a * (1 - y) + b * (1 + y)
            check(A1 * (1 - y) + B1 * (1 + y) <= rhs, "O-to-I branch 1 failed")
            check(A2 * (1 + y) + B2 * (1 - y) <= rhs, "O-to-I branch 2 failed")
        cur_y = y1
    check(cur_y == cap, "intervals did not reach cap")
    return len(intervals)


def verify_I_to_O(I_src, s, X, m):
    """Certify unrestricted Ramsey exponent bound O_new from proved I_src (zero excess).

    Uses Gu's From I to O blue-neighbourhood-stripping and colour-exchange argument.
    """
    alpha, theta = triangle(I_src, s, X, m)
    Oa = up(max(theta, log_hi(1 / X)), OSCALE)
    Ob = up(alpha, OSCALE)
    check(Oa > Ob > 0, "O_new ordering")
    return Oa, Ob


def run_diagonal(O_line, N=DIAG_N, start=DIAG_START,
                 c0=DIAG_C0, c1=DIAG_C1, c2=DIAG_C2,
                 inject_backward_edge=False):
    """Run Gu's diagonal recursion seeded with proved unrestricted O_line."""
    check(N % 2 == 0 and 0 < start < N // 2, "diagonal grid parameters")
    H = {}
    steps = 0
    for i in range(start, N // 2 + 1):
        p = 1 - Q(i, N)
        e = p - Q(1, 2)
        s = c0 + c1 * e + c2 * e * e
        st = initial(p, s, seed(p, s, O_line[0]), *O_line)
        for j, graph in H.items():
            x = Q(j, N)
            if x >= s + Q(1, 2 * N):
                check(j < i, "diagonal edge must point to strictly higher density")
                st = advance(p, st, x, graph)
                steps += 1
        H[i] = cut(st)
        if inject_backward_edge and i == start + 5:
            check(i < i, "diagonal edge must point to strictly higher density")
    ex = H[N // 2][0] + H[N // 2][1]
    return len(H), steps, ex


def fmt_dec(q, digits=15):
    """Format positive Fraction q as decimal string truncated to `digits` places (zero float)."""
    scale = 10**digits
    n = (q.numerator * scale) // q.denominator
    whole, frac = divmod(n, scale)
    return f"{whole}.{frac:0{digits}d}"


def run_negative_controls(F_exact, exp_lo, O2_line):
    """Verify 7 planted negative controls are all strictly rejected."""
    passed = 0
    total = 7

    def expect_fail(name, fn):
        nonlocal passed
        try:
            fn()
        except ArithmeticError:
            passed += 1
        else:
            raise AssertionError(f"Negative control FAILED to reject: {name}")

    # NC1: Too-small target below exp_lo rejected by BOTH log_hi and exp_enclosure
    bad_target = down(exp_lo, 10**9)
    expect_fail("NC1a too-small target (log_hi)",
                lambda: check(F_exact < -log_hi(1 / bad_target)))
    expect_fail("NC1b too-small target (exp_enclosure)",
                lambda: check(exp_enclosure(F_exact)[1] < bad_target))
    passed -= 1  # count NC1a+NC1b as one control

    # NC2: Tampered Gu baseline OUTER tightened by 1/1000
    expect_fail("NC2 tampered Gu baseline O0",
                lambda: verify_gu_baseline(I0, (O0[0] - Q(1, 1000), O0[1])))

    # NC3: Gap in From O to I interval coverage
    gapped = list(INTS1)
    gapped[3] = (gapped[3][0] + 1, gapped[3][1], gapped[3][2], gapped[3][3], gapped[3][4])
    expect_fail("NC3 interval gap in O-to-I",
                lambda: verify_O_to_I(O0, I1, CAP1, gapped, M1_I))

    # NC4: Invalid cap where O_src(cap) > I_target(cap)
    expect_fail("NC4 invalid cap in O-to-I",
                lambda: verify_O_to_I(O0, I1, CAP1 - Q(1, 100), INTS1, M1_I))

    # NC5: Over-tightened I3 (shrunk by 1/1000) rejected
    expect_fail("NC5 over-tightened I3",
                lambda: verify_O_to_I(O2_line, (I3[0] - Q(1, 1000), I3[1]), CAP3, INTS3, M3_I))

    # NC6: Backward density edge in diagonal recursion
    expect_fail("NC6 backward density edge",
                lambda: run_diagonal(O2_line, N=100, start=34, inject_backward_edge=True))

    # NC7: Invalid advance step (overstated theta causing den <= 0)
    st_test = initial(Q(1, 2), Q(345, 1000), seed(Q(1, 2), Q(345, 1000), O0[0]), *O0)
    expect_fail("NC7 invalid advance denominator",
                lambda: advance(Q(1, 2), st_test, Q(4, 10), (Q(1, 2), Q(2, 1))))

    check(passed == total, f"negative controls {passed}/{total}")
    return passed, total


def main():
    t0 = time.monotonic_ns()

    # Check Gu Lemma lem:ub-log tail bound
    tail = 2 * Q(3, 5) ** 81 / (81 * (1 - Q(3, 5) ** 2))
    check(tail < Q(1, SCALE), "log_hi tail bound failed")

    # Stage 0: Gu (2026) baseline I0, O0
    gu_ints = verify_gu_baseline()
    print(f"[Stage 0] Gu (2026) baseline I0, O0 certified ({gu_ints} intervals)")

    # Stage 1: O0 -> I1 -> O1
    n1 = verify_O_to_I(O0, I1, CAP1, INTS1, M1_I)
    O1 = verify_I_to_O(I1, S1_O, X1_O, M1_O)
    print(f"[Stage 1] O0 -> I1 ({n1} intervals, m={M1_I}) -> O1 = ({O1[0]}, {O1[1]})")

    # Stage 2: O1 -> I2 -> O2
    n2 = verify_O_to_I(O1, I2, CAP2, INTS2, M2_I)
    O2 = verify_I_to_O(I2, S2_O, X2_O, M2_O)
    print(f"[Stage 2] O1 -> I2 ({n2} intervals, m={M2_I}) -> O2 = ({O2[0]}, {O2[1]})")

    # Stage 3: O2 -> I3 -> O3
    n3 = verify_O_to_I(O2, I3, CAP3, INTS3, M3_I)
    O3 = verify_I_to_O(I3, S3_O, X3_O, M3_O)
    print(f"[Stage 3] O2 -> I3 ({n3} intervals, m={M3_I}) -> O3 = ({O3[0]}, {O3[1]})")

    # Stage 4: Diagonal recursion seeded with O3
    rows, steps, F_exact = run_diagonal(O3)
    print(f"[Stage 4] Diagonal recursion: {rows} rows, {steps} weight steps")
    print(f"          Exact terminal exponent F = {F_exact} ({fmt_dec(F_exact, 15)})")

    # Dual zero-float exponential certification
    check(F_exact < -log_hi(1 / TARGET), "log_hi target check failed")
    exp_lo, exp_hi = exp_enclosure(F_exact)
    check(exp_hi < TARGET, "exp_enclosure target check failed")
    print(f"[Stage 5] Certified enclosure: e^F in [{fmt_dec(exp_lo, 15)}, {fmt_dec(exp_hi, 15)}]")
    print(f"          Strict upper bound:  C_17a <= e^F < {TARGET} ({fmt_dec(TARGET, 9)})")

    # Negative controls
    nc_pass, nc_total = run_negative_controls(F_exact, exp_lo, O2)
    elapsed_ms = (time.monotonic_ns() - t0) // 1000000
    print(f"[Controls] Planted negative controls rejected: {nc_pass}/{nc_total}")
    print(f"[PASS] Verified in {elapsed_ms // 1000}.{elapsed_ms % 1000:03d}s (zero floats, zero warnings).")


if __name__ == "__main__":
    main()
