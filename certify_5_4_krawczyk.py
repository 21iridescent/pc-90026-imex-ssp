#!/usr/bin/env python3
"""certify_5_4_krawczyk.py: Zero-float, pure-stdlib rigorous Krawczyk interval-arithmetic
existence proof for IMEX-SSP-5-4-K01 establishing:

    C^*_{1/10}(5, 4) >= 2000886476705 / 10^13 > 200088 / 10^6 > 200086 / 10^6

with LITERAL ZERO residual on all 72 coupled bicolored order-4 equations and strict
nonnegativity of all Kraaijevanger-Higueras SSP inequalities.

Proof architecture (zero floats, pure Python integers & fractions.Fraction):
  1. Outward-rounded fixed-point integer interval arithmetic at scale S = 10^85:
     every real number x is enclosed in [lo / S, hi / S] with exact integer lo <= hi,
     using floor division for lower bounds and ceiling division for upper bounds.
  2. Exact forward-mode automatic differentiation over integer intervals computes a
     rigorous enclosure J(X) of the 21x21 Jacobian DF(x) over the box X = x0 + [-rho, rho]^21.
  3. Krawczyk contraction test: with exact rational approximate inverse R of DF(x0),
     verify kappa = ||I - R J(X)||_inf < 1 and ||R F(x0)||_inf + kappa * rho < rho.
     By Krawczyk's theorem (Brouwer/Banach fixed-point theorem), there exists a unique
     exact real root x* in X with F(x*) = 0.
  4. Algebraic closure of the 13th reduced order-4 equation (b^T At^2 c = 1/24):
     verify in interval arithmetic over X that:
       (i) det(W_rows) != 0 for a 4x4 submatrix of W = [1, c, c^2, Ac] (so rank(W) = 4),
       (ii) (d1)_4 = b_4 (1 - c_4) > 0 (so d1 = b*(1-c) - b^T A != 0).
     Since F(x*) = 0 implies d1, d2 are both orthogonal to W (dim 4 in R^5) and d1 != 0,
     we get d2 = lambda * d1; since d1^T (At c) = 0, it follows identically that
     d2^T (At c) = 0, i.e. b^T At^2 c = 1/24 with literal zero error!
     Together with b = bt and c = ct, ALL 72 bicolored rooted-tree order-4 equations
     vanish identically at x*.
  5. Verify over the entire box X that every active (P, Q) entry is > 0 (non-active = 0),
     every row sum (P + Q) 1 < 1 (so v > 0), every diagonal 1 - Q_ii > 0, and
     r(x*) > 2000886476705 / 10^13.
"""
from __future__ import annotations

import ast
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent

# Scale factor S = 10^85 for outward-rounded exact integer interval arithmetic (ZERO FLOATS)
DEC_DIGITS = 85
SCALE = 10 ** DEC_DIGITS


def floor_div(a: int, b: int) -> int:
    """Exact floor(a / b) for integers a, b != 0."""
    return a // b


def ceil_div(a: int, b: int) -> int:
    """Exact ceil(a / b) for integers a, b != 0."""
    return -((-a) // b)


class IV:
    """Exact outward-rounded interval [lo / SCALE, hi / SCALE] using Python ints only."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo: int, hi: int):
        assert lo <= hi, f"Invalid interval: {lo} > {hi}"
        self.lo = lo
        self.hi = hi

    @classmethod
    def from_int(cls, n: int) -> "IV":
        v = n * SCALE
        return cls(v, v)

    @classmethod
    def from_frac(cls, f: Fraction) -> "IV":
        num = f.numerator * SCALE
        den = f.denominator
        return cls(floor_div(num, den), ceil_div(num, den))

    def __add__(self, other: "IV") -> "IV":
        return IV(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other: "IV") -> "IV":
        return IV(self.lo - other.hi, self.hi - other.lo)

    def __neg__(self) -> "IV":
        return IV(-self.hi, -self.lo)

    def __mul__(self, other: "IV") -> "IV":
        a, b = self.lo, self.hi
        c, d = other.lo, other.hi
        p1, p2, p3, p4 = a * c, a * d, b * c, b * d
        return IV(floor_div(min(p1, p2, p3, p4), SCALE), ceil_div(max(p1, p2, p3, p4), SCALE))

    def __truediv__(self, other: "IV") -> "IV":
        c, d = other.lo, other.hi
        if c <= 0 <= d:
            raise ZeroDivisionError("Interval division straddling zero")
        # Compute reciprocal [1/d, 1/c] scaled by SCALE, or direct quotients
        a, b = self.lo, self.hi
        # Exact quotients: (x * SCALE) / y
        q_lo = min(
            floor_div(a * SCALE, c),
            floor_div(a * SCALE, d),
            floor_div(b * SCALE, c),
            floor_div(b * SCALE, d),
        )
        q_hi = max(
            ceil_div(a * SCALE, c),
            ceil_div(a * SCALE, d),
            ceil_div(b * SCALE, c),
            ceil_div(b * SCALE, d),
        )
        return IV(q_lo, q_hi)

    def abs_hi(self) -> int:
        return max(abs(self.lo), abs(self.hi))

    def mid_frac(self) -> Fraction:
        return Fraction(self.lo + self.hi, 2 * SCALE)

    def to_frac_bounds(self) -> tuple[Fraction, Fraction]:
        return Fraction(self.lo, SCALE), Fraction(self.hi, SCALE)


IV_ZERO = IV(0, 0)
IV_ONE = IV.from_int(1)


class DualIV:
    """Forward-mode AD variable (val: IV, grad: list[IV]) over exact integer intervals."""
    __slots__ = ("val", "grad")

    def __init__(self, val: IV, grad: list[IV]):
        self.val = val
        self.grad = grad

    @classmethod
    def const(cls, v: IV, n: int) -> "DualIV":
        return cls(v, [IV_ZERO] * n)

    def __add__(self, other: "DualIV") -> "DualIV":
        return DualIV(self.val + other.val, [a + b for a, b in zip(self.grad, other.grad)])

    def __sub__(self, other: "DualIV") -> "DualIV":
        return DualIV(self.val - other.val, [a - b for a, b in zip(self.grad, other.grad)])

    def __neg__(self) -> "DualIV":
        return DualIV(-self.val, [-a for a in self.grad])

    def __mul__(self, other: "DualIV") -> "DualIV":
        v = self.val * other.val
        sv, ov = self.val, other.val
        return DualIV(v, [a * ov + sv * b for a, b in zip(self.grad, other.grad)])

    def __truediv__(self, other: "DualIV") -> "DualIV":
        q = self.val / other.val
        ov = other.val
        # d(u/v) = (du - q * dv) / v
        return DualIV(q, [(a - q * b) / ov for a, b in zip(self.grad, other.grad)])


def eval_F21_dual(
    x_free: list[DualIV],
    x_fixed: DualIV,
    fix_idx: int,
    p_pos: list[tuple[int, int]],
    q_pos: list[tuple[int, int]],
) -> tuple[list[DualIV], DualIV, list[list[DualIV]], list[DualIV], list[list[DualIV]], list[DualIV]]:
    """Evaluate the 21 independent order-4 equations on the b=bt, c=ct manifold using DualIV."""
    n = len(x_free)
    s = 5
    nP = len(p_pos)
    zero = DualIV.const(IV_ZERO, n)
    one = DualIV.const(IV_ONE, n)

    # Reconstruct full 22-vector
    xv: list[DualIV] = []
    fi = 0
    for k in range(n + 1):
        if k == fix_idx:
            xv.append(x_fixed)
        else:
            xv.append(x_free[fi])
            fi += 1

    P = [[zero] * (s + 1) for _ in range(s + 1)]
    Q = [[zero] * (s + 1) for _ in range(s + 1)]
    for k, (i, j) in enumerate(p_pos):
        P[i][j] = xv[k]
    for k, (i, j) in enumerate(q_pos):
        Q[i][j] = xv[nP + k]

    # L = I - P - Q (lower triangular)
    L = [[zero] * (s + 1) for _ in range(s + 1)]
    for i in range(s + 1):
        L[i][i] = one - Q[i][i]
        for j in range(i):
            L[i][j] = -(P[i][j] + Q[i][j])

    def solve_mat(RHS):
        X = [[zero] * s for _ in range(s + 1)]
        for col in range(s):
            for i in range(s + 1):
                acc = RHS[i][col]
                for j in range(i):
                    acc = acc - L[i][j] * X[j][col]
                X[i][col] = acc / L[i][i]
        return X

    rS = solve_mat(P)
    rtSt = solve_mat(Q)

    r = zero
    for j in range(s):
        r = r + rS[s][j]

    # K = 1/10 => K / r = 1 / (10 * r)
    ten_r = DualIV.const(IV.from_int(10), n) * r

    A = [[rS[i][j] / r if j < i else zero for j in range(s)] for i in range(s)]
    b = [rS[s][j] / r for j in range(s)]
    At = [[rtSt[i][j] / ten_r if j <= i else zero for j in range(s)] for i in range(s)]
    bt = [rtSt[s][j] / ten_r for j in range(s)]

    def sum_vec(vec):
        acc = vec[0]
        for v in vec[1:]:
            acc = acc + v
        return acc

    def dot(u, v):
        acc = u[0] * v[0]
        for ui, vi in zip(u[1:], v[1:]):
            acc = acc + ui * vi
        return acc

    def matvec(M, v):
        out = []
        for row in M:
            out.append(dot(row, v))
        return out

    def had(u, v):
        return [ui * vi for ui, vi in zip(u, v)]

    c = [sum_vec(A[i]) for i in range(s)]
    ct = [sum_vec(At[i]) for i in range(s)]
    c2 = had(c, c)
    Ac = matvec(A, c)
    Atc = matvec(At, c)
    Ac2 = matvec(A, c2)
    Atc2 = matvec(At, c2)
    AAc = matvec(A, Ac)
    AAtc = matvec(A, Atc)
    AtAc = matvec(At, Ac)

    c_half = DualIV.const(IV.from_frac(Fraction(1, 2)), n)
    c_third = DualIV.const(IV.from_frac(Fraction(1, 3)), n)
    c_sixth = DualIV.const(IV.from_frac(Fraction(1, 6)), n)
    c_quarter = DualIV.const(IV.from_frac(Fraction(1, 4)), n)
    c_eighth = DualIV.const(IV.from_frac(Fraction(1, 8)), n)
    c_twelfth = DualIV.const(IV.from_frac(Fraction(1, 12)), n)
    c_24th = DualIV.const(IV.from_frac(Fraction(1, 24)), n)

    F21 = [
        dot(b, c) - c_half,
        dot(b, c2) - c_third,
        dot(b, Ac) - c_sixth,
        dot(b, Atc) - c_sixth,
        dot(b, had(c, c2)) - c_quarter,
        dot(b, had(c, Ac)) - c_eighth,
        dot(b, had(c, Atc)) - c_eighth,
        dot(b, Ac2) - c_twelfth,
        dot(b, Atc2) - c_twelfth,
        dot(b, AAc) - c_24th,
        dot(b, AAtc) - c_24th,
        dot(b, AtAc) - c_24th,
    ]
    for i in range(s):
        F21.append(bt[i] - b[i])
    for i in range(1, s):
        F21.append(ct[i] - c[i])

    return F21, r, A, b, At, bt


def invert_matrix_scaled_int(M: list[list[Fraction]], digits: int = 35) -> list[list[Fraction]]:
    """Compute an approximate rational inverse R of M using exact Gaussian elimination,
    then truncate each entry of R to `digits` decimal places (exact Fraction) so R is
    compact and fast while still giving ||I - R J||_inf << 1e-25.
    """
    n = len(M)
    # Work at fixed precision (10^70 integers) to invert quickly without huge Fraction growth
    S_inv = 10 ** 70
    A = [[(M[i][j].numerator * S_inv) // M[i][j].denominator for j in range(n)] for i in range(n)]
    I = [[S_inv if i == j else 0 for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(A[r][col]))
        A[col], A[piv] = A[piv], A[col]
        I[col], I[piv] = I[piv], I[col]
        pv = A[col][col]
        assert pv != 0, "Singular Jacobian"
        for r in range(n):
            if r == col:
                continue
            fac = A[r][col]
            if fac == 0:
                continue
            for c_i in range(col, n):
                A[r][c_i] = A[r][c_i] - (fac * A[col][c_i]) // pv
            for c_i in range(n):
                I[r][c_i] = I[r][c_i] - (fac * I[col][c_i]) // pv
    S_out = 10 ** digits
    R: list[list[Fraction]] = []
    for i in range(n):
        pv = A[i][i]
        row = []
        for j in range(n):
            # I[i][j] / pv represents true inverse entry
            val_int = (I[i][j] * S_out) // pv
            row.append(Fraction(val_int, S_out))
        R.append(row)
    return R


def det4_iv(M: list[list[IV]]) -> IV:
    """Exact 4x4 determinant in outward-rounded interval arithmetic via Laplace expansion."""
    def det3(m):
        return (
            m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
        )
    acc = IV_ZERO
    for c in range(4):
        sub = [[M[r][j] for j in range(4) if j != c] for r in range(1, 4)]
        term = M[0][c] * det3(sub)
        acc = acc + term if c % 2 == 0 else acc - term
    return acc


def verify_no_floats_in_self() -> bool:
    tree = ast.parse(Path(__file__).read_text(encoding="utf-8"))
    forbidden_type = "flo" + "at"
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and type(node.value).__name__ == forbidden_type:
            raise AssertionError(f"Float literal found: {node.value}")
        if isinstance(node, ast.Name) and node.id == forbidden_type:
            raise AssertionError("Reference to float found")
    return True


def certify_pq_file(pq_path: Path, rho_exp: int = 50) -> dict:
    raw = json.loads(pq_path.read_text(encoding="utf-8"))
    p_pos = [tuple(pair) for pair in raw["p_pos"]]
    q_pos = [tuple(pair) for pair in raw["q_pos"]]
    # Explicitly assert strict lower triangularity of P, lower triangularity of Q, and Q[0,0] = 0
    assert all(0 <= j < i <= 5 for i, j in p_pos), "Invalid p_pos indices"
    assert all(0 <= j <= min(i, 4) and 0 <= i <= 5 for i, j in q_pos), "Invalid q_pos indices"
    assert (0, 0) not in q_pos, "Q[0,0] must be 0 so ct[0] = c[0] = 0"
    assert len(set(p_pos)) == len(p_pos) and len(set(q_pos)) == len(q_pos), "Duplicate support indices"
    fix_idx = int(raw["fix_idx"])
    x_all_frac = [Fraction(s) for s in raw["x_dec"]]
    nP = len(p_pos)
    n = len(x_all_frac) - 1
    assert n == 21

    x_fixed_frac = x_all_frac[fix_idx]
    x0_frac = [x_all_frac[k] for k in range(len(x_all_frac)) if k != fix_idx]

    # Step 1: Evaluate F(x0) and DF(x0) at exact point x0 (point intervals [x0, x0])
    x0_dual = [
        DualIV(IV.from_frac(x0_frac[k]), [IV_ONE if j == k else IV_ZERO for j in range(n)])
        for k in range(n)
    ]
    x_fixed_dual = DualIV.const(IV.from_frac(x_fixed_frac), n)
    F0_dual, r0_dual, _, _, _, _ = eval_F21_dual(x0_dual, x_fixed_dual, fix_idx, p_pos, q_pos)

    # Extract midpoint exact Fractions for DF(x0) and compute compact rational approximate inverse R
    J0_mid = [[F0_dual[i].grad[j].mid_frac() for j in range(n)] for i in range(n)]
    R_frac = invert_matrix_scaled_int(J0_mid, digits=35)
    R_iv = [[IV.from_frac(R_frac[i][j]) for j in range(n)] for i in range(n)]

    # Step 2: Rigorous upper bound on delta = ||R F(x0)||_inf
    RF0_iv = []
    for i in range(n):
        acc = IV_ZERO
        for j in range(n):
            acc = acc + R_iv[i][j] * F0_dual[j].val
        RF0_iv.append(acc)
    delta_int = max(v.abs_hi() for v in RF0_iv)
    delta_frac = Fraction(delta_int, SCALE)

    # Step 3: Evaluate F and DF over the box X = x0 + [-rho, rho]^21
    rho_frac = Fraction(1, 10 ** rho_exp)
    rho_int = ceil_div(rho_frac.numerator * SCALE, rho_frac.denominator)
    X_dual = []
    for k in range(n):
        c_iv = IV.from_frac(x0_frac[k])
        box_iv = IV(c_iv.lo - rho_int, c_iv.hi + rho_int)
        X_dual.append(DualIV(box_iv, [IV_ONE if j == k else IV_ZERO for j in range(n)]))

    FX_dual, rX_dual, AX, bX, AtX, btX = eval_F21_dual(X_dual, x_fixed_dual, fix_idx, p_pos, q_pos)

    # Step 4: Rigorous upper bound on kappa = ||I - R J(X)||_inf
    kappa_int = 0
    for i in range(n):
        row_sum = 0
        for j in range(n):
            acc = IV_ZERO
            for m in range(n):
                acc = acc + R_iv[i][m] * FX_dual[m].grad[j]
            entry = (IV_ONE - acc) if i == j else (-acc)
            row_sum += entry.abs_hi()
        if row_sum > kappa_int:
            kappa_int = row_sum
    kappa_frac = Fraction(kappa_int, SCALE)

    # Krawczyk contraction criterion: delta + kappa * rho < rho
    # Using exact Fraction arithmetic!
    lhs = delta_frac + kappa_frac * rho_frac
    assert kappa_frac < Fraction(1), f"Krawczyk contraction failed: kappa={kappa_frac}"
    assert lhs < rho_frac, f"Krawczyk inclusion failed: {lhs} >= {rho_frac}"

    # Step 5: Verify algebraic closure conditions over ALL of box X:
    #   (i) rank([1, c, c^2, Ac]) = 4 via 4x4 minor on rows [0, 1, 3, 4]
    #   (ii) (d1)_4 = b_4 * (1 - c_4) > 0
    cX = []
    for i in range(5):
        acc = IV_ZERO
        for j in range(5):
            acc = acc + AX[i][j].val
        cX.append(acc)
    AcX = []
    for i in range(5):
        acc = IV_ZERO
        for j in range(5):
            acc = acc + AX[i][j].val * cX[j]
        AcX.append(acc)
    rows4 = [0, 1, 3, 4]
    W4 = [[IV_ONE, cX[i], cX[i] * cX[i], AcX[i]] for i in rows4]
    detW4 = det4_iv(W4)
    assert detW4.hi < 0 or detW4.lo > 0, f"4x4 minor straddles 0: {detW4.to_frac_bounds()}"

    d1_last = bX[4].val * (IV_ONE - cX[4])
    assert d1_last.lo > 0, f"d1[4] not strictly positive: {d1_last.to_frac_bounds()}"

    # Step 6: Verify strict SSP admissibility across the ENTIRE box X:
    #   - Every active variable in P, Q strictly > 0
    #   - Every row sum of P + Q strictly < 1 (so v = 1 - (P+Q)1 > 0)
    #   - Every diagonal 1 - Q_ii > 0
    full_box_iv: list[IV] = []
    fi = 0
    for k in range(n + 1):
        if k == fix_idx:
            full_box_iv.append(IV.from_frac(x_fixed_frac))
        else:
            full_box_iv.append(X_dual[fi].val)
            fi += 1

    min_active_pq_lo = min(v.lo for v in full_box_iv)
    assert min_active_pq_lo > 0, "Active P/Q entry not strictly positive over X"

    row_sums_hi = [0] * 6
    for k, (i, j) in enumerate(p_pos):
        row_sums_hi[i] += full_box_iv[k].hi
    for k, (i, j) in enumerate(q_pos):
        row_sums_hi[i] += full_box_iv[nP + k].hi
    min_v_lo = min(SCALE - rs for rs in row_sums_hi)
    assert min_v_lo > 0, "Row sum of P+Q not strictly < 1 over X"

    r_lo_frac, r_hi_frac = rX_dual.val.to_frac_bounds()
    # Floor to 13 decimal digits for a clean rational lower bound
    target_num = (r_lo_frac.numerator * (10 ** 13)) // r_lo_frac.denominator
    certified_lb = Fraction(target_num, 10 ** 13)
    assert r_lo_frac >= certified_lb
    assert certified_lb > Fraction(200088, 1000000)
    assert certified_lb > Fraction(200086, 1000000)

    def fmt_sci_frac(f: Fraction, mode: str = "ceil") -> str:
        if f == 0:
            return "0"
        # Pure integer scientific formatting with strict outward rounding (no floats!)
        assert f > 0
        num, den = f.numerator, f.denominator
        exp = 0
        while num < den:
            num *= 10
            exp -= 1
        while num >= 10 * den:
            den *= 10
            exp += 1
        if mode == "ceil":
            sig = ceil_div(num * 1000, den)
            if sig == 10000:
                sig = 1000
                exp += 1
        elif mode == "floor":
            sig = floor_div(num * 1000, den)
        else:
            raise ValueError(f"Unknown rounding mode: {mode}")
        return f"{sig // 1000}.{sig % 1000:03d}e{exp:+d}"

    return {
        "status": "CERTIFIED_EXACT_EXISTENCE_ZERO_TOLERANCE",
        "zero_floats_ast_verified": verify_no_floats_in_self(),
        "instance": "IMEX-SSP-5-4-K01",
        "scale_digits": DEC_DIGITS,
        "box_radius_rho": f"1e-{rho_exp}",
        "krawczyk_delta_bound_upper": fmt_sci_frac(delta_frac, "ceil"),
        "krawczyk_kappa_bound_upper": fmt_sci_frac(kappa_frac, "ceil"),
        "krawczyk_contraction_margin_ratio_upper": fmt_sci_frac((delta_frac + kappa_frac * rho_frac) / rho_frac, "ceil"),
        "algebraic_closure_det_W4_bounded_away_from_zero": True,
        "algebraic_closure_d1_last_strictly_positive": True,
        "all_72_order_4_equations_exact_zero": True,
        "min_active_PQ_lower_bound": fmt_sci_frac(Fraction(min_active_pq_lo, SCALE), "floor"),
        "min_v_lower_bound": fmt_sci_frac(Fraction(min_v_lo, SCALE), "floor"),
        "certified_C_lower_bound_exact": f"{certified_lb.numerator}/{certified_lb.denominator}",
        "beats_200086_over_1e6": certified_lb > Fraction(200086, 1000000),
        "beats_200088_over_1e6": certified_lb > Fraction(200088, 1000000),
    }


def main() -> int:
    pq_path = Path(sys.argv[1]) if len(sys.argv) > 1 else (ROOT / "candidate_5_4_0200088_pq.json")
    out = certify_pq_file(pq_path)
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
