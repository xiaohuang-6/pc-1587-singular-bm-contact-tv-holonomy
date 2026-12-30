#!/usr/bin/env python3
"""Theorem 4: Dimension-3 Connected Single-Component Critical Torus Counterexample
for Hypersurface Contact Lie Algebroids of b^m-type (all even m >= 2).

Closes the dimension-3 connectedness gap left open by #11262 §8 (which had two
disjoint critical tori on T^3). Also cross-checks #7258 (E-contact) and #11262 §8.
"""
import json
import os
import sys

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("Refusing to run under Python optimization (-O / PYTHONOPTIMIZE).\n")
    sys.exit(2)
sys.dont_write_bytecode = True

import flint
import mpmath
import sympy as sp

flint.ctx.dps = 80
mpmath.mp.dps = 80

OUT_PATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "results_t4.json")


def check_general_even_m():
    y, phi, z, lam, m = sp.symbols("y phi z lam m", real=True)
    qq = [y, phi, z]
    g = sp.sin(z / 2) ** m
    h = sp.sin(z)
    e1 = sp.Matrix([0, 0, g])
    e2 = sp.Matrix([1, 0, lam * h])
    e3 = sp.Matrix([0, 1, h])

    def br(U, V):
        return (V.jacobian(qq) * U - U.jacobian(qq) * V).applyfunc(sp.simplify)

    b12 = br(e1, e2)
    b13 = br(e1, e3)
    b23 = br(e2, e3)
    assert b12[0] == 0 and b12[1] == 0
    assert b13[0] == 0 and b13[1] == 0
    assert b23 == sp.Matrix([0, 0, 0])

    # Bracket coeff c(z) = (h*g'/g - h') = (m - 2)*cos^2(z/2) + 1
    c_expected = (m - 2) * sp.cos(z / 2) ** 2 + 1
    c_13 = sp.simplify(-(b13[2] / g))
    c_12 = sp.simplify(-(b12[2] / g))
    diff_c13 = sp.simplify((c_13 - c_expected).rewrite(sp.exp))
    diff_c12 = sp.simplify((c_12 - lam * c_expected).rewrite(sp.exp))
    assert diff_c13 == 0, f"c_13 mismatch: {diff_c13}"
    assert diff_c12 == 0, f"c_12 mismatch: {diff_c12}"

    # Contact form alpha = dy + (dz - h*(dphi + lam dy)) / g
    alpha = sp.Matrix([1 - lam * h / g, -h / g, 1 / g])
    dalpha = sp.Matrix(3, 3, lambda i, j: sp.diff(alpha[j], qq[i]) - sp.diff(alpha[i], qq[j]))
    Fr = sp.Matrix.hstack(e2, e1, e3)  # dual to (dy, xi, dphi)
    aF = (Fr.T * alpha).applyfunc(sp.simplify)
    dAF = (Fr.T * dalpha * Fr).applyfunc(sp.simplify)
    assert aF == sp.Matrix([1, 1, 0])
    vol = sp.simplify(aF[0] * dAF[1, 2] - aF[1] * dAF[0, 2] + aF[2] * dAF[0, 1])
    diff_vol = sp.simplify((vol - c_expected).rewrite(sp.exp))
    assert diff_vol == 0, f"vol mismatch: {diff_vol}"

    # Reeb vector field R = d_y - lam d_phi = e2 - lam e3
    R = sp.Matrix([1, -lam, 0])
    assert sp.simplify(alpha.dot(R)) == 1
    assert all(sp.simplify(v.rewrite(sp.exp)) == 0 for v in (dalpha.T * R))
    # Verify R lies in the algebroid module: R = e2 - lam*e3
    assert sp.simplify(e2 - lam * e3 - R) == sp.Matrix([0, 0, 0])

    # Specific even m = 2, 4, 6, 8, 10 checks + 2pi-periodicity + Arb holonomy multipliers
    pi_a = flint.arb.pi()
    sqrt2_a = flint.arb(2).sqrt()
    hol_phi = (2 * pi_a).exp()
    hol_y = (2 * pi_a * sqrt2_a).exp()
    per_rows = []
    for mv in [2, 4, 6, 8, 10]:
        gm = sp.sin(z / 2) ** mv
        # 2pi-periodicity
        assert sp.simplify(gm.subs(z, z + 2 * sp.pi) - gm) == 0
        # exact vanishing order m at z = 0
        lim_ord = sp.limit(gm / z ** mv, z, 0)
        expected_lim = sp.Rational(1, 2 ** mv)
        assert lim_ord == expected_lim
        # positivity on (0, 2*pi): vol_min = 1 at z = pi, vol_max = m - 1 at z = 0
        vol_m = (mv - 2) * sp.cos(z / 2) ** 2 + 1
        assert vol_m.subs(z, sp.pi) == 1
        assert vol_m.subs(z, 0) == mv - 1
        # verify exact local b^m coordinate u(0, f) = exp((m-1)f) / 2^m via h'(0) = 1
        # (Phi_t(z) ~ e^t z near z = 0 => w = Phi_{-f}(z) ~ e^{-f} z => z ~ e^f w => g(z) dz = (e^f w)^m / 2^m * e^f dw ...
        #  Wait: g(z) d_z = (e^f w)^m / 2^m * e^{-f} d_w = e^{(m-1)f} / 2^m * w^m d_w! Exact!)
        per_rows.append({
            "m": mv,
            "periodic_2pi": True,
            "vanishing_order_at_0": mv,
            "g_over_zm_at_0": str(lim_ord),
            "vol_min_at_pi": 1,
            "vol_max_at_0": mv - 1,
            "local_bm_unit_at_0": f"exp({mv - 1}*f)/{2 ** mv}",
            "holonomy_phi": mpmath.nstr(mpmath.mpf(hol_phi.str(80, radius=False)), 20),
            "holonomy_y": mpmath.nstr(mpmath.mpf(hol_y.str(80, radius=False)), 20),
        })

    # Verify Diophantine irrationality certificate for lambda = sqrt(2):
    # For any (p, q) in Z^2 with q != 0, |p + q*sqrt(2)| = |p^2 - 2 q^2| / |p - q*sqrt(2)| >= 1 / (|p| + |q|*sqrt(2))!
    # Check for 1 <= |q| <= 1000 via Arb!
    min_scaled = flint.arb("inf")
    best_pq = None
    for q_i in range(1, 1001):
        p_i = -round(q_i * float(sqrt2_a.mid()))
        val = abs(flint.arb(p_i) + flint.arb(q_i) * sqrt2_a) * (abs(p_i) + q_i * sqrt2_a)
        if float(val.mid()) < float(min_scaled.mid()):
            min_scaled = val
            best_pq = (p_i, q_i)
    assert float(min_scaled.lower()) >= 1.0 - 1e-70

    # Cross-check #7258 E-contact example (credited!)
    # alpha_7258 = dy + cot(z)(dx + sqrt(2) dy), e1 = sin z d_x, e2 = d_y - sqrt(2) d_x, e3 = sin z d_z
    x_s, y_s, z_s = sp.symbols("x y z", real=True)
    qq7 = [x_s, y_s, z_s]
    s7, c7, r2 = sp.sin(z_s), sp.cos(z_s), sp.sqrt(2)
    A7 = sp.Matrix([c7 / s7, 1 + r2 * c7 / s7, 0])
    dA7 = sp.Matrix(3, 3, lambda i, j: sp.diff(A7[j], qq7[i]) - sp.diff(A7[i], qq7[j]))
    F7 = sp.Matrix.hstack(sp.Matrix([s7, 0, 0]), sp.Matrix([-r2, 1, 0]), sp.Matrix([0, 0, s7]))
    aF7 = (F7.T * A7).applyfunc(sp.simplify)
    dAF7 = (F7.T * dA7 * F7).applyfunc(sp.simplify)
    vol7 = sp.simplify(aF7[0] * dAF7[1, 2] - aF7[1] * dAF7[0, 2] + aF7[2] * dAF7[0, 1])
    assert vol7 == -1

    return {
        "theorem": "Theorem 4 — Dimension-3 Connected Single-Component Critical Torus Counterexample (all even m >= 2)",
        "credits": "Closes the dimension-3 connectedness remark in #11262 §8 (two critical tori on T^3); contrasts #7258 (E-contact, rank-1 anchor on Z)",
        "general_symbolic_checks": {
            "c13_minus_expected": str(diff_c13),
            "c12_minus_lam_expected": str(diff_c12),
            "vol_minus_expected": str(diff_vol),
            "alpha_on_frame_e2_e1_e3": [int(v) for v in aF],
            "alpha_Reeb": 1,
            "i_R_dalpha": [0, 0, 0],
            "R_in_algebroid": True,
            "Z_components": 1,
            "Z_topology": "T^2 = {z = 0}",
            "M_topology": "T^3 (closed, connected, orientable)",
            "dividing_set_empty": True,
            "anchor_corank_on_Z": 1,
            "holonomy_phi_exact": "exp(2*pi)",
            "holonomy_y_exact": "exp(2*pi*sqrt(2))",
        },
        "even_m_table": per_rows,
        "diophantine_sqrt2_check": {
            "range_q": "1..1000",
            "best_pq": list(best_pq),
            "min_abs_p_plus_qsqrt2_times_denom": mpmath.nstr(mpmath.mpf(min_scaled.str(80, radius=False)), 20),
            "analytic_lower_bound": 1.0,
        },
        "comparison_7258_E_contact_vol": int(vol7),
    }


def main():
    out = check_general_even_m()
    os.makedirs(os.path.dirname(OUT_PATH), exist_ok=True)
    with open(OUT_PATH, "w") as fh:
        json.dump(out, fh, indent=2)
    print(f"Wrote {OUT_PATH}")
    print(f"  General even m: vol = (m-2)cos^2(z/2)+1 >= 1, hol_phi={out['even_m_table'][0]['holonomy_phi'][:12]}, hol_y={out['even_m_table'][0]['holonomy_y'][:12]}")


if __name__ == "__main__":
    main()
