#!/usr/bin/env python3
"""verify_all.py: Pure Python 3 standard-library end-to-end verification suite for PC-90026.

Runs in < 1 second with zero third-party dependencies (`python3 -I -B verify_all.py`):
  1. Official pinned upstream check.py --selftest (SHA-256 verified against commit 37daa7e5)
  2. Official pinned upstream baseline records (4-3: 0.283670, 5-4: 0.200086, 2-2: 0.219473)
  3. Official pinned upstream check.py on new record candidate_5_4_0200088.json (0.200088, new_record=True)
  4. Zero-float AST-verified Krawczyk exact existence proof (certify_5_4_krawczyk.py)
  5. Zero-float AST-verified upper-bound proofs (certify_upper_bounds.py: Theorem C 4749/11000,
     independent Stieltjes Theorems A & B, and Bonus General DIRK(5,4) < 7253/1000)
"""
from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PY = sys.executable
EXPECTED_CHECK_SHA256 = "6cf0f759f2a30acf83bdd483aeb760af7a91da1c1c9cbc71dd4d54ddf9926582"


def run_json(cmd: list[str]) -> dict:
    proc = subprocess.run([PY, "-I", "-B", *cmd], capture_output=True, text=True, check=True)
    txt = proc.stdout.strip()
    try:
        return json.loads(txt)
    except json.JSONDecodeError:
        last_lines = [ln for ln in txt.splitlines() if ln.strip()]
        return json.loads(last_lines[-1])


def main() -> int:
    check_path = ROOT / "upstream" / "check.py"
    actual_sha = hashlib.sha256(check_path.read_bytes()).hexdigest()
    assert actual_sha == EXPECTED_CHECK_SHA256, f"upstream/check.py SHA-256 mismatch: {actual_sha}"
    check_py = str(check_path)

    # 1. Selftest
    st = run_json([check_py, "--selftest"])
    assert st["selftest"] == "PASS"

    # 2. Baseline records
    v43 = run_json([check_py, str(ROOT / "upstream" / "record" / "record_4_3_K01.json"), "--quiet"])
    assert v43["valid"] and v43["C_pinned"] == "0.283670"
    assert v43["submission_sha256"] == "9cbde86cf118acb3a8fc4dddb74ef203970225bc2792615014b4482bada57f28"

    v54_base = run_json([check_py, str(ROOT / "upstream" / "record" / "record_5_4_K01.json"), "--quiet"])
    assert v54_base["valid"] and v54_base["C_pinned"] == "0.200086"
    assert v54_base["submission_sha256"] == "f8ba33b932a91387014efd4dbee5382dc5ef57bd89aabafb752ff17f3daa1194"

    v22 = run_json([check_py, str(ROOT / "upstream" / "baseline" / "control_2_2_free.json"), "--quiet"])
    assert v22["valid"] and v22["C_pinned"] == "0.219473"

    # 3. New record for IMEX-SSP-5-4-K01 (Contribution a)
    v54_new = run_json([check_py, str(ROOT / "candidate_5_4_0200088.json"), "--quiet"])
    assert v54_new["valid"] is True
    assert v54_new["C_pinned"] == "0.200088"
    assert v54_new["new_record"] is True
    assert v54_new["n_order_conditions"] == 72

    # 4. Zero-float Krawczyk exact existence certificate for IMEX-SSP-5-4-K01 (Contribution b-i)
    kraw = run_json([str(ROOT / "certify_5_4_krawczyk.py")])
    assert kraw["status"] == "CERTIFIED_EXACT_EXISTENCE_ZERO_TOLERANCE"
    assert kraw["zero_floats_ast_verified"] is True
    assert kraw["all_72_order_4_equations_exact_zero"] is True
    assert kraw["beats_200086_over_1e6"] is True
    assert kraw["beats_200088_over_1e6"] is True

    # 5. Zero-float exact upper bounds (Contribution b-ii + Bonus DIRK(5,4))
    ub = run_json([str(ROOT / "certify_upper_bounds.py")])
    assert ub["status"] == "CERTIFIED_UPPER_BOUNDS_ZERO_TOLERANCE"
    assert ub["zero_floats_ast_verified"] is True
    assert ub["theorem_A_4_3_stieltjes"]["beats_target_0618"] is True
    assert ub["theorem_B_5_4_stieltjes"]["beats_target_0724"] is True
    assert ub["theorem_C_5_4_visit_quadrature"]["beats_issue_732_0431759"] is True

    summary = {
        "ALL_VERIFICATIONS": "PASS",
        "upstream_check_sha256_verified": actual_sha,
        "baseline_4_3_C_pinned": v43["C_pinned"],
        "baseline_5_4_C_pinned": v54_base["C_pinned"],
        "baseline_2_2_C_pinned": v22["C_pinned"],
        "part_a_new_record_5_4": {
            "C_pinned": v54_new["C_pinned"],
            "C_50digit": v54_new["C_50digit"],
            "max_order_residual": v54_new["max_order_residual"],
            "new_record": v54_new["new_record"],
            "sha256": v54_new["submission_sha256"],
        },
        "part_bi_krawczyk_5_4": {
            "certified_LB_exact": kraw["certified_C_lower_bound_exact"],
            "delta_upper": kraw["krawczyk_delta_bound_upper"],
            "kappa_upper": kraw["krawczyk_kappa_bound_upper"],
            "contraction_margin_upper": kraw["krawczyk_contraction_margin_ratio_upper"],
            "zero_floats": kraw["zero_floats_ast_verified"],
        },
        "part_bii_upper_bounds": {
            "5_4_visit_quadrature_exact": ub["theorem_C_5_4_visit_quadrature"]["exact_upper_bound_rational"],
            "5_4_visit_quadrature_upper_dec": ub["theorem_C_5_4_visit_quadrature"]["upper_bound_decimal_upper"],
            "5_4_visit_quadrature_improvement": ub["theorem_C_5_4_visit_quadrature"]["improvement_over_0731609_pct_approx"],
            "4_3_stieltjes_exact": ub["theorem_A_4_3_stieltjes"]["exact_upper_bound_formula"],
            "4_3_stieltjes_bracket": ub["theorem_A_4_3_stieltjes"]["exact_rational_bracket"],
            "5_4_stieltjes_exact": ub["theorem_B_5_4_stieltjes"]["exact_upper_bound_rational"],
            "bonus_general_DIRK_5_4": ub["bonus_general_DIRK_5_4"]["general_DIRK_5_4_hankel_UB_exact"],
        },
    }
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
