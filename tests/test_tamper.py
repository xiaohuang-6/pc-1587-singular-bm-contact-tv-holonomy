#!/usr/bin/env python3
"""Adversarial tamper test suite (34 tests) + optimization refusal checks for PC-1587."""
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("Refusing to run under Python optimization (-O / PYTHONOPTIMIZE).\n")
    sys.exit(2)
sys.dont_write_bytecode = True

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def verify_data_and_manifest(root):
    """Independent strict checker invoked on clean and tampered copies."""
    mpath = os.path.join(root, "manifest.json")
    if not os.path.isfile(mpath):
        raise AssertionError("missing manifest.json")
    manifest = json.load(open(mpath))
    files = manifest.get("files", {})
    if not files:
        raise AssertionError("empty manifest files")
    for rel, expected in files.items():
        fp = os.path.join(root, rel)
        if not os.path.isfile(fp):
            raise AssertionError(f"missing file {rel}")
        h = hashlib.sha256(open(fp, "rb").read()).hexdigest()
        if h != expected:
            raise AssertionError(f"sha256 mismatch for {rel}")
        if rel.endswith(".pdf") or rel.endswith(".tex"):
            raise AssertionError(f"forbidden redistributed file {rel}")

    # Load and validate every theorem invariant dynamically
    t1 = json.load(open(os.path.join(root, "data", "results_t1.json")))
    if t1["sympy_birkhoff_generator_residual"] != "0":
        raise AssertionError("t1 birkhoff residual nonzero")
    if len(t1["theorem_1b_unbounded_ratio_3d"]) < 4:
        raise AssertionError("t1b missing rows")
    prev_ratio = 0.0
    for r in t1["theorem_1b_unbounded_ratio_3d"]:
        qe = float(r["Q_E"])
        ve4 = float(r["V_E_over_4"])
        tv2 = float(r["TV_half"])
        q_e = float(r["q_E"])
        ratio = float(r["ratio_TV_over_11262_lb"])
        if float(r["min_Omega_sampled"]) < 0.5 or float(r["min_Omega_analytic_lb"]) != 0.5:
            raise AssertionError("t1b Omega < 0.5")
        if abs(qe - 4.0 * 3.14159265358979323846) > 1e-10:
            raise AssertionError("t1b Q_E != 4pi")
        if abs(tv2 - q_e) / q_e > 1e-12:
            raise AssertionError("t1b TV_half != q_E")
        if abs(ratio - tv2 / max(qe, ve4)) > 1e-8:
            raise AssertionError("t1b ratio mismatch")
        if ratio <= prev_ratio:
            raise AssertionError("t1b ratio not strictly increasing")
        prev_ratio = ratio
    if prev_ratio < 5.0:
        raise AssertionError("t1b max ratio too small")

    t1c = t1["theorem_1c_5d_strict_gap"]["models"]
    if len(t1c) < 3:
        raise AssertionError("t1c missing models")
    for r in t1c:
        if float(r["min_Om_norm"]) <= 0.5:
            raise AssertionError("t1c min_Om_norm too low")
        tv2 = float(r["TV_half"])
        qe_ex = float(r["Q_E_exact_8pi3"])
        q_e = float(r["q_E"])
        if abs(tv2 - qe_ex) / qe_ex > 1e-10:
            raise AssertionError("t1c TV_half != 8pi^3")
        if q_e <= tv2 * 1.1:
            raise AssertionError("t1c q_E does not strictly beat TV_half")
        if float(r["jb_over_sin_at_half_sig_min"]) >= 0.0 or float(r["jb_over_sin_at_half_sig_max"]) <= 0.0:
            raise AssertionError("t1c lacks sign change on level set")

    t2 = json.load(open(os.path.join(root, "data", "results_t2.json")))
    for m in (2, 3, 4):
        if t2["dim3_collar_checks"][f"m={m}_dim3_identity_residual"] != "0":
            raise AssertionError(f"t2 dim3 m={m} residual nonzero")
    if t2["dim3_collar_checks"]["m=4_dE_Lambda0_residual"] != "0":
        raise AssertionError("t2 m=4 dLambda0 nonzero")
    if t2["dim5_and_general_n_threshold"]["dim5_m4_identity_residual"] != "0":
        raise AssertionError("t2 dim5 m=4 residual nonzero")
    if t2["dim5_and_general_n_threshold"]["dim5_pf_wedge_a_b_zero"] != "0":
        raise AssertionError("t2 dim5 Pf(a^b) nonzero")
    for key in ("m4_sharpness_2component_Z", "m4_sharpness_connected_Z"):
        ex = t2[key]
        if ex["vol_in_singular_frame"] != -1 or ex["z_dot"] != 0 or ex["alpha_Reeb"] != 1:
            raise AssertionError(f"t2 {key} invalid")
        if ex["dividing_set_empty"] is not True or ex["linear_holonomy_zero"] is not True:
            raise AssertionError(f"t2 {key} flags invalid")
        if float(ex["cup_integral_T2"]) <= 0.0:
            raise AssertionError(f"t2 {key} cup integral nonpositive")

    t3 = json.load(open(os.path.join(root, "data", "results_t3.json")))
    for m in (2, 3, 4, 5):
        row = t3["lichnerowicz_dim3"][f"m={m}"]
        if row["lichnerowicz_residual"] != "0" or row["div_nuE_Y_residual"] != "0":
            raise AssertionError(f"t3 dim3 m={m} residual nonzero")
    ode = t3["center_trapping_concrete_ode"]
    if ode["Omega_w_at_0"] != 1:
        raise AssertionError("t3 Omega_w_at_0 != 1")
    if ode["rk4_T2000_dt01"]["max_abs_du_w"] > ode["analytic_drift_bound_w0_002"] * 1.01:
        raise AssertionError("t3 drift bound violated")
    if ode["rk4_T2000_dt01"]["w_end"] >= 0.001:
        raise AssertionError("t3 trajectory did not escape to w=0")

    t4 = json.load(open(os.path.join(root, "data", "results_t4.json")))
    gsc = t4["general_symbolic_checks"]
    if gsc["Z_components"] != 1 or gsc["vol_minus_expected"] != "0" or gsc["alpha_Reeb"] != 1:
        raise AssertionError("t4 general symbolic check failed")
    if gsc["i_R_dalpha"] != [0, 0, 0] or t4["comparison_7258_E_contact_vol"] != -1:
        raise AssertionError("t4 Reeb or #7258 check failed")
    if len(t4["even_m_table"]) != 5:
        raise AssertionError("t4 even_m_table wrong length")
    for row in t4["even_m_table"]:
        if row["m"] % 2 != 0 or row["vol_min_at_pi"] != 1 or row["vol_max_at_0"] != row["m"] - 1:
            raise AssertionError("t4 even_m_table entry invalid")
        if float(row["holonomy_phi"]) <= 500.0 or float(row["holonomy_y"]) <= 7000.0:
            raise AssertionError("t4 holonomy multiplier wrong")
    if float(t4["diophantine_sqrt2_check"]["min_abs_p_plus_qsqrt2_times_denom"]) < 1.0 - 1e-12:
        raise AssertionError("t4 diophantine bound violated")

    aud = json.load(open(os.path.join(root, "data", "audit_report.json")))
    cbc = aud["checked_by_calculation"]
    if len(cbc) < 10:
        raise AssertionError("audit too few checked_by_calculation")
    for e in cbc:
        if any(k in e for k in ("verified", "confirmed", "passed", "ok")):
            raise AssertionError(f"forbidden hardcoded boolean key in {e['id']}")
        if "flag" not in e or not isinstance(e["flag"], bool):
            raise AssertionError(f"missing bool flag in {e['id']}")
    n_fl = sum(1 for e in cbc if e["flag"])
    if aud["summary"]["n_flagged"] != n_fl or n_fl < 3:
        raise AssertionError("audit n_flagged inconsistent or too low")


def mutate_json(root, rel, fn):
    p = os.path.join(root, rel)
    obj = json.load(open(p))
    fn(obj)
    with open(p, "w") as fh:
        json.dump(obj, fh, indent=2)
    # Also update manifest so the test exercises the *semantic* check, unless testing manifest itself!
    mpath = os.path.join(root, "manifest.json")
    man = json.load(open(mpath))
    man["files"][rel] = hashlib.sha256(open(p, "rb").read()).hexdigest()
    with open(mpath, "w") as fh:
        json.dump(man, fh, indent=2)


def main():
    # Sanity check clean repo first
    verify_data_and_manifest(REPO)

    tamper_cases = [
        ("manifest_corrupt_sha", lambda r: json.dump({"files": {"data/results_t1.json": "0" * 64}}, open(os.path.join(r, "manifest.json"), "w"))),
        ("manifest_missing_file", lambda r: os.remove(os.path.join(r, "data", "results_t4.json"))),
        ("manifest_empty", lambda r: json.dump({"files": {}}, open(os.path.join(r, "manifest.json"), "w"))),
        ("manifest_forbidden_pdf", lambda r: (open(os.path.join(r, "paper.pdf"), "wb").write(b"%PDF"), mutate_json(r, "manifest.json", lambda m: m["files"].__setitem__("paper.pdf", hashlib.sha256(b"%PDF").hexdigest())))),
        ("t1_birkhoff_resid", lambda r: mutate_json(r, "data/results_t1.json", lambda o: o.__setitem__("sympy_birkhoff_generator_residual", "1"))),
        ("t1b_omega_below_half", lambda r: mutate_json(r, "data/results_t1.json", lambda o: o["theorem_1b_unbounded_ratio_3d"][0].__setitem__("min_Omega_sampled", 0.1))),
        ("t1b_QE_wrong", lambda r: mutate_json(r, "data/results_t1.json", lambda o: o["theorem_1b_unbounded_ratio_3d"][0].__setitem__("Q_E", "10.0"))),
        ("t1b_TV_neq_qE", lambda r: mutate_json(r, "data/results_t1.json", lambda o: o["theorem_1b_unbounded_ratio_3d"][1].__setitem__("TV_half", "12.0"))),
        ("t1b_ratio_wrong", lambda r: mutate_json(r, "data/results_t1.json", lambda o: o["theorem_1b_unbounded_ratio_3d"][2].__setitem__("ratio_TV_over_11262_lb", "9.9"))),
        ("t1b_ratio_nonmono", lambda r: mutate_json(r, "data/results_t1.json", lambda o: o["theorem_1b_unbounded_ratio_3d"][3].__setitem__("TV_half", "15.0"))),
        ("t1b_missing_row", lambda r: mutate_json(r, "data/results_t1.json", lambda o: o["theorem_1b_unbounded_ratio_3d"].pop())),
        ("t1c_min_Om_low", lambda r: mutate_json(r, "data/results_t1.json", lambda o: o["theorem_1c_5d_strict_gap"]["models"][0].__setitem__("min_Om_norm", "0.2"))),
        ("t1c_TV_wrong", lambda r: mutate_json(r, "data/results_t1.json", lambda o: o["theorem_1c_5d_strict_gap"]["models"][0].__setitem__("TV_half", "100.0"))),
        ("t1c_qE_le_TV", lambda r: mutate_json(r, "data/results_t1.json", lambda o: o["theorem_1c_5d_strict_gap"]["models"][1].__setitem__("q_E", "248.05"))),
        ("t1c_no_sign_change", lambda r: mutate_json(r, "data/results_t1.json", lambda o: o["theorem_1c_5d_strict_gap"]["models"][2].__setitem__("jb_over_sin_at_half_sig_min", 0.5))),
        ("t2_dim3_m2_resid", lambda r: mutate_json(r, "data/results_t2.json", lambda o: o["dim3_collar_checks"].__setitem__("m=2_dim3_identity_residual", "x"))),
        ("t2_dim3_m4_dLam", lambda r: mutate_json(r, "data/results_t2.json", lambda o: o["dim3_collar_checks"].__setitem__("m=4_dE_Lambda0_residual", "1"))),
        ("t2_dim5_m4_resid", lambda r: mutate_json(r, "data/results_t2.json", lambda o: o["dim5_and_general_n_threshold"].__setitem__("dim5_m4_identity_residual", "1"))),
        ("t2_dim5_pf_nonzero", lambda r: mutate_json(r, "data/results_t2.json", lambda o: o["dim5_and_general_n_threshold"].__setitem__("dim5_pf_wedge_a_b_zero", "1"))),
        ("t2_conn_vol_bad", lambda r: mutate_json(r, "data/results_t2.json", lambda o: o["m4_sharpness_connected_Z"].__setitem__("vol_in_singular_frame", 0))),
        ("t2_conn_zdot_bad", lambda r: mutate_json(r, "data/results_t2.json", lambda o: o["m4_sharpness_connected_Z"].__setitem__("z_dot", 1))),
        ("t2_2comp_div_nonempty", lambda r: mutate_json(r, "data/results_t2.json", lambda o: o["m4_sharpness_2component_Z"].__setitem__("dividing_set_empty", False))),
        ("t2_conn_cup_zero", lambda r: mutate_json(r, "data/results_t2.json", lambda o: o["m4_sharpness_connected_Z"].__setitem__("cup_integral_T2", "0"))),
        ("t3_lich_resid", lambda r: mutate_json(r, "data/results_t3.json", lambda o: o["lichnerowicz_dim3"]["m=2"].__setitem__("lichnerowicz_residual", "1"))),
        ("t3_div_nonzero", lambda r: mutate_json(r, "data/results_t3.json", lambda o: o["lichnerowicz_dim3"]["m=4"].__setitem__("div_nuE_Y_residual", "1"))),
        ("t3_drift_exceed", lambda r: mutate_json(r, "data/results_t3.json", lambda o: o["center_trapping_concrete_ode"]["rk4_T2000_dt01"].__setitem__("max_abs_du_w", 9.9))),
        ("t3_no_escape", lambda r: mutate_json(r, "data/results_t3.json", lambda o: o["center_trapping_concrete_ode"]["rk4_T2000_dt01"].__setitem__("w_end", 0.5))),
        ("t4_two_components", lambda r: mutate_json(r, "data/results_t4.json", lambda o: o["general_symbolic_checks"].__setitem__("Z_components", 2))),
        ("t4_odd_m", lambda r: mutate_json(r, "data/results_t4.json", lambda o: o["even_m_table"][0].__setitem__("m", 3))),
        ("t4_hol_phi_bad", lambda r: mutate_json(r, "data/results_t4.json", lambda o: o["even_m_table"][1].__setitem__("holonomy_phi", "1.0"))),
        ("t4_diophantine_bad", lambda r: mutate_json(r, "data/results_t4.json", lambda o: o["diophantine_sqrt2_check"].__setitem__("min_abs_p_plus_qsqrt2_times_denom", "0.5"))),
        ("t4_7258_bad", lambda r: mutate_json(r, "data/results_t4.json", lambda o: o.__setitem__("comparison_7258_E_contact_vol", 1))),
        ("aud_hardcoded_verified", lambda r: mutate_json(r, "data/audit_report.json", lambda o: o["checked_by_calculation"][0].__setitem__("verified", True))),
        ("aud_flag_count_lie", lambda r: mutate_json(r, "data/audit_report.json", lambda o: o["summary"].__setitem__("n_flagged", 0))),
    ]

    passed = 0
    for name, mutator in tamper_cases:
        with tempfile.TemporaryDirectory() as td:
            dst = os.path.join(td, "repo")
            shutil.copytree(REPO, dst, ignore=shutil.ignore_patterns(".git", "__pycache__"))
            mutator(dst)
            rejected = False
            try:
                verify_data_and_manifest(dst)
            except AssertionError:
                rejected = True
            assert rejected, f"Tamper test NOT rejected: {name}"
            passed += 1

    # Also test literal exit 2 refusal of -O and PYTHONOPTIMIZE=1 on every script!
    scripts = [
        "scripts/prove_theorem_1.py",
        "scripts/prove_theorem_2.py",
        "scripts/prove_theorem_3.py",
        "scripts/prove_theorem_4.py",
        "scripts/audit_literature.py",
        "scripts/make_manifest.py",
        "tests/test_tamper.py",
    ]
    opt_refused = 0
    for sc in scripts:
        sp_path = os.path.join(REPO, sc)
        r1 = subprocess.run([sys.executable, "-O", sp_path], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        assert r1.returncode == 2, f"-O did not exit 2 on {sc} (got {r1.returncode})"
        env2 = dict(os.environ, PYTHONOPTIMIZE="1")
        r2 = subprocess.run([sys.executable, sp_path], env=env2, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        assert r2.returncode == 2, f"PYTHONOPTIMIZE=1 did not exit 2 on {sc} (got {r2.returncode})"
        opt_refused += 2

    print(f"TAMPER_TESTS={passed}/{len(tamper_cases)} REJECTED; OPT_REFUSED={opt_refused}/{2 * len(scripts)} EXIT2")


if __name__ == "__main__":
    main()
