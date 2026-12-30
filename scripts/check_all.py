#!/usr/bin/env python3
"""Integrity checker + 39 adversarial math/code/manifest/hygiene tamper tests for PC-2349."""
from __future__ import annotations

import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

if sys.flags.optimize:
    raise SystemExit("ERROR: Python optimization (-O/-OO/PYTHONOPTIMIZE) is refused.")


def load_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def has_nan_or_inf(obj) -> bool:
    if isinstance(obj, float):
        return not math.isfinite(obj)
    if isinstance(obj, str) and obj.strip().lower() in {"nan", "inf", "-inf", "+inf", "infinity"}:
        return True
    if isinstance(obj, dict):
        return any(has_nan_or_inf(v) for v in obj.values())
    if isinstance(obj, list):
        return any(has_nan_or_inf(v) for v in obj)
    return False


def validate_repo(root: Path, require_manifest: bool = True) -> None:
    # 1. Required files
    req = [
        "README.md", "proof.md", "log.md", "LICENSE", "verify.sh", ".gitignore",
        "trace/events.jsonl",
        "data/results_t1.json", "data/results_t2.json", "data/results_t3.json",
        "data/results_t4.json", "data/results_t5.json",
        "data/audit_report.json", "data/crosscheck_results.json",
    ]
    for rel in req:
        p = root / rel
        assert p.is_file() and p.stat().st_size > 0, f"Missing or empty {rel}"

    # 2. Load & validate JSON outputs (no NaN/Inf, all assertions_passed)
    t1 = load_json(root / "data/results_t1.json")
    t2 = load_json(root / "data/results_t2.json")
    t3 = load_json(root / "data/results_t3.json")
    t4 = load_json(root / "data/results_t4.json")
    t5 = load_json(root / "data/results_t5.json")
    aud = load_json(root / "data/audit_report.json")
    cc = load_json(root / "data/crosscheck_results.json")
    for name, obj in [("t1", t1), ("t2", t2), ("t3", t3), ("t4", t4), ("t5", t5), ("aud", aud), ("cc", cc)]:
        assert not has_nan_or_inf(obj), f"NaN/Inf in {name}"
    for name, obj in [("t1", t1), ("t2", t2), ("t3", t3), ("t4", t4), ("t5", t5)]:
        assert obj.get("assertions_passed") is True, f"{name} assertions_passed != True"

    # 3. Quantitative cross-theorem invariants
    assert abs(float(t1["crosscheck_scalars"]["D4_xi_fold"]) - 8.0 / 9.0) < 1e-12
    assert abs(float(t1["crosscheck_scalars"]["D4_eta_V_12_max"]) - (-12.0)) < 1e-12
    assert abs(float(t1["crosscheck_scalars"]["D10_eta_V_12_max"]) - (-22.5)) < 1e-12
    assert float(t1["crosscheck_scalars"]["D4_sample_V_plus"]) > 0.0

    assert float(t2["crosscheck_scalars"]["h_star_2506"]) > 2.0
    assert float(t2["crosscheck_scalars"]["V_appA_2506"]) < 0.0
    assert float(t2["crosscheck_scalars"]["V_appB_2506"]) > 0.01
    assert abs(float(t2["crosscheck_scalars"]["dV_dsigma_appB_2506"])) > 0.1
    assert float(t2["crosscheck_scalars"]["V_single_crit_2506"]) > 0.0
    assert float(t2["crosscheck_scalars"]["Vpp_single_crit_2506"]) < 0.0
    assert float(t2["crosscheck_scalars"]["V_esc"]) > 0.0

    assert 0.403 < float(t3["crosscheck_scalars"]["A_min_T_i_n0"]) < 0.404
    assert 3.596 < float(t3["crosscheck_scalars"]["A_max_T_i_n0"]) < 3.597
    assert float(t3["crosscheck_scalars"]["V_T_i_n0_A3p3"]) > 0.0
    assert float(t3["crosscheck_scalars"]["V_T_rho_n0_A4p0"]) > 0.0
    assert t3["sympy_checks"]["class_A_no_go_dTTb_at_A0_negative"] is True
    assert 1.65 < float(t3["crosscheck_scalars"]["Ex1_f_trunc_g4"]) < 1.66
    assert 1.91 < float(t3["crosscheck_scalars"]["Ex1_f_E8_min"]) < 1.93
    assert 1.74 < float(t3["crosscheck_scalars"]["Ex3_f_trunc_g4"]) < 1.75
    assert 2.10 < float(t3["crosscheck_scalars"]["Ex3_f_E8_min"]) < 2.12
    assert "1.88" not in (root / "proof.md").read_text(encoding="utf-8")
    assert "1.88" not in (root / "data/audit_report.json").read_text(encoding="utf-8")

    assert abs(float(t4["crosscheck_scalars"]["I_0_0_2"]) - 0.5 * (1.0 - math.log(3.0))) < 1e-12
    assert abs(float(t4["crosscheck_scalars"]["model_A_total"]) - 170.0) < 2.0
    assert abs(float(t4["crosscheck_scalars"]["model_B_total"]) - (-5.47)) < 0.2
    assert abs(float(t4["crosscheck_scalars"]["model_C_total"]) - 11.4) < 0.2
    assert t4["scherk_schwarz_bessel_checks"][0]["bessel_index_s"] == "5/2"
    assert float(t4["crosscheck_scalars"]["bessel_D4_nu1_R2"]) > 0.0
    assert float(t4["crosscheck_scalars"]["massless_D4_nu1_R2"]) > 0.0

    assert abs(float(t5["crosscheck_scalars"]["mixed_R_star"]) - 1.0 / (9.0 * math.pi)) < 1e-12
    assert abs(float(t5["crosscheck_scalars"]["frame4d_R_star"]) - 1.0 / (3.0 * math.pi)) < 1e-12
    assert abs(float(t5["crosscheck_scalars"]["frame9d_R_star"]) - 1.0 / (4.0 * math.pi)) < 1e-12
    assert 0.023 < float(t5["crosscheck_scalars"]["mixed_gs_coeff"]) < 0.024
    assert -0.025 < float(t5["crosscheck_scalars"]["mixed_Lambda_coeff"]) < -0.024
    assert float(t5["crosscheck_scalars"]["mixed_det_H"]) > 0.0
    assert float(t5["crosscheck_scalars"]["mixed_bessel_s52_ratio_at_x_star"]) > 1.0
    assert float(t5["crosscheck_scalars"]["mixed_bessel_s52_over_asymp_at_x_star"]) > 50.0
    assert t5["sympy_checks"]["exact_bessel_x52K52_strictly_decreasing"] is True
    assert t5["sympy_checks"]["exact_bessel_three_loop_dS_no_stationary_point"] is True
    assert t5["sympy_checks"]["three_loop_asymptotic_ansatz_withdrawn"] is True
    assert t5["sympy_checks"]["asymptotic_power_Dplus1_over_2_withdrawn"] is True
    lim_52 = 3.0 * math.sqrt(math.pi / 2.0)
    assert lim_52 > float(t5["crosscheck_scalars"]["x52K52_at_0p5"]) > float(t5["crosscheck_scalars"]["x52K52_at_1p5"]) > float(t5["crosscheck_scalars"]["x52K52_at_2p0"]) > 0.0
    assert float(t5["crosscheck_scalars"]["d_x52K52_at_1p5"]) < 0.0
    assert float(t5["crosscheck_scalars"]["d_x52K52_at_2p0"]) < 0.0
    assert float(t5["crosscheck_scalars"]["bessel_3L_s52_V_at_1p5_xi0p94"]) > 0.0
    assert float(t5["crosscheck_scalars"]["bessel_3L_s52_dVdR_at_1p5_xi0p94"]) < 0.0
    # Verify entire s=5/2 monotonicity grid strictly decreases with strictly negative derivative
    mgrid = t5["exact_bessel_three_loop_dS_nogo"]["monotonicity_grid"]
    assert len(mgrid) >= 12
    for i in range(len(mgrid)):
        assert 0.0 < float(mgrid[i]["x52_K52"]) < lim_52
        assert float(mgrid[i]["d_dx_x52_K52"]) < 0.0
        if i > 0:
            assert float(mgrid[i]["x52_K52"]) < float(mgrid[i - 1]["x52_K52"])

    # 4. Audit report integrity (dynamic flags, zero hardcoded dummy entries)
    calc = aud["checked_by_calculation"]
    assert len(calc) >= 12, f"Expected >=12 calc audit entries, got {len(calc)}"
    assert len(aud["manual_reading_only"]) >= 12
    assert sum(1 for c in calc if c.get("flagged") is True) == len(aud["flagged_ids"])
    assert len(aud["flagged_ids"]) >= 6, "Expected real flagged discrepancies (>=6)"
    assert all(c["id"] in aud["flagged_ids"] for c in calc if c["flagged"])
    # Check audit source code contains no hardcoded '"flagged": True' or '"flagged": False'
    aud_src = (root / "scripts/audit_literature.py").read_text(encoding="utf-8")
    assert not re.search(r'"flagged"\s*:\s*(True|False)', aud_src), "Hardcoded flagged boolean in audit_literature.py!"

    # 5. C++17 cross-check thresholds
    assert cc.get("passed") is True
    for k in ["max_rel_err_T1", "max_rel_err_T2", "max_rel_err_T3", "max_rel_err_T4", "max_rel_err_T5"]:
        assert float(cc[k]) < 1e-11, f"C++17 error too high for {k}: {cc[k]}"

    # 6. Trace schema pc-trace/1
    trace_lines = [ln for ln in (root / "trace/events.jsonl").read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert len(trace_lines) >= 5
    for ln in trace_lines:
        ev = json.loads(ln)
        assert ev.get("schema") == "pc-trace/1"
        for field in ("ts", "step", "action", "summary"):
            assert ev.get(field), f"Missing trace field {field}"

    # 7. Hygiene: no PDFs, no .tex, no leak patterns, balanced math delimiters in README.md & proof.md
    # Build regex dynamically so check_all.py does not self-match its own pattern literals.
    leak_parts = [
        "/global/" + "homes/",
        "/psc" + "ratch/",
        "gho_" + "[A-Za-z0-9]{20,}",
        "ghp_" + "[A-Za-z0-9]{20,}",
        "xhuang6" + "@",
        "sk-" + "[A-Za-z0-9]{20,}",
    ]
    leak_re = re.compile("(" + "|".join(leak_parts) + ")")
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = [d for d in dirnames if d not in {".git", "__pycache__"}]
        for fn in filenames:
            fp = Path(dirpath) / fn
            assert not fn.lower().endswith((".pdf", ".tex", ".pyc", ".pyo")), f"Forbidden file: {fp}"
            if fn.endswith((".md", ".py", ".cpp", ".sh", ".json", ".jsonl")):
                txt = fp.read_text(encoding="utf-8", errors="ignore")
                assert not leak_re.search(txt), f"Leak pattern hit in {fp.relative_to(root)}"

    for md_name in ("README.md", "proof.md"):
        txt = (root / md_name).read_text(encoding="utf-8")
        # Remove fenced code blocks before counting math delimiters
        nofence = re.sub(r"```.*?```", "", txt, flags=re.S)
        dd_count = nofence.count("$$")
        assert dd_count % 2 == 0, f"Unbalanced $$ in {md_name}: {dd_count}"
        single = re.sub(r"\$\$.*?\$\$", "", nofence, flags=re.S)
        single = re.sub(r"`[^`]*`", "", single)
        # Exclude escaped \$
        s_count = len(re.findall(r"(?<!\\)\$", single))
        assert s_count % 2 == 0, f"Unbalanced $ in {md_name}: {s_count}"

    # 8. Manifest verification
    if require_manifest:
        m = load_json(root / "manifest.json")
        assert m.get("schema") == "pc-manifest/1"
        expected = m["files"]
        actual = {}
        for dirpath, dirnames, filenames in os.walk(root):
            dirnames[:] = sorted(d for d in dirnames if d not in {".git", "__pycache__"})
            rel_dir = Path(dirpath).relative_to(root)
            for fn in sorted(filenames):
                if fn in {"manifest.json", ".DS_Store"} or fn.endswith((".pyc", ".pyo", ".tmp")):
                    continue
                fp = Path(dirpath) / fn
                rel = (rel_dir / fn).as_posix() if rel_dir != Path(".") else fn
                if rel == "scripts/crosscheck":
                    continue
                actual[rel] = hashlib.sha256(fp.read_bytes()).hexdigest()
        assert actual == expected, "Manifest SHA-256 mismatch!"


def expect_reject(name: str, root: Path, mutator, require_manifest: bool = False) -> None:
    with tempfile.TemporaryDirectory(prefix="pc2349_tamper_") as td:
        tmp = Path(td) / "repo"
        shutil.copytree(root, tmp, ignore=shutil.ignore_patterns(".git", "__pycache__"))
        mutator(tmp)
        try:
            validate_repo(tmp, require_manifest=require_manifest)
        except (AssertionError, KeyError, ValueError, json.JSONDecodeError, FileNotFoundError):
            return
        raise AssertionError(f"TAMPER TEST FAILED TO REJECT: {name}")


def mutate_json(path: Path, fn) -> None:
    d = load_json(path)
    fn(d)
    path.write_text(json.dumps(d, indent=2) + "\n", encoding="utf-8")


def main() -> int:
    root = Path(".").resolve()
    validate_repo(root, require_manifest=True)

    # Run 39 adversarial tamper tests (36 content/code/math + 3 CLI optimization flag refusals)
    tests = [
        ("01_t1_xi_fold", lambda r: mutate_json(r / "data/results_t1.json", lambda d: d["crosscheck_scalars"].update({"D4_xi_fold": "0.5"}))),
        ("02_t1_eta_d4", lambda r: mutate_json(r / "data/results_t1.json", lambda d: d["crosscheck_scalars"].update({"D4_eta_V_12_max": "-1.0"}))),
        ("03_t1_eta_d10", lambda r: mutate_json(r / "data/results_t1.json", lambda d: d["crosscheck_scalars"].update({"D10_eta_V_12_max": "22.5"}))),
        ("04_t1_V_plus_neg", lambda r: mutate_json(r / "data/results_t1.json", lambda d: d["crosscheck_scalars"].update({"D4_sample_V_plus": "-0.1"}))),
        ("05_t1_assertions_false", lambda r: mutate_json(r / "data/results_t1.json", lambda d: d.update({"assertions_passed": False}))),
        ("06_t2_h_star_small", lambda r: mutate_json(r / "data/results_t2.json", lambda d: d["crosscheck_scalars"].update({"h_star_2506": "1.5"}))),
        ("07_t2_V_appA_pos", lambda r: mutate_json(r / "data/results_t2.json", lambda d: d["crosscheck_scalars"].update({"V_appA_2506": "1e-6"}))),
        ("08_t2_V_appB_claimed", lambda r: mutate_json(r / "data/results_t2.json", lambda d: d["crosscheck_scalars"].update({"V_appB_2506": "1.55e-6"}))),
        ("09_t2_dVds_zero", lambda r: mutate_json(r / "data/results_t2.json", lambda d: d["crosscheck_scalars"].update({"dV_dsigma_appB_2506": "0.0"}))),
        ("10_t2_Vpp_single_pos", lambda r: mutate_json(r / "data/results_t2.json", lambda d: d["crosscheck_scalars"].update({"Vpp_single_crit_2506": "1e-9"}))),
        ("11_t3_A_max_shift", lambda r: mutate_json(r / "data/results_t3.json", lambda d: d["crosscheck_scalars"].update({"A_max_T_i_n0": "4.0"}))),
        ("12_t3_classA_flag", lambda r: mutate_json(r / "data/results_t3.json", lambda d: d["sympy_checks"].update({"class_A_no_go_dTTb_at_A0_negative": False}))),
        ("13_t3_ex1_f_mismatch", lambda r: mutate_json(r / "data/results_t3.json", lambda d: d["crosscheck_scalars"].update({"Ex1_f_E8_min": "1.656"}))),
        ("14_t3_proof_stale_1p88", lambda r: (r / "proof.md").write_text((r / "proof.md").read_text(encoding="utf-8") + "\n1.88\n", encoding="utf-8")),
        ("15_t4_I002_wrong", lambda r: mutate_json(r / "data/results_t4.json", lambda d: d["crosscheck_scalars"].update({"I_0_0_2": "-0.0472"}))),
        ("16_t4_modC_neg", lambda r: mutate_json(r / "data/results_t4.json", lambda d: d["crosscheck_scalars"].update({"model_C_total": "-11.4"}))),
        ("17_t4_bessel_index_wrong", lambda r: mutate_json(r / "data/results_t4.json", lambda d: d["scherk_schwarz_bessel_checks"][0].update({"bessel_index_s": "2"}))),
        ("18_t5_Rstar_wrong", lambda r: mutate_json(r / "data/results_t5.json", lambda d: d["crosscheck_scalars"].update({"mixed_R_star": "0.1"}))),
        ("19_t5_detH_neg", lambda r: mutate_json(r / "data/results_t5.json", lambda d: d["crosscheck_scalars"].update({"mixed_det_H": "-1.0"}))),
        ("20_t5_s52_ratio_le_1", lambda r: mutate_json(r / "data/results_t5.json", lambda d: d["crosscheck_scalars"].update({"mixed_bessel_s52_ratio_at_x_star": "0.5"}))),
        ("21_t5_asymp_withdrawn_flag", lambda r: mutate_json(r / "data/results_t5.json", lambda d: d["sympy_checks"].update({"asymptotic_power_Dplus1_over_2_withdrawn": False}))),
        ("22_t5_x52K52_nonmono", lambda r: mutate_json(r / "data/results_t5.json", lambda d: d["crosscheck_scalars"].update({"x52K52_at_2p0": "3.7"}))),
        ("23_t5_dx52K52_pos", lambda r: mutate_json(r / "data/results_t5.json", lambda d: d["crosscheck_scalars"].update({"d_x52K52_at_1p5": "0.1"}))),
        ("24_t5_bessel_nogo_flag", lambda r: mutate_json(r / "data/results_t5.json", lambda d: d["sympy_checks"].update({"exact_bessel_three_loop_dS_no_stationary_point": False}))),
        ("25_t5_withdrawn_flag", lambda r: mutate_json(r / "data/results_t5.json", lambda d: d["sympy_checks"].update({"three_loop_asymptotic_ansatz_withdrawn": False}))),
        ("26_t5_dVdR_pos", lambda r: mutate_json(r / "data/results_t5.json", lambda d: d["crosscheck_scalars"].update({"bessel_3L_s52_dVdR_at_1p5_xi0p94": "1e-6"}))),
        ("27_t5_grid_bump", lambda r: mutate_json(r / "data/results_t5.json", lambda d: d["exact_bessel_three_loop_dS_nogo"]["monotonicity_grid"][5].update({"x52_K52": "3.75"}))),
        ("28_nan_injection", lambda r: mutate_json(r / "data/results_t1.json", lambda d: d["crosscheck_scalars"].update({"D4_xi_fold": "NaN"}))),
        ("29_audit_flag_mismatch", lambda r: mutate_json(r / "data/audit_report.json", lambda d: d.update({"flagged_ids": []}))),
        ("30_audit_hardcoded_bool", lambda r: (r / "scripts/audit_literature.py").write_text((r / "scripts/audit_literature.py").read_text(encoding="utf-8") + '\n# "flagged": True\n', encoding="utf-8")),
        ("31_cpp_err_high", lambda r: mutate_json(r / "data/crosscheck_results.json", lambda d: d.update({"max_rel_err_T4": 1e-3}))),
        ("32_trace_bad_schema", lambda r: (r / "trace/events.jsonl").write_text('{"schema":"bad","ts":"x","step":"x","action":"x","summary":"x"}\n', encoding="utf-8")),
        ("33_forbidden_pdf", lambda r: (r / "leak.pdf").write_bytes(b"%PDF-1.4")),
        ("34_leak_path", lambda r: (r / "README.md").write_text((r / "README.md").read_text(encoding="utf-8") + "\n/psc" + "ratch/sd/x/example\n", encoding="utf-8")),
        ("35_unbalanced_math", lambda r: (r / "proof.md").write_text((r / "proof.md").read_text(encoding="utf-8") + "\n$$x=1\n", encoding="utf-8")),
        ("36_manifest_corrupt", lambda r: (r / "README.md").write_text((r / "README.md").read_text(encoding="utf-8") + "\n", encoding="utf-8")),
    ]
    for name, fn in tests:
        expect_reject(name, root, fn, require_manifest=(name == "36_manifest_corrupt"))

    # Tests 37, 38, 39: PYTHONOPTIMIZE=1 and -O refusal
    env_opt = dict(os.environ)
    env_opt["PYTHONOPTIMIZE"] = "1"
    r37 = subprocess.run(["bash", "verify.sh"], cwd=root, env=env_opt, capture_output=True, text=True)
    assert r37.returncode == 2, f"TAMPER TEST 37 FAILED: expected exit 2, got {r37.returncode}"

    r38 = subprocess.run(["bash", "verify.sh", "-O"], cwd=root, capture_output=True, text=True)
    assert r38.returncode == 2, f"TAMPER TEST 38 FAILED: expected exit 2, got {r38.returncode}"

    r39 = subprocess.run([sys.executable, "-O", "scripts/prove_theorem_1.py"], cwd=root, capture_output=True, text=True)
    assert r39.returncode != 0, "TAMPER TEST 39 FAILED: python3 -O prove_theorem_1.py was accepted!"

    print(f"CHECK_ALL_OK: {len(tests) + 3}/{len(tests) + 3} adversarial tamper tests rejected, LEAK_HITS=0, manifest verified")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
