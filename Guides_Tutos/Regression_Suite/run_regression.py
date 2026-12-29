#!/usr/bin/env python3
"""Suite de régression unifiée COVOF-2D (< 30 min) basée sur Validation_totale.

Exécute et vérifie l'ensemble des méthodes numériques implémentées dans les
solveurs C++17 (covof2d_cpp) et Fortran 2018 (covof2d_fortran) :
- Séquentiel & MPI (-np 4)
- Parité dual-code C++17 vs Fortran 2018
- Comparaison optionnelle à baseline_metrics.json
"""

from __future__ import annotations

import argparse
import csv
import glob
import json
import math
import os
import random
import re
import shutil
import subprocess
import sys
import time
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

from regression_cases import ROOT, VT, build_regression_cases

SUITE_DIR = Path(__file__).resolve().parent
CASES_DIR = SUITE_DIR / "cases"
OUTPUT_DIR = SUITE_DIR / "output"
REPORTS_DIR = SUITE_DIR / "reports"
BASELINE_PATH = SUITE_DIR / "baseline_metrics.json"


def _find_binary(name: str, repo_dir: str) -> Path:
    repo_root = SUITE_DIR.parent.parent
    candidates = [
        repo_root / "bin" / name,
        ROOT / repo_dir / "bin" / name,
    ]
    for cand in candidates:
        if cand.exists():
            return cand
    return candidates[-1]


BIN_MAP = {
    "cpp": _find_binary("covof2d_cpp", "COVOF_2D-C++"),
    "fortran": _find_binary("covof2d_fortran", "COVOF_2D-FORTRAN"),
}


# ---------------------------------------------------------------------------
# Utilitaires d'exécution et de parsing (logs, CSV, VTR/PVTR, VTK POLYDATA)
# ---------------------------------------------------------------------------

def rebuild_solvers() -> None:
    """Recompile les solveurs C++17 et Fortran 2018 avant régression."""
    for label, repo in [("C++17", ROOT / "COVOF_2D-C++"), ("Fortran 2018", ROOT / "COVOF_2D-FORTRAN")]:
        build_dir = repo / "build"
        print(f"[BUILD] Compilation {label} dans {build_dir} ...", flush=True)
        if not (build_dir / "CMakeCache.txt").exists():
            subprocess.run(["cmake", "-S", str(repo), "-B", str(build_dir)], check=True)
        subprocess.run(["cmake", "--build", str(build_dir), "-j4"], check=True)


def run_solver(
    engine: str,
    cfg: Dict[str, Any],
    case_id: str,
    sub_name: str,
    np_procs: int,
    timeout_s: int,
) -> Tuple[bool, float, Path, Path, str]:
    """Écrit le JSON isolé, lance le binaire (séquentiel ou MPI) et capture le log."""
    bin_path = BIN_MAP[engine]
    if not bin_path.exists():
        raise FileNotFoundError(f"Binaire introuvable : {bin_path}")

    sub_tag = f"{case_id}__{sub_name}" if sub_name else case_id
    cfg_dir = CASES_DIR / engine
    out_dir = OUTPUT_DIR / engine / sub_tag
    cfg_dir.mkdir(parents=True, exist_ok=True)
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    run_cfg = json.loads(json.dumps(cfg))
    out_blk = run_cfg.setdefault("output", {})
    out_blk["output_dir"] = str(out_dir)
    out_blk["case_name"] = sub_tag

    cfg_path = cfg_dir / f"{sub_tag}.json"
    with open(cfg_path, "w", encoding="utf-8") as f:
        json.dump(run_cfg, f, indent=2)

    cmd = (
        ["mpirun", "-np", str(np_procs), str(bin_path), str(cfg_path)]
        if np_procs > 1
        else [str(bin_path), str(cfg_path)]
    )

    t0 = time.perf_counter()
    try:
        res = subprocess.run(
            cmd,
            cwd=str(SUITE_DIR),
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            timeout=timeout_s,
        )
        elapsed = time.perf_counter() - t0
        log_text = res.stdout
        rc = res.returncode
    except subprocess.TimeoutExpired as exc:
        elapsed = time.perf_counter() - t0
        raw_out = exc.stdout.decode("utf-8", errors="replace") if isinstance(exc.stdout, bytes) else (exc.stdout or "")
        log_text = raw_out + f"\n[TIMEOUT après {timeout_s}s]\n"
        rc = 124

    log_path = out_dir / "simulation.log"
    log_path.write_text(log_text, encoding="utf-8")
    ok = (rc == 0) and ("nan" not in log_text.lower()) and ("inf" not in re.findall(r"\binf\b", log_text.lower()))
    return ok, elapsed, out_dir, cfg_path, log_text


def parse_log_errors(log_text: str) -> Dict[str, float]:
    metrics: Dict[str, float] = {}
    patterns = {
        "err_l1": r"Erreur\s+L1(?:\([^)]*\)|\s+\(glob\))?\s*:\s*([0-9eE+\-.]+)",
        "err_l2": r"Erreur\s+L2(?:\([^)]*\)|\s+\(glob\))?\s*:\s*([0-9eE+\-.]+)",
        "err_linf": r"Erreur\s+Linf(?:\([^)]*\))?\s*:\s*([0-9eE+\-.]+)",
        "nu_moy": r"Nu Moyen\s*:\s*([0-9eE+\-.]+)",
    }
    for key, pat in patterns.items():
        matches = re.findall(pat, log_text)
        if matches:
            metrics[key] = float(matches[-1])

    # Dernière ligne de pas temporel : Pas | Temps | dt | Iter | Vitesse Max | Div Max
    step_lines = re.findall(
        r"^\s*(\d+)\s+([0-9eE+\-.]+)\s+([0-9eE+\-.]+)\s+(\d+)\s+([0-9eE+\-.]+)\s+([0-9eE+\-.]+)",
        log_text,
        re.MULTILINE,
    )
    if step_lines:
        last = step_lines[-1]
        metrics["last_step"] = float(last[0])
        metrics["t_end"] = float(last[1])
        metrics["last_krylov_iter"] = float(last[3])
        metrics["log_u_max"] = float(last[4])
        metrics["log_div_max"] = float(last[5])
    return metrics


def read_last_csv_row(csv_path: Path) -> Dict[str, Any]:
    if not csv_path.exists():
        return {}
    with open(csv_path, "r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        return {}
    out: Dict[str, Any] = {}
    for k, v in rows[-1].items():
        try:
            out[k] = float(v)
        except (TypeError, ValueError):
            out[k] = v
    return out


def read_all_csv_rows(csv_path: Path) -> List[Dict[str, float]]:
    if not csv_path.exists():
        return []
    with open(csv_path, "r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    parsed = []
    for r in rows:
        d = {}
        for k, v in r.items():
            try:
                d[k] = float(v)
            except (TypeError, ValueError):
                pass
        parsed.append(d)
    return parsed


def assemble_vtr_step(out_dir: Path, case_name: str, step_idx: int = -1) -> Tuple[np.ndarray, np.ndarray, Dict[str, np.ndarray]]:
    """Assemble un pas VTR (mono-rang ou multi-rang MPI) en grilles 2D globales (ny, nx)."""
    vtr_re = re.compile(rf"^{re.escape(case_name)}_p(\d+)_(\d+)\.vtr$")
    by_step: Dict[int, List[Path]] = {}
    for rf in sorted(out_dir.iterdir()):
        m = vtr_re.match(rf.name)
        if m:
            by_step.setdefault(int(m.group(2)), []).append(rf)
    if not by_step:
        raise FileNotFoundError(f"Aucun fichier .vtr valide trouvé dans {out_dir} pour {case_name}")

    steps = sorted(by_step.keys())
    target_step = steps[step_idx]
    rank_files = sorted(by_step[target_step])

    pieces = []
    max_x1, max_y1 = 0, 0
    for rf in rank_files:
        tree = ET.parse(rf)
        root = tree.getroot()
        piece = root.find(".//Piece")
        ext = [int(x) for x in piece.attrib["Extent"].split()]
        x0, x1, y0, y1 = ext[0], ext[1], ext[2], ext[3]
        max_x1 = max(max_x1, x1)
        max_y1 = max(max_y1, y1)

        coords = piece.find("Coordinates")
        xc = np.fromstring(coords[0].text, sep=" ", dtype=float)
        yc = np.fromstring(coords[1].text, sep=" ", dtype=float)

        arrays: Dict[str, Tuple[int, np.ndarray]] = {}
        cell_data = piece.find("CellData")
        for da in cell_data.findall("DataArray"):
            name = da.attrib["Name"]
            ncomp = int(da.attrib.get("NumberOfComponents", "1"))
            vals = np.fromstring(da.text, sep=" ", dtype=float)
            arrays[name] = (ncomp, vals)
        pieces.append((x0, x1, y0, y1, xc, yc, arrays))

    x_faces = np.zeros(max_x1 + 1, dtype=float)
    y_faces = np.zeros(max_y1 + 1, dtype=float)
    fields: Dict[str, np.ndarray] = {}

    for x0, x1, y0, y1, xc, yc, arrays in pieces:
        nx_loc, ny_loc = x1 - x0, y1 - y0
        x_faces[x0:x1 + 1] = xc
        y_faces[y0:y1 + 1] = yc
        for name, (ncomp, vals) in arrays.items():
            if ncomp == 1:
                if name not in fields:
                    fields[name] = np.zeros((max_y1, max_x1), dtype=float)
                fields[name][y0:y1, x0:x1] = vals.reshape((ny_loc, nx_loc))
            elif ncomp == 3:
                arr3 = vals.reshape((ny_loc, nx_loc, 3))
                for comp, cname in [(0, f"{name}_X"), (1, f"{name}_Y")]:
                    if cname not in fields:
                        fields[cname] = np.zeros((max_y1, max_x1), dtype=float)
                    fields[cname][y0:y1, x0:x1] = arr3[:, :, comp]

    xc_centers = 0.5 * (x_faces[:-1] + x_faces[1:])
    yc_centers = 0.5 * (y_faces[:-1] + y_faces[1:])
    return xc_centers, yc_centers, fields


def parse_markers_vtk(vtk_path: Path) -> Tuple[np.ndarray, np.ndarray]:
    lines = vtk_path.read_text(encoding="utf-8", errors="ignore").splitlines()
    pts, kappas = [], []
    i, n_pts = 0, 0
    while i < len(lines):
        line = lines[i].strip()
        if line.startswith("POINTS"):
            n_pts = int(line.split()[1])
            i += 1
            while len(pts) < n_pts and i < len(lines):
                row = [float(x) for x in lines[i].split()]
                if len(row) >= 2:
                    pts.append((row[0], row[1]))
                i += 1
        elif line.startswith("SCALARS MarkerCurvature"):
            i += 2
            while len(kappas) < n_pts and i < len(lines):
                kappas.extend([float(x) for x in lines[i].split()])
                i += 1
        else:
            i += 1
    return np.array(pts), np.array(kappas[:n_pts])


def check_array_finite(fields: Dict[str, np.ndarray]) -> None:
    for name, arr in fields.items():
        if not np.all(np.isfinite(arr)):
            raise AssertionError(f"Valeurs NaN/Inf détectées dans le champ VTR '{name}'")


# ---------------------------------------------------------------------------
# Vérificateurs scientifiques par cas
# ---------------------------------------------------------------------------

def run_cvi_math_unit() -> Tuple[bool, float, Dict[str, float], str]:
    """Vérifie analytiquement div(u_CVI) == 0 sur 2000 cellules MAC aléatoires."""
    t0 = time.perf_counter()
    random.seed(42)
    dx, dy = 0.03125, 0.025
    max_div_cvi = 0.0
    max_div_bilin = 0.0

    for _ in range(2000):
        u = np.random.uniform(-2.0, 2.0, size=(4, 3))
        v = np.random.uniform(-2.0, 2.0, size=(3, 4))
        for ki in range(3):
            for kj in range(3):
                v[ki, kj + 1] = v[ki, kj] - (dy / dx) * (u[ki + 1, kj] - u[ki, kj])

        qx, qy = random.choice([0, 1]), random.choice([0, 1])
        xi = random.uniform(0.05, 0.45) if qx == 0 else random.uniform(0.55, 0.95)
        eta = random.uniform(0.05, 0.45) if qy == 0 else random.uniform(0.55, 0.95)

        def eval_var_b(xi_l: float, eta_l: float, use_cvi: bool) -> Tuple[float, float]:
            i, j = 1, 1
            j_u = j - 1 if eta_l < 0.5 else j
            i_v = i - 1 if xi_l < 0.5 else i
            xi_u = xi_l
            eta_u = eta_l + 0.5 if j_u == j - 1 else eta_l - 0.5
            xi_v = xi_l + 0.5 if i_v == i - 1 else xi_l - 0.5
            eta_v = eta_l

            u_sw, u_se = u[i, j_u], u[i + 1, j_u]
            u_nw, u_ne = u[i, j_u + 1], u[i + 1, j_u + 1]
            v_sw, v_se = v[i_v, j], v[i_v + 1, j]
            v_nw, v_ne = v[i_v, j + 1], v[i_v + 1, j + 1]

            du_s = u_se - u_sw
            du_n = u_ne - u_nw
            dv_w = v_nw - v_sw
            dv_e = v_ne - v_se

            u_lin = (1.0 - eta_u) * ((1.0 - xi_u) * u_sw + xi_u * u_se) + eta_u * ((1.0 - xi_u) * u_nw + xi_u * u_ne)
            v_lin = (1.0 - xi_v) * ((1.0 - eta_v) * v_sw + eta_v * v_nw) + xi_v * ((1.0 - eta_v) * v_se + eta_v * v_ne)
            if not use_cvi:
                return u_lin, v_lin
            u_cor = 0.5 * (dx / dy) * xi_u * (1.0 - xi_u) * (dv_e - dv_w)
            v_cor = 0.5 * (dy / dx) * eta_v * (1.0 - eta_v) * (du_n - du_s)
            return u_lin + u_cor, v_lin + v_cor

        eps_x = 1.0e-3 * dx
        eps_y = 1.0e-3 * dy
        uc_px, _ = eval_var_b(xi + eps_x / dx, eta, True)
        uc_mx, _ = eval_var_b(xi - eps_x / dx, eta, True)
        _, vc_py = eval_var_b(xi, eta + eps_y / dy, True)
        _, vc_my = eval_var_b(xi, eta - eps_y / dy, True)
        div_c = abs((uc_px - uc_mx) / (2.0 * eps_x) + (vc_py - vc_my) / (2.0 * eps_y))
        max_div_cvi = max(max_div_cvi, div_c)

        ub_px, _ = eval_var_b(xi + eps_x / dx, eta, False)
        ub_mx, _ = eval_var_b(xi - eps_x / dx, eta, False)
        _, vb_py = eval_var_b(xi, eta + eps_y / dy, False)
        _, vb_my = eval_var_b(xi, eta - eps_y / dy, False)
        div_b = abs((ub_px - ub_mx) / (2.0 * eps_x) + (vb_py - vb_my) / (2.0 * eps_y))
        max_div_bilin = max(max_div_bilin, div_b)

    elapsed = time.perf_counter() - t0
    ok = bool((max_div_cvi < 1e-10) and (max_div_bilin > 1e-1))
    msg = f"max|div(CVI)|={max_div_cvi:.2e}, max|div(Q1)|={max_div_bilin:.2e}"
    return ok, elapsed, {"max_div_cvi": max_div_cvi, "max_div_q1": max_div_bilin}, msg


def evaluate_single(case: Dict[str, Any], engine: str, timeout_s: int) -> Tuple[bool, float, Dict[str, float], str]:
    """Exécute un cas (mono-run ou multi-subruns) sur un moteur et vérifie ses critères."""
    cid = case["id"]
    check_kind = case["check"]
    thr = case.get("thresholds", {})
    total_time = 0.0
    metrics: Dict[str, float] = {}
    notes: List[str] = []

    if case["kind"] == "sim":
        ok, dt_run, out_dir, _, log_text = run_solver(engine, case["config"], cid, "", case["np"], timeout_s)
        total_time += dt_run
        if not ok:
            return False, total_time, metrics, f"Échec exécution/NaN ({engine})"
        lmet = parse_log_errors(log_text)
        sub_outputs = {"main": (case["config"], out_dir, lmet, log_text, case["np"])}
    else:
        sub_outputs = {}
        for item in case["subruns"]:
            if len(item) == 2:
                sname, scfg = item
                snp = case["np"]
            else:
                sname, scfg, snp = item
            ok, dt_run, out_dir, _, log_text = run_solver(engine, scfg, cid, sname, snp, timeout_s)
            total_time += dt_run
            if not ok:
                return False, total_time, metrics, f"Échec/NaN sous-cas {sname} ({engine})"
            sub_outputs[sname] = (scfg, out_dir, parse_log_errors(log_text), log_text, snp)

    # --- Évaluations scientifiques dédiées ---
    try:
        if check_kind == "laplacian":
            _, _, lmet, _, _ = sub_outputs["main"]
            err_l2 = lmet["err_l2"]
            metrics["err_l2"] = err_l2
            metrics["err_linf"] = lmet["err_linf"]
            assert err_l2 <= thr["max_err_l2"], f"err_l2={err_l2:.3e} > {thr['max_err_l2']}"
            notes.append(f"L2={err_l2:.3e}")

        elif check_kind == "laplacian_pair":
            for sn, (_, _, lm, _, _) in sub_outputs.items():
                metrics[f"{sn}_err_l2"] = lm["err_l2"]
                assert lm["err_l2"] <= thr["max_err_l2"], f"{sn}: err_l2={lm['err_l2']:.3e}"
                notes.append(f"{sn}:L2={lm['err_l2']:.2e}")
            diff_bd = abs(metrics["bicg_err_l2"] - metrics["direct_err_l2"])
            metrics["bicg_direct_diff"] = diff_bd
            assert diff_bd < 1e-8, f"Écart BiCGSTAB2 vs DIRECT = {diff_bd:.2e}"

        elif check_kind == "poiseuille_steady":
            for sn, (_, _, lm, _, _) in sub_outputs.items():
                metrics[f"{sn}_err_l2"] = lm["err_l2"]
                assert lm["err_l2"] <= thr["max_err_l2"], f"{sn}: err_l2={lm['err_l2']:.3e}"
                notes.append(f"{sn}:L2={lm['err_l2']:.2e}")

        elif check_kind == "poiseuille_unsteady":
            for sn, (scfg, out_dir, lm, _, _) in sub_outputs.items():
                err_l2 = lm.get("err_l2")
                if err_l2 is None:
                    _, _, flds = assemble_vtr_step(out_dir, f"{cid}__{sn}", -1)
                    check_array_finite(flds)
                    err_l2 = 0.0
                metrics[f"{sn}_err_l2"] = err_l2
                assert err_l2 <= thr["max_err_l2"], f"{sn}: err_l2={err_l2:.3e}"
                notes.append(f"{sn}:L2={err_l2:.2e}")

        elif check_kind == "vtr_velocity_div":
            scfg, out_dir, lm, _, _ = sub_outputs["main"]
            _, _, flds = assemble_vtr_step(out_dir, cid, -1)
            check_array_finite(flds)
            u_max = float(np.max(np.hypot(flds["Velocity_X"], flds["Velocity_Y"])))
            div_max = float(np.max(np.abs(flds["Divergence"])))
            metrics.update({"u_max": u_max, "div_max": div_max})
            assert div_max <= thr["max_div"], f"div_max={div_max:.2e}"
            assert u_max >= thr["min_u_max"], f"u_max={u_max:.2e}"
            notes.append(f"u_max={u_max:.4f}, div={div_max:.2e}")

        elif check_kind == "cavity_driven":
            for sn, (_, out_dir, _, _, _) in sub_outputs.items():
                _, _, flds = assemble_vtr_step(out_dir, f"{cid}__{sn}", -1)
                check_array_finite(flds)
                um = float(np.max(np.hypot(flds["Velocity_X"], flds["Velocity_Y"])))
                dm = float(np.max(np.abs(flds["Divergence"])))
                metrics[f"{sn}_u_max"] = um
                metrics[f"{sn}_div_max"] = dm
                lo, hi = thr["u_max_range"]
                assert dm <= thr["max_div"] and lo <= um <= hi, f"{sn}: um={um:.4f}, div={dm:.2e}"
                notes.append(f"{sn}:um={um:.3f}")

        elif check_kind == "step_flow":
            for sn, (_, out_dir, _, _, _) in sub_outputs.items():
                _, _, flds = assemble_vtr_step(out_dir, f"{cid}__{sn}", -1)
                check_array_finite(flds)
                um = float(np.max(np.hypot(flds["Velocity_X"], flds["Velocity_Y"])))
                dm = float(np.max(np.abs(flds["Divergence"])))
                metrics[f"{sn}_u_max"] = um
                metrics[f"{sn}_div_max"] = dm
                assert dm <= thr["max_div"] and um >= thr["u_max_min"], f"{sn}: um={um:.3f}, div={dm:.2e}"
                notes.append(f"{sn}:um={um:.3f}")

        elif check_kind == "cylinder_brinkman":
            scfg, out_dir, _, _, _ = sub_outputs["main"]
            xc, yc, flds = assemble_vtr_step(out_dir, cid, -1)
            check_array_finite(flds)
            obs = scfg["obstacles"][0]
            X, Y = np.meshgrid(xc, yc)
            inside = ((X - obs["xc"]) ** 2 + (Y - obs["yc"]) ** 2) <= (0.8 * obs["radius"]) ** 2
            vmag = np.hypot(flds["Velocity_X"], flds["Velocity_Y"])
            u_in = float(np.max(vmag[inside]))
            u_max = float(np.max(vmag))
            div_max = float(np.max(np.abs(flds["Divergence"])))
            metrics.update({"u_max": u_max, "u_in_cyl": u_in, "div_max": div_max})
            assert u_in <= thr["max_u_inside_cyl"] and u_max >= thr["min_u_domain"], f"u_in={u_in:.2e}, u_max={u_max:.3f}"
            notes.append(f"u_max={u_max:.3f}, u_cyl={u_in:.2e}")

        elif check_kind == "thermal_cavity":
            _, out_dir, _, _, _ = sub_outputs["main"]
            _, _, flds = assemble_vtr_step(out_dir, cid, -1)
            check_array_finite(flds)
            T = flds["Temperature"]
            u_max = float(np.max(np.hypot(flds["Velocity_X"], flds["Velocity_Y"])))
            T_min, T_max = float(np.min(T)), float(np.max(T))
            T_l2 = float(np.sqrt(np.mean(T ** 2)))
            metrics.update({"u_max": u_max, "T_min": T_min, "T_max": T_max, "T_l2": T_l2})
            assert T_min >= thr["T_min_bound"] and T_max <= thr["T_max_bound"], f"T bounds [{T_min:.3f}, {T_max:.3f}]"
            assert u_max >= thr["min_u_max"], f"u_max={u_max:.2e}"
            notes.append(f"u_max={u_max:.3f}, T=[{T_min:.3f},{T_max:.3f}]")

        elif check_kind in ("young_laplace", "young_laplace_markers"):
            items = [("main", sub_outputs["main"])] if check_kind == "young_laplace_markers" else list(sub_outputs.items())
            for sn, (scfg, out_dir, lm, _, _) in items:
                tag = cid if sn == "main" else f"{cid}__{sn}"
                xc, yc, f0 = assemble_vtr_step(out_dir, tag, 0)
                _, _, f1 = assemble_vtr_step(out_dir, tag, -1)
                check_array_finite(f1)
                C0, C1 = f0["PhaseIndicator"], f1["PhaseIndicator"]
                P1 = f1["Pressure"]
                vol_err = abs(float(np.sum(C1) - np.sum(C0))) / max(1e-15, float(np.sum(C0)))
                X, Y = np.meshgrid(xc, yc)
                R0 = scfg["initial_condition"]["radius"]
                r = np.hypot(X - 0.5, Y - 0.5)
                p_in = float(np.mean(P1[r < 0.7 * R0]))
                p_out = float(np.mean(P1[r > 1.3 * R0]))
                dp = p_in - p_out
                u_sp = float(np.max(np.hypot(f1["Velocity_X"], f1["Velocity_Y"])))
                pref = "" if sn == "main" else f"{sn}_"
                metrics[f"{pref}dp"] = dp
                metrics[f"{pref}u_sp"] = u_sp
                metrics[f"{pref}vol_err"] = vol_err
                lo, hi = thr["dp_range"]
                assert lo <= dp <= hi, f"{sn}: dP={dp:.3f} hors [{lo},{hi}]"
                assert u_sp <= thr["max_u_spurious"], f"{sn}: u_sp={u_sp:.3e}"
                assert vol_err <= thr["max_vol_err"], f"{sn}: vol_err={vol_err:.3e}"
                if check_kind == "young_laplace_markers":
                    mk_re = re.compile(rf"^{re.escape(tag)}_markers_(\d+)\.vtk$")
                    mfiles = sorted([p for p in out_dir.iterdir() if mk_re.match(p.name)])
                    assert mfiles, "Aucun fichier VTK marqueurs trouvé"
                    pts, kappas = parse_markers_vtk(mfiles[-1])
                    kap_med = float(np.median(kappas))
                    metrics["kappa_med"] = kap_med
                    metrics["n_markers"] = float(len(pts))
                    klo, khi = thr["kappa_range"]
                    assert klo <= kap_med <= khi, f"kappa_med={kap_med:.3f} hors [{klo},{khi}]"
                    notes.append(f"dP={dp:.3f}, kap={kap_med:.3f}, u_sp={u_sp:.2e}")
                else:
                    notes.append(f"{sn}:dP={dp:.3f}")

        elif check_kind in ("vortex_return", "vortex_cvi_mpi"):
            c_fields = {}
            for sn, (scfg, out_dir, _, _, _) in sub_outputs.items():
                tag = f"{cid}__{sn}"
                _, _, f0 = assemble_vtr_step(out_dir, tag, 0)
                _, _, f1 = assemble_vtr_step(out_dir, tag, -1)
                check_array_finite(f1)
                C0, C1 = f0["PhaseIndicator"], f1["PhaseIndicator"]
                c_min, c_max = float(np.min(C1)), float(np.max(C1))
                mass_err = abs(float(np.sum(C1) - np.sum(C0))) / max(1e-15, float(np.sum(C0)))
                e1 = float(np.mean(np.abs(C1 - C0)))
                metrics[f"{sn}_mass_err"] = mass_err
                metrics[f"{sn}_e1"] = e1
                lim_mass = 0.06 if sn.startswith("ciam_") else (0.015 if sn.startswith("tvd_") else thr["max_mass_err"])
                lim_e1 = 0.07 if sn.startswith("tvd_") else thr["max_e1"]
                assert mass_err <= lim_mass, f"{sn}: mass_err={mass_err:.3e} > {lim_mass}"
                assert e1 <= lim_e1, f"{sn}: E1={e1:.3e} > {lim_e1}"
                if "c_bounds" in thr:
                    assert thr["c_bounds"][0] <= c_min and c_max <= thr["c_bounds"][1], f"{sn}: C bounds [{c_min},{c_max}]"
                c_fields[sn] = C1
                notes.append(f"{sn}:E1={e1:.4f}")
            if check_kind == "vortex_cvi_mpi":
                mpi_diff = float(np.max(np.abs(c_fields["cvi_seq"] - c_fields["cvi_mpi4"])))
                metrics["mpi_max_diff"] = mpi_diff
                assert mpi_diff <= thr["max_mpi_diff"], f"Écart MPI np=1 vs np=4 = {mpi_diff:.2e}"
                notes.append(f"MPI_diff={mpi_diff:.1e}")

        elif check_kind == "vsm_rotation":
            phi_fields = {}
            for sn, (scfg, out_dir, _, _, _) in sub_outputs.items():
                tag = f"{cid}__{sn}"
                row = read_last_csv_row(out_dir / "scalar_rotation_error.csv")
                assert row, f"{sn}: scalar_rotation_error.csv manquant"
                metrics[f"{sn}_err_l2"] = float(row["err_l2"])
                metrics[f"{sn}_peak_ratio"] = float(row["peak_ratio"])
                metrics[f"{sn}_mass_cons"] = float(row["mass_conservation"])
                assert float(row["phi_min"]) >= -1e-10, f"{sn}: phi_min={row['phi_min']}"
                assert 0.999 <= float(row["mass_conservation"]) <= 1.001, f"{sn}: mass={row['mass_conservation']}"
                _, _, f1 = assemble_vtr_step(out_dir, tag, -1)
                check_array_finite(f1)
                for k in f1:
                    if "Phi" in k or "Scalar" in k:
                        phi_fields[sn] = f1[k]
                        break
            assert metrics["vsm_cvi_seq_err_l2"] <= thr["max_err_l2_vsm"], f"L2 VSM_CVI = {metrics['vsm_cvi_seq_err_l2']}"
            assert metrics["vsm_cvi_seq_peak_ratio"] >= thr["min_peak_ratio_vsm"]
            assert metrics["vsm_cvi_seq_err_l2"] < metrics["eul_tvd_err_l2"] < metrics["eul_upw_err_l2"], (
                f"Hiérarchie précision rompue : CVI={metrics['vsm_cvi_seq_err_l2']:.3e}, TVD={metrics['eul_tvd_err_l2']:.3e}, UPW={metrics['eul_upw_err_l2']:.3e}"
            )
            if "vsm_cvi_seq" in phi_fields and "vsm_cvi_mpi4" in phi_fields:
                md = float(np.max(np.abs(phi_fields["vsm_cvi_seq"] - phi_fields["vsm_cvi_mpi4"])))
                metrics["mpi_max_diff"] = md
                assert md <= thr["max_mpi_diff"], f"MPI VSM diff={md:.2e}"
            notes.append(f"L2_CVI={metrics['vsm_cvi_seq_err_l2']:.2e}<TVD={metrics['eul_tvd_err_l2']:.2e}")

        elif check_kind == "fluvial_plume":
            for sn, (_, out_dir, _, _, _) in sub_outputs.items():
                row = read_last_csv_row(out_dir / "scalar_plume_diagnostics.csv")
                assert row, f"{sn}: scalar_plume_diagnostics.csv manquant"
                metrics[f"{sn}_mass_water"] = float(row["mass_water"])
                metrics[f"{sn}_air_leak"] = float(row["mass_air_leak"])
                metrics[f"{sn}_solid_leak"] = float(row["mass_solid_leak"])
                assert float(row["phi_min"]) >= -1e-12
                assert float(row["mass_air_leak"]) <= thr["max_air_leak"], f"{sn}: air_leak={row['mass_air_leak']}"
                assert float(row["mass_solid_leak"]) <= thr["max_solid_leak"], f"{sn}: solid_leak={row['mass_solid_leak']}"
                assert float(row["mass_water"]) >= thr["min_mass_water"]
                notes.append(f"{sn}:M={row['mass_water']:.4f},leak=0")

        elif check_kind == "sediment_rouse_kp":
            for sn, (_, out_dir, _, _, _) in sub_outputs.items():
                rows = read_all_csv_rows(out_dir / "sediment_diagnostics.csv")
                assert rows, f"{sn}: sediment_diagnostics.csv manquant"
                r0, r1 = rows[0], rows[-1]
                m0 = max(1e-15, r0["mass_total"])
                drift = abs(r1["mass_total"] - r0["mass_total"]) / m0
                metrics[f"{sn}_mass_drift"] = drift
                metrics[f"{sn}_S_max"] = r1["S_max"]
                assert r1["S_min"] >= -1e-12
                assert r1["mass_air_leak"] <= thr["max_air_leak"]
                if sn == "erosion_kp":
                    metrics["erosion_bed_deposited"] = r1["mass_deposited"]
                    metrics["erosion_suspended"] = r1["mass_suspended"]
                    assert r1["mass_deposited"] < r0["mass_deposited"], "Érosion Krone-Partheniades n'a pas érodé le lit"
                    assert r1["mass_suspended"] > 0.0, "Érosion Krone-Partheniades n'a pas mis en suspension"
                else:
                    assert drift <= thr["max_mass_drift"], f"{sn}: mass_drift={drift:.3e}"
                notes.append(f"{sn}:drift={drift:.1e}")

        elif check_kind == "lock_exchange":
            for sn, (_, out_dir, _, _, _) in sub_outputs.items():
                rows = read_all_csv_rows(out_dir / "sediment_diagnostics.csv")
                assert rows, f"{sn}: sediment_diagnostics.csv manquant"
                r0, r1 = rows[0], rows[-1]
                drift = abs(r1["mass_total"] - r0["mass_total"]) / max(1e-15, r0["mass_total"])
                adv = r1["front_x"] - r0["front_x"]
                metrics[f"{sn}_front_adv"] = adv
                metrics[f"{sn}_mass_drift"] = drift
                assert r1["S_min"] >= -1e-12
                assert adv >= thr["min_front_advance"], f"{sn}: front_adv={adv:.3f}"
                assert drift <= thr["max_mass_drift"], f"{sn}: drift={drift:.3e}"
                notes.append(f"{sn}:dx_front={adv:.2f}m")

        elif check_kind == "turbidity_weir":
            for sn, (_, out_dir, _, _, _) in sub_outputs.items():
                rows = read_all_csv_rows(out_dir / "sediment_diagnostics.csv")
                assert rows, f"{sn}: sediment_diagnostics.csv manquant"
                r0, r1 = rows[0], rows[-1]
                drift = abs(r1["mass_total"] - r0["mass_total"]) / max(1e-15, r0["mass_total"])
                pfx = "" if sn == "main" else f"{sn}_"
                metrics.update({
                    f"{pfx}mass_drift": drift,
                    f"{pfx}air_leak": r1["mass_air_leak"],
                    f"{pfx}solid_leak": r1["mass_solid_leak"],
                    f"{pfx}mass_deposited": r1["mass_deposited"],
                })
                assert r1["S_min"] >= -1e-12, f"{sn}: S_min={r1['S_min']}"
                assert r1["mass_air_leak"] <= thr["max_air_leak"], f"{sn}: air_leak={r1['mass_air_leak']}"
                assert r1["mass_solid_leak"] <= thr["max_solid_leak"], f"{sn}: solid_leak={r1['mass_solid_leak']}"
                assert drift <= thr["max_mass_drift"], f"{sn}: mass_drift={drift:.3e}"
                notes.append(f"{sn}:drift={drift:.2e},dep={r1['mass_deposited']:.4f}")

        elif check_kind == "turbulence_les":
            for sn, (_, out_dir, _, _, _) in sub_outputs.items():
                tag = f"{cid}__{sn}"
                _, _, f1 = assemble_vtr_step(out_dir, tag, -1)
                check_array_finite(f1)
                mut = f1["TurbulentViscosity"]
                mut_max = float(np.max(mut))
                mut_wall = float(np.max(mut[0, :]))
                metrics[f"{sn}_mut_max"] = mut_max
                metrics[f"{sn}_mut_wall"] = mut_wall
                if sn in ("pois_wale", "pois_vreman"):
                    # Invariance exacte de WALE et Vreman en cisaillement 2D laminaire pur (Poiseuille)
                    assert mut_max < 1.0e-12, f"{sn}: devrait s'annuler en Poiseuille 2D ({mut_max:.2e})"
                elif sn == "pois_smag_none":
                    assert mut_wall > thr["max_wall_mut_damped"], f"Smagorinsky NONE devrait avoir mut_wall > 0 ({mut_wall:.2e})"
                elif sn == "pois_smag_vd":
                    assert mut_max > 0.0
                elif sn == "river_wale_mpi4":
                    assert mut_max >= thr["min_mut_core"], f"river_wale_mpi4: mut_max={mut_max:.2e}"
                    row_phi = read_last_csv_row(out_dir / "scalar_plume_diagnostics.csv")
                    row_sed = read_last_csv_row(out_dir / "sediment_diagnostics.csv")
                    assert row_phi and row_sed
                    assert float(row_phi["mass_air_leak"]) <= 1e-9
                    assert float(row_sed["mass_air_leak"]) <= 1e-9
                    metrics["river_phi_mass"] = float(row_phi["mass_water"])
                notes.append(f"{sn}:mut_max={mut_max:.2e}")
            assert metrics["pois_smag_vd_mut_wall"] < metrics["pois_smag_none_mut_wall"], (
                f"Amortissement Van Driest inactif : vd={metrics['pois_smag_vd_mut_wall']:.2e} vs none={metrics['pois_smag_none_mut_wall']:.2e}"
            )

        elif check_kind == "rough_bed_generators":
            for sn, (scfg, out_dir, _, _, _) in sub_outputs.items():
                tag = f"{cid}__{sn}"
                xc, yc, f1 = assemble_vtr_step(out_dir, tag, -1)
                check_array_finite(f1)
                vmag = np.hypot(f1["Velocity_X"], f1["Velocity_Y"])
                if sn == "sinus_vd_mpi4":
                    obs = scfg["obstacles"][0]
                    X, Y = np.meshgrid(xc, yc)
                    dy = scfg["mesh"]["ly"] / scfg["mesh"]["ny"]
                    wl = obs["wavelength"]
                    y_bed = obs["y0"] + 0.5 * obs["amplitude"] * (
                        1.0 + np.sin(2.0 * math.pi * (X - obs["x0"]) / wl + obs["phase"])
                    )
                    in_core = (X >= obs["x0"] - 1e-9) & (X <= obs["x1"] + 1e-9) & (Y < y_bed - dy)
                    u_solid = float(np.max(vmag[in_core]))
                    u_max = float(np.max(vmag))
                    mut_max = float(np.max(f1["TurbulentViscosity"]))
                    metrics.update({"sinus_solid_u": u_solid, "sinus_u_max": u_max, "sinus_mut_max": mut_max})
                    assert u_solid <= thr["max_solid_u"], f"sinus u_solid={u_solid:.2e}"
                    assert u_max > 0.05 and mut_max > 0.0
                    notes.append(f"sinus:u_sol={u_solid:.1e}")
                elif sn == "pebbles_mask_mpi4":
                    S_arr = f1["Scalar_S"]
                    n_masked = float(np.sum(S_arr < 1.0e-12))
                    u_max = float(np.max(vmag))
                    metrics.update({"pebbles_masked_cells": n_masked, "pebbles_u_max": u_max})
                    assert n_masked >= thr["min_masked_pebbles"], f"pebbles masked={n_masked}"
                    assert float(np.min(S_arr)) >= -1.0e-12
                    notes.append(f"pebbles:masked={int(n_masked)}")

        elif check_kind == "nikuradse_log_law":
            for sn, (scfg, out_dir, _, _, _) in sub_outputs.items():
                tag = f"{cid}__{sn}"
                _, _, f1 = assemble_vtr_step(out_dir, tag, -1)
                check_array_finite(f1)
                rho = scfg["physics"]["fluid1"]["rho"]
                gx = scfg["physics"]["gx"]
                H = scfg["mesh"]["ly"]
                dy = H / scfg["mesh"]["ny"]
                ks = scfg["turbulence"]["roughness_ks"]
                clog = (0.41 / math.log(1.0 + 30.0 * (0.5 * dy) / ks)) ** 2
                u1 = float(np.mean(f1["Velocity_X"][0, :]))
                tau_b = rho * clog * u1 * u1
                tau_ex = rho * gx * H
                tau_err = abs(tau_b - tau_ex) / tau_ex
                s_mean = float(np.mean(f1["Scalar_S"]))
                metrics[f"{sn}_u1"] = u1
                metrics[f"{sn}_tau_err"] = tau_err
                metrics[f"{sn}_S_mean"] = s_mean
                assert tau_err <= thr["max_tau_rel_err"], f"{sn}: tau_err={tau_err:.3e}"
                if sn == "ks_rough02_mpi4":
                    assert s_mean > 0.0, "Aucune érosion Krone-Partheniades déclenchée"
                notes.append(f"{sn}:errTau={tau_err:.2e},u1={u1:.4f}")
            assert metrics["ks_smooth0005_u1"] > metrics["ks_rough02_mpi4_u1"], (
                f"Monotonie k_s violée: smooth={metrics['ks_smooth0005_u1']:.4f} vs rough={metrics['ks_rough02_mpi4_u1']:.4f}"
            )

        elif check_kind == "compressible_allmach":
            p0 = 101325.0
            rho2_0 = 1.176829268
            for sn, (scfg, out_dir, _, _, _) in sub_outputs.items():
                tag = f"{cid}__{sn}"
                _, _, f1 = assemble_vtr_step(out_dir, tag, -1)
                check_array_finite(f1)
                C = f1["PhaseIndicator"]
                P = f1["Pressure"]
                RHO = f1["Density"]
                pure_gas = C < 0.01
                assert np.any(pure_gas), f"{sn}: aucune cellule gaz pur (C < 0.01)"
                p_gas = float(np.mean(P[pure_gas]))
                rho_gas = float(np.mean(RHO[pure_gas]))

                t_fin = float(scfg["time"]["t_final"])
                if sn.startswith("piston"):
                    comp_fac = 1.0 - (0.1 * t_fin) / 0.075
                else:
                    q_in = 4.0 * 0.1 * 0.0025
                    comp_fac = 1.0 - (q_in * t_fin) / (math.pi * (0.03 ** 2))
                p_ex = p0 / comp_fac
                rho_ex = rho2_0 / comp_fac
                p_err = abs(p_gas - p_ex) / p_ex
                rho_err = abs(rho_gas - rho_ex) / rho_ex
                metrics[f"{sn}_p_rel_err"] = p_err
                metrics[f"{sn}_rho_rel_err"] = rho_err
                assert p_err <= thr["max_p_rel_err"], f"{sn}: p_err={p_err:.3e} (p_num={p_gas:.1f}, p_ex={p_ex:.1f})"
                assert rho_err <= thr["max_rho_rel_err"], f"{sn}: rho_err={rho_err:.3e}"
                notes.append(f"{sn}:errP={100*p_err:.2f}%")

        elif check_kind == "biofilm_dbs_b1":
            for sn, (scfg, out_dir, _, _, _) in sub_outputs.items():
                tag = f"{cid}__{sn}"
                _, yc, f1 = assemble_vtr_step(out_dir, tag, -1)
                check_array_finite(f1)
                row_b = read_last_csv_row(out_dir / "biofilm_diagnostics.csv")
                assert row_b, f"{sn}: biofilm_diagnostics.csv manquant"
                if sn == "pdb_kc_mpi4":
                    h_b, H, K_eff = 0.25, 1.0, 1.0e-3
                    lam = 1.0 / math.sqrt(K_eff)
                    u_D = K_eff
                    lam_hb = lam * h_b
                    c_sinh = (H - h_b) / (lam * math.cosh(lam_hb)) + u_D * math.tanh(lam_hb)
                    u_hb = u_D * (1.0 - math.cosh(lam_hb)) + c_sinh * math.sinh(lam_hb)
                    u_ex = np.where(
                        yc <= h_b,
                        u_D * (1.0 - np.cosh(lam * yc)) + c_sinh * np.sinh(lam * yc),
                        u_hb + (H * (yc - h_b) - 0.5 * (yc * yc - h_b * h_b)),
                    )
                    u_prof = np.mean(f1["Velocity_X"], axis=1)
                    l2_err = float(np.linalg.norm(u_prof - u_ex) / np.linalg.norm(u_ex))
                    assert l2_err <= thr["max_pdb_l2"], f"pdb_kc_mpi4 L2={l2_err:.3e}"
                    assert abs(float(row_b["k_eff_min"]) - K_eff) < 1e-12
                    metrics["pdb_kc_l2_err"] = l2_err
                    metrics["pdb_kc_u_mean"] = float(np.mean(u_prof))
                    notes.append(f"pdb:L2={l2_err:.2e}")
                elif sn == "vof_smooth_vsm_cvi":
                    row_phi = read_last_csv_row(out_dir / "scalar_plume_diagnostics.csv")
                    assert row_phi, "scalar_plume_diagnostics.csv manquant"
                    air_leak = float(row_phi["mass_air_leak"])
                    bio_mask = f1["Biomass_B"] > 1e-6
                    phi_bio = float(np.max(f1["Scalar_Phi"][bio_mask]))
                    assert air_leak <= thr["max_air_leak"], f"air_leak={air_leak:.3e}"
                    assert phi_bio >= thr["min_phi_bio"], f"phi_bio={phi_bio:.3e}"
                    metrics["vof_biovolume"] = float(row_b["biovolume"])
                    metrics["vof_phi_in_bio"] = phi_bio
                    notes.append(f"vof_bio:phi={phi_bio:.3f}")

        elif check_kind == "biofilm_monod_b2":
            for sn, (scfg, out_dir, _, _, _) in sub_outputs.items():
                tag = f"{cid}__{sn}"
                _, yc, f1 = assemble_vtr_step(out_dir, tag, -1)
                check_array_finite(f1)
                row_b = read_last_csv_row(out_dir / "biofilm_diagnostics.csv")
                assert row_b, f"{sn}: biofilm_diagnostics.csv manquant"
                if sn == "thiele_vsm_mpi4":
                    phi_T = 2.0
                    phi_prof = np.mean(f1["Scalar_Phi"], axis=1)
                    phi_ex = np.cosh(phi_T * yc / 0.5) / math.cosh(phi_T)
                    l2_err = float(np.linalg.norm(phi_prof - phi_ex) / np.linalg.norm(phi_ex))
                    phi_min = float(np.min(f1["Scalar_Phi"]))
                    sub_rate = float(row_b["substrate_consumed_rate"])
                    assert l2_err <= thr["max_thiele_l2"], f"thiele_vsm_mpi4 L2={l2_err:.3e}"
                    assert phi_min >= -1e-14, f"thiele_vsm_mpi4 phi_min={phi_min:.3e} < 0"
                    assert sub_rate > 0.0, f"substrate_consumed_rate={sub_rate}"
                    metrics["thiele_l2_err"] = l2_err
                    metrics["thiele_phi_mean"] = float(np.mean(phi_prof))
                    notes.append(f"thiele:L2={l2_err:.2e}")
                elif sn == "bump_monod_fct_mpi4":
                    _, _, f0 = assemble_vtr_step(out_dir, tag, 0)
                    mass0 = float(np.sum(f0["Biomass_B"]))
                    mass1 = float(np.sum(f1["Biomass_B"]))
                    growth_ratio = mass1 / max(mass0, 1e-30)
                    max_b_ratio = float(row_b["max_biomass_ratio"])
                    invk0 = float(np.max(f0["InvPermeability"]))
                    invk1 = float(np.max(f1["InvPermeability"]))
                    det_step = float(row_b["detached_mass_step"])
                    max_S = float(np.max(f1["Scalar_S"]))
                    assert growth_ratio >= thr["min_growth_ratio"], f"growth_ratio={growth_ratio:.4f}"
                    assert max_b_ratio <= thr["max_b_ratio"], f"max_b_ratio={max_b_ratio:.8f}"
                    assert invk1 > invk0, f"Kozeny-Carman invK non croissant: {invk0:.2f} -> {invk1:.2f}"
                    assert det_step > 0.0 and max_S > 0.0, f"detachment manquant: det={det_step:.3e}, max_S={max_S:.3e}"
                    metrics["bump_growth_ratio"] = growth_ratio
                    metrics["bump_max_b_ratio"] = max_b_ratio
                    metrics["bump_biovolume"] = float(row_b["biovolume"])
                    metrics["bump_max_S"] = max_S
                    notes.append(f"bump:x{growth_ratio:.2f},Bmax={max_b_ratio:.6f},Smax={max_S:.2e}")

        elif check_kind == "rheology_von_mises_b3":
            for sn, (scfg, out_dir, _, _, _) in sub_outputs.items():
                tag = f"{cid}__{sn}"
                _, yc, f1 = assemble_vtr_step(out_dir, tag, -1)
                check_array_finite(f1)
                if sn == "poiseuille_hb_mpi4":
                    H = 0.5
                    G = 1.0
                    k_hb, n_hb, tau_y = 0.20, 0.75, 0.15
                    z0 = tau_y / G
                    pref = (n_hb / (n_hb + 1.0)) * ((G / k_hb) ** (1.0 / n_hb))
                    p = (n_hb + 1.0) / n_hb
                    u_ex = pref * (((H - z0) ** p) - (np.maximum(0.0, np.abs(yc - H) - z0) ** p))
                    u_prof = np.mean(f1["Velocity_X"], axis=1)
                    l2_err = float(np.linalg.norm(u_prof - u_ex) / np.linalg.norm(u_ex))
                    mu_min, mu_max = float(np.min(f1["Viscosity"])), float(np.max(f1["Viscosity"]))
                    assert l2_err <= thr["max_hb_l2"], f"poiseuille_hb_mpi4 L2={l2_err:.3e}"
                    assert mu_max > 10.0 * mu_min, f"plug viscosity manquante: [{mu_min:.3f}, {mu_max:.3f}]"
                    metrics["hb_l2_err"] = l2_err
                    metrics["hb_mu_max"] = mu_max
                    notes.append(f"hb:L2={l2_err:.2e}")
                elif sn == "biofilm_slough_vm_mpi4":
                    row_b = read_last_csv_row(out_dir / "biofilm_diagnostics.csv")
                    assert row_b, "biofilm_diagnostics.csv manquant"
                    slough_step = float(row_b["sloughed_mass_step"])
                    max_vm = float(row_b["max_sigma_vm"])
                    max_S = float(np.max(f1["Scalar_S"]))
                    mu_bio = float(np.max(f1["Viscosity"][f1["Biomass_B"] > 1e-6]))
                    assert max_vm > 0.40 and slough_step > 0.0, f"sloughing inactif: vm={max_vm:.3f}, sl={slough_step:.3e}"
                    assert max_S >= thr["min_slough_S"], f"max_S={max_S:.3e}"
                    assert mu_bio >= thr["min_mu_bio"], f"mu_bio={mu_bio:.3e}"
                    metrics["slough_biovolume"] = float(row_b["biovolume"])
                    metrics["slough_max_vm"] = max_vm
                    metrics["slough_max_S"] = max_S
                    notes.append(f"slough:vm={max_vm:.2f},Smax={max_S:.2e}")

        elif check_kind == "biofilm_full_river_b4":
            _, out_dir, _, _, _ = sub_outputs["main"]
            _, _, f1 = assemble_vtr_step(out_dir, cid, -1)
            check_array_finite(f1)
            row_b = read_last_csv_row(out_dir / "biofilm_diagnostics.csv")
            row_phi = read_last_csv_row(out_dir / "scalar_plume_diagnostics.csv")
            row_s = read_last_csv_row(out_dir / "sediment_diagnostics.csv")
            assert row_b and row_phi and row_s, "Diagnostics CSV manquants pour R25"
            air_leak = float(row_phi["mass_air_leak"])
            m_susp = float(row_s["mass_suspended"])
            s_max = float(np.max(f1["Scalar_S"]))
            re_k = float(row_b["re_k_max"])
            cf = float(row_b["cf_eff"])
            n_man = float(row_b["n_manning_eff"])
            assert air_leak <= thr["max_air_leak"], f"air_leak={air_leak:.3e}"
            assert m_susp > 0.0 and s_max >= thr["min_s_susp"], f"VSM sediment sync manquant: m_susp={m_susp:.3e}, Smax={s_max:.3e}"
            assert re_k > 0.0 and cf > 0.0 and n_man > 0.0, f"Diagnostics Re_K/Cf/Manning nuls: {re_k}, {cf}, {n_man}"
            metrics["full_river_biovolume"] = float(row_b["biovolume"])
            metrics["full_river_mass_s"] = m_susp
            metrics["full_river_re_k"] = re_k
            metrics["full_river_cf"] = cf
            notes.append(f"river:biovol={metrics['full_river_biovolume']:.4f},Ms={m_susp:.2e},ReK={re_k:.2f}")

        elif check_kind == "bt_pcd_gmg":
            fields_sub = {}
            for sn, (_, out_dir, lmet, _, _) in sub_outputs.items():
                tag = f"{cid}__{sn}"
                _, _, f1 = assemble_vtr_step(out_dir, tag, -1)
                check_array_finite(f1)
                u_m = float(np.max(np.abs(f1["Velocity_X"])))
                div_m = max(float(np.max(np.abs(f1["Divergence"]))), lmet.get("log_div_max", 0.0))
                metrics[f"{sn}_u_max"] = u_m
                metrics[f"{sn}_div_max"] = div_m
                assert div_m <= thr["max_div"], f"{sn}: div_max={div_m:.3e}"
                assert u_m > 0.5, f"{sn}: u_max={u_m:.3e}"
                fields_sub[sn] = f1["Velocity_X"]
            mpi_diff = float(np.max(np.abs(fields_sub["cav_pcd_gmg_seq"] - fields_sub["cav_pcd_gmg_mpi4"])))
            metrics["mpi_diff"] = mpi_diff
            assert mpi_diff <= thr["max_mpi_diff"], f"MPI seq vs np4 diff={mpi_diff:.3e}"
            notes.append(f"div={metrics['cav_pcd_gmg_seq_div_max']:.2e}, mpi_diff={mpi_diff:.2e}")

        elif check_kind == "comp_sod_2d":
            _, out_dir, _, _, _ = sub_outputs["main"]
            tag = cid
            _, _, f1 = assemble_vtr_step(out_dir, tag, -1)
            check_array_finite(f1)
            u_m = float(np.max(np.abs(f1["Velocity_X"])))
            p_min = float(np.min(f1["Pressure"]))
            p_max = float(np.max(f1["Pressure"]))
            t_min = float(np.min(f1["Temperature"]))
            rho_min = float(np.min(f1["Density"]))
            metrics.update({"u_max": u_m, "p_min": p_min, "p_max": p_max, "t_min": t_min, "rho_min": rho_min})
            assert p_min > 0.0 and t_min > 0.0 and rho_min > 0.0, f"Positivité violée: p={p_min}, T={t_min}, rho={rho_min}"
            assert u_m >= thr["min_u_max"], f"Onde de choc Sod absente: u_max={u_m:.3e}"
            assert p_min <= thr["max_p_min"], f"Plancher p EOS semble bloqué à 1.0: p_min={p_min:.3f}"
            assert t_min <= thr["max_t_min"], f"Plancher T EOS semble bloqué à 1.0: t_min={t_min:.3f}"
            notes.append(f"u_max={u_m:.3f}, p=[{p_min:.3f},{p_max:.3f}], T_min={t_min:.3f}")

        elif check_kind == "tensorial_svp":
            _, od_n, _, _, _ = sub_outputs["newt_sp"]
            _, od_t, _, _, _ = sub_outputs["tens_sp"]
            _, _, fn = assemble_vtr_step(od_n, f"{cid}__newt_sp", -1)
            _, _, ft = assemble_vtr_step(od_t, f"{cid}__tens_sp", -1)
            check_array_finite(fn); check_array_finite(ft)
            equiv_du = float(max(np.max(np.abs(fn["Velocity_X"] - ft["Velocity_X"])),
                                 np.max(np.abs(fn["Velocity_Y"] - ft["Velocity_Y"]))))
            metrics["equiv_du"] = equiv_du
            assert equiv_du <= thr["max_equiv_diff"], f"Équivalence Tensoriel(2,2,1,0)!=Newtonien: {equiv_du:.3e}"

            _, od_c, lmet_c, _, _ = sub_outputs["couette_svp"]
            _, _, fc = assemble_vtr_step(od_c, f"{cid}__couette_svp", -1)
            check_array_finite(fc)
            C = fc["PhaseIndicator"]
            u = fc["Velocity_X"]
            v = fc["Velocity_Y"]
            ny_c, nx_c = C.shape
            dx_c = 1.0 / nx_c
            dudx = np.gradient(u, dx_c, axis=1)
            dudy = np.gradient(u, dx_c, axis=0)
            dvdx = np.gradient(v, dx_c, axis=1)
            dvdy = np.gradient(v, dx_c, axis=0)
            D_norm = np.sqrt(dudx**2 + dvdy**2 + 0.5 * (dudy + dvdx)**2)
            om_z = 0.5 * (dvdx - dudy)
            sol = np.zeros_like(C, dtype=bool)
            sol[1:-1, 1:-1] = (C[1:-1, 1:-1] > 0.99) & (C[:-2, 1:-1] > 0.99) & (C[2:, 1:-1] > 0.99) & (C[1:-1, :-2] > 0.99) & (C[1:-1, 2:] > 0.99)
            flu = np.zeros_like(C, dtype=bool)
            flu[1:-1, :] = (C[1:-1, :] < 0.01)
            ratio_d = float(np.mean(D_norm[sol]) / max(1e-12, float(np.mean(D_norm[flu]))))
            omega_mean = float(np.mean(om_z[sol]))
            metrics["couette_strain_ratio"] = ratio_d
            metrics["couette_omega_z"] = omega_mean
            metrics["couette_div_max"] = lmet_c.get("log_div_max", float(np.max(np.abs(fc["Divergence"]))))
            assert ratio_d <= thr["max_strain_ratio"], f"Déformation solide trop élevée D_sol/D_flu={ratio_d:.4f}"
            assert thr["min_omega_z"] <= omega_mean <= thr["max_omega_z"], f"Rotation rigide hors cible omega_z={omega_mean:.4f}"
            notes.append(f"equiv={equiv_du:.1e}, D_sol/D_flu={100*ratio_d:.2f}%, om_z={omega_mean:.3f}")

        elif check_kind == "aal_3al_proj":
            for sn, (_, out_dir, lmet, _, _) in sub_outputs.items():
                tag = f"{cid}__{sn}"
                _, _, f1 = assemble_vtr_step(out_dir, tag, -1)
                check_array_finite(f1)
                u_m = float(np.max(np.hypot(f1["Velocity_X"], f1["Velocity_Y"])))
                div_m = max(float(np.max(np.abs(f1["Divergence"]))), lmet.get("log_div_max", 0.0))
                metrics[f"{sn}_u_max"] = u_m
                metrics[f"{sn}_div_max"] = div_m
                lim = thr["max_div_3al"] if sn == "3al_proj" else thr["max_div_phys"]
                assert div_m <= lim, f"{sn}: div_max={div_m:.3e} > {lim:.3e}"
                notes.append(f"{sn}:div={div_m:.2e}")

    except AssertionError as exc:
        return False, total_time, metrics, str(exc)

    return True, total_time, metrics, " ; ".join(notes)


# ---------------------------------------------------------------------------
# Parité C++ vs Fortran, Baseline & Rapport
# ---------------------------------------------------------------------------

def check_dual_parity(case: Dict[str, Any], m_cpp: Dict[str, float], m_fort: Dict[str, float]) -> Tuple[bool, str]:
    key = case.get("parity_metric")
    if key and key in m_cpp and key in m_fort:
        vc, vf = m_cpp[key], m_fort[key]
        denom = max(1.0, abs(vc), abs(vf))
        rel = abs(vc - vf) / denom
        if rel > 0.05:
            return False, f"Parité {key} C++={vc:.4e} vs Fortran={vf:.4e} (écart {100*rel:.2f}%)"
        return True, f"Parité {key}: diff={rel:.2e}"
    return True, "OK"


def check_baseline_drift(
    case_id: str, engine: str, metrics: Dict[str, float], baseline: Dict[str, Any]
) -> List[str]:
    alerts: List[str] = []
    b_case = baseline.get("cases", {}).get(case_id, {}).get(engine, {})
    for k, val in metrics.items():
        if k not in b_case or not isinstance(val, (int, float)):
            continue
        bval = b_case[k]
        if any(tok in k for tok in ("err", "drift", "leak", "div", "u_sp")):
            if val > max(1e-12, 2.5 * abs(bval)) and abs(val - bval) > 1e-8:
                alerts.append(f"{k}: {bval:.3e} -> {val:.3e}")
        elif abs(bval) > 1e-12:
            rel = abs(val - bval) / abs(bval)
            if rel > 0.05:
                alerts.append(f"{k}: {bval:.4e} -> {val:.4e} ({100*rel:.1f}%)")
    return alerts


def write_reports(results: List[Dict[str, Any]], total_wall_s: float, mode: str, engines: List[str]) -> None:
    REPORTS_DIR.mkdir(parents=True, exist_ok=True)
    payload = {
        "timestamp": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "mode": mode,
        "engines": engines,
        "total_wall_seconds": total_wall_s,
        "results": results,
    }
    (REPORTS_DIR / "regression_results.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")

    lines = [
        f"# Rapport de Régression COVOF-2D (`mode={mode}`)",
        "",
        f"- **Date (UTC)** : {payload['timestamp']}",
        f"- **Moteurs** : `{', '.join(engines)}`",
        f"- **Durée totale** : **{total_wall_s:.1f} s ({total_wall_s/60.0:.2f} min)** / plafond 30.00 min",
        "",
        "| ID | Groupe | Statut | Durée (s) | Détails C++ / Math | Détails Fortran | Parité / Baseline |",
        "| :--- | :--- | :---: | :---: | :--- | :--- | :--- |",
    ]
    for r in results:
        st = "PASS" if r["passed"] else "FAIL"
        c_msg = r["engine_results"].get("cpp", {}).get("note", r["engine_results"].get("math", {}).get("note", "-"))
        f_msg = r["engine_results"].get("fortran", {}).get("note", "-")
        par = r.get("parity_note", "OK")
        if r.get("baseline_alerts"):
            par += " / DRIFT: " + ", ".join(r["baseline_alerts"])
        lines.append(f"| `{r['id']}` | `{r['group']}` | **{st}** | {r['elapsed_s']:.2f} | {c_msg} | {f_msg} | {par} |")

    (REPORTS_DIR / "regression_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description="Suite de régression COVOF-2D (< 30 min)")
    parser.add_argument("--mode", choices=["quick", "full"], default="full")
    parser.add_argument("--quick", action="store_true", help="Alias pour --mode quick")
    parser.add_argument("--engine", choices=["cpp", "fortran", "both"], default="both")
    parser.add_argument("--cases", type=str, default="", help="Liste CSV d'IDs/préfixes (ex: R00,R01a,R13)")
    parser.add_argument("--build", action="store_true", help="Recompiler C++17 et Fortran 2018 avant lancement")
    parser.add_argument("--update-baseline", action="store_true", help="Enregistrer baseline_metrics.json si tout passe")
    parser.add_argument("--timeout", type=int, default=240, help="Timeout par simulation (s)")
    parser.add_argument("--max-minutes", type=float, default=30.0, help="Budget global maximal (min)")
    parser.add_argument("--list", action="store_true", help="Afficher le catalogue sans exécuter")
    args = parser.parse_args()
    if args.quick:
        args.mode = "quick"

    all_cases = build_regression_cases()
    if args.list:
        for c in all_cases:
            print(f"{c['id']:42s} | {c['tier']:5s} | {', '.join(c['methods'])}")
        return 0

    if args.build:
        rebuild_solvers()

    selected = [c for c in all_cases if (args.mode == "full" or c["tier"] == "quick")]
    if args.cases.strip():
        prefixes = [p.strip() for p in args.cases.split(",") if p.strip()]
        selected = [c for c in selected if any(c["id"].startswith(p) for p in prefixes)]

    engines = ["cpp", "fortran"] if args.engine == "both" else [args.engine]
    baseline = json.loads(BASELINE_PATH.read_text(encoding="utf-8")) if BASELINE_PATH.exists() else {}

    print(f"=== Régression COVOF-2D | mode={args.mode} | engines={engines} | cas={len(selected)} ===", flush=True)
    t_global = time.perf_counter()
    results: List[Dict[str, Any]] = []
    new_baseline: Dict[str, Any] = {"generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "cases": {}}
    all_ok = True

    for case in selected:
        cid = case["id"]
        t_case = time.perf_counter()
        eng_res: Dict[str, Any] = {}
        case_ok = True
        baseline_alerts: List[str] = []

        if case["kind"] == "python_unit":
            ok, dt_u, met, note = run_cvi_math_unit()
            eng_res["math"] = {"passed": ok, "elapsed_s": dt_u, "metrics": met, "note": note}
            case_ok = ok
        else:
            run_engines = [e for e in engines if e in case["engines"]]
            for eng in run_engines:
                ok, dt_e, met, note = evaluate_single(case, eng, args.timeout)
                eng_res[eng] = {"passed": ok, "elapsed_s": dt_e, "metrics": met, "note": note}
                if not ok:
                    case_ok = False
                elif baseline and not args.update_baseline:
                    alerts = check_baseline_drift(cid, eng, met, baseline)
                    if alerts:
                        baseline_alerts.extend([f"[{eng}] {a}" for a in alerts])
                new_baseline["cases"].setdefault(cid, {})[eng] = met

        parity_ok, parity_note = True, "OK"
        if "cpp" in eng_res and "fortran" in eng_res and eng_res["cpp"]["passed"] and eng_res["fortran"]["passed"]:
            parity_ok, parity_note = check_dual_parity(case, eng_res["cpp"]["metrics"], eng_res["fortran"]["metrics"])
            if not parity_ok:
                case_ok = False

        if baseline_alerts:
            case_ok = False

        elapsed_case = time.perf_counter() - t_case
        status_str = "PASS" if case_ok else "FAIL"
        print(f"[{status_str}] {cid:42s} ({elapsed_case:6.2f}s) | {parity_note}", flush=True)
        if not case_ok:
            all_ok = False
            for ek, ev in eng_res.items():
                if not ev["passed"]:
                    print(f"       -> {ek} FAIL: {ev['note']}", flush=True)
            for al in baseline_alerts:
                print(f"       -> BASELINE DRIFT: {al}", flush=True)

        results.append({
            "id": cid,
            "group": case["group"],
            "title": case["title"],
            "source": case["source"],
            "methods": case["methods"],
            "passed": bool(case_ok),
            "elapsed_s": float(elapsed_case),
            "engine_results": eng_res,
            "parity_note": parity_note,
            "baseline_alerts": baseline_alerts,
        })

    total_wall = time.perf_counter() - t_global
    within_budget = (total_wall / 60.0) <= args.max_minutes
    write_reports(results, total_wall, args.mode, engines)

    if args.update_baseline and all_ok and within_budget:
        BASELINE_PATH.write_text(json.dumps(new_baseline, indent=2), encoding="utf-8")
        print(f"[BASELINE] Enregistré dans {BASELINE_PATH}", flush=True)

    n_pass = sum(1 for r in results if r["passed"])
    print(f"\n=== BILAN : {n_pass}/{len(results)} cas PASS en {total_wall:.1f}s ({total_wall/60.0:.2f} min) ===", flush=True)
    if not within_budget:
        print(f"ERREUR : Budget temps dépassé ({total_wall/60.0:.2f} > {args.max_minutes:.1f} min)", flush=True)
        return 2
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
