#!/usr/bin/env python3
"""Catalogue des cas de régression dérivés de Validation_totale.

Chaque cas de régression s'appuie directement sur les cas validés présents
dans Validation_totale (Run_Valide-CASES, RUN_FC-WY-CVI-Marker,
RUN_VSM-CVI-Transport-Turbidite et spécifications compressibles Run_CASES).
"""

from __future__ import annotations

import copy
import json
import math
import os
from pathlib import Path
from typing import Any, Callable, Dict, List

SUITE_DIR = Path(__file__).resolve().parent


def _resolve_root() -> Path:
    env_root = os.environ.get("COVOF_2D_ROOT")
    if env_root and Path(env_root).exists():
        return Path(env_root).resolve()
    for anc in SUITE_DIR.parents:
        if (anc / "COVOF_2D-C++").is_dir() or (anc / "COVOF_2D-FORTRAN").is_dir():
            return anc
    return Path("/Users/elhadjiibrahimathiam/Documents/PROJET_COVOF-2D")


ROOT = _resolve_root()
VT = ROOT / "Validation_totale"
TMPL_DIR = SUITE_DIR / "templates"


def _load_json(rel_path: str) -> Dict[str, Any]:
    tmpl_path = TMPL_DIR / rel_path
    path = tmpl_path if tmpl_path.exists() else (VT / rel_path)
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f)


def _patch(
    cfg: Dict[str, Any],
    *,
    nx: int | None = None,
    ny: int | None = None,
    dt: float | None = None,
    t_final: float | None = None,
    vtk_interval: int | None = None,
    log_interval: int | None = None,
    write_csv: bool | None = None,
    extra: Dict[str, Any] | None = None,
) -> Dict[str, Any]:
    out = copy.deepcopy(cfg)
    if nx is not None:
        out.setdefault("mesh", {})["nx"] = nx
    if ny is not None:
        out.setdefault("mesh", {})["ny"] = ny
    if dt is not None:
        out.setdefault("time", {})["dt"] = dt
    if t_final is not None:
        out.setdefault("time", {})["t_final"] = t_final
    if vtk_interval is not None:
        out.setdefault("output", {})["vtk_interval"] = vtk_interval
    if log_interval is not None:
        out.setdefault("output", {})["log_interval"] = log_interval
    if write_csv is not None:
        out.setdefault("output", {})["write_csv_history"] = write_csv
    if extra:
        for k, v in extra.items():
            if isinstance(v, dict) and isinstance(out.get(k), dict):
                out[k].update(v)
            else:
                out[k] = v
    return out


def _compress_piston_cfg(solver_type: str, eos1: str) -> Dict[str, Any]:
    """Basé sur Validation_totale/Run_CASES/validation_cas_8_piston_compressible.md."""
    f1: Dict[str, Any] = {"rho": 1000.0, "mu": 0.001, "eos": eos1}
    if eos1 == "LINEAR":
        f1.update({"chi_T": 4.44e-10, "cv": 4180.0})
    elif eos1 == "NASG":
        f1.update({
            "gamma": 1.19,
            "cv": 3610.0,
            "p_inf": 702800000.0,
            "b_nasg": 0.000661,
            "q_nasg": -1170000.0,
        })

    sol: Dict[str, Any] = {
        "type": solver_type,
        "linear_solver": "BICGSTAB2",
        "use_precond": True,
        "precond_type": "JACOBI" if solver_type == "C-AAL" else "BLOCK_TRIANGULAR",
        "tol": 1e-10,
        "max_iter": 1000,
        "r_al": 100.0 if solver_type == "C-AAL" else 0.0,
    }
    if solver_type == "C-AAL":
        sol.update({"adaptative_al": True, "k_aal": 100.0, "uzawa_iter": 5, "uzawa_tol": 1e-7})

    return {
        "mode": "NAVIER_STOKES",
        "test_case": "CAS_10_PISTON_COMPRESSIBLE",
        "mesh": {"nx": 32, "ny": 32, "lx": 0.1, "ly": 0.1},
        "physics": {
            "enable_two_phase": True,
            "compressible": True,
            "flow_regime": "ALL_MACH",
            "enable_ssp_rk3_momentum": True,
            "enable_convection": True,
            "enable_surface_tension": False,
            "enable_energy": False,
            "T_ref": 300.0,
            "gx": 0.0,
            "gy": 0.0,
            "fluid1": f1,
            "fluid2": {
                "rho": 1.176829268,
                "mu": 1.85e-5,
                "eos": "IDEAL_GAS",
                "r_gas": 287.0,
                "gamma": 1.4,
                "cv": 717.5,
                "chi_T": 9.8692327e-6,
            },
        },
        "initial_condition": {
            "type": "DAM_BREAK",
            "box_x0": 0.0,
            "box_y0": 0.0,
            "box_x1": 0.1,
            "box_y1": 0.025,
            "p_init": 101325.0,
        },
        "time": {"dt": 0.001, "t_final": 0.375, "time_scheme": "EULER", "cfl_max": 0.5, "adaptive_dt": False},
        "boundary_conditions": {
            "left": {"type": "FREE_SLIP", "u": 0.0, "v": 0.0},
            "right": {"type": "FREE_SLIP", "u": 0.0, "v": 0.0},
            "bottom": {"type": "DIRICHLET", "u": 0.0, "v": 0.1},
            "top": {"type": "FREE_SLIP", "u": 0.0, "v": 0.0},
        },
        "solver": sol,
        "vof": {
            "advection_method": "WEYMOUTH_YUE",
            "reconstruction_method": "PLIC",
            "tvd_limiter": "NONE",
            "cfl_vof": 0.5,
            "use_markers": False,
        },
        "output": {"vtk_interval": 375, "log_interval": 125, "write_csv_history": True},
    }


def _compress_bubble_cfg() -> Dict[str, Any]:
    """Basé sur Validation_totale/Run_CASES/validation_cas_9_compression_bulle.md."""
    return {
        "mode": "NAVIER_STOKES",
        "test_case": "CAS_11_COMPRESSION_BULLE",
        "mesh": {"nx": 32, "ny": 32, "lx": 0.1, "ly": 0.1},
        "physics": {
            "enable_two_phase": True,
            "compressible": True,
            "flow_regime": "ALL_MACH",
            "enable_ssp_rk3_momentum": True,
            "enable_convection": True,
            "enable_surface_tension": True,
            "sigma": 0.5,
            "enable_energy": False,
            "T_ref": 300.0,
            "gx": 0.0,
            "gy": 0.0,
            "fluid1": {"rho": 1000.0, "mu": 0.001, "eos": "LINEAR", "chi_T": 4.44e-10},
            "fluid2": {"rho": 1.176829268, "mu": 1.85e-5, "eos": "IDEAL_GAS", "r_gas": 287.0, "chi_T": 9.8692327e-6},
        },
        "initial_condition": {
            "type": "BUBBLE",
            "center_x": 0.05,
            "center_y": 0.05,
            "radius": 0.03,
            "axis_a": 0.03,
            "axis_b": 0.03,
            "pert_amp": 0.0,
            "p_init": 101325.0,
        },
        "time": {"dt": 0.0005, "t_final": 0.2, "time_scheme": "EULER", "cfl_max": 0.5, "adaptive_dt": False},
        "boundary_conditions": {
            "left": {"type": "DIRICHLET", "u": 0.0025, "v": 0.0},
            "right": {"type": "DIRICHLET", "u": -0.0025, "v": 0.0},
            "bottom": {"type": "DIRICHLET", "u": 0.0, "v": 0.0025},
            "top": {"type": "DIRICHLET", "u": 0.0, "v": -0.0025},
        },
        "solver": {
            "type": "MONOLITHIC",
            "linear_solver": "BICGSTAB2",
            "use_precond": True,
            "precond_type": "BLOCK_TRIANGULAR",
            "tol": 1e-10,
            "max_iter": 1000,
            "r_al": 0.0,
        },
        "vof": {
            "advection_method": "WEYMOUTH_YUE",
            "reconstruction_method": "PLIC",
            "tvd_limiter": "NONE",
            "cfl_vof": 0.5,
            "use_markers": True,
            "markers_per_cell": 6,
            "marker_advection_scheme": "CVI_RK2",
            "marker_curvature": True,
            "marker_normals_plic": True,
            "write_markers_vtk": True,
        },
        "output": {"vtk_interval": 200, "log_interval": 200, "write_csv_history": True},
    }


def _rough_bed_sinus_cfg() -> Dict[str, Any]:
    return {
        "mode": "NAVIER_STOKES",
        "test_case": "R20_ROUGH_BED_SINUS",
        "mesh": {"nx": 40, "ny": 20, "lx": 1.0, "ly": 0.4},
        "physics": {
            "enable_two_phase": False,
            "enable_convection": True,
            "convective_scheme": "CENTERED",
            "fluid1": {"rho": 1000.0, "mu": 0.1},
            "gx": 0.0,
            "gy": 0.0,
        },
        "obstacles": [
            {
                "type": "ROUGH_BED_SINUS",
                "x0": 0.1,
                "x1": 0.9,
                "y0": 0.02,
                "amplitude": 0.08,
                "wavelength": 0.4,
                "phase": 0.3,
                "permeability": 1.0e-14,
            }
        ],
        "turbulence": {
            "enabled": True,
            "model": "SMAGORINSKY",
            "wall_damping": "VAN_DRIEST",
            "u_star": 0.05,
        },
        "time": {"time_scheme": "EULER", "dt": 0.02, "t_final": 0.1, "adaptive_dt": False},
        "boundary_conditions": {
            "left": {"type": "DIRICHLET", "profile": "UNIFORM", "u": 0.2, "v": 0.0},
            "right": {"type": "NEUMANN", "u": 0.0, "v": 0.0},
            "bottom": {"type": "DIRICHLET", "u": 0.0, "v": 0.0},
            "top": {"type": "FREE_SLIP", "u": 0.0, "v": 0.0},
        },
        "solver": {
            "type": "MONOLITHIC",
            "preconditioner": "BLOCK_TRIANGULAR",
            "linear_solver": "FGMRES",
            "tol": 1e-11,
            "max_iter": 150,
            "gmres_restart": 30,
        },
        "output": {"vtk_interval": 5, "log_interval": 5, "write_csv_history": False},
    }


def _rough_bed_pebbles_cfg() -> Dict[str, Any]:
    return {
        "mode": "NAVIER_STOKES",
        "test_case": "R20_ROUGH_BED_PEBBLES",
        "mesh": {"nx": 50, "ny": 24, "lx": 1.0, "ly": 0.4},
        "physics": {
            "enable_two_phase": False,
            "enable_convection": True,
            "convective_scheme": "CENTERED",
            "fluid1": {"rho": 1000.0, "mu": 0.05},
            "gx": 0.0,
            "gy": 0.0,
        },
        "obstacles": [
            {
                "type": "ROUGH_BED_PEBBLES",
                "x0": 0.1,
                "x1": 0.9,
                "y0": 0.02,
                "d50": 0.08,
                "spacing": 0.11,
                "sigma_g": 1.35,
                "seed": 42,
                "permeability": 1.0e-14,
            }
        ],
        "sediment": {
            "enabled": True,
            "scheme": "EULERIAN_TVD",
            "buoyancy_mode": "NONE",
            "w_s0": 0.0,
            "diffusivity": 1.0e-5,
            "bed_flux_enabled": False,
            "mask_obstacles": True,
            "ic_type": "UNIFORM",
            "ic_value": 1.0,
        },
        "turbulence": {"enabled": True, "model": "WALE"},
        "time": {"time_scheme": "EULER", "dt": 0.02, "t_final": 0.1, "adaptive_dt": False},
        "boundary_conditions": {
            "left": {"type": "DIRICHLET", "profile": "UNIFORM", "u": 0.25, "v": 0.0, "S_type": "DIRICHLET", "S": 1.0},
            "right": {"type": "NEUMANN", "u": 0.0, "v": 0.0, "S_type": "NEUMANN"},
            "bottom": {"type": "DIRICHLET", "u": 0.0, "v": 0.0, "S_type": "NEUMANN"},
            "top": {"type": "FREE_SLIP", "u": 0.0, "v": 0.0, "S_type": "NEUMANN"},
        },
        "solver": {
            "type": "MONOLITHIC",
            "preconditioner": "BLOCK_TRIANGULAR",
            "linear_solver": "FGMRES",
            "tol": 1e-11,
            "max_iter": 150,
            "gmres_restart": 30,
        },
        "output": {"vtk_interval": 5, "log_interval": 5, "write_csv_history": False},
    }


def _nikuradse_log_law_cfg(ks: float, t_final: float) -> Dict[str, Any]:
    dt = 5.0
    return {
        "mode": "NAVIER_STOKES",
        "test_case": "R21_NIKURADSE_LOG_LAW",
        "mesh": {"nx": 16, "ny": 20, "lx": 0.4, "ly": 0.2},
        "physics": {
            "enable_two_phase": False,
            "enable_convection": False,
            "fluid1": {"rho": 1000.0, "mu": 1.0e-3},
            "gx": 0.01,
            "gy": 0.0,
        },
        "turbulence": {
            "enabled": True,
            "model": "PARABOLIC_ROUSE",
            "u_star": math.sqrt(0.01 * 0.2),
            "channel_height": 0.2,
            "wall_stress_model": "LOG_LAW",
            "roughness_ks": ks,
        },
        "sediment": {
            "enabled": True,
            "scheme": "EULERIAN_TVD",
            "buoyancy_mode": "NONE",
            "w_s0": 0.0,
            "diffusivity": 1.0e-5,
            "bed_flux_enabled": True,
            "initial_bed_mass": 5.0,
            "tau_cd": 1.0,
            "tau_ce": 0.2,
            "M_e": 1.0e-3,
            "erodible_infinite_bed": False,
            "write_diagnostics": True,
            "ic_type": "ZERO",
        },
        "time": {"time_scheme": "EULER", "dt": dt, "t_final": t_final, "adaptive_dt": False},
        "boundary_conditions": {
            "left": {"type": "PERIODIC", "S_type": "PERIODIC"},
            "right": {"type": "PERIODIC", "S_type": "PERIODIC"},
            "bottom": {"type": "DIRICHLET", "u": 0.0, "v": 0.0, "S_type": "NEUMANN"},
            "top": {"type": "FREE_SLIP", "u": 0.0, "v": 0.0, "S_type": "NEUMANN"},
        },
        "solver": {
            "type": "MONOLITHIC",
            "preconditioner": "BLOCK_TRIANGULAR",
            "linear_solver": "FGMRES",
            "tol": 1e-11,
            "max_iter": 150,
            "gmres_restart": 30,
        },
        "output": {"vtk_interval": int(round(t_final / dt)), "log_interval": 50, "write_csv_history": False},
    }


def _biofilm_pdb_cfg() -> Dict[str, Any]:
    return {
        "mode": "NAVIER_STOKES",
        "test_case": "R22_BIOFILM_PDB",
        "mesh": {"nx": 16, "ny": 64, "lx": 2.0, "ly": 1.0},
        "physics": {
            "enable_two_phase": False,
            "enable_convection": True,
            "convective_scheme": "CENTERED",
            "convective_linearization": "PICARD",
            "gx": 1.0,
            "gy": 0.0,
            "fluid1": {"rho": 1.0, "mu": 1.0},
        },
        "biofilm": {
            "enabled": True,
            "perm_model": "KOZENY_CARMAN",
            "K0_bio": 36.0e-3,
            "rho_bio": 1040.0,
            "eps_min": 0.10,
            "les_damping_mode": "POROSITY_POWER",
            "les_damping_exp": 2.0,
            "diffusivity_model": "MILLINGTON_QUIRK",
            "allow_scalar_inside": True,
            "write_diagnostics": True,
            "ic_type": "BOX",
            "ic_eps0": 0.25,
            "ic_x0": 0.0,
            "ic_y0": 0.0,
            "ic_x1": 2.0,
            "ic_y1": 0.25,
        },
        "time": {"time_scheme": "GEAR", "dt": 0.04, "t_final": 4.0, "adaptive_dt": False},
        "boundary_conditions": {
            "left": {"type": "PERIODIC"},
            "right": {"type": "PERIODIC"},
            "bottom": {"type": "DIRICHLET", "u": 0.0, "v": 0.0},
            "top": {"type": "FREE_SLIP", "u": 0.0, "v": 0.0},
        },
        "solver": {
            "type": "MONOLITHIC",
            "preconditioner": "BLOCK_TRIANGULAR",
            "linear_solver": "FGMRES",
            "tol": 1e-10,
            "max_iter": 200,
            "gmres_restart": 30,
        },
        "output": {"vtk_interval": 100, "log_interval": 50, "write_csv_history": False},
    }


def _biofilm_smooth_vof_cfg() -> Dict[str, Any]:
    return {
        "mode": "NAVIER_STOKES",
        "test_case": "R22_BIOFILM_VOF_SMOOTH",
        "mesh": {"nx": 32, "ny": 16, "lx": 1.0, "ly": 0.4},
        "physics": {
            "enable_two_phase": True,
            "enable_convection": True,
            "convective_scheme": "TVD_SUPERBEE",
            "gx": 0.0,
            "gy": -9.81,
            "fluid1": {"rho": 1000.0, "mu": 0.001},
            "fluid2": {"rho": 1.2, "mu": 1.8e-5},
        },
        "biofilm": {
            "enabled": True,
            "perm_model": "KOZENY_CARMAN",
            "K0_bio": 36.0e-4,
            "rho_bio": 1040.0,
            "eps_min": 0.10,
            "les_damping_mode": "POROSITY_POWER",
            "les_damping_exp": 2.0,
            "diffusivity_model": "MILLINGTON_QUIRK",
            "allow_scalar_inside": True,
            "write_diagnostics": True,
            "ic_type": "SMOOTH_BOX",
            "ic_eps0": 0.25,
            "ic_x0": 0.0,
            "ic_y0": 0.0,
            "ic_x1": 1.0,
            "ic_y1": 0.08,
            "ic_smooth_delta": 0.025,
        },
        "vof": {
            "reconstruction_method": "PLIC",
            "advection_method": "WEYMOUTH_YUE",
            "use_markers": True,
            "marker_advection_scheme": "CVI_RK2",
        },
        "initial_condition": {
            "type": "DAM_BREAK",
            "box_x0": 0.0,
            "box_y0": 0.0,
            "box_x1": 1.0,
            "box_y1": 0.28,
            "u": 0.25,
            "v": 0.0,
        },
        "time": {"time_scheme": "EULER", "dt": 0.005, "t_final": 0.08, "adaptive_dt": False},
        "boundary_conditions": {
            "left": {"type": "DIRICHLET", "u": 0.25, "v": 0.0, "water_height": 0.28, "phi_type": "DIRICHLET", "phi": 0.0},
            "right": {"type": "NEUMANN", "u": 0.0, "v": 0.0, "phi_type": "NEUMANN"},
            "bottom": {"type": "DIRICHLET", "u": 0.0, "v": 0.0, "phi_type": "NEUMANN"},
            "top": {"type": "FREE_SLIP", "u": 0.0, "v": 0.0, "phi_type": "NEUMANN"},
        },
        "scalar_transport": {
            "enabled": True,
            "scheme": "VSM_CVI",
            "diffusivity": 1.0e-4,
            "phase_confined": True,
            "water_threshold": 0.5,
            "mask_obstacles": True,
            "drop_outflow_particles": True,
            "write_diagnostics": True,
            "ic_type": "DISK",
            "ic_xc": 0.35,
            "ic_yc": 0.08,
            "ic_radius": 0.06,
            "ic_value": 1.0,
        },
        "vsm": {"enabled": True, "ppdpc": 4, "reseeding_mode": "SUBQUADRANT_2X2", "max_per_quadrant": 8, "write_particles_vtk": False},
        "turbulence": {"enabled": True, "model": "WALE", "C_w": 0.325, "Sc_t_phi": 0.7, "two_phase_water_only": True},
        "solver": {
            "type": "MONOLITHIC",
            "preconditioner": "BLOCK_TRIANGULAR",
            "linear_solver": "FGMRES",
            "tol": 1e-8,
            "max_iter": 150,
            "gmres_restart": 30,
        },
        "output": {"vtk_interval": 16, "log_interval": 8, "write_csv_history": False},
    }


def _biofilm_thiele_vsm_cfg() -> Dict[str, Any]:
    """Benchmark analytique de diffusion-réaction de Thiele (VSM_CVI, FIRST_ORDER)."""
    L_b = 0.5
    gamma = 0.01
    eps0 = 0.25
    rho_bio = 1040.0
    B_val = rho_bio * (1.0 - eps0)
    Y = 0.45
    Ks = 1.0
    phi_T = 2.0
    lam = (phi_T ** 2) * gamma / (L_b ** 2)
    mu_max = lam * Y * Ks / B_val
    return {
        "mode": "NAVIER_STOKES",
        "test_case": "R23_BIOFILM_THIELE_VSM",
        "mesh": {"nx": 16, "ny": 32, "lx": 0.5, "ly": L_b},
        "physics": {"enable_two_phase": False, "enable_convection": False, "gx": 0.0, "gy": 0.0, "fluid1": {"rho": 1000.0, "mu": 1.0e-3}},
        "biofilm": {
            "enabled": True,
            "perm_model": "CONSTANT_POROUS",
            "K0_bio": 1.0e-4,
            "rho_bio": rho_bio,
            "eps_min": 0.10,
            "diffusivity_model": "CONSTANT_RATIO",
            "diffusivity_ratio": 1.0,
            "allow_scalar_inside": True,
            "write_diagnostics": True,
            "ic_type": "BOX",
            "ic_eps0": eps0,
            "ic_x0": 0.0,
            "ic_y0": 0.0,
            "ic_x1": 0.5,
            "ic_y1": L_b,
            "reaction_enabled": True,
            "growth_enabled": False,
            "kinetics_model": "FIRST_ORDER",
            "mu_max": mu_max,
            "yield_Y": Y,
            "Ks": Ks,
        },
        "scalar_transport": {
            "enabled": True,
            "scheme": "VSM_CVI",
            "diffusivity": gamma,
            "phase_confined": False,
            "mask_obstacles": True,
            "write_diagnostics": True,
            "ic_type": "UNIFORM",
            "ic_value": 1.0,
        },
        "vsm": {"enabled": True, "ppdpc": 4, "reseeding_mode": "SUBQUADRANT_2X2", "max_per_quadrant": 8, "write_particles_vtk": False},
        "time": {"time_scheme": "EULER", "dt": 2.0, "t_final": 80.0, "adaptive_dt": False},
        "boundary_conditions": {
            "left": {"type": "PERIODIC", "phi_type": "PERIODIC"},
            "right": {"type": "PERIODIC", "phi_type": "PERIODIC"},
            "bottom": {"type": "DIRICHLET", "u": 0.0, "v": 0.0, "phi_type": "NEUMANN"},
            "top": {"type": "FREE_SLIP", "u": 0.0, "v": 0.0, "phi_type": "DIRICHLET", "phi": 1.0},
        },
        "solver": {"type": "MONOLITHIC", "preconditioner": "BLOCK_TRIANGULAR", "linear_solver": "FGMRES", "tol": 1e-10, "max_iter": 100, "gmres_restart": 30},
        "output": {"vtk_interval": 40, "log_interval": 20, "write_csv_history": False},
    }


def _biofilm_bump_growth_cfg() -> Dict[str, Any]:
    """Croissance Monod sur fond rugueux (BOX), FCT 1/8, Kozeny-Carman dynamique et détachement -> Scalar_S."""
    return {
        "mode": "NAVIER_STOKES",
        "test_case": "R23_BIOFILM_BUMP_GROWTH",
        "mesh": {"nx": 24, "ny": 16, "lx": 1.0, "ly": 0.4},
        "physics": {
            "enable_two_phase": False,
            "enable_convection": True,
            "convective_scheme": "TVD_SUPERBEE",
            "gx": 0.0,
            "gy": 0.0,
            "fluid1": {"rho": 1000.0, "mu": 1.0e-3},
        },
        "obstacles": [
            {"type": "BOX", "x0": 0.35, "y0": 0.0, "x1": 0.55, "y1": 0.08, "permeability": 1.0e-14}
        ],
        "biofilm": {
            "enabled": True,
            "perm_model": "KOZENY_CARMAN",
            "K0_bio": 36.0e-4,
            "rho_bio": 1040.0,
            "eps_min": 0.10,
            "les_damping_mode": "POROSITY_POWER",
            "les_damping_exp": 2.0,
            "diffusivity_model": "MILLINGTON_QUIRK",
            "allow_scalar_inside": True,
            "write_diagnostics": True,
            "ic_type": "CONFORMAL_BED",
            "ic_eps0": 0.18,
            "ic_layer_thickness": 0.06,
            "reaction_enabled": True,
            "growth_enabled": True,
            "kinetics_model": "MONOD",
            "mu_max": 0.02,
            "yield_Y": 500.0,
            "Ks": 0.2,
            "kd": 0.0,
            "tau_in": 0.5,
            "k_det": 0.005,
            "tau_ce_bio": 0.01,
            "couple_detachment_to_sediment": True,
            "time_accel": 50.0,
            "update_interval": 2,
            "fct_max_passes": 256,
        },
        "scalar_transport": {
            "enabled": True,
            "scheme": "EULERIAN_TVD",
            "diffusivity": 1.0e-4,
            "phase_confined": False,
            "mask_obstacles": True,
            "drop_outflow_particles": True,
            "write_diagnostics": True,
            "ic_type": "UNIFORM",
            "ic_value": 1.0,
        },
        "sediment": {
            "enabled": True,
            "scheme": "EULERIAN_TVD",
            "buoyancy_mode": "NONE",
            "w_s0": 0.0,
            "diffusivity": 1.0e-5,
            "bed_flux_enabled": False,
            "ic_type": "ZERO",
            "write_diagnostics": True,
        },
        "turbulence": {"enabled": True, "model": "WALE", "C_w": 0.325},
        "initial_condition": {"type": "UNIFORM", "u": 0.2, "v": 0.0},
        "time": {"time_scheme": "EULER", "dt": 0.01, "t_final": 0.30, "adaptive_dt": False},
        "boundary_conditions": {
            "left": {"type": "DIRICHLET", "u": 0.2, "v": 0.0, "phi_type": "DIRICHLET", "phi": 1.0, "S_type": "DIRICHLET", "S": 0.0},
            "right": {"type": "NEUMANN", "u": 0.0, "v": 0.0, "phi_type": "NEUMANN", "S_type": "NEUMANN"},
            "bottom": {"type": "DIRICHLET", "u": 0.0, "v": 0.0, "phi_type": "NEUMANN", "S_type": "NEUMANN"},
            "top": {"type": "FREE_SLIP", "u": 0.0, "v": 0.0, "phi_type": "NEUMANN", "S_type": "NEUMANN"},
        },
        "solver": {
            "type": "MONOLITHIC",
            "preconditioner": "BLOCK_TRIANGULAR",
            "linear_solver": "FGMRES",
            "tol": 1e-9,
            "max_iter": 150,
            "gmres_restart": 30,
        },
        "output": {"vtk_interval": 30, "log_interval": 15, "write_csv_history": False},
    }


def _rheology_hb_poiseuille_cfg() -> Dict[str, Any]:
    """Poiseuille analytique Herschel-Bulkley Papanastasiou (rhéofluidifiant n=0.75, tau_y=0.15)."""
    return {
        "mode": "NAVIER_STOKES",
        "test_case": "R24_POISEUILLE_HB",
        "mesh": {"nx": 12, "ny": 48, "lx": 0.5, "ly": 1.0},
        "physics": {
            "enable_two_phase": False,
            "enable_convection": False,
            "gx": 1.0,
            "gy": 0.0,
            "viscosity_model": "HERSCHEL_BULKLEY",
            "hb_K": 0.20,
            "hb_n": 0.75,
            "hb_tau_y": 0.15,
            "hb_m_reg": 400.0,
            "hb_gamma_min": 1.0e-5,
            "hb_mu_max": 200.0,
            "fluid1": {"rho": 1.0, "mu": 0.20},
        },
        "time": {"time_scheme": "EULER", "dt": 0.05, "t_final": 8.0, "adaptive_dt": False},
        "boundary_conditions": {
            "left": {"type": "PERIODIC"},
            "right": {"type": "PERIODIC"},
            "bottom": {"type": "DIRICHLET", "u": 0.0, "v": 0.0},
            "top": {"type": "DIRICHLET", "u": 0.0, "v": 0.0},
        },
        "solver": {
            "type": "MONOLITHIC",
            "preconditioner": "BLOCK_TRIANGULAR",
            "linear_solver": "FGMRES",
            "tol": 1e-10,
            "max_iter": 300,
            "gmres_restart": 60,
        },
        "output": {"vtk_interval": 160, "log_interval": 80, "write_csv_history": False},
    }


def _biofilm_slough_vm_cfg() -> Dict[str, Any]:
    """Biofilm EPS Herschel-Bulkley + rupture cohésive de von Mises -> Scalar_S."""
    return {
        "mode": "NAVIER_STOKES",
        "test_case": "R24_BIOFILM_SLOUGH_VM",
        "mesh": {"nx": 24, "ny": 16, "lx": 1.0, "ly": 0.4},
        "physics": {
            "enable_two_phase": False,
            "enable_convection": True,
            "convective_scheme": "TVD_SUPERBEE",
            "gx": 0.0,
            "gy": 0.0,
            "fluid1": {"rho": 1000.0, "mu": 1.0e-3},
        },
        "obstacles": [
            {"type": "BOX", "x0": 0.35, "y0": 0.0, "x1": 0.55, "y1": 0.08, "permeability": 1.0e-14}
        ],
        "biofilm": {
            "enabled": True,
            "perm_model": "KOZENY_CARMAN",
            "K0_bio": 36.0e-4,
            "rho_bio": 1040.0,
            "eps_min": 0.10,
            "les_damping_mode": "POROSITY_POWER",
            "les_damping_exp": 2.0,
            "ic_type": "CONFORMAL_BED",
            "ic_eps0": 0.20,
            "ic_layer_thickness": 0.06,
            "reaction_enabled": False,
            "growth_enabled": True,
            "mu_max": 0.0,
            "kd": 0.0,
            "k_det": 0.0,
            "couple_detachment_to_sediment": True,
            "time_accel": 10.0,
            "update_interval": 1,
            "rheology_model": "HERSCHEL_BULKLEY",
            "eps_hb_K": 0.20,
            "eps_hb_n": 0.70,
            "eps_hb_tau_y": 0.10,
            "eps_hb_m_reg": 200.0,
            "eps_hb_gamma_min": 1.0e-5,
            "eps_hb_mu_max": 10.0,
            "sigma_vm_crit": 0.40,
            "k_slough": 0.50,
        },
        "sediment": {
            "enabled": True,
            "scheme": "EULERIAN_TVD",
            "buoyancy_mode": "NONE",
            "w_s0": 0.0,
            "diffusivity": 1.0e-5,
            "bed_flux_enabled": False,
            "ic_type": "ZERO",
            "write_diagnostics": True,
        },
        "turbulence": {"enabled": True, "model": "WALE", "C_w": 0.325},
        "initial_condition": {"type": "UNIFORM", "u": 0.35, "v": 0.0},
        "time": {"time_scheme": "EULER", "dt": 0.005, "t_final": 0.15, "adaptive_dt": False},
        "boundary_conditions": {
            "left": {"type": "DIRICHLET", "u": 0.35, "v": 0.0, "S_type": "DIRICHLET", "S": 0.0},
            "right": {"type": "NEUMANN", "u": 0.0, "v": 0.0, "S_type": "NEUMANN"},
            "bottom": {"type": "DIRICHLET", "u": 0.0, "v": 0.0, "S_type": "NEUMANN"},
            "top": {"type": "FREE_SLIP", "u": 0.0, "v": 0.0, "S_type": "NEUMANN"},
        },
        "solver": {
            "type": "MONOLITHIC",
            "preconditioner": "BLOCK_TRIANGULAR",
            "linear_solver": "FGMRES",
            "tol": 1e-9,
            "max_iter": 150,
            "gmres_restart": 30,
        },
        "output": {"vtk_interval": 30, "log_interval": 15, "write_csv_history": False},
    }


def build_regression_cases() -> List[Dict[str, Any]]:
    """Construit le catalogue complet des cas de régression."""
    cases: List[Dict[str, Any]] = [
        # --- GROUPE 0 : Vérification mathématique CVI ---
        {
            "id": "R00_cvi_math_solenoidality",
            "group": "G0_CVI_Math",
            "title": "Vérification analytique divergence CVI Variante B vs bilinéaire Q1",
            "source": "Run_CASES/RUN_FC-WY-CVI-Marker/verify_cvi_markers.py",
            "methods": ["CVI_RK2", "BILINEAR_Q1"],
            "tier": "quick",
            "kind": "python_unit",
            "engines": ["math"],
            "np": 1,
            "check": "cvi_math",
        },

        # --- GROUPE 1 : Elliptique & Navier-Stokes monophasique (Run_Valide-CASES 1-5, 8-12) ---
        {
            "id": "R01a_laplacian_dirichlet_cg",
            "group": "G1_Mono_NS",
            "title": "Laplacien Dirichlet (CG + JACOBI)",
            "source": "Run_Valide-CASES/validation_cas_1_laplacian",
            "methods": ["LAPLACIAN", "DIRICHLET", "CG", "JACOBI"],
            "tier": "quick",
            "kind": "sim",
            "engines": ["cpp", "fortran"],
            "np": 1,
            "config": _load_json("Run_Valide-CASES/validation_cas_1_laplacian/case/cpp/cas_1_g32_cg.json"),
            "check": "laplacian",
            "thresholds": {"max_err_l2": 1.0e-4},
            "parity_metric": "err_l2",
        },
        {
            "id": "R01b_laplacian_dirichlet_bicg_direct",
            "group": "G1_Mono_NS",
            "title": "Laplacien Dirichlet (BICGSTAB2 & DIRECT)",
            "source": "Run_Valide-CASES/validation_cas_1_laplacian",
            "methods": ["LAPLACIAN", "BICGSTAB2", "DIRECT"],
            "tier": "full",
            "kind": "multi_sim",
            "subruns": [
                ("bicg", _load_json("Run_Valide-CASES/validation_cas_1_laplacian/case/cpp/cas_1_g32_bicgstab2.json")),
                ("direct", _load_json("Run_Valide-CASES/validation_cas_1_laplacian/case/cpp/cas_1_g32_direct.json")),
            ],
            "engines": ["cpp", "fortran"],
            "np": 1,
            "check": "laplacian_pair",
            "thresholds": {"max_err_l2": 1.0e-4},
        },
        {
            "id": "R02_laplacian_neumann",
            "group": "G1_Mono_NS",
            "title": "Laplacien Neumann homogène (BICGSTAB2)",
            "source": "Run_Valide-CASES/validation_cas_2_neumann",
            "methods": ["LAPLACIAN", "NEUMANN", "BICGSTAB2"],
            "tier": "quick",
            "kind": "sim",
            "engines": ["cpp", "fortran"],
            "np": 1,
            "config": _load_json("Run_Valide-CASES/validation_cas_2_neumann/case/cpp/cas_2_neumann_g32_bicgstab2.json"),
            "check": "laplacian",
            "thresholds": {"max_err_l2": 1.0e-3},
            "parity_metric": "err_l2",
        },
        {
            "id": "R03_poiseuille_steady_mono_al_direct",
            "group": "G1_Mono_NS",
            "title": "Poiseuille stationnaire (MONOLITHIC, AL, DIRECT)",
            "source": "Run_Valide-CASES/validation_cas_3_poiseuille",
            "methods": ["NAVIER_STOKES", "PARABOLIC", "MONOLITHIC", "AUGMENTED_LAGRANGIAN", "DIRECT"],
            "tier": "quick",
            "kind": "multi_sim",
            "subruns": [
                ("mono", _load_json("Run_Valide-CASES/validation_cas_3_poiseuille/case/cpp/cas_3_poiseuille_g32_mono.json")),
                ("al", _load_json("Run_Valide-CASES/validation_cas_3_poiseuille/case/cpp/cas_3_poiseuille_g32_al.json")),
                ("direct", _load_json("Run_Valide-CASES/validation_cas_3_poiseuille/case/cpp/cas_3_poiseuille_g16_direct.json")),
            ],
            "engines": ["cpp", "fortran"],
            "np": 1,
            "check": "poiseuille_steady",
            "thresholds": {"max_err_l2": 1.0e-8},
        },
        {
            "id": "R04_poiseuille_unsteady_euler_gear_periodic",
            "group": "G1_Mono_NS",
            "title": "Poiseuille instationnaire périodique (EULER vs GEAR/BDF2)",
            "source": "Run_Valide-CASES/validation_cas_4_poiseuille_instat",
            "methods": ["PERIODIC", "EULER", "GEAR"],
            "tier": "full",
            "kind": "multi_sim",
            "subruns": [
                ("euler", _load_json("Run_Valide-CASES/validation_cas_4_poiseuille_instat/case/cpp/cas_4_unsteady_c1_ny16_dt0_001.json")),
                ("gear", _load_json("Run_Valide-CASES/validation_cas_4_poiseuille_instat/case/cpp/cas_4_unsteady_c3_gear_ny16_dt0_001.json")),
            ],
            "engines": ["cpp", "fortran"],
            "np": 1,
            "check": "poiseuille_unsteady",
            "thresholds": {"max_err_l2": 5.0e-4},
        },
        {
            "id": "R05_poiseuille_var_visc_aal_mpi",
            "group": "G1_Mono_NS",
            "title": "Poiseuille viscosité exponentielle (AAL + MPI np=4)",
            "source": "Run_Valide-CASES/validation_cas_5_poiseuille_visc_variable",
            "methods": ["viscosity_model=EXPONENTIAL", "AAL", "MPI_NP4"],
            "tier": "full",
            "kind": "sim",
            "engines": ["cpp", "fortran"],
            "np": 4,
            "config": _patch(
                _load_json("Run_Valide-CASES/validation_cas_5_poiseuille_visc_variable/case/cpp/cas_5_var_visc_aal_bicg_ny32.json"),
                t_final=20.0,
            ),
            "check": "vtr_velocity_div",
            "thresholds": {"max_div": 1.0e-7, "min_u_max": 0.2},
            "parity_metric": "u_max",
        },
        {
            "id": "R06_lid_cavity_ab2_picard_tvd",
            "group": "G1_Mono_NS",
            "title": "Cavité entraînée (AB2, PICARD, TVD_SUPERBEE)",
            "source": "Run_Valide-CASES/validation_cas_8_cavite_entrainee",
            "methods": ["CENTERED", "AB2", "PICARD", "TVD_SUPERBEE", "MONOLITHIC"],
            "tier": "full",
            "kind": "multi_sim",
            "subruns": [
                ("ab2", _patch(_load_json("Run_Valide-CASES/validation_cas_8_cavite_entrainee/case/cpp/cas_8_lin_ab2_64.json"), nx=32, ny=32, t_final=5.0, vtk_interval=100, log_interval=50)),
                ("tvd", _patch(_load_json("Run_Valide-CASES/validation_cas_8_cavite_entrainee/case/cpp/cas_8_sch_tvd_128.json"), nx=32, ny=32, t_final=5.0, vtk_interval=100, log_interval=50, extra={"physics": {"convective_linearization": "PICARD"}})),
            ],
            "engines": ["cpp", "fortran"],
            "np": 1,
            "check": "cavity_driven",
            "thresholds": {"max_div": 1.0e-6, "u_max_range": [0.65, 1.05]},
        },
        {
            "id": "R07_step_solvers_preconds",
            "group": "G1_Mono_NS",
            "title": "Marche descendante (POISEUILLE_STEP, GMRES, ILU0, SSOR, UPWIND)",
            "source": "Run_Valide-CASES/validation_cas_9_marche_descendante",
            "methods": ["POISEUILLE_STEP", "BOX_BRINKMAN", "UPWIND", "GMRES", "ILU0", "SSOR"],
            "tier": "full",
            "kind": "multi_sim",
            "subruns": [
                ("gmres_upw", _patch(_load_json("Run_Valide-CASES/validation_cas_9_marche_descendante/case/cpp/cas_9_sol_gmres_400.json"), nx=64, ny=16, t_final=2.5, vtk_interval=50, log_interval=25, extra={"physics": {"convective_scheme": "UPWIND"}, "solver": {"type": "MONOLITHIC", "r_al": 0.0}})),
                ("ilu0", _patch(_load_json("Run_Valide-CASES/validation_cas_9_marche_descendante/case/cpp/cas_9_sol_ilu0_400.json"), nx=64, ny=16, t_final=2.5, vtk_interval=50, log_interval=25, extra={"solver": {"type": "MONOLITHIC", "r_al": 0.0}})),
                ("ssor", _patch(_load_json("Run_Valide-CASES/validation_cas_9_marche_descendante/case/cpp/cas_9_sol_ssor_400.json"), nx=64, ny=16, t_final=2.5, vtk_interval=50, log_interval=25, extra={"solver": {"type": "MONOLITHIC", "r_al": 0.0}})),
            ],
            "engines": ["cpp", "fortran"],
            "np": 1,
            "check": "step_flow",
            "thresholds": {"max_div": 5.0e-6, "u_max_min": 1.0},
        },
        {
            "id": "R08_cylinder_wake_brinkman",
            "group": "G1_Mono_NS",
            "title": "Sillage cylindre immergé Brinkman (CYLINDER + NEWTON)",
            "source": "Run_Valide-CASES/validation_cas_10_sillage_cylindre",
            "methods": ["CYLINDER_BRINKMAN", "NEWTON", "GEAR"],
            "tier": "quick",
            "kind": "sim",
            "engines": ["cpp", "fortran"],
            "np": 1,
            "config": _patch(_load_json("Run_Valide-CASES/validation_cas_10_sillage_cylindre/case/cpp/cas_10_grid_50x25.json"), t_final=10.0, vtk_interval=200, log_interval=100),
            "check": "cylinder_brinkman",
            "thresholds": {"max_div": 1.0e-6, "max_u_inside_cyl": 1.0e-4, "min_u_domain": 0.9},
            "parity_metric": "u_max",
        },
        {
            "id": "R09_thermal_cavity_boussinesq",
            "group": "G1_Mono_NS",
            "title": "Cavité chauffage différentiel (enable_energy + Boussinesq Ra=1e4)",
            "source": "Run_Valide-CASES/validation_cas_11_cavite_chauffage_differentiel",
            "methods": ["enable_energy", "BOUSSINESQ_THERMAL", "fix_thermal_boussinesq_sign"],
            "tier": "quick",
            "kind": "sim",
            "engines": ["cpp", "fortran"],
            "np": 1,
            "config": _patch(
                _load_json("Run_Valide-CASES/validation_cas_11_cavite_chauffage_differentiel/case/cpp/cas_11_ra1e4_n32.json"),
                t_final=0.6,
                vtk_interval=300,
                log_interval=150,
                extra={"turbulence": {"enabled": False, "fix_thermal_boussinesq_sign": True}},
            ),
            "check": "thermal_cavity",
            "thresholds": {"T_min_bound": -0.51, "T_max_bound": 0.51, "min_u_max": 1.0},
            "parity_metric": "u_max",
        },
        {
            "id": "R10_porous_darcy_brinkman_mpi",
            "group": "G1_Mono_NS",
            "title": "Convection poreuse Darcy-Brinkman (BOX poreux + MPI np=4)",
            "source": "Run_Valide-CASES/validation_cas_12_convection_poreux_darcy_brinkman",
            "methods": ["BOX_POROUS", "enable_energy", "MPI_NP4"],
            "tier": "full",
            "kind": "sim",
            "engines": ["cpp", "fortran"],
            "np": 4,
            "config": _patch(_load_json("Run_Valide-CASES/validation_cas_12_convection_poreux_darcy_brinkman/case/cpp/cas_12_n32.json"), t_final=5.0, vtk_interval=100, log_interval=50),
            "check": "thermal_cavity",
            "thresholds": {"T_min_bound": -0.51, "T_max_bound": 0.51, "min_u_max": 2.0e-6},
            "parity_metric": "T_l2",
        },

        # --- GROUPE 2 : Diphasique VOF, Reconstructions, CSF & CVI-Markers ---
        {
            "id": "R11a_young_laplace_vof_schemes",
            "group": "G2_VOF_CVI",
            "title": "Young-Laplace sans marqueurs (CIAM/PLIC, VOF_TVD, STANDARD_PROJECTION)",
            "source": "Run_Valide-CASES/validation_cas_6_laplace_droplet",
            "methods": ["CIAM", "PLIC", "VOF_TVD", "SUPERBEE", "STANDARD_PROJECTION", "diffusion_smoothing"],
            "tier": "full",
            "kind": "multi_sim",
            "subruns": [
                ("ciam_plic", _patch(_load_json("Run_Valide-CASES/validation_cas_6_laplace_droplet/case/cpp/cas_6_axeA_ciam_plic_n32.json"), dt=0.0005, t_final=0.025, vtk_interval=50, log_interval=25)),
                ("tvd_sup", _patch(_load_json("Run_Valide-CASES/validation_cas_6_laplace_droplet/case/cpp/cas_6_axeA_tvd_sup_n32.json"), dt=0.0005, t_final=0.025, vtk_interval=50, log_interval=25)),
                ("proj_wy", _patch(_load_json("Run_Valide-CASES/validation_cas_6_laplace_droplet/case/cpp/cas_6_axeC_proj.json"), nx=32, ny=32, dt=0.0005, t_final=0.025, vtk_interval=50, log_interval=25)),
            ],
            "engines": ["cpp", "fortran"],
            "np": 1,
            "check": "young_laplace",
            "thresholds": {"dp_range": [3.0, 5.0], "max_u_spurious": 0.08, "max_vol_err": 0.02},
        },
        {
            "id": "R11b_young_laplace_cvi_markers_svof",
            "group": "G2_VOF_CVI",
            "title": "Young-Laplace CVI-Markers + SVOF (WY/PLIC + courbure marqueurs)",
            "source": "Run_Valide-CASES/validation_cas_6_laplace_droplet + RUN_FC-WY-CVI-Marker",
            "methods": ["WEYMOUTH_YUE", "PLIC", "use_markers", "CVI_RK2", "marker_curvature", "enable_svof_smoothing", "MONOLITHIC"],
            "tier": "quick",
            "kind": "sim",
            "engines": ["cpp", "fortran"],
            "np": 1,
            "config": _patch(
                _load_json("Run_Valide-CASES/validation_cas_6_laplace_droplet/case/cpp/cas_6_axeB_cvi_markers_svof.json"),
                nx=32, ny=32, dt=0.0005, t_final=0.025, vtk_interval=50, log_interval=25,
                extra={"solver": {"type": "MONOLITHIC", "r_al": 0.0, "precond_type": "BLOCK_TRIANGULAR"}},
            ),
            "check": "young_laplace_markers",
            "thresholds": {"dp_range": [3.0, 5.0], "kappa_range": [3.5, 4.5], "max_u_spurious": 0.08, "max_vol_err": 0.02},
            "parity_metric": "dp",
        },
        {
            "id": "R12a_vortex_reconstructions_limiters",
            "group": "G2_VOF_CVI",
            "title": "Vortex Rider-Kothe : SLIC, ELVIRA, LVIRA, HRIC, MUSCL, VAN_LEER",
            "source": "Run_Valide-CASES/validation_cas_7_vortex_shear",
            "methods": ["VORTEX_ADVECTION", "SLIC", "ELVIRA", "LVIRA", "HRIC", "MUSCL", "VAN_LEER"],
            "tier": "full",
            "kind": "multi_sim",
            "subruns": [
                ("wy_slic", _patch(_load_json("Run_Valide-CASES/validation_cas_7_vortex_shear/case/cpp/cas_7_wy_slic_n64.json"), nx=64, ny=64, dt=0.01, t_final=6.0, vtk_interval=600, log_interval=300)),
                ("wy_elvira", _patch(_load_json("Run_Valide-CASES/validation_cas_7_vortex_shear/case/cpp/cas_7_wy_elvira_n64.json"), nx=64, ny=64, dt=0.01, t_final=6.0, vtk_interval=600, log_interval=300)),
                ("ciam_lvira", _patch(_load_json("Run_Valide-CASES/validation_cas_7_vortex_shear/case/cpp/cas_7_ciam_lvira_n64.json"), nx=64, ny=64, dt=0.005, t_final=6.0, vtk_interval=1200, log_interval=600)),
                ("tvd_hric", _patch(_load_json("Run_Valide-CASES/validation_cas_7_vortex_shear/case/cpp/cas_7_tvd_hric_n64.json"), nx=64, ny=64, dt=0.01, t_final=6.0, vtk_interval=600, log_interval=300)),
                ("tvd_muscl", _patch(_load_json("Run_Valide-CASES/validation_cas_7_vortex_shear/case/cpp/cas_7_tvd_muscl_n64.json"), nx=64, ny=64, dt=0.01, t_final=6.0, vtk_interval=600, log_interval=300)),
                ("tvd_vanleer", _patch(_load_json("Run_Valide-CASES/validation_cas_7_vortex_shear/case/cpp/cas_7_tvd_van_leer_n64.json"), nx=64, ny=64, dt=0.01, t_final=6.0, vtk_interval=600, log_interval=300)),
            ],
            "engines": ["cpp", "fortran"],
            "np": 1,
            "check": "vortex_return",
            "thresholds": {"max_mass_err": 1.0e-3, "max_e1": 0.05, "c_bounds": [-1e-8, 1.0 + 1e-8]},
        },
        {
            "id": "R12b_vortex_cvi_markers_mpi_ablation",
            "group": "G2_VOF_CVI",
            "title": "Rider-Kothe CVI-Markers vs Bilinéaire + Parité MPI np=1 vs np=4",
            "source": "Run_CASES/RUN_FC-WY-CVI-Marker + validation_cas_7_vortex_shear",
            "methods": ["CVI_RK2", "BILINEAR_RK2", "prune_and_reseed", "MPI_NP4"],
            "tier": "quick",
            "kind": "multi_sim",
            "subruns": [
                ("cvi_seq", _patch(_load_json("Run_Valide-CASES/validation_cas_7_vortex_shear/case/cpp/cas_7_wy_plic_n64_markers.json"), dt=0.005, t_final=6.0, vtk_interval=1200, log_interval=600), 1),
                ("cvi_mpi4", _patch(_load_json("Run_Valide-CASES/validation_cas_7_vortex_shear/case/cpp/cas_7_wy_plic_n64_markers.json"), dt=0.005, t_final=6.0, vtk_interval=1200, log_interval=600), 4),
                ("bil_seq", _patch(_load_json("Run_Valide-CASES/validation_cas_7_vortex_shear/case/cpp/cas_7_wy_plic_n64_markers.json"), dt=0.005, t_final=6.0, vtk_interval=1200, log_interval=600, extra={"vof": {"marker_advection_scheme": "BILINEAR_RK2"}}), 1),
            ],
            "engines": ["cpp", "fortran"],
            "np": 1,
            "check": "vortex_cvi_mpi",
            "thresholds": {"max_mass_err": 0.015, "max_e1": 0.02, "max_mpi_diff": 1.0e-10},
        },

        # --- GROUPE 3 : VSM-CVI, Polluant Fluvial, Sédiments, Turbidité & LES (P1-P4) ---
        {
            "id": "R13_vsm_scalar_rotation_ablation_mpi",
            "group": "G3_VSM_Sediment_LES",
            "title": "Rotation pic conique : VSM_CVI vs VSM_BIL vs EUL_TVD/UPW + MPI np=4",
            "source": "Run_CASES/RUN_VSM-CVI-Transport-Turbidite/01_cas_pic_conique_rotation_solide_vsm_cvi",
            "methods": ["SCALAR_ROTATION", "VSM_CVI", "VSM_BILINEAR", "EULERIAN_TVD", "EULERIAN_UPWIND", "SOS", "LIE", "SUBQUADRANT_2X2", "MPI_NP4"],
            "tier": "quick",
            "kind": "multi_sim",
            "subruns": [
                ("vsm_cvi_seq", _load_json("Run_CASES/RUN_VSM-CVI-Transport-Turbidite/01_cas_pic_conique_rotation_solide_vsm_cvi/case/cpp/cas01_axeA_vsm_cvi_n32.json"), 1),
                ("vsm_cvi_mpi4", _patch(_load_json("Run_CASES/RUN_VSM-CVI-Transport-Turbidite/01_cas_pic_conique_rotation_solide_vsm_cvi/case/cpp/cas01_axeA_vsm_cvi_n32.json")), 4),
                ("vsm_bil", _load_json("Run_CASES/RUN_VSM-CVI-Transport-Turbidite/01_cas_pic_conique_rotation_solide_vsm_cvi/case/cpp/cas01_axeA_vsm_bil_n32.json"), 1),
                ("eul_tvd", _load_json("Run_CASES/RUN_VSM-CVI-Transport-Turbidite/01_cas_pic_conique_rotation_solide_vsm_cvi/case/cpp/cas01_axeA_eul_tvd_n32.json"), 1),
                ("eul_upw", _load_json("Run_CASES/RUN_VSM-CVI-Transport-Turbidite/01_cas_pic_conique_rotation_solide_vsm_cvi/case/cpp/cas01_axeA_eul_upw_n32.json"), 1),
                ("vsm_lie", _patch(_load_json("Run_CASES/RUN_VSM-CVI-Transport-Turbidite/01_cas_pic_conique_rotation_solide_vsm_cvi/case/cpp/cas01_axeC_split_lie.json"), nx=32, ny=32, vtk_interval=800), 1),
            ],
            "engines": ["cpp", "fortran"],
            "np": 1,
            "check": "vsm_rotation",
            "thresholds": {"max_err_l2_vsm": 5.0e-3, "min_peak_ratio_vsm": 0.90, "max_mpi_diff": 1.0e-9},
        },
        {
            "id": "R14_fluvial_pollutant_vof_brinkman_jet",
            "group": "G3_VSM_Sediment_LES",
            "title": "Polluant fluvial VOF-CVI + Seuil Brinkman + JET_INLET + DISK (MPI np=4)",
            "source": "Run_CASES/RUN_VSM-CVI-Transport-Turbidite/02_cas_polluant_fluvial_vof_brinkman_jet",
            "methods": ["scalar_transport", "phase_confined", "mask_obstacles", "JET_INLET", "DISK_SOURCE", "MPI_NP4"],
            "tier": "quick",
            "kind": "multi_sim",
            "subruns": [
                ("weir_vsm_mpi4", _patch(_load_json("Run_CASES/RUN_VSM-CVI-Transport-Turbidite/02_cas_polluant_fluvial_vof_brinkman_jet/case/cpp/cas02_axeB_weir_vsm_cvi_n96.json"), nx=64, ny=24, t_final=1.0, vtk_interval=200, log_interval=100), 4),
                ("jet_vsm", _patch(_load_json("Run_CASES/RUN_VSM-CVI-Transport-Turbidite/02_cas_polluant_fluvial_vof_brinkman_jet/case/cpp/cas02_axeA_jet_vsm_cvi.json"), nx=48, ny=24, t_final=0.75, vtk_interval=150, log_interval=75), 1),
            ],
            "engines": ["cpp", "fortran"],
            "np": 1,
            "check": "fluvial_plume",
            "thresholds": {"max_air_leak": 1.0e-10, "max_solid_leak": 1.0e-10, "min_mass_water": 1.0e-4},
        },
        {
            "id": "R15_sediment_rouse_krone_partheniades",
            "group": "G3_VSM_Sediment_LES",
            "title": "Sédimentation Rouse 1D (VSM/TVD/COMBINED, Richardson-Zaki & Krone-Partheniades)",
            "source": "Run_CASES/RUN_VSM-CVI-Transport-Turbidite/03_cas_sedimentation_rouse_1d_krone_partheniades",
            "methods": ["sediment", "PARABOLIC_ROUSE", "RICHARDSON_ZAKI", "KRONE_PARTHENIADES", "STRANG_VERTICAL", "COMBINED"],
            "tier": "quick",
            "kind": "multi_sim",
            "subruns": [
                ("rouse_vsm", _patch(_load_json("Run_CASES/RUN_VSM-CVI-Transport-Turbidite/03_cas_sedimentation_rouse_1d_krone_partheniades/case/cpp/cas03_axeB_rouse_vsm_n32.json"), t_final=40.0, vtk_interval=1600, log_interval=800)),
                ("rouse_tvd", _patch(_load_json("Run_CASES/RUN_VSM-CVI-Transport-Turbidite/03_cas_sedimentation_rouse_1d_krone_partheniades/case/cpp/cas03_axeB_rouse_tvd_n32.json"), t_final=40.0, vtk_interval=1600, log_interval=800)),
                ("rouse_comb", _patch(_load_json("Run_CASES/RUN_VSM-CVI-Transport-Turbidite/03_cas_sedimentation_rouse_1d_krone_partheniades/case/cpp/cas03_axeB_rouse_comb_n32.json"), t_final=40.0, vtk_interval=1600, log_interval=800)),
                ("drop_rz", _patch(_load_json("Run_CASES/RUN_VSM-CVI-Transport-Turbidite/03_cas_sedimentation_rouse_1d_krone_partheniades/case/cpp/cas03_axeA_drop_tvd_rz.json"), nx=8, ny=32, t_final=10.0, vtk_interval=400, log_interval=200)),
                ("erosion_kp", _load_json("Run_CASES/RUN_VSM-CVI-Transport-Turbidite/03_cas_sedimentation_rouse_1d_krone_partheniades/case/cpp/cas03_axeC_erosion_dirichlet.json")),
            ],
            "engines": ["cpp", "fortran"],
            "np": 1,
            "check": "sediment_rouse_kp",
            "thresholds": {"max_mass_drift": 1.0e-3, "max_air_leak": 1.0e-12},
        },
        {
            "id": "R16_turbidity_lock_exchange_bouss_full_kd",
            "group": "G3_VSM_Sediment_LES",
            "title": "Courant de turbidité Lock-Exchange (BOUSSINESQ vs FULL_DENSITY + Krieger-Dougherty)",
            "source": "Run_CASES/RUN_VSM-CVI-Transport-Turbidite/04_cas_courant_turbidite_lock_exchange",
            "methods": ["LOCK_EXCHANGE_LEFT", "BOUSSINESQ", "FULL_DENSITY", "KRIEGER_DOUGHERTY", "w_s0>0"],
            "tier": "full",
            "kind": "multi_sim",
            "subruns": [
                ("bouss", _patch(_load_json("Run_CASES/RUN_VSM-CVI-Transport-Turbidite/04_cas_courant_turbidite_lock_exchange/case/cpp/cas04_axeA_lock_vsm_bouss.json"), nx=80, ny=16, t_final=4.0, vtk_interval=200, log_interval=50)),
                ("full_kd", _patch(_load_json("Run_CASES/RUN_VSM-CVI-Transport-Turbidite/04_cas_courant_turbidite_lock_exchange/case/cpp/cas04_axeB_s15_full_kd.json"), nx=80, ny=16, t_final=3.0, vtk_interval=200, log_interval=50)),
                ("ws_settling", _patch(_load_json("Run_CASES/RUN_VSM-CVI-Transport-Turbidite/04_cas_courant_turbidite_lock_exchange/case/cpp/cas04_axeC_turb_ws005_vsm.json"), nx=80, ny=16, t_final=3.0, vtk_interval=200, log_interval=50)),
                ("ws_settling_comb", _patch(_load_json("Run_CASES/RUN_VSM-CVI-Transport-Turbidite/04_cas_courant_turbidite_lock_exchange/case/cpp/cas04_axeC_turb_ws005_comb.json"), nx=80, ny=16, t_final=3.0, vtk_interval=200, log_interval=50)),
            ],
            "engines": ["cpp", "fortran"],
            "np": 1,
            "check": "lock_exchange",
            "thresholds": {"min_front_advance": 0.15, "max_mass_drift": 1.0e-3},
        },
        {
            "id": "R17_turbidity_weir_vof_mpi",
            "group": "G3_VSM_Sediment_LES",
            "title": "Courant de turbidité sur seuil VOF-CVI + dépôt lit (STRANG & COMBINED_CVI, MPI np=4)",
            "source": "Run_CASES/RUN_VSM-CVI-Transport-Turbidite/05_cas_courant_turbidite_seuil_vof_mpi",
            "methods": ["VOF_WY_CVI", "sediment_VSM_CVI", "COMBINED_CVI", "deposit_on_obstacles", "MPI_NP4"],
            "tier": "full",
            "kind": "multi_sim",
            "subruns": [
                ("main", _patch(_load_json("Run_CASES/RUN_VSM-CVI-Transport-Turbidite/05_cas_courant_turbidite_seuil_vof_mpi/case/cpp/axeB_weir_vsm_strang.json"), nx=64, ny=20, t_final=1.5, vtk_interval=150, log_interval=50), 4),
                ("comb", _patch(_load_json("Run_CASES/RUN_VSM-CVI-Transport-Turbidite/05_cas_courant_turbidite_seuil_vof_mpi/case/cpp/axeB_weir_vsm_comb.json"), nx=64, ny=20, t_final=1.5, vtk_interval=150, log_interval=50), 4),
            ],
            "engines": ["cpp", "fortran"],
            "np": 4,
            "check": "turbidity_weir",
            "thresholds": {"max_air_leak": 1.0e-8, "max_solid_leak": 1.0e-8, "max_mass_drift": 1.0e-4},
        },
        {
            "id": "R18_turbulence_les_models_and_river",
            "group": "G3_VSM_Sediment_LES",
            "title": "Turbulence LES (WALE, VREMAN, SMAGORINSKY Van Driest/None) + Canal fluvial couplé MPI",
            "source": "Run_CASES/RUN_VSM-CVI-Transport-Turbidite/06_cas_turbulence_les_wale_seuil_vof_transport",
            "methods": ["WALE", "VREMAN", "SMAGORINSKY", "VAN_DRIEST", "buoyancy_damping", "QUADRATIC_CD", "two_phase_water_only", "MPI_NP4"],
            "tier": "quick",
            "kind": "multi_sim",
            "subruns": [
                ("pois_wale", _patch(_load_json("Run_CASES/RUN_VSM-CVI-Transport-Turbidite/06_cas_turbulence_les_wale_seuil_vof_transport/case/cpp/axeB_pois_wale.json"), t_final=2.0, vtk_interval=40, log_interval=20), 1),
                ("pois_smag_vd", _patch(_load_json("Run_CASES/RUN_VSM-CVI-Transport-Turbidite/06_cas_turbulence_les_wale_seuil_vof_transport/case/cpp/axeB_pois_smag_vd.json"), t_final=2.0, vtk_interval=40, log_interval=20), 1),
                ("pois_smag_none", _patch(_load_json("Run_CASES/RUN_VSM-CVI-Transport-Turbidite/06_cas_turbulence_les_wale_seuil_vof_transport/case/cpp/axeB_pois_smag_none.json"), t_final=2.0, vtk_interval=40, log_interval=20), 1),
                ("pois_vreman", _patch(_load_json("Run_CASES/RUN_VSM-CVI-Transport-Turbidite/06_cas_turbulence_les_wale_seuil_vof_transport/case/cpp/axeB_pois_vreman.json"), t_final=2.0, vtk_interval=40, log_interval=20), 1),
                ("river_wale_mpi4", _patch(_load_json("Run_CASES/RUN_VSM-CVI-Transport-Turbidite/06_cas_turbulence_les_wale_seuil_vof_transport/case/cpp/axeE_river_wale_np4.json"), nx=48, ny=20, t_final=0.6, vtk_interval=120, log_interval=40), 4),
            ],
            "engines": ["cpp", "fortran"],
            "np": 1,
            "check": "turbulence_les",
            "thresholds": {"max_wall_mut_damped": 1.0e-5, "min_mut_core": 1.0e-6},
        },
        {
            "id": "R20_rough_bed_sinus_pebbles_mpi",
            "group": "G3_VSM_Sediment_LES",
            "title": "Fonds rugueux Palier B0 : ROUGH_BED_SINUS (Van Driest) & ROUGH_BED_PEBBLES (Park-Miller, MPI np=4)",
            "source": "Run_CASES/RUN_Biofilm_Fond_Rugueux/04_cas_palier_b0_nikuradse_fonds_rugueux",
            "methods": ["ROUGH_BED_SINUS", "ROUGH_BED_PEBBLES", "PARK_MILLER", "VAN_DRIEST", "WALE", "MPI_NP4"],
            "tier": "quick",
            "kind": "multi_sim",
            "subruns": [
                ("sinus_vd_mpi4", _rough_bed_sinus_cfg(), 4),
                ("pebbles_mask_mpi4", _rough_bed_pebbles_cfg(), 4),
            ],
            "engines": ["cpp", "fortran"],
            "np": 4,
            "check": "rough_bed_generators",
            "thresholds": {"max_solid_u": 1.0e-12, "min_masked_pebbles": 15},
            "parity_metric": "pebbles_masked_cells",
        },
        {
            "id": "R21_nikuradse_log_law_sediment",
            "group": "G3_VSM_Sediment_LES",
            "title": "Loi de paroi rugueuse de Nikuradse (k_s) : bilan tau_b = rho*gx*H & érosion K-P",
            "source": "Run_CASES/RUN_Biofilm_Fond_Rugueux/04_cas_palier_b0_nikuradse_fonds_rugueux",
            "methods": ["LOG_LAW", "NIKURADSE_KS", "PARABOLIC_ROUSE", "KRONE_PARTHENIADES", "MPI_NP4"],
            "tier": "quick",
            "kind": "multi_sim",
            "subruns": [
                ("ks_rough02_mpi4", _nikuradse_log_law_cfg(0.02, 800.0), 4),
                ("ks_smooth0005", _nikuradse_log_law_cfg(0.0005, 1200.0), 1),
            ],
            "engines": ["cpp", "fortran"],
            "np": 1,
            "check": "nikuradse_log_law",
            "thresholds": {"max_tau_rel_err": 1.0e-3},
            "parity_metric": "ks_rough02_mpi4_u1",
        },
        {
            "id": "R22_biofilm_dbs_kozeny_carman",
            "group": "G3_VSM_Sediment_LES",
            "title": "Biofilm poreux Darcy-Brinkman-Stokes Palier B1 (Kozeny-Carman analytique + SMOOTH_BOX VOF/WALE/VSM_CVI, MPI np=4)",
            "source": "biblio_biofilm/FEUILLE_DE_ROUTE_IMPLEMENTATION_BIOFILM_PALIER_B1.md",
            "methods": ["BIOFILM_DBS", "KOZENY_CARMAN", "SMOOTH_BOX", "MILLINGTON_QUIRK", "POROSITY_POWER", "VOF_CVI", "VSM_CVI", "MPI_NP4"],
            "tier": "quick",
            "kind": "multi_sim",
            "subruns": [
                ("pdb_kc_mpi4", _biofilm_pdb_cfg(), 4),
                ("vof_smooth_vsm_cvi", _biofilm_smooth_vof_cfg(), 4),
            ],
            "engines": ["cpp", "fortran"],
            "np": 4,
            "check": "biofilm_dbs_b1",
            "thresholds": {"max_pdb_l2": 0.015, "max_air_leak": 1.0e-10, "min_phi_bio": 1.0e-4},
            "parity_metric": "pdb_kc_u_mean",
        },
        {
            "id": "R23_biofilm_monod_thiele_growth",
            "group": "G3_VSM_Sediment_LES",
            "title": "Biofilm réactif Palier B2 (Thiele/Monod VSM_CVI + croissance CONFORMAL_BED/FCT 1/8/KC dynamique/détachement, MPI np=4)",
            "source": "biblio_biofilm/FEUILLE_DE_ROUTE_IMPLEMENTATION_BIOFILM_PALIER_B2.md",
            "methods": ["BIOFILM_MONOD", "THIELE_MODULUS", "FCT_MOORE_1_8", "KOZENY_CARMAN_DYN", "BIOFILM_DETACH_S", "VSM_CVI", "MPI_NP4"],
            "tier": "quick",
            "kind": "multi_sim",
            "subruns": [
                ("thiele_vsm_mpi4", _biofilm_thiele_vsm_cfg(), 4),
                ("bump_monod_fct_mpi4", _biofilm_bump_growth_cfg(), 4),
            ],
            "engines": ["cpp", "fortran"],
            "np": 4,
            "check": "biofilm_monod_b2",
            "thresholds": {"max_thiele_l2": 0.005, "max_b_ratio": 1.0 + 1e-11, "min_growth_ratio": 1.05},
            "parity_metric": "bump_biovolume",
        },
        {
            "id": "R24_rheology_hb_von_mises_sloughing",
            "group": "G3_VSM_Sediment_LES",
            "title": "Rhéologie Herschel-Bulkley analytique & sloughing cohésif de von Mises (Palier B3, MPI np=4)",
            "source": "biblio_biofilm/FEUILLE_DE_ROUTE_IMPLEMENTATION_BIOFILM_PALIER_B3.md",
            "methods": ["HERSCHEL_BULKLEY", "PAPANASTASIOU", "EPS_RHEOLOGY", "VON_MISES_SLOUGHING", "MPI_NP4"],
            "tier": "quick",
            "kind": "multi_sim",
            "subruns": [
                ("poiseuille_hb_mpi4", _rheology_hb_poiseuille_cfg(), 4),
                ("biofilm_slough_vm_mpi4", _biofilm_slough_vm_cfg(), 4),
            ],
            "engines": ["cpp", "fortran"],
            "np": 4,
            "check": "rheology_von_mises_b3",
            "thresholds": {"max_hb_l2": 0.015, "min_mu_bio": 0.10, "min_slough_S": 0.05},
            "parity_metric": "slough_biovolume",
        },

        # --- GROUPE 4 : Compressible All-Mach (spécifications Run_CASES/validation_cas_8 & 9) ---
        {
            "id": "R19_compressible_allmach_piston_bubble",
            "group": "G4_AllMach_Compressible",
            "title": "All-Mach compressible : Piston (LINEAR/NASG, MONO/C-AAL) & Bulle (IDEAL_GAS + CVI)",
            "source": "Run_CASES/validation_cas_8_piston_compressible.md + validation_cas_9_compression_bulle.md",
            "methods": ["ALL_MACH", "SSP_RK3_MOMENTUM", "LINEAR_EOS", "IDEAL_GAS_EOS", "NASG_EOS", "C-AAL", "MONOLITHIC", "BUBBLE_CVI"],
            "tier": "quick",
            "kind": "multi_sim",
            "subruns": [
                ("piston_mono_lin", _compress_piston_cfg("MONOLITHIC", "LINEAR")),
                ("piston_caal_lin", _compress_piston_cfg("C-AAL", "LINEAR")),
                ("piston_mono_nasg", _compress_piston_cfg("MONOLITHIC", "NASG")),
                ("bubble_mono_cvi", _compress_bubble_cfg()),
            ],
            "engines": ["cpp", "fortran"],
            "np": 1,
            "check": "compressible_allmach",
            "thresholds": {"max_p_rel_err": 0.03, "max_rho_rel_err": 0.03},
        },
    ]
    return cases
