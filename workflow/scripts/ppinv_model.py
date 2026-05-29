from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import yaml
from scipy.optimize import brentq


def load_params(path: str | Path) -> dict[str, Any]:
    with Path(path).open() as handle:
        return yaml.safe_load(handle)


def lipid_record(lipid_name: str, params: dict[str, Any]) -> dict[str, Any]:
    try:
        return params["lipids"][lipid_name]
    except KeyError as exc:
        raise KeyError(f"Unknown lipid '{lipid_name}'") from exc


def molecular_weight(lipid_name: str, params: dict[str, Any]) -> float:
    return float(lipid_record(lipid_name, params)["molecular_weight"])


def v_ch2_ch2(params: dict[str, Any]) -> float:
    return 2.0 * float(params["model"]["v_ch2"])


def delta_v_db(params: dict[str, Any]) -> float:
    model = params["model"]
    return float(model["v_ch_ch"]) - v_ch2_ch2(params)


def hydrocarbon_volume(lipid_name: str, params: dict[str, Any]) -> float:
    model = params["model"]
    rec = lipid_record(lipid_name, params)
    return (
        float(model["v_hc_dope_base"])
        + float(rec["delta_ch2_pairs_from_dope"]) * v_ch2_ch2(params)
        + float(rec["delta_double_bonds_from_dope"]) * delta_v_db(params)
        + float(rec["delta_ether_linkages_from_dope"]) * float(model["delta_v_ether"])
    )


def ap0_value(lipid_name: str, params: dict[str, Any]) -> float:
    model = params["model"]
    rec = lipid_record(lipid_name, params)
    return float(model["ap0_pe"]) + (
        float(model["delta_ap_pc"]) if rec["headgroup"] == "PC" else 0.0
    )


def apsat_value(lipid_name: str, params: dict[str, Any]) -> float:
    model = params["model"]
    rec = lipid_record(lipid_name, params)
    return float(model["apsat_pe"]) + (
        float(model["delta_ap_pc"]) if rec["headgroup"] == "PC" else 0.0
    )


def kappa_a(params: dict[str, Any]) -> float:
    model = params["model"]
    return float(model["kappa_v"]) * float(model["r_aniso"])


def solve_radius(
    a: float,
    v_hc_lipid: float,
    v_ts_added: float,
    ap0: float,
    apsat: float,
) -> tuple[float, float, float, float, float]:
    a_cell = (math.sqrt(3.0) / 2.0) * a**2
    lower = 1.0e-6
    upper = a / 2.0 - 1.0e-6

    def root_func(rp: float) -> float:
        annulus_area = math.pi * ((a / 2.0) ** 2 - rp**2)
        if annulus_area <= 0:
            return math.inf
        v_ts_max = v_hc_lipid * (a**2 * (math.sqrt(3.0) / 2.0 - math.pi / 4.0)) / annulus_area
        theta = min(1.0, min(v_ts_added, v_ts_max) / v_ts_max)
        ap = ap0 + theta * (apsat - ap0)
        geom_area = (a_cell - math.pi * rp**2) / (2.0 * math.pi * rp)
        geom_vol = (v_hc_lipid + min(v_ts_added, v_ts_max)) / ap
        return geom_area - geom_vol

    grid = np.linspace(lower, upper, 2000)
    values = np.asarray([root_func(float(point)) for point in grid], dtype=float)
    signs = np.sign(values)

    bracket = None
    for idx in range(len(grid) - 1):
        if not np.isfinite(values[idx]) or not np.isfinite(values[idx + 1]):
            continue
        if signs[idx] == 0:
            bracket = (grid[idx], grid[idx])
            break
        if signs[idx] != signs[idx + 1]:
            bracket = (grid[idx], grid[idx + 1])
            break

    if bracket is None:
        best_idx = int(np.nanargmin(np.abs(values)))
        if abs(values[best_idx]) > 1e-5:
            raise RuntimeError(
                "Could not bracket pivotal-plane root "
                f"(min |f|={abs(values[best_idx]):.3e}, a={a:.3f}, V_hc={v_hc_lipid:.3f})"
            )
        rp = float(grid[best_idx])
    elif bracket[0] == bracket[1]:
        rp = float(bracket[0])
    else:
        rp = float(brentq(root_func, float(bracket[0]), float(bracket[1]), maxiter=500))

    annulus_area = math.pi * ((a / 2.0) ** 2 - rp**2)
    v_ts_max = v_hc_lipid * (a**2 * (math.sqrt(3.0) / 2.0 - math.pi / 4.0)) / annulus_area
    v_ts_incorp = min(v_ts_added, v_ts_max)
    theta = min(1.0, v_ts_incorp / v_ts_max)
    ap_final = ap0 + theta * (apsat - ap0)
    return rp, a_cell, v_ts_max, v_ts_incorp, ap_final


def compute_central_estimates(df: pd.DataFrame, params: dict[str, Any]) -> pd.DataFrame:
    model = params["model"]
    dope_name = "DOPE-DAG"
    ref_temp = float(model["reference_temperature_c"])
    ref_press = float(model["reference_pressure_bar"])
    alpha_v = float(model["alpha_v"])
    alpha_a = float(model["alpha_a"])
    kappa_v_value = float(model["kappa_v"])
    kappa_a_value = kappa_a(params)
    ts_mw = float(model["ts_molecular_weight"])
    ts_molar_volume = float(model["ts_molar_volume"])

    guest_mw = df["lipid_guest"].map(lambda name: molecular_weight(name, params))
    guest_vhc = df["lipid_guest"].map(lambda name: hydrocarbon_volume(name, params))
    guest_ap0 = df["lipid_guest"].map(lambda name: ap0_value(name, params))
    guest_apsat = df["lipid_guest"].map(lambda name: apsat_value(name, params))
    dope_mw = molecular_weight(dope_name, params)
    dope_vhc = hydrocarbon_volume(dope_name, params)
    dope_ap0 = ap0_value(dope_name, params)
    dope_apsat = apsat_value(dope_name, params)

    result = df.copy()
    result["frac_guest"] = result["frac_guest"].astype(float)
    result["ts"] = result["ts"].astype(float)
    result["temp"] = result["temp"].astype(float)
    result["press"] = result["press"].astype(float)
    result["q"] = result["q"].astype(float)
    result["rep"] = result["rep"].astype(int)
    if "pct_peg" in result.columns:
        result["pct_peg"] = result["pct_peg"].astype(float)
    if "osmop" in result.columns:
        result["osmop"] = pd.to_numeric(result["osmop"], errors="coerce")
        result["osmop_sem"] = pd.to_numeric(result["osmop_sem"], errors="coerce")
        result["osmop_bar"] = result["osmop"].fillna(0.0) / 1.0e6
        result["osmop_sem_bar"] = result["osmop_sem"].fillna(0.0) / 1.0e6

    result["d"] = 2.0 * math.pi / result["q"]
    result["a"] = 2.0 * result["d"] / math.sqrt(3.0)
    result["is_pure"] = (result["frac_guest"] == 0.0) | (result["frac_guest"] == 1.0)
    result["is_hosted"] = (result["frac_guest"] > 0.0) & (result["frac_guest"] < 1.0)
    result["guest_mw"] = guest_mw.astype(float)
    result["guest_vhc_ref"] = guest_vhc.astype(float)
    result["guest_ap0_ref"] = guest_ap0.astype(float)
    result["guest_apsat_ref"] = guest_apsat.astype(float)
    result["mix_mw"] = (1.0 - result["frac_guest"]) * dope_mw + result["frac_guest"] * result["guest_mw"]
    result["vp_scale"] = (
        1.0
        + alpha_v * (result["temp"] - ref_temp)
        - kappa_v_value * (result["press"] - ref_press)
    )
    result["ap_scale"] = (
        1.0
        + alpha_a * (result["temp"] - ref_temp)
        - kappa_a_value * (result["press"] - ref_press)
    )
    result["v_hc_lipid"] = (
        (1.0 - result["frac_guest"]) * dope_vhc + result["frac_guest"] * result["guest_vhc_ref"]
    ) * result["vp_scale"]
    result["v_ts_added"] = (
        np.where(
            result["ts"] > 0.0,
            (result["ts"] / (1.0 - result["ts"])) * (result["mix_mw"] / ts_mw) * ts_molar_volume,
            0.0,
        )
        * result["vp_scale"]
    )
    result["ap0"] = (
        (1.0 - result["frac_guest"]) * dope_ap0 + result["frac_guest"] * result["guest_ap0_ref"]
    ) * result["ap_scale"]
    result["apsat"] = (
        (1.0 - result["frac_guest"]) * dope_apsat + result["frac_guest"] * result["guest_apsat_ref"]
    ) * result["ap_scale"]

    solved = result.apply(
        lambda row: solve_radius(
            a=float(row["a"]),
            v_hc_lipid=float(row["v_hc_lipid"]),
            v_ts_added=float(row["v_ts_added"]),
            ap0=float(row["ap0"]),
            apsat=float(row["apsat"]),
        ),
        axis=1,
        result_type="expand",
    )
    solved.columns = ["r", "a_cell", "v_ts_max", "v_ts_incorp", "ap_final"]
    result = pd.concat([result, solved], axis=1)
    result["theta"] = np.minimum(1.0, result["v_ts_incorp"] / result["v_ts_max"])
    result["ts_sat"] = result["v_ts_incorp"] < result["v_ts_added"] - 1e-9
    result["c"] = -1.0 / result["r"]
    result["h_eff"] = -result["r"] + np.sqrt(
        result["r"] ** 2 + (2.0 * result["v_hc_lipid"] * result["r"]) / result["ap_final"]
    )
    result["alpha_v"] = alpha_v
    result["alpha_a"] = alpha_a
    result["kappa_v"] = kappa_v_value
    result["kappa_a"] = kappa_a_value
    result["r_aniso"] = float(model["r_aniso"])
    result["v_ch2"] = float(model["v_ch2"])
    result["v_ch_ch"] = float(model["v_ch_ch"])
    result["delta_v_db"] = delta_v_db(params)
    result["delta_v_ether"] = float(model["delta_v_ether"])
    result["delta_ap_pc"] = float(model["delta_ap_pc"])

    base_columns = [
        "samp",
        "q",
        "d",
        "a",
        "temp",
        "press",
        "pdir",
        "rep",
        "lipid_guest",
        "frac_guest",
        "ts",
        "is_pure",
        "is_hosted",
        "fname",
        "guest_mw",
        "guest_vhc_ref",
        "guest_ap0_ref",
        "guest_apsat_ref",
        "mix_mw",
        "vp_scale",
        "ap_scale",
        "alpha_v",
        "alpha_a",
        "kappa_v",
        "kappa_a",
        "r_aniso",
        "v_ch2",
        "v_ch_ch",
        "delta_v_db",
        "delta_v_ether",
        "delta_ap_pc",
        "v_hc_lipid",
        "v_ts_added",
        "a_cell",
        "ap0",
        "apsat",
        "r",
        "v_ts_max",
        "v_ts_incorp",
        "theta",
        "ap_final",
        "ts_sat",
        "c",
        "h_eff",
    ]
    optional_columns = [column for column in ["pct_peg", "osmop", "osmop_sem", "osmop_bar", "osmop_sem_bar"] if column in result.columns]
    column_order = []
    for column in base_columns:
        column_order.append(column)
        if column == "fname":
            column_order.extend(optional_columns)
    return result[column_order].sort_values(
        ["temp", "lipid_guest", "frac_guest", "ts", "samp", "press", "pdir", "rep"]
    )
