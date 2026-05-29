from __future__ import annotations

from pathlib import Path

import yaml

from supp_table_utils import format_docx_number, format_machine_sci


PARAMETER_ORDER = [
    "r_aniso",
    "kappa_v",
    "ap0_pe",
    "alpha_a",
    "apsat_pe",
    "v_hc_dope_base",
    "delta_v_ether",
    "alpha_v",
    "ts_molar_volume",
    "v_ch2",
    "v_ch_ch",
    "delta_ap_pc",
]

PARAMETER_LABELS = {
    "r_aniso": "$$R_{\\mathrm{aniso}}$$",
    "kappa_v": "$$\\kappa_V$$",
    "ap0_pe": "$$a_{p,0}^{\\mathrm{PE}}$$",
    "alpha_a": "$$\\alpha_A$$",
    "apsat_pe": "$$a_{p,\\mathrm{sat}}^{\\mathrm{PE}}$$",
    "v_hc_dope_base": "$$V_{\\mathrm{HC}}^{\\mathrm{DOPE}}$$",
    "delta_v_ether": "$$\\Delta V_{\\mathrm{ether}}$$",
    "alpha_v": "$$\\alpha_V$$",
    "ts_molar_volume": "$$V_{\\mathrm{TS}}$$",
    "v_ch2": "$$V_{\\mathrm{CH_2}}$$",
    "v_ch_ch": "$$V_{\\mathrm{CH{=}CH}}$$",
    "delta_ap_pc": "$$\\Delta a_p^{\\mathrm{PC}}$$",
}

PARAMETER_UNITS = {
    "r_aniso": "",
    "kappa_v": "$$\\mathrm{bar}^{-1}$$",
    "ap0_pe": "$$\\mathrm{\\AA}^2$$",
    "alpha_a": "$$\\mathrm{K}^{-1}$$",
    "apsat_pe": "$$\\mathrm{\\AA}^2$$",
    "v_hc_dope_base": "$$\\mathrm{\\AA}^3$$",
    "delta_v_ether": "$$\\mathrm{\\AA}^3$$",
    "alpha_v": "$$\\mathrm{K}^{-1}$$",
    "ts_molar_volume": "$$\\mathrm{\\AA}^3$$",
    "v_ch2": "$$\\mathrm{\\AA}^3$$",
    "v_ch_ch": "$$\\mathrm{\\AA}^3$$",
    "delta_ap_pc": "$$\\mathrm{\\AA}^2$$",
}

SECTION_SPECS = [
    {
        "label": "(A)",
        "metric": "c",
        "subset": "pure_75C",
        "title": "$$-c_0$$ of unhosted samples at $$75^\\circ\\mathrm{C}$$",
        "delta_units": "$$\\mathrm{\\AA}^{-1}$$",
    },
    {
        "label": "(B)",
        "metric": "c",
        "subset": "hosted_35C",
        "title": "$$-c_0$$ of guest lipids at $$35^\\circ\\mathrm{C}$$",
        "delta_units": "$$\\mathrm{\\AA}^{-1}$$",
    },
    {
        "label": "(C)",
        "metric": "h_eff",
        "subset": "pure_75C",
        "title": "$$h_{\\mathrm{eff}}$$ of unhosted samples at $$75^\\circ\\mathrm{C}$$",
        "delta_units": "$$\\mathrm{\\AA}$$",
    },
]


def load_sensitivity_config(path: str) -> dict:
    with open(path, "r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def param_rank(parameter: str) -> int:
    try:
        return PARAMETER_ORDER.index(parameter)
    except ValueError:
        return len(PARAMETER_ORDER) + 1


def format_bound(value: float) -> str:
    return format_docx_number(float(value), sig_figs=3)


def format_machine_bound(value: float) -> str:
    return format_machine_sci(float(value), default_sig_figs=6)


def latex_pair(parameter_a: str, parameter_b: str) -> str:
    return f"{PARAMETER_LABELS[parameter_a]} + {PARAMETER_LABELS[parameter_b]}"


def ensure_parent(path: str) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
