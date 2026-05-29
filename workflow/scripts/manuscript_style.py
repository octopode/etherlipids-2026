from __future__ import annotations

from dataclasses import dataclass


BACKBONE_COLORS = {
    "DAG": "#F9C53F",
    "APG": "#4DBEB5",
    "AEG": "#F39C12",
    "DEG": "#FF5757",
}

CATEGORY_ORDER = [
    "SOPx-DAG",
    "SOPx-APG",
    "POPx-DAG",
    "POPx-AEG",
    "POPx-DEG",
]


@dataclass(frozen=True)
class PlotIdentity:
    category: str
    backbone: str
    headgroup: str
    chain_group: str


def parse_identity(lipid_guest: str) -> PlotIdentity:
    prefix, backbone = lipid_guest.split("-")
    chain_group = "SOPx" if prefix.startswith("SO") else "POPx"
    headgroup = "PC" if prefix.endswith("PC") else "PE"
    category = f"{chain_group}-{backbone}"
    return PlotIdentity(category=category, backbone=backbone, headgroup=headgroup, chain_group=chain_group)
