#!/usr/bin/env python3
"""
rt_histograms.py

Save a combined retention-time histogram by diagnostic ion across all input files.
Produces only RT_distribution_all_files_<timestamp>.png in the chosen directory.
"""
from __future__ import annotations

import os
from datetime import datetime
from typing import Dict, Any

import pandas as pd
import matplotlib.pyplot as plt


def _label_ion(x: Any, mapping: Dict[float, str]) -> str:
    # try numeric lookup into mapping; fallback to numeric formatting/string
    try:
        fx = float(x)
        return mapping.get(fx, f"{fx:.4f}")
    except Exception:
        return str(x)


def plot_rt_histograms(ind_hits_l: pd.DataFrame, labels: Dict[float, str], out_dir_root: str) -> str:
    """Save the combined RT histogram and return its output directory."""
    out_dir = out_dir_root
    os.makedirs(out_dir, exist_ok=True)
    ts_file = datetime.now().strftime("%y-%m-%d_%H-%M-%S")

    # ---------------- Plot merged (all files) ----------------
    plt.figure(figsize=(10, 6))
    for ion, ion_sub in ind_hits_l.groupby("ion"):
        lbl = _label_ion(ion, labels)
        plt.hist(ion_sub["rt"], bins=50, alpha=0.5, label=lbl)
    plt.xlabel("Retention time (min)")
    plt.ylabel("Count of scans")
    plt.title("RT distributions by diagnostic ions of cyanopeptide (Merged across all files)")
    plt.legend()
    plt.tight_layout()

    out_fig_merged = os.path.join(out_dir, f"RT_distribution_all_files_{ts_file}.png")
    plt.savefig(out_fig_merged, dpi=300, bbox_inches="tight", facecolor="white")
    print(f" Saved merged figure: {os.path.abspath(out_fig_merged)}")
    plt.close()

    return out_dir
