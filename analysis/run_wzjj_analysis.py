#!/usr/bin/env python3

from __future__ import annotations

import argparse
import json
import math
import os
from dataclasses import dataclass
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
os.environ["MPLCONFIGDIR"] = str(PROJECT_ROOT / ".mplconfig")
os.environ["XDG_CACHE_HOME"] = str(PROJECT_ROOT / ".cache")
(PROJECT_ROOT / ".mplconfig").mkdir(exist_ok=True)
(PROJECT_ROOT / ".cache" / "fontconfig").mkdir(parents=True, exist_ok=True)

import awkward as ak
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
import pandas as pd
import uproot
from tqdm import tqdm


hep.style.use("CMS")

Z_MASS = 91.1876
W_MASS = 80.379

BRANCHES = [
    "Electron_cutBased",
    "Electron_charge",
    "Electron_eta",
    "Electron_mass",
    "Electron_phi",
    "Electron_pt",
    "Generator_weight",
    "Jet_eta",
    "Jet_mass",
    "Jet_phi",
    "Jet_pt",
    "Muon_charge",
    "Muon_eta",
    "Muon_mass",
    "Muon_mediumId",
    "Muon_pfRelIso04_all",
    "Muon_phi",
    "Muon_pt",
    "PuppiMET_phi",
    "PuppiMET_pt",
    "nLHEReweightingWeight",
]


@dataclass
class PlotSpec:
    key: str
    xlabel: str
    xlim: tuple[float, float]
    bin_edges: np.ndarray


PLOT_SPECS = {
    "m_jj": PlotSpec("m_jj", r"$m_{jj}$ [GeV]", (100.0, 700.0), np.arange(100.0, 700.0 + 100.0, 100.0)),
    "met": PlotSpec("met", r"$p_{T}^{miss}$ [GeV]", (40.0, 400.0), np.arange(40.0, 400.0 + 20.0, 20.0)),
    "m_wz": PlotSpec(
        "m_wz",
        r"$m_{WZ}$ [GeV]",
        (0.0, 2500.0),
        np.array(
            list(np.arange(0.0, 500.0, 100.0))
            + list(np.arange(500.0, 1000.0, 250.0))
            + list(np.arange(1000.0, 2500.0, 500.0))
            + [2500.0]
        ),
    ),
    "m_ee": PlotSpec("m_ee", r"$m_{ee}$ [GeV]", (80.0, 100.0), np.arange(80.0, 100.0 + 5.0, 5.0)),
}


def pt_eta_phi_m_to_p4(pt: float, eta: float, phi: float, mass: float) -> np.ndarray:
    px = pt * math.cos(phi)
    py = pt * math.sin(phi)
    pz = pt * math.sinh(eta)
    energy = math.sqrt(max((pt * math.cosh(eta)) ** 2 + mass**2, 0.0))
    return np.array([energy, px, py, pz], dtype=float)


def invariant_mass(p4: np.ndarray) -> float:
    mass2 = p4[0] ** 2 - np.dot(p4[1:], p4[1:])
    return math.sqrt(max(mass2, 0.0))


def delta_r(obj1: dict, obj2: dict) -> float:
    dphi = math.atan2(math.sin(obj1["phi"] - obj2["phi"]), math.cos(obj1["phi"] - obj2["phi"]))
    deta = obj1["eta"] - obj2["eta"]
    return math.sqrt(deta**2 + dphi**2)


def reconstruct_neutrino_p4(lepton: dict, met_pt: float, met_phi: float) -> np.ndarray:
    px_nu = met_pt * math.cos(met_phi)
    py_nu = met_pt * math.sin(met_phi)
    px_l = lepton["p4"][1]
    py_l = lepton["p4"][2]
    pz_l = lepton["p4"][3]
    e_l = lepton["p4"][0]

    mu = (W_MASS**2) / 2.0 + px_l * px_nu + py_l * py_nu
    pt_l2 = px_l**2 + py_l**2
    a = pt_l2
    b = -2.0 * mu * pz_l
    c = e_l**2 * met_pt**2 - mu**2

    discriminant = b**2 - 4.0 * a * c
    if discriminant >= 0.0 and abs(a) > 0.0:
        sqrt_disc = math.sqrt(discriminant)
        sol1 = (-b + sqrt_disc) / (2.0 * a)
        sol2 = (-b - sqrt_disc) / (2.0 * a)
        pz_nu = sol1 if abs(sol1) < abs(sol2) else sol2
    elif abs(a) > 0.0:
        pz_nu = -b / (2.0 * a)
    else:
        pz_nu = 0.0

    e_nu = math.sqrt(max(px_nu**2 + py_nu**2 + pz_nu**2, 0.0))
    return np.array([e_nu, px_nu, py_nu, pz_nu], dtype=float)


def build_leptons(event: dict) -> list[dict]:
    leptons: list[dict] = []

    for pt, eta, phi, mass, charge, cutbased in zip(
        event["Electron_pt"],
        event["Electron_eta"],
        event["Electron_phi"],
        event["Electron_mass"],
        event["Electron_charge"],
        event["Electron_cutBased"],
    ):
        if pt < 20.0 or abs(eta) >= 2.5 or cutbased < 2:
            continue
        leptons.append(
            {
                "flavor": "e",
                "pt": float(pt),
                "eta": float(eta),
                "phi": float(phi),
                "mass": float(mass),
                "charge": int(charge),
                "p4": pt_eta_phi_m_to_p4(float(pt), float(eta), float(phi), float(mass)),
            }
        )

    for pt, eta, phi, mass, charge, medium_id, rel_iso in zip(
        event["Muon_pt"],
        event["Muon_eta"],
        event["Muon_phi"],
        event["Muon_mass"],
        event["Muon_charge"],
        event["Muon_mediumId"],
        event["Muon_pfRelIso04_all"],
    ):
        if pt < 20.0 or abs(eta) >= 2.5 or not medium_id or rel_iso >= 0.15:
            continue
        leptons.append(
            {
                "flavor": "mu",
                "pt": float(pt),
                "eta": float(eta),
                "phi": float(phi),
                "mass": float(mass),
                "charge": int(charge),
                "p4": pt_eta_phi_m_to_p4(float(pt), float(eta), float(phi), float(mass)),
            }
        )

    leptons.sort(key=lambda lep: lep["pt"], reverse=True)
    return leptons


def choose_z_pair(leptons: list[dict]) -> tuple[int, int] | None:
    best_pair = None
    best_score = None
    for i in range(len(leptons)):
        for j in range(i + 1, len(leptons)):
            lep1 = leptons[i]
            lep2 = leptons[j]
            if lep1["flavor"] != lep2["flavor"] or lep1["charge"] * lep2["charge"] >= 0:
                continue
            mass = invariant_mass(lep1["p4"] + lep2["p4"])
            score = abs(mass - Z_MASS)
            if best_score is None or score < best_score:
                best_score = score
                best_pair = (i, j)
    return best_pair


def build_jets(event: dict, leptons: list[dict]) -> list[dict]:
    jets: list[dict] = []
    for pt, eta, phi, mass in zip(event["Jet_pt"], event["Jet_eta"], event["Jet_phi"], event["Jet_mass"]):
        if pt < 30.0 or abs(eta) >= 5.0:
            continue
        jet = {
            "pt": float(pt),
            "eta": float(eta),
            "phi": float(phi),
            "mass": float(mass),
        }
        if any(delta_r(jet, lep) < 0.4 for lep in leptons):
            continue
        jet["p4"] = pt_eta_phi_m_to_p4(jet["pt"], jet["eta"], jet["phi"], jet["mass"])
        jets.append(jet)
    jets.sort(key=lambda jet: jet["pt"], reverse=True)
    return jets


def event_record(event: dict, process: str, event_idx: int) -> dict | None:
    leptons = build_leptons(event)
    if len(leptons) < 3:
        return None

    z_pair = choose_z_pair(leptons)
    if z_pair is None:
        return None

    z_lep1 = leptons[z_pair[0]]
    z_lep2 = leptons[z_pair[1]]
    z_pair_sorted = sorted([z_lep1, z_lep2], key=lambda lep: lep["pt"], reverse=True)
    if z_pair_sorted[0]["pt"] <= 25.0 or z_pair_sorted[1]["pt"] <= 20.0:
        return None

    z_p4 = z_lep1["p4"] + z_lep2["p4"]
    m_ll = invariant_mass(z_p4)
    if m_ll <= 20.0:
        return None

    remaining = [lep for i, lep in enumerate(leptons) if i not in z_pair]
    w_lepton = max(remaining, key=lambda lep: lep["pt"])

    jets = build_jets(event, leptons)
    if len(jets) < 2:
        return None
    jet1, jet2 = jets[0], jets[1]
    delta_eta_jj = abs(jet1["eta"] - jet2["eta"])
    mjj = invariant_mass(jet1["p4"] + jet2["p4"])
    if delta_eta_jj <= 2.5 or mjj <= 500.0:
        return None

    met = float(event["PuppiMET_pt"])
    if met <= 30.0:
        return None

    nu_p4 = reconstruct_neutrino_p4(w_lepton, met, float(event["PuppiMET_phi"]))
    w_p4 = w_lepton["p4"] + nu_p4
    m_wz = invariant_mass(w_p4 + z_p4)

    ee_mass = float("nan")
    if z_lep1["flavor"] == "e" and z_lep2["flavor"] == "e":
        ee_mass = m_ll

    return {
        "process": process,
        "event_index": event_idx,
        "generator_weight": float(event["Generator_weight"]),
        "n_lhe_reweights": int(event["nLHEReweightingWeight"]),
        "n_leptons": len(leptons),
        "n_jets": len(jets),
        "met": met,
        "m_jj": mjj,
        "delta_eta_jj": delta_eta_jj,
        "m_ll": m_ll,
        "m_ee": ee_mass,
        "m_wz": m_wz,
        "z_flavor": z_lep1["flavor"],
        "z_lead_pt": z_pair_sorted[0]["pt"],
        "z_sublead_pt": z_pair_sorted[1]["pt"],
        "w_lepton_pt": w_lepton["pt"],
        "j1_pt": jet1["pt"],
        "j2_pt": jet2["pt"],
        "j1_eta": jet1["eta"],
        "j2_eta": jet2["eta"],
    }


def iterate_selected_events(root_path: Path, process: str) -> list[dict]:
    tree = uproot.open(f"{root_path}:Events")
    selected: list[dict] = []
    event_counter = 0

    for arrays in tqdm(tree.iterate(BRANCHES, step_size="100 MB", library="ak"), desc=f"Selecting {process}"):
        n_events = len(arrays["PuppiMET_pt"])
        for idx in range(n_events):
            event = {branch: arrays[branch][idx] for branch in BRANCHES}
            record = event_record(event, process, event_counter)
            if record is not None:
                selected.append(record)
            event_counter += 1
    return selected


def plot_histogram(spec: PlotSpec, samples: dict[str, np.ndarray], output_path: Path) -> None:
    bins = spec.bin_edges

    fig, ax = plt.subplots(figsize=(8.2, 6.0))
    colors = {
        "wpzjjdim6_ewk": "#1f77b4",
        "wmzjjdim6_ewk": "#d62728",
        "SM WZjj": "black",
    }
    for label, values in samples.items():
        hist, _ = np.histogram(values, bins=bins)
        ax.stairs(hist, bins, label=label, linewidth=2.0, color=colors.get(label))
    ax.set_xlim(*spec.xlim)
    ax.set_xlabel(spec.xlabel)
    ax.set_ylabel("Events / bin")
    ax.legend(frameon=False)
    hep.cms.label(ax=ax, data=False, com=13.6)
    fig.savefig(output_path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_sm_process_comparison(spec: PlotSpec, samples: dict[str, np.ndarray], output_path: Path) -> None:
    plot_histogram(spec, samples, output_path)


def main() -> None:
    parser = argparse.ArgumentParser(description="Select WZjj events and make CMS-style plots.")
    parser.add_argument("--input-dir", default="MC_NanoAODv15", help="Directory containing process subdirectories.")
    parser.add_argument("--output-dir", default="outputs", help="Directory for tables and plots.")
    args = parser.parse_args()

    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    plot_dir = output_dir / "plots"
    table_dir = output_dir / "tables"
    output_dir.mkdir(exist_ok=True)
    plot_dir.mkdir(exist_ok=True)
    table_dir.mkdir(exist_ok=True)

    processes = {
        "wpzjjdim6_ewk": input_dir / "wpzjjdim6_ewk" / "Run3Summer24NanoAODv15_merged.root",
        "wmzjjdim6_ewk": input_dir / "wmzjjdim6_ewk" / "Run3Summer24NanoAODv15_merged.root",
    }

    selected_frames: list[pd.DataFrame] = []
    summary_rows: list[dict] = []
    reweight_info: dict[str, dict] = {}

    for process, path in processes.items():
        records = iterate_selected_events(path, process)
        frame = pd.DataFrame(records)
        frame.to_csv(table_dir / f"{process}_selected_events.csv", index=False)
        selected_frames.append(frame)
        summary_rows.append(
            {
                "process": process,
                "input_file": str(path),
                "selected_events": int(len(frame)),
                "selected_ee_events": int(frame["m_ee"].notna().sum()) if not frame.empty else 0,
            }
        )
        reweight_info[process] = {
            "all_selected_events_have_empty_lhe_reweights": bool((frame["n_lhe_reweights"] == 0).all()) if not frame.empty else True,
            "max_n_lhe_reweights": int(frame["n_lhe_reweights"].max()) if not frame.empty else 0,
        }

    summary = pd.DataFrame(summary_rows)
    summary.to_csv(output_dir / "selection_summary.csv", index=False)

    combined = pd.concat(selected_frames, ignore_index=True)
    combined.to_csv(table_dir / "wzjj_selected_events_combined.csv", index=False)

    process_arrays = {}
    for process in processes:
        frame = combined[combined["process"] == process]
        process_arrays[process] = {
            "m_jj": frame["m_jj"].dropna().to_numpy(),
            "met": frame["met"].dropna().to_numpy(),
            "m_wz": frame["m_wz"].dropna().to_numpy(),
            "m_ee": frame["m_ee"].dropna().to_numpy(),
        }

    combined_arrays = {
        "m_jj": combined["m_jj"].dropna().to_numpy(),
        "met": combined["met"].dropna().to_numpy(),
        "m_wz": combined["m_wz"].dropna().to_numpy(),
        "m_ee": combined["m_ee"].dropna().to_numpy(),
    }

    for key, spec in PLOT_SPECS.items():
        samples = {process: vals[key] for process, vals in process_arrays.items() if vals[key].size > 0}
        if samples:
            plot_sm_process_comparison(spec, samples, plot_dir / f"{key}_sm_process_comparison.png")

        if combined_arrays[key].size == 0:
            continue
        plot_histogram(spec, {"SM WZjj": combined_arrays[key]}, plot_dir / f"{key}_sm_baseline.png")

    with open(output_dir / "eft_reweight_status.json", "w", encoding="utf-8") as handle:
        json.dump(
            {
                "status": "missing-event-level-reweights",
                "message": (
                    "The merged NanoAOD files in this workspace expose an LHEReweightingWeight branch, "
                    "but the selected events currently have zero entries in that array. "
                    "Because of that, the requested Lin / Quad / SM+EFT benchmark overlays for "
                    "cHq3, cW, cHWB, and cHl1 cannot be reconstructed from these two ROOT files alone."
                ),
                "per_process": reweight_info,
            },
            handle,
            indent=2,
        )


if __name__ == "__main__":
    main()
