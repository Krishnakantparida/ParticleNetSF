import os

import ROOT
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import mplhep as hep
from matplotlib.colors import LogNorm
from tqdm.auto import tqdm

hep.style.use("CMS")
ROOT.gROOT.SetBatch(True)


ROOT_PATH = "/eos/cms/store/group/phys_jetmet/lpaizano/Run3/2024/mc_nom/ttbar-powheg_tree.root"
TREE_NAME = "Events"
CSV_PATH = "fj1_ratio_histograms.csv"

PT_RATIO_PNG = "fj1_ptsd_over_pt_hist.png"
MASS_RATIO_PNG = "fj1_sdmass_over_rawmass_hist.png"
RATIO2D_PNG = "fj1_massratio_vs_ptratio_hist2d.png"

N_BINS_1D = 60
N_BINS_2D = 60
PT_RATIO_MIN = 0.0
PT_RATIO_MAX = 1.2
MASS_RATIO_MIN = 0.0
MASS_RATIO_MAX = 1.2


def branch_exists(tree, branch_name):
    return bool(tree.GetBranch(branch_name) or tree.GetLeaf(branch_name))


def build_subjet_p4(tree, subjet_prefix):
    pt_branch = f"{subjet_prefix}_pt"
    eta_branch = f"{subjet_prefix}_eta"
    phi_branch = f"{subjet_prefix}_phi"
    mass_branch = f"{subjet_prefix}_rawmass"

    for branch_name in (pt_branch, eta_branch, phi_branch, mass_branch):
        if not branch_exists(tree, branch_name):
            raise KeyError(f"Required branch '{branch_name}' not found in '{TREE_NAME}'")

    subjet_p4 = ROOT.TLorentzVector()
    subjet_p4.SetPtEtaPhiM(
        float(getattr(tree, pt_branch)),
        float(getattr(tree, eta_branch)),
        float(getattr(tree, phi_branch)),
        float(getattr(tree, mass_branch)),
    )
    return subjet_p4


def get_groomed_fatjet_pt(tree):
    sj1_p4 = build_subjet_p4(tree, "fj_1_sj1")
    sj2_p4 = build_subjet_p4(tree, "fj_1_sj2")
    groomed_fatjet_p4 = sj1_p4 + sj2_p4
    return groomed_fatjet_p4.Pt()

def apply_event_selection(df):
    return df[
        np.isfinite(df["fj_1_pt"])
        & np.isfinite(df["fj_1_pt_SD"])
        & np.isfinite(df["fj_1_rawmass"])
        & np.isfinite(df["fj_1_sdmass"])
        & np.isfinite(df["fj_1_pt_ratio"])
        & np.isfinite(df["fj_1_mass_ratio"])
        & (df["fj_1_pt"] > 0.0)
        & (df["fj_1_pt_SD"] > 0.0)
        & (df["fj_1_rawmass"] > 0.0)
        & (df["fj_1_sdmass"] > 0.0)
        & (df["fj_1_pt_ratio"] > 0.0)
        & (df["fj_1_mass_ratio"] > 0.0)
    ].copy()

def load_dataframe():
    if os.path.exists(CSV_PATH):
        print(f"Loading from CSV: {CSV_PATH}")
        return apply_event_selection(pd.read_csv(CSV_PATH))

    print(f"Reading ROOT file: {ROOT_PATH}")
    root_file = ROOT.TFile.Open(ROOT_PATH)
    if not root_file or root_file.IsZombie():
        raise OSError(f"Could not open ROOT file: {ROOT_PATH}")

    tree = root_file.Get(TREE_NAME)
    if tree is None:
        raise KeyError(f"Tree '{TREE_NAME}' not found in {ROOT_PATH}")

    required_branches = [
        "fj_1_pt",
        "fj_1_rawmass",
        "fj_1_sdmass",
        "fj_1_sj1_pt",
        "fj_1_sj1_eta",
        "fj_1_sj1_phi",
        "fj_1_sj1_rawmass",
        "fj_1_sj2_pt",
        "fj_1_sj2_eta",
        "fj_1_sj2_phi",
        "fj_1_sj2_rawmass",
    ]

    for branch_name in required_branches:
        if not branch_exists(tree, branch_name):
            raise KeyError(f"Required branch '{branch_name}' not found in '{TREE_NAME}'")

    n_entries = tree.GetEntries()
    rows = []

    for i in tqdm(
        range(n_entries),
        total=n_entries,
        desc="Reading ROOT tree",
        unit="events",
        dynamic_ncols=True,
        ascii=True,
    ):
        tree.GetEntry(i)

        fj1_pt = float(getattr(tree, "fj_1_pt"))
        fj1_pt_sd = get_groomed_fatjet_pt(tree)
        fj1_rawmass = float(getattr(tree, "fj_1_rawmass"))
        fj1_sdmass = float(getattr(tree, "fj_1_sdmass"))

        if (
            np.isfinite(fj1_pt)
            and np.isfinite(fj1_pt_sd)
            and np.isfinite(fj1_rawmass)
            and np.isfinite(fj1_sdmass)
            and fj1_pt > 0.0
            and fj1_pt_sd > 0.0
            and fj1_rawmass > 0.0
            and fj1_sdmass > 0.0
        ):
            pt_ratio = fj1_pt_sd / fj1_pt
            mass_ratio = fj1_sdmass / fj1_rawmass

            if (
                np.isfinite(pt_ratio)
                and np.isfinite(mass_ratio)
                and pt_ratio > 0.0
                and mass_ratio > 0.0
            ):
                rows.append(
                    {
                        "fj_1_pt": fj1_pt,
                        "fj_1_pt_SD": fj1_pt_sd,
                        "fj_1_rawmass": fj1_rawmass,
                        "fj_1_sdmass": fj1_sdmass,
                        "fj_1_pt_ratio": pt_ratio,
                        "fj_1_mass_ratio": mass_ratio,
                    }
                )

    root_file.Close()

    df = pd.DataFrame(rows)
    df = apply_event_selection(df)
    #df.to_csv(CSV_PATH, index=False)
    #print(f"Saved CSV: {CSV_PATH}")
    print("Not saving the dataframe to CSV due to space constraints...")
    return df


def make_pt_ratio_hist(df):
    values = df["fj_1_pt_ratio"].to_numpy()
    bins = np.linspace(PT_RATIO_MIN, PT_RATIO_MAX, N_BINS_1D + 1)

    fig, ax = plt.subplots(figsize=(12, 8))
    ax.hist(values, bins=bins, histtype="stepfilled", color="steelblue", alpha=0.8)
    ax.set_xlabel(r"fj$_1$ $p_T^{SD}$ / fj$_1$ $p_T$")
    ax.set_ylabel("Events / bin")
    ax.set_xlim(PT_RATIO_MIN, PT_RATIO_MAX)
    ax.grid(alpha=0.2)
    hep.cms.label(data=False, com=13.6, ax=ax)
    plt.tight_layout()
    plt.savefig(PT_RATIO_PNG, dpi=200)
    plt.close(fig)
    print(f"Plot saved successfully: {PT_RATIO_PNG}")


def make_mass_ratio_hist(df):
    values = df["fj_1_mass_ratio"].to_numpy()
    bins = np.linspace(MASS_RATIO_MIN, MASS_RATIO_MAX, N_BINS_1D + 1)

    fig, ax = plt.subplots(figsize=(12, 8))
    ax.hist(values, bins=bins, histtype="stepfilled", color="darkorange", alpha=0.8)
    ax.set_xlabel(r"fj$_1$ SD mass / fj$_1$ raw mass")
    ax.set_ylabel("Events / bin")
    ax.set_xlim(MASS_RATIO_MIN, MASS_RATIO_MAX)
    ax.grid(alpha=0.2)
    hep.cms.label(data=False, com=13.6, ax=ax)
    plt.tight_layout()
    plt.savefig(MASS_RATIO_PNG, dpi=200)
    plt.close(fig)
    print(f"Plot saved successfully: {MASS_RATIO_PNG}")


def make_ratio2d_hist(df):
    x_vals = df["fj_1_pt_ratio"].to_numpy()
    y_vals = df["fj_1_mass_ratio"].to_numpy()

    xbins = np.linspace(PT_RATIO_MIN, PT_RATIO_MAX, N_BINS_2D + 1)
    ybins = np.linspace(MASS_RATIO_MIN, MASS_RATIO_MAX, N_BINS_2D + 1)
    hist, xedges, yedges = np.histogram2d(x_vals, y_vals, bins=[xbins, ybins])

    fig, ax = plt.subplots(figsize=(12, 10))
    mesh = ax.pcolormesh(
        xedges,
        yedges,
        hist.T,
        cmap="viridis",
        norm=LogNorm(vmin=1, vmax=max(1, hist.max())),
        shading="auto",
    )
    plt.colorbar(mesh, ax=ax, label="Events / bin")

    ax.set_xlabel(r"fj$_1$ $p_T^{SD}$ / fj$_1$ $p_T$")
    ax.set_ylabel(r"fj$_1$ SD mass / fj$_1$ raw mass")
    ax.set_xlim(PT_RATIO_MIN, PT_RATIO_MAX)
    ax.set_ylim(MASS_RATIO_MIN, MASS_RATIO_MAX)
    ax.grid(alpha=0.2)
    hep.cms.label(data=False, com=13.6, ax=ax)
    plt.tight_layout()
    plt.savefig(RATIO2D_PNG, dpi=200)
    plt.close(fig)
    print(f"Plot saved successfully: {RATIO2D_PNG}")


def main():
    print("Fetching ROOT file")
    df = load_dataframe()
    make_pt_ratio_hist(df)
    make_mass_ratio_hist(df)
    make_ratio2d_hist(df)
    print("All plots saved successfully!")


if __name__ == "__main__":
    main()

