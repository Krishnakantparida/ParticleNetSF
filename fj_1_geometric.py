import ROOT
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import mplhep as hep
from tqdm.auto import tqdm

hep.style.use("CMS")
ROOT.gROOT.SetBatch(True)


MC_ROOT_PATH = "/eos/cms/store/group/phys_jetmet/lpaizano/Run3/2024/mc_nom/ttbar-powheg_tree.root"
DATA_ROOT_PATH = "/eos/cms/store/group/phys_jetmet/lpaizano/Run3/2024/data/singlemu_tree.root"
TREE_NAME = "Events"

MUON_PT_MIN = 55.0
MUON_ETA_MAX = 2.4
MUON_MINIISO_MAX = 0.10
MET_MIN = 50.0
LEPTONIC_W_PT_MIN = 150.0
AK8_PT_MIN = 200.0
AK8_ETA_MAX = 2.4

POINT_SIZE = 8
POINT_ALPHA = 0.35

DATASETS = [
    {
        "label": "MC simulation",
        "root_path": MC_ROOT_PATH,
        "png_path": "fj1_eta_phi_geometry_mc_preselection.png",
        "cms_data": False,
    },
    {
        "label": "Data",
        "root_path": DATA_ROOT_PATH,
        "png_path": "fj1_eta_phi_geometry_data_preselection.png",
        "cms_data": True,
    },
]


def branch_exists(tree, branch_name):
    return bool(tree.GetBranch(branch_name) or tree.GetLeaf(branch_name))


def load_dataframe(root_path, tree_name):
    print(f"Reading ROOT branches into pandas dataframe from {root_path}")
    root_file = ROOT.TFile.Open(root_path)
    if not root_file or root_file.IsZombie():
        raise OSError(f"Could not open ROOT file: {root_path}")

    tree = root_file.Get(tree_name)
    if tree is None:
        raise KeyError(f"Tree '{tree_name}' not found in {root_path}")

    required_branches = [
        "passMu50Trig",
        "passmetfilters",
        "muon_pt",
        "muon_eta",
        "muon_miniIso",
        "met",
        "leptonicW_pt",
        "fj_1_is_qualified",
        "fj_1_pt",
        "fj_1_eta",
        "fj_1_phi",
        "fj_1_sj1_eta",
        "fj_1_sj1_phi",
        "fj_1_sj2_eta",
        "fj_1_sj2_phi",
    ]

    for branch_name in required_branches:
        if not branch_exists(tree, branch_name):
            raise KeyError(f"Required branch '{branch_name}' not found in '{tree_name}'")

    columns = {branch_name: [] for branch_name in required_branches}
    n_entries = tree.GetEntries()

    for i in tqdm(
        range(n_entries),
        total=n_entries,
        desc="Reading ROOT tree",
        unit="events",
        dynamic_ncols=True,
        ascii=True,
    ):
        tree.GetEntry(i)
        for branch_name in required_branches:
            columns[branch_name].append(getattr(tree, branch_name))

    root_file.Close()
    return pd.DataFrame(columns)


def apply_preselection(df):
    mask = (
        df["passMu50Trig"].astype(bool)
        & df["passmetfilters"].astype(bool)
        & np.isfinite(df["muon_pt"])
        & np.isfinite(df["muon_eta"])
        & np.isfinite(df["muon_miniIso"])
        & np.isfinite(df["met"])
        & np.isfinite(df["leptonicW_pt"])
        & np.isfinite(df["fj_1_pt"])
        & np.isfinite(df["fj_1_eta"])
        & np.isfinite(df["fj_1_phi"])
        & np.isfinite(df["fj_1_sj1_eta"])
        & np.isfinite(df["fj_1_sj1_phi"])
        & np.isfinite(df["fj_1_sj2_eta"])
        & np.isfinite(df["fj_1_sj2_phi"])
        & (df["muon_pt"] >= MUON_PT_MIN)
        & (np.abs(df["muon_eta"]) < MUON_ETA_MAX)
        & (df["muon_miniIso"] < MUON_MINIISO_MAX)
        & (df["met"] >= MET_MIN)
        & (df["leptonicW_pt"] >= LEPTONIC_W_PT_MIN)
        & df["fj_1_is_qualified"].astype(bool)
        & (df["fj_1_pt"] >= AK8_PT_MIN)
        & (np.abs(df["fj_1_eta"]) < AK8_ETA_MAX)
    )

    selected = df.loc[mask].copy()
    print(f"Selected {len(selected):,} / {len(df):,} events after preselection")
    return selected


def make_plot(df, dataset_cfg):
    fig, ax = plt.subplots(figsize=(12, 10))

    ax.scatter(
        df["fj_1_eta"],
        df["fj_1_phi"],
        s=POINT_SIZE,
        alpha=POINT_ALPHA,
        color="orange",
        label=r"fj$_1$",
        edgecolors="none",
    )
    ax.scatter(
        df["fj_1_sj1_eta"],
        df["fj_1_sj1_phi"],
        s=POINT_SIZE,
        alpha=POINT_ALPHA,
        color="green",
        label=r"fj$_1$ sj$_1$",
        edgecolors="none",
    )
    ax.scatter(
        df["fj_1_sj2_eta"],
        df["fj_1_sj2_phi"],
        s=POINT_SIZE,
        alpha=POINT_ALPHA,
        color="red",
        label=r"fj$_1$ sj$_2$",
        edgecolors="none",
    )

    ax.set_xlabel(r"$\eta$")
    ax.set_ylabel(r"$\phi$")
    ax.set_title(
        f"{dataset_cfg['label']}: fj_1 and subjet geometry after preselection"
    )
    ax.set_xlim(-2.8, 2.8)
    ax.set_ylim(-3.3, 3.3)
    ax.legend()
    ax.grid(alpha=0.2)

    hep.cms.label(data=dataset_cfg["cms_data"], com=13.6, ax=ax)

    plt.tight_layout()
    plt.savefig(dataset_cfg["png_path"], dpi=200)
    plt.close(fig)
    print(f"Plot saved successfully: {dataset_cfg['png_path']}")


def main():
    for dataset_cfg in DATASETS:
        print(f"\nProcessing {dataset_cfg['label']}")
        df = load_dataframe(dataset_cfg["root_path"], TREE_NAME)
        df = apply_preselection(df)

        if len(df) == 0:
            raise ValueError(f"No events survive the preselection in {dataset_cfg['root_path']}")

        make_plot(df, dataset_cfg)

    print("\nAll plots saved successfully!")


if __name__ == "__main__":
    main()

