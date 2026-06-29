import ROOT
import numpy as np
import matplotlib.pyplot as plt
import mplhep as hep
from tqdm.auto import tqdm

hep.style.use("CMS")
ROOT.gROOT.SetBatch(True)


MC_ROOT_PATH = "/eos/cms/store/group/phys_jetmet/lpaizano/Run3/2024/mc_nom/ttbar-powheg_tree.root"
DATA_ROOT_PATH = "/eos/cms/store/group/phys_jetmet/lpaizano/Run3/2024/data/singlemu_tree.root"
TREE_NAME = "Events"

PLOTS = [
    {
        "branch": "fj_1_tau21",
        "png_path": "fj1_tau21_data_vs_mc.png",
        "x_label": r"fj$_1$ $\tau_{21}$",
        "x_min": 0.0,
        "x_max": 1.0,
        "n_bins": 50,
    },
    {
        "branch": "fj_1_sj1_tau21",
        "png_path": "fj1_sj1_tau21_data_vs_mc.png",
        "x_label": r"fj$_1$ sj$_1$ $\tau_{21}$",
        "x_min": 0.0,
        "x_max": 1.0,
        "n_bins": 50,
    },
]


def branch_exists(tree, branch_name):
    return bool(tree.GetBranch(branch_name) or tree.GetLeaf(branch_name))


def load_branch_values(root_path, tree_name, branch_name, x_min=None, x_max=None):
    print(f"Reading {branch_name} from {root_path}")
    root_file = ROOT.TFile.Open(root_path)
    if not root_file or root_file.IsZombie():
        raise OSError(f"Could not open ROOT file: {root_path}")

    tree = root_file.Get(tree_name)
    if tree is None:
        raise KeyError(f"Tree '{tree_name}' not found in {root_path}")

    if not branch_exists(tree, branch_name):
        raise KeyError(f"Required branch '{branch_name}' not found in '{tree_name}'")

    values = []
    n_entries = tree.GetEntries()

    for i in tqdm(
        range(n_entries),
        total=n_entries,
        desc=f"Reading {branch_name}",
        unit="events",
        dynamic_ncols=True,
        ascii=True,
    ):
        tree.GetEntry(i)
        value = float(getattr(tree, branch_name))

        if not np.isfinite(value):
            continue
        if x_min is not None and value < x_min:
            continue
        if x_max is not None and value > x_max:
            continue

        values.append(value)

    root_file.Close()
    return np.asarray(values, dtype=np.float64)


def make_overlay_plot(mc_values, data_values, plot_cfg):
    bins = np.linspace(plot_cfg["x_min"], plot_cfg["x_max"], plot_cfg["n_bins"] + 1)

    fig, ax = plt.subplots(figsize=(12, 8))

    ax.hist(
        mc_values,
        bins=bins,
        histtype="step",
        linewidth=2,
        color="royalblue",
        label=f"MC simulation ({len(mc_values):,} events)",
    )
    ax.hist(
        data_values,
        bins=bins,
        histtype="step",
        linewidth=2,
        color="black",
        label=f"Data ({len(data_values):,} events)",
    )

    ax.set_xlabel(plot_cfg["x_label"])
    ax.set_ylabel("Events / bin")
    ax.set_xlim(plot_cfg["x_min"], plot_cfg["x_max"])
    ax.legend()
    ax.grid(alpha=0.2)

    hep.cms.label(data=True, com=13.6, ax=ax)

    plt.tight_layout()
    plt.savefig(plot_cfg["png_path"], dpi=200)
    plt.close(fig)
    print(f"Plot saved successfully: {plot_cfg['png_path']}")


def main():
    for plot_cfg in PLOTS:
        branch_name = plot_cfg["branch"]
        print(f"\nProcessing {branch_name}")

        mc_values = load_branch_values(
            MC_ROOT_PATH,
            TREE_NAME,
            branch_name,
            x_min=plot_cfg["x_min"],
            x_max=plot_cfg["x_max"],
        )
        data_values = load_branch_values(
            DATA_ROOT_PATH,
            TREE_NAME,
            branch_name,
            x_min=plot_cfg["x_min"],
            x_max=plot_cfg["x_max"],
        )

        if len(mc_values) == 0:
            raise ValueError(f"No valid MC entries found for {branch_name}")
        if len(data_values) == 0:
            raise ValueError(f"No valid data entries found for {branch_name}")

        make_overlay_plot(mc_values, data_values, plot_cfg)

    print("\nAll plots saved successfully!")


if __name__ == "__main__":
    main()

