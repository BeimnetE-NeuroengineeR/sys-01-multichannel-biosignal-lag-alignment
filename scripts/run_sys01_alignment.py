import shutil, subprocess
from pathlib import Path
import matplotlib.pyplot as plt, pandas as pd

RESULTS_DIR, FIGURES_DIR = Path("results"), Path("figures")
JULIA_SRC = Path("src/biosignal_lag_alignment.jl")

def main() -> None:
    RESULTS_DIR.mkdir(exist_ok=True); FIGURES_DIR.mkdir(exist_ok=True)
    out_csv = RESULTS_DIR / "biosignal_lag_alignment.csv"
    assert shutil.which("julia") and JULIA_SRC.exists(), "Julia runtime and src/biosignal_lag_alignment.jl required."
    subprocess.run(["julia", str(JULIA_SRC), str(out_csv)], check=True)
    df = pd.read_csv(out_csv)

    plt.rcParams.update({"font.family": "sans-serif", "font.size": 10})
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.3), dpi=300)
    palette = {"Raw_Channels": "#6C757D", "Instant_Common_Sub": "#E76F51", "Lag_Aligned_Drift_Sub": "#2A9D8F"}
    for m, grp in df.groupby("method"):
        grp = grp.sort_values("channel_noise")
        axes[0].plot(grp["channel_noise"], grp["local_signal_r2"], marker="o", linewidth=2.0, label=m, color=palette.get(m))
        axes[1].plot(grp["channel_noise"], grp["common_drift_leak_r2"], marker="s", linewidth=2.0, label=m, color=palette.get(m))
    axes[0].set_title("A. Local Biosignal Recovery R2", fontweight="bold", loc="left")
    axes[0].set_xlabel("Channel Noise Std"); axes[0].set_ylabel("R2 with True Local Signal")
    axes[0].grid(True, linestyle=":", alpha=0.5)
    axes[1].set_title("B. Common Drift Leakage R2", fontweight="bold", loc="left")
    axes[1].set_xlabel("Channel Noise Std"); axes[1].set_ylabel("R2 with Common Drift")
    axes[1].grid(True, linestyle=":", alpha=0.5)
    axes[1].legend(frameon=False, fontsize=8.5)
    plt.tight_layout()
    fig.savefig(FIGURES_DIR / "sys01_lag_alignment.png", bbox_inches="tight")
    print("Completed sys-01 multi-channel biosignal lag alignment benchmark.")

if __name__ == "__main__":
    main()
