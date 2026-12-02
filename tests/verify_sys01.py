from pathlib import Path
import pandas as pd

def main():
    p = Path("results/biosignal_lag_alignment.csv")
    assert p.exists(), "Run scripts/run_sys01_alignment.py first."
    df = pd.read_csv(p)
    loc_piv = df.pivot(index="channel_noise", columns="method", values="local_signal_r2")
    assert (loc_piv["Lag_Aligned_Drift_Sub"] > loc_piv["Raw_Channels"]).all(), "Expected Lag_Aligned_Drift_Sub > Raw_Channels on local_signal_r2."
    assert loc_piv.loc[0.10, "Lag_Aligned_Drift_Sub"] > loc_piv.loc[1.00, "Lag_Aligned_Drift_Sub"], "Expected higher recovery at low noise vs high noise."
    leak_piv = df.pivot(index="channel_noise", columns="method", values="common_drift_leak_r2")
    assert (leak_piv["Lag_Aligned_Drift_Sub"] < leak_piv["Raw_Channels"]).all(), "Expected lower drift leakage than Raw_Channels."
    print("ALL SYS-01 VERIFICATION GATES PASSED.")

if __name__ == "__main__":
    main()
