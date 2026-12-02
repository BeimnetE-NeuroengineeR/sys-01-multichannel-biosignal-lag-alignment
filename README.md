# sys-01-multichannel-biosignal-lag-alignment

## Executive Summary

This benchmark evaluates multi-channel physiological signal separation under shared slow drift, propagated oscillations with channel-specific lags (`-1.5 s` to `+1.5 s`), and additive channel noise (`channel_noise` in `0.10, 0.35, 0.65, 1.00`) across four random seeds (`10, 20, 30, 40`) in Julia (`src/biosignal_lag_alignment.jl`) and Python (`scripts/run_sys01_alignment.py`).

`Lag_Aligned_Drift_Sub` improves local biosignal recovery (`local_signal_r2 = 0.5302` at `channel_noise = 0.10` vs. `0.5226` for `Instant_Common_Sub` and `0.3592` for `Raw_Channels`) and reduces common drift leakage from `0.4020` to `0.0024`. Because the ensemble mean mixes zero-lag drift with lag-shifted propagated components, `lag_rmse_sec` stays near `0.98–1.03 s`, and at higher noise (`0.65` and `1.00`) `Lag_Aligned_Drift_Sub` converges with `Instant_Common_Sub` (`0.3975` and `0.2995` local `R2`, with drift leakage `0.0015` and `0.0011` vs. `0.3348` and `0.2720` for `Raw_Channels`).

## Method & Verification

- **Julia multi-channel lag engine (`src/biosignal_lag_alignment.jl`)**: Simulates `C = 8` channels over `T = 400` samples (`fs = 10.0 Hz`) with common baseline drift, lag-shifted propagated waves, local channel signals, and additive noise; estimates lags via cross-correlation and compares `Raw_Channels`, `Instant_Common_Sub`, and `Lag_Aligned_Drift_Sub`.
- **Python runner & figure (`scripts/run_sys01_alignment.py`)**: Writes `results/biosignal_lag_alignment.csv` and renders `figures/sys01_lag_alignment.png`.
- **Verification gate (`tests/verify_sys01.py`)**: Confirms higher local signal `R2` and lower common drift leakage for `Lag_Aligned_Drift_Sub` relative to `Raw_Channels`, plus noise degradation from `0.10` to `1.00`.

## Key Results Across Channel Noise

- **Low noise (`channel_noise = 0.10`)**: `Lag_Aligned_Drift_Sub` achieves `local_signal_r2 = 0.5302`, `common_drift_leak_r2 = 0.0024`, and `lag_rmse_sec = 1.0289` (vs. `Instant_Common_Sub` `0.5226` / `0.0022`; `Raw_Channels` `0.3592` / `0.4020`).
- **High noise (`channel_noise = 1.00`)**: `Lag_Aligned_Drift_Sub` achieves `local_signal_r2 = 0.2995`, `common_drift_leak_r2 = 0.0011`, and `lag_rmse_sec = 0.9820` (vs. `Raw_Channels` `0.2467` / `0.2720`).

## Reproducibility

```bash
python3 scripts/run_sys01_alignment.py
python3 tests/verify_sys01.py
```

![sys-01 Lag Alignment](figures/sys01_lag_alignment.png)
