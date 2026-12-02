using LinearAlgebra, Statistics, Random, Printf

function zscore_vec(x::Vector{Float64})
    mu = mean(x)
    sd = std(x; corrected=false)
    sd < 1e-12 ? zeros(length(x)) : (x .- mu) ./ sd
end

function shift_vec(x::Vector{Float64}, lag_steps::Float64)
    T = length(x)
    out = zeros(T)
    for t in 1:T
        src = Float64(t) - lag_steps
        i0 = floor(Int, src)
        frac = src - i0
        c0 = clamp(i0, 1, T)
        c1 = clamp(i0 + 1, 1, T)
        out[t] = (1.0 - frac) * x[c0] + frac * x[c1]
    end
    return out
end

function moving_avg(x::Vector{Float64}, half_win::Int)
    T = length(x)
    out = zeros(T)
    for t in 1:T
        lo = clamp(t - half_win, 1, T)
        hi = clamp(t + half_win, 1, T)
        out[t] = mean(x[lo:hi])
    end
    return out
end

function regress_out_1d(y::Vector{Float64}, ref::Vector{Float64})
    denom = dot(ref, ref) + 1e-8
    beta = dot(ref, y) / denom
    return y .- beta .* ref
end

function safe_r2(a::Vector{Float64}, b::Vector{Float64})
    if std(a; corrected=false) < 1e-12 || std(b; corrected=false) < 1e-12
        return 0.0
    end
    r = cor(a, b)
    return isnan(r) ? 0.0 : clamp(r^2, 0.0, 1.0)
end

function run_noise_level(ch_noise::Float64, seed::Int)
    rng = MersenneTwister(seed)
    T = 400
    C = 8
    fs = 10.0
    t = collect(0:(T-1)) ./ fs

    common_drift = zscore_vec(sin.(2pi * 0.08 .* t .+ 0.2) .+ 0.4 .* cos.(2pi * 0.13 .* t .- 0.5))
    true_lags_sec = collect(range(-1.5, 1.5; length=C))
    true_lags_samples = true_lags_sec .* fs

    # Shared propagated physiological wave + channel-specific local biosignal components
    shared_wave = zscore_vec(sin.(2pi * 0.35 .* t .+ 0.7) .+ 0.35 .* cos.(2pi * 0.55 .* t .+ 0.1))
    local_signals = [zscore_vec(sin.(2pi * (0.22 + 0.03 * c) .* t .+ 0.4 * c) .+ 0.25 .* randn(rng, T)) for c in 1:C]

    signals = zeros(T, C)
    propagated = zeros(T, C)
    for c in 1:C
        prop_c = shift_vec(shared_wave, true_lags_samples[c])
        propagated[:, c] = prop_c
        signals[:, c] = 0.90 .* common_drift .+ 0.85 .* local_signals[c] .+ 0.70 .* prop_c .+ ch_noise .* randn(rng, T)
    end

    common_mean = vec(mean(signals; dims=2))
    # Estimate per-channel lag relative to common_mean using lag-shifted cross-correlation
    est_lags_samples = zeros(C)
    for c in 1:C
        best_r = -2.0
        best_lag = 0.0
        for step in -20:20
            cand = Float64(step)
            r = cor(signals[:, c], shift_vec(common_mean, cand))
            if !isnan(r) && r > best_r
                best_r = r
                best_lag = cand
            end
        end
        est_lags_samples[c] = best_lag
    end
    lag_rmse_sec = sqrt(mean(((est_lags_samples .- true_lags_samples) ./ fs) .^ 2))

    methods = ["Raw_Channels", "Instant_Common_Sub", "Lag_Aligned_Drift_Sub"]
    out = Dict{String, Tuple{Float64, Float64}}()
    for m in methods
        loc_r2_acc = 0.0
        leak_r2_acc = 0.0
        for c in 1:C
            y = signals[:, c]
            cleaned = if m == "Raw_Channels"
                copy(y)
            elseif m == "Instant_Common_Sub"
                regress_out_1d(y, common_mean)
            else
                aligned_common = shift_vec(common_mean, est_lags_samples[c])
                regress_out_1d(y, aligned_common)
            end
            loc_r2_acc += safe_r2(cleaned, local_signals[c])
            leak_r2_acc += safe_r2(cleaned, common_drift)
        end
        out[m] = (loc_r2_acc / C, leak_r2_acc / C)
    end
    return lag_rmse_sec, out
end

function main()
    length(ARGS) < 1 && error("Usage: julia biosignal_lag_alignment.jl <out_csv>")
    out_csv = ARGS[1]
    noises = [0.1, 0.35, 0.65, 1.0]
    seeds = [10, 20, 30, 40]
    open(out_csv, "w") do io
        println(io, "channel_noise,method,local_signal_r2,common_drift_leak_r2,lag_rmse_sec")
        for nz in noises
            rmse_sum = 0.0
            acc = Dict(m => [0.0, 0.0] for m in ["Raw_Channels", "Instant_Common_Sub", "Lag_Aligned_Drift_Sub"])
            for s in seeds
                rmse, res = run_noise_level(nz, s)
                rmse_sum += rmse
                for (m, tup) in res
                    acc[m][1] += tup[1]
                    acc[m][2] += tup[2]
                end
            end
            ns = Float64(length(seeds))
            mean_rmse = rmse_sum / ns
            for m in ["Raw_Channels", "Instant_Common_Sub", "Lag_Aligned_Drift_Sub"]
                @printf(io, "%.2f,%s,%.6f,%.6f,%.6f\n", nz, m, acc[m][1]/ns, acc[m][2]/ns, mean_rmse)
            end
        end
    end
end

main()
