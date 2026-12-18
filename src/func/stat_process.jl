"""
    sample_stats(dataset)

Summary statistics of one sample.

Returns a 1 × 6 matrix `[mean std median IQR skewness kurtosis]`. The IQR is Q3 − Q1 with
the quartiles taken as the medians of the lower and upper halves of the sorted data (the
median itself is excluded when the length is odd). The kurtosis is the excess kurtosis
(`StatsBase.kurtosis`). See [`sample_stats_multi`](@ref) for several variables at once.
"""
function sample_stats(dataset)
    NoSamp = length(dataset)  # Number of samples in dataset
    stats = zeros(Float64, 1, 6)    # [μ σ med() IQR skew() kurt()]

    stats[1] = mean(dataset)
    stats[2] = std(dataset)
    stats[3] = median(dataset)
    temp_sort = sort(dataset)

    if mod(NoSamp,2) == 0
        Q1 = median(temp_sort[1:Int(NoSamp/2)])
        Q3 = median(temp_sort[Int(NoSamp/2+1):end])
        stats[4] = Q3.-Q1
    else
        Q1 = median(temp_sort[1:Int((NoSamp-1)/2)])
        Q3 = median(temp_sort[Int((NoSamp+3)/2):end])
        stats[4] = Q3.-Q1
    end

    stats[5] = skewness(dataset)
    stats[6] = kurtosis(dataset)

    return stats
end

"""
    sample_stats_multi(datasets)

[`sample_stats`](@ref) for each column of `datasets` (one variable per column, same number
of samples).

Returns an N_vars × 6 matrix with rows `[mean std median IQR skewness kurtosis]`.
"""
function sample_stats_multi(datasets)
    NoSamp = size(datasets)[1]  # Number of samples in each dataset
    NoVars = size(datasets)[2]  # Total number of variables
    stats = zeros(Float64, NoVars, 6)    # [μ σ med() IQR skew() kurt()]

    stats[:,1] = mean(datasets, dims=1)' 
    stats[:,2] = std(datasets, dims=1)'
    stats[:,3] = median(datasets, dims=1)'
    temp_sort = sort(datasets, dims=1)

    if mod(NoSamp,2) == 0
        Q1 = median(temp_sort[1:Int(NoSamp/2),:], dims=1)
        Q3 = median(temp_sort[Int(NoSamp/2+1):end,:], dims=1)
        stats[:,4] = Q3.-Q1
    else
        Q1 = median(temp_sort[1:Int((NoSamp-1)/2),:], dims=1)
        Q3 = median(temp_sort[Int((NoSamp+3)/2):end,:], dims=1)
        stats[:,4] = Q3.-Q1
    end
    for i ∈ 1:NoVars
        stats[i,5] = skewness(datasets[:,i])
        stats[i,6] = kurtosis(datasets[:,i])
    end

    return stats
end

function remove_outliers(dataset,cσ)
    # Remove outliers based on the std of the sample
    # cσ: factor of std for threshold of outliers
    L = length(dataset)
    proc_dset = Array{Float64}(undef,0) # Processed dataset (excluding outliers)
    ipd = Array{Int64}(undef,0) # Indices of qualified data points

    stats = sample_stats(dataset)

    for i ∈ 1:L
        if abs(dataset[i]) < stats[3] + cσ*stats[2]
            push!(proc_dset, dataset[i])
            push!(ipd, i)
        end
    end
    
    return proc_dset, ipd
end

function remove_outliers_iqr(data::Vector{Float64})
    # Calculate Q1, Q3, and IQR
    Q1 = quantile(data, 0.25)
    Q3 = quantile(data, 0.75)
    IQR = Q3 - Q1

    # Define outlier bounds
    lower_bound = Q1 - 1.5 * IQR
    upper_bound = Q3 + 1.5 * IQR

    # Find indices of inliers (non-outliers)
    inlier_indices = findall(x -> lower_bound <= x <= upper_bound, data)

    println("$(length(data)-length(inlier_indices)) outliers out of $(length(data)) data points.")

    # Return cleaned data and inlier indices
    return data[inlier_indices], inlier_indices
end

"""
    distr_fit_metrics(data, dist)

Goodness-of-fit measures of a fitted distribution `dist` for the sample `data`.

Returns a `Dict` with:
- `"AIC"`, `"BIC"`: information criteria, with k = number of parameters of `dist`;
- `"KS_Stat"`, `"KS_p_value"`: approximate one-sample Kolmogorov–Smirnov test;
- `"RMSE"`, `"NMSE"`: error between the sorted data and the theoretical quantiles at the
  plotting positions i/(n + 1) (a Q–Q comparison); NMSE = MSE / var(data);
- `"Log_Likelihood"`.
"""
function distr_fit_metrics(data::Vector{Float64}, dist::Distribution)
    n = length(data)
    
    # 1. Information Criteria (AIC & BIC)
    log_lik = loglikelihood(dist, data)
    k = length(params(dist)) # Number of parameters in the model
    
    aic = 2k - 2log_lik
    bic = k * log(n) - 2log_lik
    
    # 2. Kolmogorov-Smirnov Test
    ks_test = ApproximateOneSampleKSTest(data, dist)
    ks_stat = ks_test.δ
    ks_p = pvalue(ks_test)
    
    # 3. Quantile Residual Metrics (RMSE & NMSE)
    data_quantiles = sort(data)
    theor_quantiles = quantile.(dist, (1:length(data)) / (length(data) + 1)) 
    
    mse = mean((data_quantiles .- theor_quantiles).^2)
    rmse = sqrt(mse)
    nmse = mse / var(data_quantiles)
    
    return Dict(
        "AIC" => aic,
        "BIC" => bic,
        "KS_Stat" => ks_stat,
        "KS_p_value" => ks_p,
        "RMSE" => rmse,
        "NMSE" => nmse,
        "Log_Likelihood" => log_lik
    )
end

function generate_param_label(dist_type, params)
    # Define it locally without `const`
    dist_labels = Dict(
        Weibull           => p -> "κ=$(p[1]), λ=$(p[2])",
        Exponential       => p -> "λ=$(p[1])",
        Rayleigh          => p -> "σ=$(p[1])",
        GeneralizedPareto => p -> "ξ=$(p[1]), β=$(p[2])",
        InverseGaussian   => p -> "μ=$(p[1]), λ=$(p[2])",
        Gamma             => p -> "κ=$(p[1]), θ=$(p[2])",
        Normal            => p -> "μ=$(p[1]), σ=$(p[2])",
        LogNormal         => p -> "μ=$(p[1]), σ=$(p[2])",
        Uniform           => p -> "a=$(p[1]), b=$(p[2])",
        Beta              => p -> "α=$(p[1]), β=$(p[2])"
    )

    par_rnd = round.(params .* 1e3) ./ 1e3
    
    # Other types (e.g. RayleighExceedance, func/peak_dist.jl): field names and values
    formatter = get(dist_labels, dist_type) do
        p -> join(("$(f)=$(v)" for (f, v) in zip(fieldnames(dist_type), p)), ", ")
    end
    
    return "$dist_type : $(formatter(par_rnd))"
end

"""
    value_range_logspace(dist_type, dataset, x̅, s, bins)

Range of `bins` x-values on which to evaluate a fitted distribution of type `dist_type`
(e.g. for plotting its pdf over a histogram).

- `Normal`: x̅ ± 4s (sample mean `x̅`, standard deviation `s`);
- `Uniform`: from the minimum to the maximum of `dataset`;
- `Beta`: [0, 1];
- any other type: from exp(μ − 4σ) to exp(μ + 3σ), where μ and σ are the mean and standard
  deviation of log(x) over the positive values of `dataset` (the grid itself is linear).
  `x̅` and `s` are not used in this case.
"""
function value_range_logspace(dist_type, dataset, x̅, s, bins)
    dist_ranges = Dict(
        # Exceptions, stay in linear space
        Normal => (data, x̄, s, b) -> range(x̄ - 4*s, x̄ + 4*s, length=b),
        Uniform => (data, x̄, s, b) -> range(minimum(data), maximum(data), length=b),
        Beta    => (data, x̄, s, b) -> range(0.0, 1.0, length=b)
    )

    range_generator = get(dist_ranges, dist_type) do
        return (data, x̄, s, b) -> begin
            # 1. Map data to log-space safely (ignoring zeros if any)
            log_data = log.(filter(x -> x > 0, data))
            
            # 2. Compute mean and sigma in log-space
            μ_log = mean(log_data)
            σ_log = std(log_data)
            
            # 3. Define symmetric bounds in log space, then exponentiate back
            lower = exp(μ_log - 4 * σ_log)
            upper = exp(μ_log + 3 * σ_log)
            
            value_range = collect(range(lower, upper, length=b))
            return value_range
        end
    end

    return range_generator(dataset, x̅, s, bins)
end

function histogram_fit_1d(dataset)
    # 1. Freedman-Diaconis rule to find optimal bin width
    n = length(dataset)
    temp_sort = sort(dataset)

    # Determine indices for Q1 and Q3
    Q1 = quantile(temp_sort, 0.25)
    Q3 = quantile(temp_sort, 0.75)
    IQR = Q3 - Q1

    # Calculate bin width (wᵇ) and number of bins (N₁)
    wᵇ = 2 * IQR / cbrt(n)
    xˡᵇ, xᵘᵇ = minimum(dataset), maximum(dataset)
    N₁ = Int(floor((xᵘᵇ - xˡᵇ) / wᵇ)) + 1
    # 2. Create the precise bin edges
    xᵇ = range(xˡᵇ, xᵘᵇ, length=N₁) 

    # 3. Fit the Histogram using StatsBase (using PDF normalization)
    # This ensures the weights match the scale of the :pdf plot
    hist = fit(Histogram, dataset, xᵇ, closed=:right)
    hist_norm = normalize(hist, mode=:pdf)

    # Extract your edges and matching densities
    edges = hist_norm.edges[1]
    Wᴴ = hist_norm.weights  # Probability densities

    return hist_norm, Wᴴ, edges
end

# Fit of `dist_type` to `dataset` by maximum likelihood (`fit`; the GPD by peaks over 0), its
# metrics (`distr_fit_metrics`), fitted and empirical functions on `bins` points, and the
# figures (histogram and pdf, Q-Q, survival); `fplot = false` builds no figure (`StatPlots`
# is then `nothing`).
function dist_fit(dataset, dist_type, bins; fplot::Bool = true)
    # Sample Statistics
    x̅ = mean(dataset)   # Sample mean
    s = std(dataset)    # Sample standard deviation
    samp_params = [x̅;s]

    # Fit the specified distribution to the dataset
    # fitted_dist = fit(dist_type, dataset)
    fitted_dist = nothing
    if dist_type == GeneralizedPareto
        pm = PeakOverThreshold(dataset,0.0)
        fitted_dist = fit(GeneralizedPareto, pm)
    else
        fitted_dist = fit(dist_type, dataset)
    end

    # Extract the parameters of the fitted distribution
    params = [getfield(fitted_dist, field) for field in fieldnames(typeof(fitted_dist))]
    param_lab = generate_param_label(dist_type, params)

    # Create a range of values for plotting the PDF
    value_range = value_range_logspace(dist_type, dataset, x̅, s, bins)

    p_emp = (1:length(dataset)) / (length(dataset) + 1) # Empirical probabilities

    # Functions of the fitted distribution (Theoretical)
    Qfit = quantile.(fitted_dist, p_emp)    # Quantile function
    Pfit = pdf.(fitted_dist, value_range)   # Probability Density Function
    Φfit = cdf.(fitted_dist, value_range)   # Cumulative Distribution Function
    Sfit = 1.0 .- Φfit                      # Complementary CDF (Survival function)

    # Empirical Functions
    Qemp = sort(dataset)    # Empirical quantiles
    Φemp = (1:length(Qemp)) ./ (length(Qemp) + 1)  # Empirical cdf
    Semp = 1.0 .- Φemp  # Complementary CDF (Survival function)
    
    # Information criteria, goodness of fit and statistical metrics
    metrics = distr_fit_metrics(dataset, fitted_dist)

    # Plots
    # Create a histogram of the dataset
    hist_norm, Wᴴ, edges = histogram_fit_1d(dataset)
    FitFuncs = (Qfit, Pfit, Φfit, Sfit)
    EmpFuncs = (Qemp, Wᴴ, Φemp, Semp)
    fplot || return FitFuncs, EmpFuncs, fitted_dist, params, samp_params, metrics, nothing, value_range
    hst_plt = plot(hist_norm, lab=false, palette=[cb[8]; cb[11]; cb[5]])

    # hst_plt = histogram(dataset, normalize=:pdf, lab=:false, palette=[cb[8]; cb[11]; cb[5]])
    plot!(hst_plt, value_range, Pfit, lw=2, label=param_lab, xlab=L"x", ylab=L"f(x)")

    ## Q-Q plot
    QQplt = plot(xlab=L"Q(p)", ylab=L"\hat{Q}(p)", title="Q-Q Plot", palette=[cb[11]; cb[8]], leg=:topleft)
    plot!(QQplt, Qfit, Qemp, lab=L"\hat{Q}(Q)", lw=2)
    plot!(QQplt, Qfit, Qfit, linestyle=:dash, lab="45°")

    CCDFplt = plot(title="Survival Function", xlab=L"x", ylab=L"S(x)", palette=[cb[11]; cb[8]], legend_position = :topright)
    plot!(CCDFplt, value_range, Sfit, yscale=:log10, ylim=(1e-4,1), lab=L"S(x)", lw=2)
    plot!(CCDFplt, Qemp, Semp, yscale=:log10, ylim=(1e-4,1), lab=L"\hat{S}(x)", lw=2)

    StatPlots = (hst_plt, QQplt, CCDFplt)

    return FitFuncs, EmpFuncs, fitted_dist, params, samp_params, metrics, StatPlots, value_range
end

# GEV fit of `SampVar` by maximum likelihood (Nelder-Mead from ξ = 0.1, σ = std, μ = median),
# its metrics, fitted and empirical functions, and the figures (histogram and pdf, Q-Q,
# survival); `fplot = false` builds no figure (`hplt`, `QQplt`, `CCDFplt` are `nothing`).
function GEV_fit(SampVar; fplot::Bool = true)
    # Generalised Extreme Value distribution fitting
    ## Define a robust NLL function
    function gev_nll(params, data)
        ξ, log_σ, μ = params
        σ = exp(log_σ)
        
        # GEV Support constraint: 1 + ξ(x - μ)/σ > 0
        # If this is violated, the logpdf is undefined.
        for x in data
            if 1 + ξ * (x - μ) / σ <= 0
                return 1e10  # Large penalty for invalid regions
            end
        end

        try
            # NOTE: Distributions.jl order is (location, scale, shape)
            dist = GeneralizedExtremeValue(μ, σ, ξ)
            return -sum(logpdf(dist, x) for x in data)
        catch
            return 1e10
        end
    end

    # 2. Improve initial guesses (very important for GEV)
    μ_init = median(SampVar)
    σ_init = std(SampVar)
    ξ_init = 0.1  # Start near 0 (Gumbel-like) to stay in valid support
    initial_params = [ξ_init, log(σ_init), μ_init]

    # 3. Use Nelder-Mead for the first pass (it handles discontinuities better than LBFGS)
    result = optimize(p -> gev_nll(p, SampVar), initial_params, NelderMead())

    # Extract results
    ξ_fit, log_σ_fit, μ_fit = Optim.minimizer(result)
    σ_fit = exp(log_σ_fit)

    # Create the distribution object
    fitted_dist = GeneralizedExtremeValue(μ_fit, σ_fit, ξ_fit)

    # Generate x range with a small buffer
    x = value_range_logspace(GeneralizedExtremeValue, SampVar, mean(SampVar), std(SampVar), 2^9)
    # Calculate the pdf, cdf and quantile functions
    p_emp = (1:length(SampVar)) / (length(SampVar) + 1) # Empirical probabilities

    # Functions of the fitted distribution (Theoretical)
    Pfit = pdf.(fitted_dist, x)   # Probability Density Function
    Φfit = cdf.(fitted_dist, x)   # Cumulative Distribution Function
    Sfit = 1.0 .- Φfit                      # Complementary CDF (Survival function)
    Qfit = quantile.(fitted_dist, p_emp)    # Quantile function

    # Empirical Functions
    Qemp = sort(SampVar)    # Empirical quantiles
    Φemp = (1:length(Qemp)) ./ (length(Qemp) + 1)  # Empirical cdf
    Semp = 1.0 .- Φemp  # Complementary CDF (Survival function)

    # Exceedance probabilities output
    GEV_CCDF = (x, Sfit, Qemp, collect(Semp))

    ### Fitted distribution metrics
    metrics = distr_fit_metrics(SampVar, fitted_dist)
    println("GEV: NMSE=$(round(metrics["NMSE"],digits=3)), "*
            "AIC=$(round(metrics["AIC"],digits=3)), "*
            "BIC=$(round(metrics["BIC"],digits=3)), "*
            "KS_Stat=$(round(metrics["KS_Stat"],digits=3))")
    fplot || return fitted_dist, ξ_fit, σ_fit, μ_fit, Pfit, Φfit, Qfit, Φemp, Qemp, GEV_CCDF, nothing, nothing, nothing, x, metrics

    ### Plot PDF - Compare sample & fit
    hist_norm, Wᴴ, edges = histogram_fit_1d(SampVar)
    hplt = plot(hist_norm, lab=false, palette=[cb[8]; cb[11]; cb[5]])

    plot!(hplt, title="PDF - f(x)", xlab="x", ylab="f(x)")
    plot!(hplt, x, Pfit, lw=2, lab="GEV: ξ=$(round(ξ_fit*1e3)/1e3), σ=$(round(σ_fit*1e3)/1e3), μ=$(round(μ_fit*1e3)/1e3)")
    plot!(hplt, xlim=(x[1], x[end]))

    ### Q-Q plot of sample & fit
    QQplt = plot(xlab=L"Q(p)", ylab=L"\hat{Q}(p)", title="Q-Q Plot", palette=[cb[11]; cb[8]], leg=:topleft)
    plot!(QQplt, Qfit, Qemp, lab=L"\hat{Q}(Q)", lw=2)
    plot!(QQplt, Qfit, Qfit, linestyle=:dash, lab="45°")

    CCDFplt = plot(title="CCCDF - S(x)", xlab="x", ylab="S(x)", palette=[cb[11]; cb[8]], legend_position = :topright)
    plot!(CCDFplt, x, Sfit, yscale=:log10, ylim=(1e-4,1), lab=L"S(x)", lw=2)
    plot!(CCDFplt, Qemp, Semp, yscale=:log10, ylim=(1e-4,1), lab=L"\hat{S}(x)", lw=2)

    return fitted_dist, ξ_fit, σ_fit, μ_fit, Pfit, Φfit, Qfit, Φemp, Qemp, GEV_CCDF, hplt, QQplt, CCDFplt, x, metrics
end

"""
    GPD_fit(x, u; tol = 1e-9)

Generalised Pareto fit of the peaks `x` over the known threshold `u` (peaks over threshold:
the model of exceedances, whose density is largest at the threshold, where a GEV is not;
methodology.md §5.3, 2026-12-18): maximum likelihood of the excesses x − u (Nelder–Mead on
(log σ, ξ), from (log mean(x − u), 0.1)). Every value must be at least `u` (within `tol`, for
the rounding of a threshold computed apart; values below it by less are taken as at it).

Returns `(dist, ξ, σ, ccdf, metrics)`: `dist = GeneralizedPareto(u, σ, ξ)`; `ccdf = (xr, Sfit,
Qemp, Semp)`, the fitted survival function on a range from `u` and the empirical one at the
plotting positions i/(n + 1) (the layout of the `GEV_CCDF` of [`GEV_fit`](@ref), for
`Fmoor_quants`); `metrics` of [`distr_fit_metrics`](@ref) on `x` against `dist`, with AIC and BIC
counted with 2 parameters (u is given, not fitted).
"""
function GPD_fit(SampVar::AbstractVector{<:Real}, u::Real; tol::Real = 1e-9)
    x = Vector{Float64}(SampVar)
    n = length(x)
    n ≥ 2 || throw(ArgumentError("GPD_fit: at least 2 values needed, got $n"))
    minimum(x) ≥ u - tol || throw(ArgumentError("GPD_fit: smallest value $(minimum(x)) is below the threshold $u"))
    y = max.(x .- u, 0.0)
    function nll(p)
        σ, ξ = exp(p[1]), p[2]
        any(1 + ξ * v / σ <= 0 for v ∈ y) && return 1e10
        return -sum(logpdf(GeneralizedPareto(0.0, σ, ξ), v) for v ∈ y)
    end
    p = Optim.minimizer(optimize(nll, [log(max(mean(y), eps())), 0.1], NelderMead()))
    σ, ξ = exp(p[1]), p[2]
    d = GeneralizedPareto(Float64(u), σ, ξ)
    metrics = distr_fit_metrics(x, d)
    metrics["AIC"] -= 2           # distr_fit_metrics counts 3 parameters; u is not fitted
    metrics["BIC"] -= log(n)
    xr = collect(range(u, maximum(x) + 3std(x), length = 2^9))
    Qemp = sort(x)
    Semp = 1.0 .- (1:n) ./ (n + 1)
    return d, ξ, σ, (xr, ccdf.(d, xr), Qemp, collect(Semp)), metrics
end

function Gumbel_fit(SampVar)
    # Gumbel distribution fitting via maximum likelihood optimization
    ## 1. Define robust NLL function
    function gumbel_nll(params, data)
        log_σ, μ = params
        σ = exp(log_σ)
        
        try
            # Distributions.jl constructor: Gumbel(μ, σ) where μ=location, σ=scale
            dist = Gumbel(μ, σ)
            return -sum(logpdf(dist, x) for x in data)
        catch
            return 1e10
        end
    end

    # 2. Initial parameter estimates via Method of Moments
    # Mean = μ + γ * σ  and  Std = (π / √6) * σ
    γ_euler = 0.5772156649015329
    σ_init = (sqrt(6) / π) * std(SampVar)
    μ_init = mean(SampVar) - γ_euler * σ_init
    initial_params = [log(σ_init), μ_init]

    # 3. Optimize likelihood using Nelder-Mead
    result = optimize(p -> gumbel_nll(p, SampVar), initial_params, NelderMead())

    # Extract fitted values
    log_σ_fit, μ_fit = Optim.minimizer(result)
    σ_fit = exp(log_σ_fit)
    params = (μ_fit, σ_fit)
    samp_params = (mean(SampVar), std(SampVar))

    # Create the distribution object
    fitted_dist = Gumbel(μ_fit, σ_fit)

    # Generate x range with a small buffer
    x = value_range_logspace(Gumbel, SampVar, mean(SampVar), std(SampVar), 2^9)

    # Calculate empirical probabilities
    p_emp = (1:length(SampVar)) ./ (length(SampVar) + 1)

    # Theoretical functions
    Pfit = pdf.(fitted_dist, x)
    Φfit = cdf.(fitted_dist, x)
    Sfit = 1.0 .- Φfit
    Qfit = quantile.(fitted_dist, p_emp)

    # Empirical functions
    Qemp = sort(SampVar)
    Φemp = (1:length(Qemp)) ./ (length(Qemp) + 1)
    Semp = 1.0 .- Φemp

    # Exceedance probabilities output
    Gumbel_CCDF = (x, Sfit, Qemp, collect(Semp))

    ### Plot PDF - Compare sample & fit
    hist_norm, Wᴴ, edges = histogram_fit_1d(SampVar)
    hplt = plot(hist_norm, lab=false, palette=[cb[8]; cb[11]; cb[5]])
    
    plot!(hplt, title="PDF - f(x)", xlab="x", ylab="f(x)")
    plot!(hplt, x, Pfit, lw=2, lab="Gumbel: σ=$(round(σ_fit*1e3)/1e3), μ=$(round(μ_fit*1e3)/1e3)")
    plot!(hplt, xlim=(x[1], x[end]))

    ### Fitted distribution metrics
    metrics = distr_fit_metrics(SampVar, fitted_dist)
    println("Gumbel: NMSE=$(round(metrics["NMSE"],digits=3)), "*
            "AIC=$(round(metrics["AIC"],digits=3)), "*
            "BIC=$(round(metrics["BIC"],digits=3)), "*
            "KS_Stat=$(round(metrics["KS_Stat"],digits=3))")

    ### Q-Q plot
    QQplt = plot(xlab=L"Q(p)", ylab=L"\hat{Q}(p)", title="Q-Q Plot", palette=[cb[11]; cb[8]], leg=:topleft)
    plot!(QQplt, Qfit, Qemp, lab=L"\hat{Q}(Q)", lw=2)
    plot!(QQplt, Qfit, Qfit, linestyle=:dash, lab="45°")

    ### CCDF plot
    CCDFplt = plot(title="CCCDF - S(x)", xlab="x", ylab="S(x)", palette=[cb[11]; cb[8]], legend_position = :topright)
    plot!(CCDFplt, x, Sfit, yscale=:log10, ylim=(1e-4,1), lab=L"S(x)", lw=2)
    plot!(CCDFplt, Qemp, Semp, yscale=:log10, ylim=(1e-4,1), lab=L"\hat{S}(x)", lw=2)

    FitFuncs = (Qfit, Pfit, Φfit, Sfit)
    EmpFuncs = (Qemp, Wᴴ, Φemp, Semp)
    StatPlots = (hplt, QQplt, CCDFplt)

    return FitFuncs, EmpFuncs, fitted_dist, params, samp_params, metrics, StatPlots, x
end

# Location-scale Student-t fit of `SampVar` by maximum likelihood, its metrics and the figures;
# `fplot = false` builds no figure (the three plots are `nothing`). Nelder-Mead from
# `initial_params` = [μ, σ, ν] on (μ, log σ, logit of ν in [lower_bounds[3], upper_bounds[3]]),
# so σ > 0 and ν stays within its bounds; the bounds of μ and σ are not used.
# Until 2026-12-15 Fminbox(NelderMead()) within all the bounds: when the optimum lies towards
# large ν (near-Normal data) it stopped after one outer iteration with μ and σ still at their
# initial values (on a Normal sample: NLL 2985.5 against 2978.0 at the optimum).
function student_fit(SampVar, initial_params, lower_bounds, upper_bounds; fplot::Bool = true)
    # Fit Student's T-distribution
    νˡ, νᵘ = Float64(lower_bounds[3]), Float64(upper_bounds[3])
    θ(u) = [u[1], exp(u[2]), νˡ + (νᵘ - νˡ) / (1 + exp(-u[3]))]
    μ₀, σ₀, ν₀ = Float64.(initial_params)
    ν₀ = clamp(ν₀, νˡ + 1e-6*(νᵘ - νˡ), νᵘ - 1e-6*(νᵘ - νˡ))
    u₀ = [μ₀, log(σ₀), log((ν₀ - νˡ) / (νᵘ - ν₀))]

    # Optimize the parameters
    results = optimize(u -> negative_log_likelihood(θ(u), SampVar), u₀, NelderMead(),
                       Optim.Options(iterations = 10_000, g_tol = 1e-10))

    # Extract the fitted parameters
    fitted_params = θ(Optim.minimizer(results))
    println("t-dist fit parameters: ", fitted_params)
    μ_fit, σ_fit, ν_fit = fitted_params
    param_lab = "Student's t : μ=$(round(μ_fit*1e3)/1e3), σ=$(round(σ_fit*1e3)/1e3), ν=$(round(ν_fit*1e3)/1e3)"

    fitted_dist = LocationScale(μ_fit, σ_fit, TDist(ν_fit))
    x = range(minimum(SampVar), stop=maximum(SampVar), length=2^9)

    # Calculate the pdf, cdf and quantile functions
    p_emp = (1:length(SampVar)) / (length(SampVar) + 1) # Empirical probabilities

    # Functions of the fitted distribution (Theoretical)
    Pfit = pdf.(fitted_dist, x)   # Probability Density Function
    Φfit = cdf.(fitted_dist, x)   # Cumulative Distribution Function
    Sfit = 1.0 .- Φfit                      # Complementary CDF (Survival function)
    Qfit = quantile.(fitted_dist, p_emp)    # Quantile function

    # Empirical Functions
    Qemp = sort(SampVar)    # Empirical quantiles
    Φemp = (1:length(Qemp)) ./ (length(Qemp) + 1)  # Empirical cdf
    Semp = 1.0 .- Φemp  # Complementary CDF (Survival function)

    metrics = distr_fit_metrics(SampVar, fitted_dist)
    println("t̅ᶜᵣ - TDist: NMSE=$(metrics["NMSE"]), AIC=$(metrics["AIC"]), BIC=$(metrics["BIC"]), KS_Stat=$(metrics["KS_Stat"])")
    fplot || return fitted_params, fitted_dist, nothing, nothing, nothing, metrics

    plt_hist = histogram(SampVar, normalize=:pdf, lab=:false, palette=[cb[8]; cb[11]; cb[5]])
    plot!(plt_hist, x, Pfit, lw=2, label=param_lab, xlabel="x", ylabel="Density", title="Fitted Student's t-Distribution PDF")

    QQplt = plot(title="Q-Q plot", xlabel=L"Q_{th}", ylabel=L"Q_{emp}", palette=[cb[11]; cb[8]], legend_position = :bottomleft)
    plot!(QQplt,  Qfit, Qemp, lab=L"Q_{emp}(Q_{th})", lw=2)
    plot!(QQplt, Qfit, Qfit, linestyle=:dash, lab="45°")

    CCDFplt = plot(title="Complementary CDF", xlab=L"Value", ylab=L"\overline{F}_X", palette=[cb[11]; cb[8]], legend_position = :topright)
    plot!(CCDFplt, x, Sfit, yscale=:log10, ylim=(1e-4,1), lab=L"\mathrm{\overline{F}_{X,th}}", lw=2)
    plot!(CCDFplt, Qemp, Semp, yscale=:log10, ylim=(1e-4,1), lab=L"\mathrm{\overline{F}_{X,emp}}", lw=2)

    return fitted_params, fitted_dist, plt_hist, QQplt, CCDFplt, metrics
end

"""
    gmm_cluster(dataset, data_lab, option)

Split a one-dimensional sample into a low and a high regime with a two-component Gaussian
mixture model (`GaussianMixtures.GMM`, k-means initialisation). Component 1 is always the
one with the lower mean. Prints a summary, labelled with `data_lab`.

Each sample is assigned to the component with the larger posterior probability. The
boundary `x_crit = (μ₂σ₁ + μ₁σ₂)/(σ₁ + σ₂)` is the point equally many standard deviations
from both means.

`option` sets how ambiguous samples near the boundary are handled:
- `0`: a buffer from `x_crit − σ₁/2` to `x_crit + σ₂/2`. The exclusive sets leave the buffer
  out; the shared sets include it in both regimes.
- otherwise: a sample belongs to a regime only if its posterior probability is ≥ 0.95; the
  shared sets equal the exclusive ones.

Returns `SR₁, SR₂, ER₁, ER₂, R₁, R₂, R₁_stats, R₂_stats, x_crit`: the shared (`SR`),
exclusive (`ER`) and hard-assignment (`R`) subsets of the low (1) and high (2) regimes,
the `(μ, σ, weight)` of each component, and the boundary.
"""
function gmm_cluster(dataset, data_lab, option)
    data_matrix = reshape(dataset, length(dataset), 1)

    # Fit 2-component GMM
    gmm = GMM(2, data_matrix, method=:kmeans)

    # Enforce Index Sorting by Mean Value:
    # This guarantees component index [1] is ALWAYS the Low State 
    # and component index [2] is ALWAYS the High State.
    idx_order = sortperm(vec(gmm.μ))
    
    means   = vec(gmm.μ)[idx_order]
    vars    = vec(gmm.Σ)[idx_order]
    weights = gmm.w[idx_order]

    println("GMM clustering for ", data_lab)
    println("Discovered Weights (Low [1], High [2]): ", weights)
    println("Discovered Means (Low [1], High [2]):   ", means)
    println("Discovered Variances (Low [1], High [2]): ", vars)

    # Extract posteriors and permute columns to match our sorted index order
    raw_probas = gmmposterior(gmm, data_matrix)[1]
    t_probas   = raw_probas[:, idx_order] 

    # Hard cluster assignments (Since 1 is Low and 2 is High, p[1] is Low probability)
    cluster_assignments = [p[1] > 0.5 ? 1 : 2 for p in eachrow(t_probas)]

    # Histogram diagnostics for probabilities
    _, W₁, e₁ = histogram_fit_1d(t_probas[:,1])
    W̅ = W₁./sum(W₁) * 100
    println("Probability weight distribution for subset 1 (Low):")
    println("Bins:", round.(e₁, digits=2)')
    println("Weights:", round.(W̅', digits=2))

    _, W₂, e₂ = histogram_fit_1d(t_probas[:,2])
    W̅ = W₂./sum(W₂) * 100
    println("Probability weight distribution for subset 2 (High):")
    println("Bins:", round.(e₂', digits=2))
    println("Weights:", round.(W̅', digits=2))

    # Unbuffered baseline regimes
    R₁ = dataset[cluster_assignments .== 1] # Strictly Low State Bulk
    R₂ = dataset[cluster_assignments .== 2] # Strictly High State Bulk
 
    # Extract clean localized parameters
    μ₁ = means[1]; σ₁ = sqrt(vars[1])  # Low State Parameters
    μ₂ = means[2]; σ₂ = sqrt(vars[2])  # High State Parameters

    # Calculate exact intersection
    x_crit = (μ₂ * σ₁ + μ₁ * σ₂) / (σ₂ + σ₁)

    println("--- Separation Summary ---")
    println("Total samples: ", length(dataset))
    println("Critical equilibrium boundary (curves cross): ", x_crit)
    println("Regime 1 (Low State) Count:  ", length(R₁), " ($(round(length(R₁)/length(dataset)*100, digits=1))%)")
    println("Regime 2 (High State) Count: ", length(R₂), " ($(round(length(R₂)/length(dataset)*100, digits=1))%)")

    # Local definitions initialized outside block to maintain return scope
    PR₁ = Vector{Float64}()
    PR₂ = Vector{Float64}()

    if option == 0
        # Physical buffer steps away from intersection zone
        buffer_low  = x_crit - 0.5 * σ₁  
        buffer_high = x_crit + 0.5 * σ₂ 
        # Exclusion of ambiguous values
        ER₁ = dataset[dataset .<= buffer_low]   # Pure Low State
        ER₂ = dataset[dataset .>= buffer_high]  # Pure High State
        # Sharing of ambiguous values
        SR₁ = dataset[dataset .<= buffer_high]   # Low State with sharing
        SR₂ = dataset[dataset .>= buffer_low]  # High State with sharing
        println("Ambiguous samples at $(round(buffer_low, digits=3)) < x < $(round(buffer_high, digits=3)): ", length(dataset) - (length(ER₁) + length(ER₂)))
    else
        # Probability threshold filtering 
        confidence_threshold = 0.95
        ER₁ = dataset[t_probas[:, 1] .>= confidence_threshold]  # Pure Low State
        ER₂ = dataset[t_probas[:, 2] .>= confidence_threshold]  # Pure High State
        # Sharing not applicable with this option
        SR₁ = ER₁
        SR₂ = ER₂
        println("Ambiguous samples skipped at 95% threshold: ", length(dataset) - (length(ER₁) + length(ER₂)))
    end

    R₁_stats = (μ₁, σ₁, weights[1])  # Low State Stats Tuple
    R₂_stats = (μ₂, σ₂, weights[2])  # High State Stats Tuple

    return SR₁, SR₂, ER₁, ER₂, R₁, R₂, R₁_stats, R₂_stats, x_crit
end

# The 2-component Gaussian mixture of `gmm_cluster` (`R₁_stats`, `R₂_stats` = (μ, σ, weight))
# as a `MixtureModel`, with its log-likelihood, AIC and BIC (6 parameters counted) on
# `dataset`, fitted and empirical functions on `bins` points and the figures; `fplot = false`
# builds no figure (`StatPlots` is `nothing`).
function mixture_dist_fit(dataset, R₁_stats, R₂_stats, bins; fplot::Bool = true)
    # 1. Sample Statistics
    x̅ = mean(dataset)   # Sample mean
    s = std(dataset)    # Sample standard deviation
    samp_params = [x̅; s]

    # Unpack stats tuples 
    μ₁, σ₁, w₁ = R₁_stats
    μ₂, σ₂, w₂ = R₂_stats

    # Assign components 
    components = [Normal(μ₁, σ₁), Normal(μ₂, σ₂)]
    weights = [w₁, w₂]
    
    # Construct the cohesive MixtureModel
    fitted_dist = MixtureModel(components, weights)

    # 3. Format parameters and generate readable labels for the plot
    params = [w₁, μ₁, σ₁, w₂, μ₂, σ₂]
    
    param_lab = "GMM Fit:\n" *
                "Regime 1: w=$(round(w₁, digits=2)), μ=$(round(μ₁, digits=2)), σ=$(round(σ₁, digits=2))\n" *
                "Regime 2: w=$(round(w₂, digits=2)), μ=$(round(μ₂, digits=2)), σ=$(round(σ₂, digits=2))"

    # 4. Range configuration for plotting curves
    # Generates a linear range spanning from minimum to maximum data points
    value_range = range(minimum(dataset), maximum(dataset), length=bins)

    p_emp = (1:length(dataset)) / (length(dataset) + 1) # Empirical probabilities

    # 5. Functions of the fitted Mixture Model (Theoretical)
    Qfit = quantile.(fitted_dist, p_emp)    # Mixed Quantile function
    Pfit = pdf.(fitted_dist, value_range)   # Mixed Probability Density Function
    Φfit = cdf.(fitted_dist, value_range)   # Mixed Cumulative Distribution Function
    Sfit = 1.0 .- Φfit                      # Mixed Complementary CDF (Survival function)

    # 6. Empirical Functions
    Qemp = sort(dataset)    # Empirical quantiles
    Φemp = (1:length(Qemp)) ./ (length(Qemp) + 1)  # Empirical cdf
    Semp = 1.0 .- Φemp  # Complementary CDF (Survival function)
    
    # 7. Calculate Information criteria and goodness-of-fit metrics
    # Replicated standard metric calculations inline for the GMM profile
    N = length(dataset)
    loglik = sum(logpdf.(fitted_dist, dataset))
    k_params = length(params) # Total parameters (weights + means + variances)
    
    AIC = -2 * loglik + 2 * k_params
    BIC = -2 * loglik + k_params * log(N)
    metrics = (LogLikelihood = loglik, AIC = AIC, BIC = BIC)
    fplot || return (Qfit, Pfit, Φfit, Sfit), (Qemp, nothing, Φemp, Semp), fitted_dist, params, samp_params, metrics, nothing, value_range

    # 8. Plot Generation
    # Mocking a basic color map array to match your 'cb' environment variable array
    # If using custom color schemes, replace these with your workspace palette references
    my_colors = [:teal, :orange, :navy] 

    # Plot 1: Mixed PDF vs Histogram
    # Simulates your custom internal histogram function logic
    hist_norm, Wᴴ, edges = histogram_fit_1d(dataset)
    hst_plt = plot(hist_norm, lab=false, color=my_colors[1])
    plot!(hst_plt, value_range, Pfit, lw=2, label=param_lab, xlab=L"x", ylab=L"f(x)")

    # Plot 2: Q-Q Plot
    QQplt = plot(xlab=L"Q(p)", ylab=L"\hat{Q}(p)", title="Q-Q Plot", color=my_colors[1], leg=:topleft)
    plot!(QQplt, Qfit, Qemp, lab=L"\hat{Q}(Q)", lw=2)
    plot!(QQplt, Qfit, Qfit, linestyle=:dash, color=:black, lab="45°")

    # Plot 3: Complementary CDF (Survival Function Plot)
    CCDFplt = plot(title="Survival Function", xlab=L"x", ylab=L"S(x)", color=my_colors[1], legend_position = :bottomleft)
    plot!(CCDFplt, value_range, Sfit, yscale=:log10, ylim=(1e-4,1), lab=L"S(x)", lw=2)
    plot!(CCDFplt, Qemp, Semp, yscale=:log10, ylim=(1e-4,1), color=my_colors[2], lab=L"\hat{S}(x)", lw=2)

    FitFuncs = (Qfit, Pfit, Φfit, Sfit)
    EmpFuncs = (Qemp, Wᴴ, Φemp, Semp)
    StatPlots = (hst_plt, QQplt, CCDFplt)

    return FitFuncs, EmpFuncs, fitted_dist, params, samp_params, metrics, StatPlots, value_range
end

function extract_fit_summary(fit_dist::Distribution, metrics::Dict{String, Float64})
    # 1. Extract and pad the raw distribution parameters
    # params(dist) returns a tuple of the distribution's core parameters
    raw_params = params(fit_dist)
    p1 = length(raw_params) >= 1 ? raw_params[1] : NaN
    p2 = length(raw_params) >= 2 ? raw_params[2] : NaN
    
    # 2. Extract standard statistical moments safely with try-catch blocks
    m   = try mean(fit_dist)     catch; NaN end
    s   = try std(fit_dist)      catch; NaN end
    med = try median(fit_dist)   catch; NaN end
    sk  = try skewness(fit_dist) catch; NaN end
    kt  = try kurtosis(fit_dist) catch; NaN end
    md  = try mode(fit_dist)     catch; NaN end

    # 3. Pull metrics from the dictionary safely
    nmse    = get(metrics, "NMSE", NaN)
    aic     = get(metrics, "AIC", NaN)
    bic     = get(metrics, "BIC", NaN)
    ks_stat = get(metrics, "KS_Stat", NaN)

    # 4. Construct and return the flat Float64 vector
    return Float64[p1, p2, m, s, med, md, sk, kt, nmse, aic, bic, ks_stat]
end

function copula2d_fit_eval(CopType,X₁,X₂,f₁,f₂,res,grid_size)
    # X₁, X₂:     original samples
    # f₁, f₂:     pdfs of marginal distributions
    # res:        resolution of sampling from pdfs
    # grid_size:  resolution of the grid for the evaluation of the copula
    
    # Calculate the CDFs of the marginal Distributions
    F₁ = cdf.(f₁,X₁)
    F₂ = cdf.(f₂,X₂)
    data = hcat(F₁, F₂)'

    # Fit the selected copula
    copula_fit = fit(CopType, data)
    # Corresponding joint probability distribution
    joint_pdf = SklarDist(copula_fit,(f₁,f₂))  

    # Evaluation of copula & plotting
    ## Grid of the unit cube [0,1]² for plotting
    x_grid = range(0, stop=1, length=grid_size)
    y_grid = range(0, stop=1, length=grid_size)
    ## Grid on the original scale
    x_grid_OG = range(minimum(X₁), stop=maximum(X₁), length=grid_size)
    y_grid_OG = range(minimum(X₂), stop=maximum(X₂), length=grid_size)
    ## Transform the OG scaled grid to the probability scale using the CDFs
    F₁OG = cdf.(f₁,x_grid_OG)
    F₂OG = cdf.(f₂,y_grid_OG)

    # Evaluate the copula density on the grid
    dens = zeros(grid_size, grid_size)
    dens_OG = zeros(grid_size, grid_size)
    
    for i in 1:grid_size
        for j in 1:grid_size
            # Create a point as a vector of length 2
            point = [x_grid[i], y_grid[j]]  # Point on the unit cube grid
            OG_point = [F₁OG[i], F₂OG[j]]   # Point on the OG scaled grid transformed to probability scale
            # Evaluate the PDF at this point
            dens[i, j] = pdf(copula_fit, point) # Probability density of point on unit cube grid
            dens_OG[i, j] = pdf(copula_fit, OG_point) # Probability density corresponding to OG point
        end
    end

    ## Plot the copula densities
    plt_cop = contour(x_grid, y_grid, dens, fill=true, c=:viridis, title="Copula Density")
    plt_cop_OG = contour(x_grid_OG, y_grid_OG, dens_OG,fill=true, c=:viridis, title="Copula Density - Original Scale")

    return joint_pdf, copula_fit, plt_cop, plt_cop_OG
end

function copula3d_fit_eval(CopType,X₁,X₂,X₃,f₁,f₂,f₃,res,grid_size)
    # X₁, X₂, X₃:     original samples
    # f₁, f₂, f₃:     pdfs of marginal distributions
    # res:        resolution of sampling from pdfs
    # grid_size:  resolution of the grid for the evaluation of the copula
    
    # Calculate the CDFs of the marginal Distributions
    F₁ = cdf.(f₁,rand(f₁,res))
    F₂ = cdf.(f₂,rand(f₂,res))
    F₃ = cdf.(f₃,rand(f₃,res))
    data = hcat(F₁, F₂, F₃)'

    # Fit the selected copula
    copula_fit = fit(CopType, data)
    # Corresponding joint probability distribution
    joint_pdf = SklarDist(copula_fit,(f₁,f₂,f₃))  

    # Evaluation of copula & plotting
    ## Grid of the unit cube [0,1]² for plotting
    x_grid = range(0, stop=1, length=grid_size)
    y_grid = range(0, stop=1, length=grid_size)
    z_grid = range(0, stop=1, length=grid_size)
    ## Grid on the original scale
    x_grid_OG = range(minimum(X₁), stop=maximum(X₁), length=grid_size)
    y_grid_OG = range(minimum(X₂), stop=maximum(X₂), length=grid_size)
    z_grid_OG = range(minimum(X₃), stop=maximum(X₃), length=grid_size)
    ## Transform the OG scaled grid to the probability scale using the CDFs
    F₁OG = cdf.(f₁,x_grid_OG)
    F₂OG = cdf.(f₂,y_grid_OG)
    F₃OG = cdf.(f₃,z_grid_OG)

    # Evaluate the copula density on the grid
    dens = zeros(grid_size, grid_size, grid_size)
    dens_OG = zeros(grid_size, grid_size, grid_size)
    
    for i in 1:grid_size
        for j in 1:grid_size
            for k ∈ 1:grid_size
                # Create a point as a vector of length 2
                point = [x_grid[i], y_grid[j], z_grid[k]]  # Point on the unit cube grid
                OG_point = [F₁OG[i], F₂OG[j], F₃OG[k]]   # Point on the OG scaled grid transformed to probability scale
                # Evaluate the PDF at this point
                dens[i, j, k] = pdf(copula_fit, point) # Probability density of point on unit cube grid
                dens_OG[i, j, k] = pdf(copula_fit, OG_point) # Probability density corresponding to OG point
            end
        end
    end

    ## Plot the copula densities
    plt_cop_xy = contour(x_grid, y_grid, dens[:,:,Int(grid_size/2)], fill=true, c=:viridis, title="Copula Density")
    plt_cop_xz = contour(x_grid, z_grid, dens[:,Int(grid_size/2),:], fill=true, c=:viridis, title="Copula Density")
    plt_cop_yz = contour(y_grid, z_grid, dens[Int(grid_size/2),:,:], fill=true, c=:viridis, title="Copula Density")
    plt_cop_OG_xy = contour(x_grid_OG, y_grid_OG, dens_OG[:,:,Int(grid_size/2)],fill=true, c=:viridis, title="Copula Density - Original Scale")
    plt_cop_OG_xz = contour(x_grid_OG, z_grid_OG, dens_OG[:,Int(grid_size/2),:],fill=true, c=:viridis, title="Copula Density - Original Scale")
    plt_cop_OG_yz = contour(y_grid_OG, z_grid_OG, dens_OG[Int(grid_size/2),:,:],fill=true, c=:viridis, title="Copula Density - Original Scale")

    return joint_pdf, copula_fit, plt_cop_xy, plt_cop_OG_xy, plt_cop_xz, plt_cop_OG_xz, plt_cop_yz, plt_cop_OG_yz
end

"""
    negative_log_likelihood(params, data)

Negative log-likelihood of `data` under a location–scale Student-t distribution with
`params = (μ, σ, ν)`. Returns `Inf` when σ ≤ 0 or ν ≤ 0, so it can be minimised directly
(as in the Student-t fit of this file).
"""
function negative_log_likelihood(params, data)
    μ, σ, ν = params
    if σ <= 0 || ν <= 0
        return Inf  # Ensure σ and ν are positive
    end
    dist = LocationScale(μ, σ, TDist(ν))
    return -sum(logpdf(dist, x) for x in data)
end

function conditional_sampling(joint_pdf,N,x₁ᶜ,w)
    # For a given joint pdf P(x₁,x₂), sample values of x₂ for given arguments for x₁
    # joint_pdf: PDF of the joint probability distribution
    # N: number of samples to be drawn

    # Sample from joint probability distribution
    samp_rand = rand(joint_pdf,N)
    x₁_rand = samp_rand[1,:]
    x₂_rand = samp_rand[2,:]

    # Which of the randomly sampled pairs from the joint pdf belong in the specified bin of x₁
    x₁_samp, x₂_samp = [], []
    for i ∈ 1:N
        if x₁_rand[i] < (x₁ᶜ+w/2) && x₁_rand[i] > (x₁ᶜ-w/2)
            push!(x₁_samp,x₁_rand[i])
            push!(x₂_samp,x₂_rand[i])
        end
    end

    x₁_samp, x₂_samp = Float64.(x₁_samp), Float64.(x₂_samp)
    x₁_range = [x₁ᶜ-w/2 x₁ᶜ+w/2]
    # What is the distribution of the x₂ values in the specified x₁ bin
    hist_x2 = histogram(x₂_samp, normalize=:pdf, lab=:false, palette=[cb[8]; cb[11]; cb[5]])
    hist_x1x2 = histogram2d(x₁_samp, x₂_samp, normalize=:pdf, show_empty_bins=true, color=:plasma)

    return x₁_samp, x₂_samp, x₁_range, hist_x2, hist_x1x2
end

function copula_2D_histogram(joint_pdf,N)
    # For a given joint pdf P(x₁,x₂), sample pairs (x₁,x₂) and generate a 2D histogram from the sampled values 
    # joint_pdf: PDF of the joint probability distribution
    # N: number of samples to be drawn

    # Sample from joint probability distribution
    samp_rand = rand(joint_pdf,N)
    x₁_samp = samp_rand[1,:]
    x₂_samp = samp_rand[2,:]

    # What is the distribution of the x₂ values in the specified x₁ bin
    hist_x1x2 = histogram2d(x₁_samp, x₂_samp, normalize=:pdf, show_empty_bins=true, color=:plasma)

    return hist_x1x2, x₁_samp, x₂_samp
end

function copula_2D_hmap(joint_pdf,N)
    # For a given joint pdf P(x₁,x₂), sample pairs (x₁,x₂) and generate a 2D hsitogram from the sampled values 
    # joint_pdf: PDF of the joint probability distribution
    # N: number of samples to be drawn

    # Sample from joint probability distribution
    samp_rand = rand(joint_pdf,N)
    x₁_samp = samp_rand[1,:]
    x₂_samp = samp_rand[2,:]

    # What is the distribution of the x₂ values in the specified x₁ bin
    hist_x1x2,_ = joint_pdf_hmap(x₁_samp, x₂_samp, 1)

    return hist_x1x2, x₁_samp, x₂_samp
end

function copula_3D_histograms(joint_pdf,N)
    # For a given joint pdf P(x₁,x₂), sample triplets (x₁,x₂) and generate three 2D hsitograms from the sampled values 
    # joint_pdf: PDF of the joint probability distribution
    # N: number of samples to be drawn

    # Sample from joint probability distribution
    samp_rand = rand(joint_pdf,N)
    x₁_samp = samp_rand[1,:]
    x₂_samp = samp_rand[2,:]
    x₃_samp = samp_rand[3,:]

    # What is the distribution of the x₂ values in the specified x₁ bin
    hist_x1x2 = histogram2d(x₁_samp, x₂_samp, normalize=:pdf, show_empty_bins=true, color=:plasma)
    hist_x1x3 = histogram2d(x₁_samp, x₃_samp, normalize=:pdf, show_empty_bins=true, color=:plasma)
    hist_x2x3 = histogram2d(x₂_samp, x₃_samp, normalize=:pdf, show_empty_bins=true, color=:plasma)

    return hist_x1x2, hist_x1x3, hist_x2x3, x₁_samp, x₂_samp, x₃_samp
end

"""
    distance_corr(x, y)

Distance correlation dCor(x, y) of two equally long samples (Székely et al., 2007): 0 when
x and y are independent, 1 for a linear relation, and sensitive to non-linear dependence,
unlike the Pearson coefficient.

Uses the double-centred distance matrices without storing them (O(n) memory, O(n²) time),
with the V-statistic normalisation 1/n². Returns 0.0 when either sample has zero distance
variance.
"""
function distance_corr(x::Vector{Float64}, y::Vector{Float64})
    n = length(x)
    @assert n == length(y) "Vectors must be of equal length"
    
    # Pre-calculate row/column means in O(n) memory instead of allocating n x n grids
    # For distance matrices, row means equal column means (since they are symmetric)
    mean_x_rows = zeros(Float64, n)
    mean_y_rows = zeros(Float64, n)
    
    for i in 1:n
        sum_x = 0.0
        sum_y = 0.0
        for j in 1:n
            sum_x += abs(x[i] - x[j])
            sum_y += abs(y[i] - y[j])
        end
        mean_x_rows[i] = sum_x / n
        mean_y_rows[i] = sum_y / n
    end
    
    grand_mean_x = mean(mean_x_rows)
    grand_mean_y = mean(mean_y_rows)
    
    # Accumulate the variances and covariance on the fly (O(1) temporary memory)
    dcov_xx = 0.0
    dcov_yy = 0.0
    dcov_xy = 0.0
    
    for i in 1:n
        for j in 1:n
            # Double-center mathematically without saving matrices
            A_hat = abs(x[i] - x[j]) - mean_x_rows[i] - mean_x_rows[j] + grand_mean_x
            B_hat = abs(y[i] - y[j]) - mean_y_rows[i] - mean_y_rows[j] + grand_mean_y
            
            dcov_xx += A_hat * A_hat
            dcov_yy += B_hat * B_hat
            dcov_xy += A_hat * B_hat
        end
    end
    
    dcov_xx /= (n^2)
    dcov_yy /= (n^2)
    dcov_xy /= (n^2)
    
    if dcov_xx * dcov_yy == 0
        return 0.0
    else
        return sqrt(dcov_xy / sqrt(dcov_xx * dcov_yy))
    end
end

function joint_pdf_hmap(x₁, x₂, fbin; lims = nothing)
    # fbin: Bin flag = 0: sqrt, [1:∞]: Freedman-Diaconis rule
    # lims: nothing (the edges span the samples) or ((x₁ˡᵇ, x₁ᵘᵇ), (x₂ˡᵇ, x₂ᵘᵇ)): the edges span
    #   these limits and the pairs outside them are dropped. For samples drawn from a fitted
    #   model, pass the range of the data: one extreme sample would otherwise set the range,
    #   and with the Freedman-Diaconis width the number of bins (up to an OutOfMemoryError).
    if !isnothing(lims)
        (x₁ˡᵇ, x₁ᵘᵇ), (x₂ˡᵇ, x₂ᵘᵇ) = lims
        inl = (x₁ˡᵇ .<= x₁ .<= x₁ᵘᵇ) .& (x₂ˡᵇ .<= x₂ .<= x₂ᵘᵇ)
        x₁, x₂ = x₁[inl], x₂[inl]
    else
        x₁ᵘᵇ = maximum(x₁) 
        x₁ˡᵇ = minimum(x₁) 
        x₂ᵘᵇ = maximum(x₂) 
        x₂ˡᵇ = minimum(x₂) 
    end
    n₁ = length(x₁)
    n₂ = length(x₂)

    if fbin == 0
        # Number of bins
        N₁ = Int(floor(sqrt(n₁))+1)
        N₂ = Int(floor(sqrt(n₂))+1)
    else 
        temp_sort = sort(x₁)
        if mod(n₁,2) == 0
            Q1 = median(temp_sort[1:Int(n₁/2)])
            Q3 = median(temp_sort[Int(n₁/2+1):end])
            IQR = Q3.-Q1
        else
            Q1 = median(temp_sort[1:Int((n₁-1)/2)])
            Q3 = median(temp_sort[Int((n₁+3)/2):end])
            IQR = Q3.-Q1
        end
        wᵇ = 2*IQR*n₁^(-1/3)
        N₁ = Int(floor((x₁ᵘᵇ-x₁ˡᵇ)/wᵇ)) + 1  

        temp_sort = sort(x₂)
        if mod(n₂,2) == 0
            Q1 = median(temp_sort[1:Int(n₂/2)])
            Q3 = median(temp_sort[Int(n₂/2+1):end])
            IQR = Q3.-Q1
        else
            Q1 = median(temp_sort[1:Int((n₂-1)/2)])
            Q3 = median(temp_sort[Int((n₂+3)/2):end])
            IQR = Q3.-Q1
        end
        wᵇ = 2*IQR*n₂^(-1/3)
        N₂ = Int(floor((x₂ᵘᵇ-x₂ˡᵇ)/wᵇ)) + 1 
    end

    x₁ᵇ = range(x₁ˡᵇ, x₁ᵘᵇ, length=N₁)
    x₂ᵇ = range(x₂ˡᵇ, x₂ᵘᵇ, length=N₂)

    # Calculate Spearman's Rho
    spearman_rho = corspearman(x₁, x₂)
    println("Spearman's Rho: ", spearman_rho)
    # Calculate Kendall's Tau
    kendall_tau = corkendall(x₁, x₂)
    println("Kendall's Tau: ", kendall_tau)
    # Distance correlation
    dcor = distance_corr(x₁, x₂)
    println("Distance Correlation: ", dcor)
    # Mutual Information
    mi_val = get_mutual_information(x₁, x₂, mode = "uniform_width", number_of_bins = N₁, base=2)
    println("Mutual Information: ", mi_val)
    println(" ")

    hist = fit(Histogram, (x₁, x₂), (x₁ᵇ,x₂ᵇ), closed=:right)
    e₁ = hist.edges[1]
    e₂ = hist.edges[2]
    Wᴴ = hist.weights
    probabs = (Wᴴ / sum(Wᴴ))'
    hmap_x1x2 = contourf(e₁[1:end-1],e₂[1:end-1],probabs*100, 
                color=:plasma, colorbar_title="P [%]", lw=0, size = (630, 540), grid=:false)

    return hmap_x1x2, probabs, e₁, e₂, Wᴴ
end

"""
    compare_jpmds(P, Q; ϵ = 1e-12)

Compare two joint probability matrices of the same size (e.g. 2-D histograms of measured and
generated data). Both are first normalised to sum to 1. Prints the results.

Returns a named tuple:
- `KL_Divergence`: D_KL(P ‖ Q) over the cells where both are > 0, each renormalised there;
- `NRMSE`: RMS difference over all cells, divided by the range of P;
- `Hellinger`: Hellinger distance over all cells, in [0, 1];
- `Log_MSE_Tails`: mean squared difference of log₁₀ P and log₁₀ Q over the shared cells,
  which weights the low-probability tails.

`ϵ` is not used. `verbose = false` does not print (since 2026-12-15, for the repeated draws
of `DHGModel.fit_checks`).
"""
function compare_jpmds(P::AbstractMatrix{<:Real}, Q::AbstractMatrix{<:Real}; ϵ=1e-12, verbose::Bool=true)
    @assert size(P) == size(Q) "Matrix dimensions must match: size(P) = $(size(P)), size(Q) = $(size(Q))"
    
    # 1. Convert to Float64 and re-normalize full matrices
    P_f = Float64.(P) ./ sum(P)
    Q_f = Float64.(Q) ./ sum(Q)

    # 2. Global Matrix Metrics (evaluated over the ENTIRE grid)
    rmse = sqrt(mean((P_f .- Q_f).^2))
    nrmse = rmse / (maximum(P_f) - minimum(P_f))
    hellinger = (1 / sqrt(2)) * sqrt(sum((sqrt.(P_f) .- sqrt.(Q_f)).^2))

    # 3. Mask for Active Shared Domain (where BOTH distributions are > 0)
    iₐ = (P_f .> 0.0) .& (Q_f .> 0.0)
    
    # Re-normalize local subsets strictly for KL Divergence so sum(P_sub) == 1.0
    P_sub = P_f[iₐ] ./ sum(P_f[iₐ])
    Q_sub = Q_f[iₐ] ./ sum(Q_f[iₐ])
    
    kl_div = sum(P_sub .* log.(P_sub ./ Q_sub))

    # 4. Tail Log-MSE (evaluated on significant non-zero values in the active domain)
    log_mse = mean((log10.(P_sub) .- log10.(Q_sub)).^2)

    # Print summary
    if verbose
        println("Dₖₗ       = ", round(kl_div, digits=3))
        println("NRMSE     = ", round(nrmse, digits=3))
        println("Hellinger = ", round(hellinger, digits=3))
        println("Log-MSE   = ", round(log_mse, digits=3))
        println(" ")
    end
    
    return (
        KL_Divergence = kl_div,
        NRMSE = nrmse,
        Hellinger = hellinger,
        Log_MSE_Tails = log_mse
    )
end

function conditional_matrix(W)
    # Turn a joint histogram weight matrix into a row-normalized Conditional Matrix P(Y | X)
    row_sums = sum(W, dims=2)
    # Avoid division by zero for empty bins
    row_sums[row_sums .== 0] .= 1.0 
    CM = W ./ row_sums

    return CM
end

function distros_from_jpd(x₁, x₂, dist_type,leg_var)
    # x₁: Dataset of conditioning variable
    # x₂: Dataset of contidional variable
    fbin = 1    # Bin flag = 0: sqrt, [1:∞]: Freedman-Diaconis rule
    Nˢₘᵢₙ = 100 # Minimum number of samples in bin for distribution fitting
    L = length(x₁)  # Number of samples in datasets

    hmap, P₁₂, e₁, e₂, W₁₂ = joint_pdf_hmap(x₁, x₂, fbin)
    
    Nᵇ₁ = length(e₁)-1 # Number of bins for x₁
    samples = zeros(Int64,Nᵇ₁)  # Number of samples per bin
    [samples[i] = sum(W₁₂[i,:]) for i ∈ 1:Nᵇ₁]

    # x₁ Lower and upper bounds
    iˡᵇ = 1
    while (samples[iˡᵇ]-Nˢₘᵢₙ) < 0
        iˡᵇ += 1
    end

    iᵘᵇ = Nᵇ₁
    while (samples[iᵘᵇ]-Nˢₘᵢₙ) < 0
        iᵘᵇ -= 1
    end

    # Final bin edges
    x₁ᵇ = e₁[iˡᵇ:iᵘᵇ]
    
    # Bin widths
    w₁ᵇ = e₁[2] - e₁[1]
    # Bin central values
    x₁ᵇᶜ = x₁ᵇ[1:end-1] .+ w₁ᵇ/2
    Nᴮ = length(x₁ᵇᶜ)

    # Compute the distribution in each x₁ bin based on the x₂ samples that belong to it
    ## Initialisation
    x₂_Fits = zeros(Float64,Nᴮ,2)
    if dist_type == GeneralizedExtremeValue
        x₂_Fits = zeros(Float64,Nᴮ,3)
    end
    x₂_Modes = zeros(Float64,Nᴮ)
    plt_bin_distros = plot(title="Distribution per bin", legend=:outerright, legendcolumns=1, palette=:darkrainbow)
    Ø = Array{Float64}(undef,0)

    NMSEs = zeros(Float64,Nᴮ)
    plt_NMSEs = plot(xlab=latexstring(leg_var), ylab="NMSE")

    for i ∈ 1:Nᴮ
        x₂_samp = Ø[:]
        for j ∈ 1:L
            if x₁[j] < x₁ᵇ[i+1] && x₁[j] > x₁ᵇ[i]
                push!(x₂_samp,x₂[j])
            end
        end
        # println("Number of samples in bin x₁= $(round(x₁ᵇᶜ[i]*1000)/1000): $(length(x₂_samp))")

        Nbins = 2^9
        pdf_values, fitted_dist, dist_params, x₂_range = [], [], [], []
        if dist_type == GeneralizedExtremeValue
            fitted_dist, ξ_fit, σ_fit, μ_fit, pdf_values, _, _, _, _, _, _, x₂_range = GEV_fit(x₂_samp)
            dist_params = [μ_fit; σ_fit; ξ_fit]
        else
            FitFuncs, _, fitted_dist, dist_params, _, metrics, _, x₂_range = dist_fit(x₂_samp, dist_type, Nbins)
            pdf_values = FitFuncs[2]
            NMSEs[i] = metrics["NMSE"]
        end
        plot!(plt_bin_distros, x₂_range, pdf_values, lw=2, lab=latexstring(leg_var)*"=$(round(x₁ᵇᶜ[i]*1000)/1000)")

        x₂_Fits[i,:] = dist_params[:]
        x₂_Modes[i] = modes(fitted_dist)[1]

        plot!(hmap, [x₁ᵇ[i]; x₁ᵇ[i]], [e₂[1]; e₂[end]], ls=:dash, leg=:false)
        plot!(hmap, [x₁ᵇ[i+1]; x₁ᵇ[i+1]], [e₂[1]; e₂[end]], ls=:dash, leg=:false)
    end
    plot!(plt_NMSEs, x₁ᵇᶜ, NMSEs, st=:scatter, ms=3, mc=:red, lab=:false)
    println(leg_var, string(dist_type))
    println("Median NMSE = ", median(NMSEs))
    println("MAD NMSE = ", sum(abs.(NMSEs.-mean(NMSEs)))/Nᴮ)

    return x₁ᵇᶜ, x₂_Fits, x₂_Modes, hmap, plt_bin_distros, plt_NMSEs
end

function poly_interp_jpd(x₁, x₂, x₁_Fit, dist_type, lab_x₁, lab_x₂, Π₁_pd, Π₂_pd)
    # Applies only to two parameter (Π₁, Π₂) distributions
    # Polynomial interpolation of Π₁, Π₂ through the values of each x₁-bin
    # x₁: Dataset of conditioning variable
    # x₂: Dataset of conditional variable
    # Π₁_pd, Π₂_pd: Polynomial degree for Π₁, Π₂

    # Call function to calculate the distributions per x₁-bin of the joint pdf
    dist_name = nameof(dist_type) |> string
    x₁_bins, x₂_Fits, x₂_FitModes, plt_hmap, plt_Fits, plt_NMSEs = distros_from_jpd(x₁, x₂, dist_type, lab_x₁)
    ## Add variable info to the returned plots 
    jpd_title = latexstring(raw"\mathrm{P(",lab_x₁,",",lab_x₂,")}")
    Δb = x₁_bins[2]-x₁_bins[1]
    plot!(plt_hmap, xlab=latexstring(lab_x₁), ylab=latexstring(lab_x₂), title=jpd_title, 
            xlim=(minimum(x₁),maximum(x₁)), ylim=(minimum(x₂),maximum(x₂))) # xlim=(x₁_bins[1]-Δb,x₁_bins[end]+Δb)
    plot!(plt_Fits, xlab=latexstring(lab_x₁), ylab=latexstring(lab_x₂), palette=:darkrainbow)

    # Interpolation of resulting distribution parameters per bin
    ## Π₁
    Π₁ = x₂_Fits[:,1]

    ### 1: B-spline interpolation for shape parameter
    Π₁_itp = interpolate(x₁_bins, Π₁, BSplineOrder(4))    
    x₁_range = range(x₁_bins[1],x₁_bins[end],1000)
    Π₁ᴮ = Π₁_itp.(x₁_range)  

    ### 2: Polynomial interpolation
    Π₁_poly = pfit(x₁_bins, Π₁, Π₁_pd)
    Π₁ᴾ_coefs = Π₁_poly[:]   # Polynomial coefficients
    Π₁ᴾ = Π₁_poly.(x₁_range)

    # Plot interpolations
    plt_Π₁ = plot(title=latexstring(raw"\mathrm{", lab_x₂,"|",lab_x₁, "~distributions:~ $dist_name ~ parameters}"), 
            ylab=L"\Pi_1", size = (630, 540), palette=[cb[11];cb[8];cb[4]])
    plot!(plt_Π₁, x₁_bins, Π₁, seriestype=:scatter, lab=L"\Pi_1"*"(bins)")
    plot!(plt_Π₁, x₁_range, Π₁ᴮ, lab=latexstring(raw"\Pi_1 (",lab_x₁,")")*" B-Spline", lw=2)
    plot!(plt_Π₁, x₁_range, Π₁ᴾ, lw=2, lab=latexstring(raw"\Pi_1 (",lab_x₁,")")*" Poly")

    ## Π₂
    Π₂ = x₂_Fits[:,2]

    ### 1: B-spline interpolation for shape parameter
    Π₂_itp = interpolate(x₁_bins, Π₂, BSplineOrder(4))    
    x₁_range = range(x₁_bins[1],x₁_bins[end],1000)
    Π₂ᴮ = Π₂_itp.(x₁_range)  

    ### 2: Polynomial interpolation
    Π₂_poly = pfit(x₁_bins, Π₂, Π₂_pd)
    Π₂ᴾ_coefs = Π₂_poly[:]   # Polynomial coefficients
    Π₂ᴾ = Π₂_poly.(x₁_range)

    # Plot interpolations
    plt_Π₂ = plot(xlab=latexstring(lab_x₁), ylab=L"\Pi_2", size = (630, 540), palette=[cb[11];cb[8];cb[4]])
    plot!(plt_Π₂, x₁_bins, Π₂, seriestype=:scatter, lab=L"\Pi_1"*"(bins)")
    plot!(plt_Π₂, x₁_range, Π₂ᴮ, lab=latexstring(raw"\Pi_2 (",lab_x₁,")")*" B-Spline", lw=2)
    plot!(plt_Π₂, x₁_range, Π₂ᴾ, lw=2, lab=latexstring(raw"\Pi_2 (",lab_x₁,")")*" Poly")

    plt_Π = plot(plt_Π₁, plt_Π₂, layout=@layout [a;b])

    # Generate a smoothed joint pdf as a sanity check for the interpolation.
    # x₁ is drawn only within the fitted range (the outer bin centres): beyond it the
    # polynomials are extrapolated and can give parameters near zero (on the A̅ | T̅_d Weibull,
    # 2026-12-15: shape 7e-5 and an infinite A̅).
    x₁_lims = (x₁_bins[1], x₁_bins[end])
    x₁_Fitᵗ = truncated(x₁_Fit, x₁_lims...)
    Ø = Array{Float64}(undef,0)
    x₁_samp = Ø[:]
    x₂_samp = Ø[:]
    for i ∈ 1:2^16
        x₁_tmp = rand(x₁_Fitᵗ)
        Π₁_tmp = Π₁_poly(x₁_tmp)
        Π₂_tmp = Π₂_poly(x₁_tmp)
        if dist_type == Gamma || dist_type == Weibull
            while Π₁_tmp < 0 || Π₂_tmp < 0
                x₁_tmp = rand(x₁_Fitᵗ)
                Π₁_tmp = Π₁_poly(x₁_tmp)
                Π₂_tmp = Π₂_poly(x₁_tmp)
            end
        else
            while Π₂_tmp < 0
                x₁_tmp = rand(x₁_Fitᵗ)
                Π₁_tmp = Π₁_poly(x₁_tmp)
                Π₂_tmp = Π₂_poly(x₁_tmp)
            end
        end
        fitted_dist = string_to_distribution(dist_name, Π₁_tmp, Π₂_tmp)
        push!(x₁_samp, x₁_tmp)
        push!(x₂_samp, rand(fitted_dist))
    end

    # Histogram edges on the fitted range of x₁ and the data range of x₂, not the samples'
    hmap_smooth,_ = joint_pdf_hmap(x₁_samp, x₂_samp, 1; lims = (x₁_lims, (minimum(x₂), maximum(x₂))))
    plot!(hmap_smooth, xlab=latexstring(lab_x₁), ylab=latexstring(lab_x₂), 
            title=latexstring(raw"\mathrm{Theoretical~-~P(",lab_x₁,",",lab_x₂,")}"), 
            xlim=(minimum(x₁),maximum(x₁)), ylim=(minimum(x₂),maximum(x₂))) # xlim=(x₁_bins[1]-Δb,x₁_bins[end]+Δb)

    FuncPlots = (plt_Π, plt_hmap, hmap_smooth, plt_NMSEs)

    # x₁_lims: the range of x₁ the polynomials were fitted on (outer bin centres)
    return Π₁_poly, Π₂_poly, Π₁ᴾ_coefs, Π₂ᴾ_coefs, FuncPlots, x₁_lims
end

"""
    fourier_approx(x, t, N_terms)

Approximate the signal `x(t)` by its mean value plus its `N_terms` largest Fourier
components, each written as m cos(2πf t + ϕ) with the phase referred to the actual start
time `t[1]` and wrapped to (−π, π].

Returns `x_rec, dc_val, f_top, m_top, p_top`: the reconstruction on `t`, the mean value, and
the frequencies [Hz], amplitudes and phases [rad] of the retained components (largest first).
"""
function fourier_approx(x::AbstractVector{T}, t::AbstractVector{T}, N_terms::Int) where T<:Real
    L = length(x)
    T_total = t[end] - t[1]
    t0 = t[1]
    
    # Direct FFT
    H = fft(x)
    
    # Single-sided spectrum metrics
    dc_val = abs(H[1]) / L
    
    num_freqs = L ÷ 2
    mags = 2.0 .* abs.(H[2:num_freqs+1]) ./ L
    phases = angle.(H[2:num_freqs+1])
    freqs = [k / T_total for k in 1:num_freqs]
    
    # Sort by magnitude
    idx = sortperm(mags, rev=true)
    n_components = min(N_terms, length(idx))
    top_idx = idx[1:n_components]
    
    # Top parameters
    f_top = freqs[top_idx]
    m_top = mags[top_idx]
    
    # Fold t0 into the phase shift: ϕ' = ϕ - 2π*f*t0
    p_top = phases[top_idx] .- (2π .* f_top .* t0)
    
    # Standardize phase angles to (-π, π] range for clean parameter recording
    p_top = rem2pi.(p_top, RoundNearest)
    
    # Reconstruction test
    x_rec = fill(dc_val, length(t))
    for i in 1:n_components
        x_rec .+= m_top[i] .* cos.(2π .* f_top[i] .* t .+ p_top[i])
    end
    
    return x_rec, dc_val, f_top, m_top, p_top
end

function fourier_interp_jpd(x₁, x₂, x₁_Fit, dist_type, lab_x₁, lab_x₂, Π₁_ft, Π₂_ft)
    # x₁: Dataset of conditioning variable
    # x₂: Dataset of contidional variable
    # Applies only to two parameter (Π₁, Π₂) distributions
    # Fourier regression of Π₁, Π₂ through the values of each x₁-bin
    # Π₁_ft, Π₂_ft: Number of Fourier terms for Π₁, Π₂

    # Call function to calculate the distributions per x₁-bin of the joint pdf
    dist_name = nameof(dist_type) |> string
    x₁_bins, x₂_Fits, x₂_FitModes, plt_hmap, plt_Fits, plt_NMSEs = distros_from_jpd(x₁, x₂, dist_type, lab_x₁)
    ## Add variable info to the returned plots 
    jpd_title = latexstring(raw"\mathrm{P(",lab_x₁,",",lab_x₂,")}")
    plot!(plt_hmap, xlab=latexstring(lab_x₁), ylab=latexstring(lab_x₂), title=jpd_title, 
            xlim=(x₁_bins[1],x₁_bins[end]), ylim=(minimum(x₂),maximum(x₂)))
    plot!(plt_Fits, xlab=latexstring(lab_x₁), ylab=latexstring(lab_x₂), palette=:darkrainbow)

    # Interpolation of resulting distribution parameters per bin
    ## Π₁
    Π₁ = x₂_Fits[:,1]

    ### 1A: B-spline interpolation for shape parameter
    Π₁_itp = interpolate(x₁_bins, Π₁, BSplineOrder(4))    
    x₁_range = range(x₁_bins[1],x₁_bins[end],1000)
    Π₁ᴮ = Π₁_itp.(x₁_range)  

    ### 2A: Interpolation with Gaussian function 
    s₁ = median(Π₁[:,1])     # y-axis shift
    sₜ₁ =  x₁_range[findmax(abs.(Π₁ᴮ.-s₁))[2]] # x-axis shift 
    Π₁ᴳ = Π₁ᴮ[findmax(abs.(Π₁ᴮ.-s₁))[2]] - s₁   # Peak value of function
    # Dispersion
    p1 = findall(diff(sign.(Π₁ᴮ.-s₁.-Π₁ᴳ*exp(-1/4))) .== 2)
    p2 = findall(diff(sign.(Π₁ᴮ.-s₁.-Π₁ᴳ*exp(-1/4))) .== -2)
    T₁ = abs(x₁_range[p2[1]] - x₁_range[p1[1]])  

    Π₁ᴳ_pars = [sₜ₁; Π₁ᴳ; T₁; s₁]; Π₁ᴳ_pars = round.(Π₁ᴳ_pars.*1e6)./1e6

    g₁ = cgaussian(x₁_range, Π₁ᴳ, sₜ₁, T₁) .+ s₁

    plt_Π₁ = plot(title=latexstring(raw"\mathrm{", lab_x₂, "|", lab_x₁, "~distributions:~ $dist_name ~parameters}"), 
            ylab=L"\Pi_1", palette=[cb[11];cb[8];cb[4]])
            plot!(plt_Π₁, x₁_bins, Π₁, seriestype=:scatter, lab=L"\Pi_1"*"(bins)")
    plot!(plt_Π₁, x₁_range, Π₁ᴮ, lab=latexstring(raw"\Pi_1 (",lab_x₁,")")*" B-Spline", lw=2)
    plot!(plt_Π₁, x₁_range, g₁, lw=2, lab=latexstring(raw"\Pi_1 (",lab_x₁,")")*" Gaussian")

    ### 3A: Fourier regression 
    FR_Π₁, MAG_Π₁, ϕ_Π₁, _ = one_side_asp(Π₁ᴮ.-g₁, x₁_range; norm=:padded)   # rebuilt as a Fourier series
    Π₁⁰ = MAG_Π₁[1] 
    i_sort = sortperm(MAG_Π₁[2:end], rev=true) .+ 1
    MAG_Π₁_sort = MAG_Π₁[i_sort]
    FR_Π₁_sort = FR_Π₁[i_sort]
    ϕ_Π₁_sort = ϕ_Π₁[i_sort]
    Π₁_rec = zeros(Float64,1000)

    for i ∈ 1:Π₁_ft
        Π₁_rec[:] = Π₁_rec[:] .+ MAG_Π₁_sort[i]*cos.(2π*FR_Π₁_sort[i].*x₁_range .- ϕ_Π₁_sort[i])
    end
    Π₁_rec = Π₁⁰ .+ Π₁_rec .+ g₁

    Π₁¹ = MAG_Π₁_sort[1:Π₁_ft]
    Π₁² = 2π*FR_Π₁_sort[1:Π₁_ft]
    Π₁³ = ϕ_Π₁_sort[1:Π₁_ft]

    # Plot interpolations
    plot!(plt_Π₁, x₁_range, Π₁_rec, lw=2, lab=latexstring(raw"\Pi_1 (",lab_x₁,")")*" Fourier")

    ## Π₂
    Π₂ = x₂_Fits[:,2]

    ### 1B: B-spline interpolation for shape parameter
    Π₂_itp = interpolate(x₁_bins, Π₂, BSplineOrder(4))    
    x₁_range = range(x₁_bins[1],x₁_bins[end],1000)
    Π₂ᴮ = Π₂_itp.(x₁_range)  

    ### 2A: Interpolation with Gaussian function 
    s₂ = median(Π₂[:,1])     # y-axis shift
    sₜ₂ =  x₁_range[findmax(abs.(Π₂ᴮ.-s₂))[2]] # x-axis shift 
    Π₂ᴳ =  Π₂ᴮ[findmax(abs.(Π₂ᴮ.-s₂))[2]] - s₂   # Peak value of function

    # Dispersion
    p1 = findall(diff(sign.(Π₂ᴮ.-s₂.-Π₂ᴳ*exp(-1/4))) .== 2)
    p2 = findall(diff(sign.(Π₂ᴮ.-s₂.-Π₂ᴳ*exp(-1/4))) .== -2)
    T₂ = abs(x₁_range[p2[1]] - x₁_range[p1[1]])  

    Π₂ᴳ_pars = [sₜ₂; Π₂ᴳ; T₂; s₂]; Π₂ᴳ_pars = round.(Π₂ᴳ_pars.*1e6)./1e6

    g₂ = cgaussian(x₁_range, Π₂ᴳ, sₜ₂, T₂) .+ s₂

    plt_Π₂ = plot(xlab=latexstring(lab_x₁), ylab=L"\Pi_2", palette=[cb[11];cb[8];cb[4]])
    plot!(plt_Π₂, x₁_bins, Π₂, seriestype=:scatter, lab=L"\Pi_1"*"(bins)")
    plot!(plt_Π₂, x₁_range, Π₂ᴮ, lab=latexstring(raw"\Pi_2 (",lab_x₁,")")*" B-Spline", lw=2)
    plot!(plt_Π₂, x₁_range, g₂, lw=2, lab=latexstring(raw"\Pi_2 (",lab_x₁,")")*" Gaussian")

    ### 3B: Fourier regression 
    FR_Π₂, MAG_Π₂, ϕ_Π₂, _ = one_side_asp(Π₂ᴮ.-g₂, x₁_range; norm=:padded)   # rebuilt as a Fourier series
    Π₂⁰ = MAG_Π₂[1]
    i_sort = sortperm(MAG_Π₂[2:end], rev=true) .+ 1
    MAG_Π₂_sort = MAG_Π₂[i_sort]
    FR_Π₂_sort = FR_Π₂[i_sort]
    ϕ_Π₂_sort = ϕ_Π₂[i_sort]
    Π₂_rec = zeros(Float64,1000)

    for i ∈ 1:Π₂_ft
        Π₂_rec[:] = Π₂_rec[:] .+ MAG_Π₂_sort[i]*cos.(2π*FR_Π₂_sort[i].*x₁_range .- ϕ_Π₂_sort[i])
    end
    Π₂_rec = Π₂⁰ .+ Π₂_rec .+ g₂

    Π₂¹ = MAG_Π₂_sort[1:Π₂_ft]
    Π₂² = 2π*FR_Π₂_sort[1:Π₂_ft]
    Π₂³ = ϕ_Π₂_sort[1:Π₂_ft]

    # Plot interpolations
    plot!(plt_Π₂, x₁_range, Π₂_rec, lw=2, lab=latexstring(raw"\Pi_2 (",lab_x₁,")")*" Fourier")

    plt_Π = plot(plt_Π₁, plt_Π₂, layout=@layout [a;b])

    Π₁_pars = (Π₁⁰, Π₁¹, Π₁², Π₁³)
    Π₂_pars = (Π₂⁰, Π₂¹, Π₂², Π₂³)

    # Generate a smoothed joint pdf as a sanity check for the interpolation
    Ø = Array{Float64}(undef,0)
    x₁_samp = Ø[:]
    x₂_samp = Ø[:]
    for i ∈ 1:2^16
        x₁_tmp = rand(x₁_Fit)
        g₁ = Π₁ᴳ*exp(-((x₁_tmp-sₜ₁)/T₁)^2) + s₁
        g₂ = Π₂ᴳ*exp(-((x₁_tmp-sₜ₂)/T₁)^2) + s₂
        Π₁_tmp = Π₁⁰ + sum(Π₁¹.*cos.(Π₁²*x₁_tmp .- Π₁³)) + g₁
        Π₂_tmp = Π₂⁰ + sum(Π₂¹.*cos.(Π₂²*x₁_tmp .- Π₂³)) + g₂
        if dist_type == Gamma || dist_type == InverseGaussian
            while Π₁_tmp < 0 || Π₂_tmp < 0
                x₁_tmp = rand(x₁_Fit)
                Π₁_tmp = Π₁⁰ + sum(Π₁¹.*cos.(Π₁²*x₁_tmp .- Π₁³)) + g₁
                Π₂_tmp = Π₂⁰ + sum(Π₂¹.*cos.(Π₂²*x₁_tmp .- Π₂³)) + g₂
            end
        else
            while Π₂_tmp < 0
                x₁_tmp = rand(x₁_Fit)
                Π₁_tmp = Π₁⁰ + sum(Π₁¹.*cos.(Π₁²*x₁_tmp .- Π₁³)) + g₁
                Π₂_tmp = Π₂⁰ + sum(Π₂¹.*cos.(Π₂²*x₁_tmp .- Π₂³)) + g₂
            end
        end
        fitted_dist = string_to_distribution(dist_name, Π₁_tmp, Π₂_tmp)
        push!(x₁_samp, x₁_tmp)
        push!(x₂_samp, rand(fitted_dist))
    end

    hmap_smooth,_ = joint_pdf_hmap(x₁_samp, x₂_samp, 1)
    plot!(hmap_smooth, xlab=latexstring(lab_x₁), ylab=latexstring(lab_x₂), 
            title=latexstring(raw"\mathrm{Theoretical~-~P(",lab_x₁,",",lab_x₂,")}"), 
            xlim=(x₁_bins[1],x₁_bins[end]), ylim=(minimum(x₂),maximum(x₂)))

    FuncPlots = (plt_Π, plt_hmap, hmap_smooth, plt_NMSEs)

    return Π₁_pars, Π₂_pars, FuncPlots
end

"""
    mean_spectra(db_path, case_id, t̅)

Average amplitude and phase spectra of the 1st-order (`event_lin`) and 2nd-order
difference-frequency (`eta_2nd-`) elevations of all events of a case, normalised by the
peak amplitude of the case's JONSWAP spectrum, and the mean 1st-order event rebuilt from
them on the normalised time `t̅`.

Reads the number of runs and events from the `ReEvent` database at `db_path`, and the event
files from `library/SE/<case_id>/<run>/Decomposition/<case_str>/EV<n>/` (the older folder
layout, without the depth folder). Relies on the globals `libpath`, `case_str`, `Tcut` and
`Øˢ`, and assumes dt = 0.125 s.

Returns `MeanPlots`, a vector of plots.
"""
function mean_spectra(db_path, case_id, t̅)
    Nᴿ, _, _, RunNoEv, _ = read_reeventdb_stats(db_path)
    Hₛᴿ, Tₚᴿ, _ = read_max_fair_99th(db_path)
    MeanPlots = Array{Any}(undef,0)

    ### Initialisations
    dt = 0.125; fₛ = 1/dt;  fᴺʸ = fₛ/2
    Nₜ = length(t̅)
    Nₛ₂ = Int(nextpow(2,Nₜ)/2)
    all_sp1, all_sp2, all_phi1, all_phi2, fⱼ, Aᴶ = [Øˢ[:,:] for _ = 1:6]  # For means of linear and 2nd-
    fsp = range(0.0,fᴺʸ,Nₛ₂)   # Frequency range

    pltSP1 = plot(xlab = L"\overline{f}=\frac{f}{f_p}", ylab = L"A/A^J [-]", palette=:darkrainbow)
    pltPHI1 = plot(xlab = L"\overline{f}=\frac{f}{f_p}", ylab = L"\phi [rad]", palette=:darkrainbow)
    pltSP2 = plot(xlab = L"\overline{f}=\frac{f}{f_p}", ylab = L"A/A^J [-]", palette=:darkrainbow)
    pltPHI2 = plot(xlab = L"\overline{f}=\frac{f}{f_p}", ylab = L"\phi [rad]", palette=:darkrainbow)

    # Read through text files from all runs
    TotEvID = 0 # Temporary counter for events
    for run_id ∈ 1:Nᴿ
        Decpath = joinpath(libpath,"SE","$(case_id)","$(run_id)","Decomposition")   # Path to Decomposition folder

        for evID ∈ 1:RunNoEv[run_id]
            # Paths
            evdir = joinpath(case_str,"EV$evID")
            Eventpath = joinpath(Decpath,evdir)
            fid_eta1st = joinpath(Eventpath,"event_lin")
            fid_eta2nd = joinpath(Eventpath,"eta_2nd-")

            TotEvID += 1

            # Linear spectrum
            cont_1st = parse_fxw(fid_eta1st, 0)     
            time_ev = cont_1st[:,1]
            eta1st = cont_1st[:,2]
            freq_1st, mag_1st,phi_1st,_ = one_side_asp(eta1st, time_ev)

            # Re-sampling spectrum
            itp_sp1 = interpolate(freq_1st, mag_1st, BSplineOrder(4))
            itp_mag_1st = itp_sp1.(fsp)
            # Re-sampling phase
            itp_phi = interpolate(freq_1st, unwrap(phi_1st), BSplineOrder(4))
            itp_phi_1st = itp_phi.(fsp)

            # JONSWAP peak spectral amplitude
            dfⱼ = fsp[2]-fsp[1]
            Ncut = Int(round((1/Tcut - fsp[2])/dfⱼ + 1))
            fⱼ,Sⱼ = spectrum(Hₛᴿ,Tₚᴿ,3.3,Tcut,1/fsp[2],Ncut) # Generate JONSWAP spectrum
            # dfⱼ = abs(fⱼ[end]-fⱼ[1])/(length(fⱼ)-1)
            η̂ = sqrt.(2*Sⱼ*dfⱼ)
            Amax = maximum(η̂)
            Aᴶ = η̂./Amax
            # Sᴶ = 5/16*1/(2π) * Hₛᴿ^2 * Tₚᴿ * exp(-5/4)*3.3*(1-0.287*log(3.3))
            # Aᴶ = sqrt(2*Sᴶ*(fsp[2]-fsp[1]))
            # Scale spectra to JONSWAP
            all_sp1[:, TotEvID] = itp_mag_1st[:]./Amax
            all_phi1[:, TotEvID] = itp_phi_1st[:]

            # Read 2nd minus spectrum
            cont_2nd = parse_fxw(fid_eta2nd, 0)     
            time_ev = cont_2nd[:,1]
            eta2nd = cont_2nd[:,2]
            freq_2nd, mag_2nd,phi_2nd,_ = one_side_asp(eta2nd, time_ev)

            # Re-sampling spectrum
            itp_sp2 = interpolate(freq_2nd, mag_2nd, BSplineOrder(4))
            itp_mag_2nd = itp_sp2.(fsp)
            # Re-sampling phase
            itp_phi = interpolate(freq_2nd, unwrap(phi_2nd), BSplineOrder(4))
            itp_phi_2nd = itp_phi.(fsp)

            # Scale spectra to JONSWAP
            all_sp2[:, TotEvID] = itp_mag_2nd[:]./Amax
            all_phi2[:, TotEvID] = itp_phi_2nd[:]
            fₚ = 1/Tₚᴿ
            
            plot!(pltSP1, fsp./fₚ, itp_mag_1st./Amax, lab=:false, line=:dot, lc=:gray)
            plot!(pltPHI1, fsp./fₚ, itp_phi_1st, lab=:false, line=:dot, lc=:gray)
            plot!(pltSP2, fsp./fₚ, itp_mag_2nd./Amax, lab=:false, line=:dot, lc=:gray)
            plot!(pltPHI2, fsp./fₚ, itp_phi_2nd, lab=:false, line=:dot, lc=:gray)
        end
    end

    # Mean spectrum of linear components
    sp1mean = mean!(ones(Nₛ₂,1),all_sp1[:,1:TotEvID])
    sp1mean = sp1mean[:,1]
    fₚᵐ = fsp[findmax(sp1mean)[2]]
    plot!(pltSP1, fsp./fₚᵐ, sp1mean, lw=3, lab="Mean", xlim=(0,4), lc=:red)
    plot!(pltSP1, fⱼ./fₚᵐ, Aᴶ, lw=2, lab="JONSWAP", lc=:green)
    # Mean phase angle of linear components
    phi1mean = mean!(ones(Nₛ₂,1),all_phi1[:,1:TotEvID])
    plot!(pltPHI1, fsp./fₚᵐ, phi1mean, lw=3, lab="Mean", xlim=(0,4), ylim=(-100,100), lc=:red)
    
    plt_FFT1 = plot(pltSP1, pltPHI1, layout = @layout[a b])
    push!(MeanPlots,plt_FFT1)
    # Peak period of mean linear spectrum
    T̅ᵖ₁ = 1/fsp[findmax(sp1mean)[2]] * fₚᵐ

    # Mean spectrum of 2nd- components
    sp2mean = mean!(ones(Nₛ₂,1),all_sp2[:,1:TotEvID])
    sp2mean = sp2mean[:,1]
    plot!(pltSP2, fsp./fₚᵐ, sp2mean, lw=3, lab="Mean", xlim=(0,2), lc=:red)
    # Mean phase angle of 2nd- components
    phi2mean = mean!(ones(Nₛ₂,1),all_phi2[:,1:TotEvID])
    plot!(pltPHI2, fsp./fₚᵐ, phi2mean, lw=3, lab="Mean", xlim=(0,2), ylim=(-100,100), lc=:red)

    plt_FFT2 = plot(pltSP2, pltPHI2, layout = @layout[a b])
    push!(MeanPlots,plt_FFT2)
    # Peak period of mean 2nd- spectrum
    T̅ᵖ₂₋ = 1/fsp[findmax(sp2mean)[2]] *fₚᵐ

    pltSP12 = plot(xlab = L"\overline{f}=\frac{f}{f_p}", ylab = L"A/A^J [-]", palette=[cb[11];cb[4];cb[11];cb[4]])
    plot!(pltSP12, fsp./fₚᵐ, sp1mean, lw=3, lab=L"1_{st}")
    plot!(pltSP12, fsp./fₚᵐ, sp2mean, lw=3, lab=L"2_{nd}^{-}")
    plot!(pltSP12,[1/T̅ᵖ₁ 1/T̅ᵖ₁],[0 maximum(sp1mean)], leg=:false, ls=:dash)
    plot!(pltSP12,[1/T̅ᵖ₂₋ 1/T̅ᵖ₂₋],[0 maximum(sp1mean)], lab=L"\overline{f}_{2^{-}}="*"$(1/T̅ᵖ₂₋)", ls=:dash, xlim=(0,2))
    push!(MeanPlots,pltSP12)

    # Reconstruction of 1st-order component via ifft based on the mean spectrum and phase angle
    H2 = Nₛ₂*sp1mean.*exp.(1im*phi1mean)
    # H2 = Nₛ₂*sp2mean.*exp.(1im*2π*rand(Nₛ₂))
    H2 = vcat(H2,0,conj(H2[end:-1:2]))
    η₁ = real(ifft(H2))
    η₁ = [η₁[Int(Nₜ/2):end]; η₁[1:Int(Nₜ/2-1)]]

    plt_eta1 = plot(t̅, η₁, xlab = L"\overline{t}", ylab = L"\eta_{1st} ~[m]", lw=2)
    # push!(MeanPlots,plt_eta1)

    # Reconstruction of 2nd- component via ifft based on the mean spectrum and phase angle
    H2 = Nₛ₂*sp2mean.*exp.(1im*phi2mean)
    # H2 = Nₛ₂*sp2mean.*exp.(1im*2π*rand(Nₛ₂))
    H2 = vcat(H2,0,conj(H2[end:-1:2]))
    η₂₋ = real(ifft(H2))
    η₂₋ = [η₂₋[Int(Nₜ/2):end]; η₂₋[1:Int(Nₜ/2-1)]]

    plt_eta2 = plot(t̅, η₂₋, xlab = L"\overline{t}", ylab = L"\eta_{2nd} ~[m]", lw=2)
    # push!(MeanPlots,plt_eta2)

    return MeanPlots
end

function read_ofast_stats(case_str,case_id,FirstRun,NoRuns)
    # Read from OpenFAST simulation results
    NoEv = zeros(Int8,NoRuns)   # Number of events per run
    TotNoEv, RunCnt = 0, 0
    FairTen = []
    CaseStats = zeros(Float64,NoRuns,6)
    Hₛᴿ = zeros(Float64,NoRuns)
    Tₚᴿ = zeros(Float64,NoRuns)

    for run_id ∈ FirstRun:(FirstRun+NoRuns-1)
        RunCnt += 1
        # Paths
        postOFpath = joinpath(libpath,"SE","$(case_id)","$(run_id)","0","postOFAST")
        fid_tinsts = joinpath(postOFpath,"MaxFair_tinsts_1ptile")
        fid_mfstat = joinpath(postOFpath,case_str,"StatMetrics")
        Decpath = joinpath(libpath,"SE","$(case_id)","$(run_id)","Decomposition")
        fsimpar = joinpath(Decpath,"sim_pars")       # Sea-state parameters file path

        # Parse files
        instances = parse_fxw(fid_tinsts, 0)
        cont_cstats = parse_fxw(fid_mfstat, 1) # CaseStats = [μ σ med() rms() skew() kurt()]
        CaseStats[RunCnt,:] = cont_cstats[1:6]
        SimPars = parse_fxw(fsimpar,1)
        Hₛᴿ[RunCnt] = SimPars[1]
        Tₚᴿ[RunCnt] = SimPars[2]

        NoEv[RunCnt] = size(instances)[1]
        TotNoEv += NoEv[RunCnt]
        for i ∈ 1:NoEv[RunCnt]
            push!(FairTen, instances[i,2])
        end
    end

    FairTen = Float64.(FairTen);
    H̃ₛᴿ = median(Hₛᴿ) # Median significant wave height from all runs
    T̃ₚᴿ = median(Tₚᴿ) # Median peak wave period from all runs
    MaxNoEv = maximum(NoEv) # Highest number of events in all Runs - For matrix initialisation

    # Candlestick plot for Fairled tensions per run
    plt_CStats = plot(legend=false, title="Fairlead tension response", xlabel="Simulation", ylabel=L"\mu \pm \sigma [N]")
    for i in 1:NoRuns
        plot!(plt_CStats, [i, i], [CaseStats[i,1], CaseStats[i,1]], linewidth=3) # mean
        plot!(plt_CStats, [i, i], [CaseStats[i,1] - CaseStats[i,2], CaseStats[i,1] + CaseStats[i,2]], linewidth=1) # ±std
    end
    plot!(plt_CStats)

    # Effective steepness
    ϵₛₛ = Hₛᴿ ./ Tₚᴿ.^2 * 2π/g

    return FairTen, Hₛᴿ, Tₚᴿ, ϵₛₛ, H̃ₛᴿ, T̃ₚᴿ, NoEv, TotNoEv, plt_CStats
end

function read_ergees_pars(case_str,case_id, FirstRun, NoRuns, TotNoEv, t̅)
    # Read and assign event and Gaussian Elementary Envelopes' (GEEs) parameters

    # Inputs
    Nₜ = length(t̅)
    Nₛ₂ = Int(nextpow(2,Nₜ)/2)
    Ø = Array{Float64}(undef,0)
    Øˢ = zeros(Float64,Nₛ₂,TotNoEv)
    Øᵃ = Array{Any}(undef,0)

    ## Initialise variables 
    allΩ, allωₚ, allβ̇, allcᵦ, allT₂₋, allΔTₑᵥ, allN, maxAₒ, allΩth, allϕ̃  = [Ø[:] for _ = 1:10]   # For event parameters - Length TotNoEv
    allβ, alltᶜ, alltᶜᵣ, alltᶜₑ, allAₒ, allTₒ, allTₒᵣ, allTₒₑ = [Ø[:] for _ = 1:8] # For GEEs' parameters - Length TotNoGEEs
    allΔtᶜ, allΔtᶜᵣ, allΔtᶜₑ = [Ø[:] for _ = 1:3]    # Time difference between t̅ᶜ of each GEE - Length < TotNoGEEs
    allNMSEᵤ, allNMSEₛ = [Ø[:] for _ = 1:2]    # Reconstruction NMSE
    ScatterPlots, MeanPlots = [Øᵃ[:] for _ = 1:2]
    T̅metric = Ø[:]

    ### For means
    allG = zeros(Float64,Nₜ,TotNoEv)    # For event envelopes G(t)
    all_sp1, all_sp2, all_phi1, all_phi2, fⱼ, Aᴶ = [Øˢ[:,:] for _ = 1:6]  # For means of linear and 2nd-
    fsp = range(0.0,4.0,Nₛ₂)   # Frequency range
    TotEvID = 0 # Temporary counter for events

    # Initialise plots
    pltG = plot(xlab = L"\overline{t}", ylab = L"\overline{A}", palette=:darkrainbow)
    pltGEE1 = plot3d(xlab = L"\overline{T}", ylab = L"\overline{t}_c", zlab = L"\overline{A}", legend=:false)
    pltGEE2 = plot(xlab = L"\overline{T}", ylab = L"\overline{A}", legend=:false)
    pltGEE3 = plot(xlab = L"\overline{t}_c", ylab = L"\overline{T}", legend=:false)
    pltGEE4 = plot(xlab = L"\overline{t}_c", ylab = L"\overline{A}", legend=:false)
    pltGEE5 = plot(xlab = L"\overline{t}_c", ylab = L"\tilde{\beta}"*" [rad]", legend=:false)
    pltGEE6 = plot(xlab = "Event", ylab = L"\Delta\overline{t}_c", legend=:false)
    pltSP1 = plot(xlab = L"\overline{f}=\frac{f}{f_p}", ylab = L"A/A^J [-]", palette=:darkrainbow)
    pltPHI1 = plot(xlab = L"\overline{f}=\frac{f}{f_p}", ylab = L"\phi [rad]", palette=:darkrainbow)
    pltSP2 = plot(xlab = L"\overline{f}=\frac{f}{f_p}", ylab = L"A/A^J [-]", palette=:darkrainbow)
    pltPHI2 = plot(xlab = L"\overline{f}=\frac{f}{f_p}", ylab = L"\phi [rad]", palette=:darkrainbow)

    # Read through text files from all runs
    for run_id ∈ FirstRun:(FirstRun+NoRuns-1)
        Decpath = joinpath(libpath,"SE","$(case_id)","$(run_id)","Decomposition")   # Path to Decomposition folder
        for evID ∈ 1:NoEv[run_id-FirstRun+1]
            # Paths
            evdir = joinpath(case_str,"EV$evID")
            Eventpath = joinpath(Decpath,evdir)
            ReEvpath = joinpath(Decpath,"ReEvent") 
            GRrespath = joinpath(Eventpath,"ERGEEs")
            # fid_pEWG = joinpath(GRrespath,"EWG_norm_pars")
            fid_pGEE = joinpath(ReEvpath,evdir,"GEEs_norm_pars")
            fid_recstats = joinpath(ReEvpath,evdir,"recon_stats")
            fid_theta_fit = joinpath(ReEvpath,evdir,"theta_fit")
            fid_pG = joinpath(GRrespath,"G_pars")
            fid_evpars = joinpath(Eventpath,"ev_pars")
            fid_eta1st = joinpath(Eventpath,"event_lin")
            fid_eta2nd = joinpath(Eventpath,"eta_2nd-")

            # Read EWGs parameters
            # cont = parse_fxw(fid_pEWG, 1)   
            cont = parse_fxw(fid_pGEE, 1) 
            t̅ᶜ, T̅ₒ, A̅ₒ, β̃ = cont[:,1], cont[:,2], cont[:,3], cont[:,4]
            lenT = length(t̅ᶜ)
            cont2 = parse_fxw(fid_pG, 1)     # Read event and GR parameters
            Hₛ, Tₚ, Ω = cont2[1:3]
            ϵₛₛ = Hₛ ./ Tₚ.^2 * 2π/g  # Effective steepness
            cont20 = parse_fxw(fid_theta_fit, 1)     # Read event and GR parameters
            Ωth, ϕ̃ = cont20[1:2]

            # Read parameters event reconstruction stats
            cont10 = parse_fxw(fid_recstats, 1)     
            NMSEᵤ, NMSEₛ = cont10[1], cont10[5]
            push!(allNMSEᵤ, NMSEᵤ)
            push!(allNMSEₛ, NMSEₛ)

            # Read parameters of Gaussian Regression of wave event
            cont0 = parse_fxw(fid_evpars, 1)     # Read event parameters
            T₂₋, ΔTₑᵥ = cont0[4], cont0[5]

            ΔT̅ₑᵥ = ΔTₑᵥ/(ϵₛₛ*T₀ₛ)   # Normalisation of ΔTₑᵥ
            push!(allT₂₋,T₂₋/Tₚ)    # Normalisation of T₂₋
            push!(allΔTₑᵥ, ΔT̅ₑᵥ)
            # push!(allN, lenT/ΔT̅ₑᵥ)
            push!(allN, lenT/(ΔTₑᵥ/T₀ₛ))

            push!(allΩ, Ω)
            push!(allωₚ, 2π/Tₚ)
            push!(maxAₒ, maximum(A̅ₒ))
            push!(allΩth, Ωth)
            push!(allϕ̃, ϕ̃)

            ΣT̅ = 0.0
            for EWG ∈ 1:lenT
                push!(allAₒ,A̅ₒ[EWG])
                push!(allTₒ,T̅ₒ[EWG])
                push!(alltᶜ,t̅ᶜ[EWG])
                push!(alltᶜᵣ,t̅ᶜ[EWG]*Tₚ/T₀ₚ)
                push!(alltᶜₑ,t̅ᶜ[EWG]*Tₚ/nextpow(2,ΔTₑᵥ))
                push!(allβ,β̃[EWG])
                push!(allTₒᵣ,T̅ₒ[EWG]*Tₚ/T₀ₚ)
                push!(allTₒₑ,T̅ₒ[EWG]*Tₚ/nextpow(2,ΔTₑᵥ))
                ΣT̅ += T̅ₒ[EWG]
            end

            # Peak instance intervals
            s_t̅ᶜ = sort(t̅ᶜ)
            for EWG ∈ 1:lenT-1
                push!(allΔtᶜ,s_t̅ᶜ[EWG+1]-s_t̅ᶜ[EWG])
            end

            ## Re-normalise t̅ᶜ to the FOWT dynamics for the Δtᶜ calculation
            # t̅ᶜᵣ = Tₚ*t̅ᶜ./T₀ₛ
            t̅ᶜᵣ = t̅ᶜ.*(Tₚ/T₀ₚ)
            s_t̅ᶜᵣ = sort(t̅ᶜᵣ)
            for EWG ∈ 1:lenT-1
                push!(allΔtᶜᵣ,s_t̅ᶜᵣ[EWG+1]-s_t̅ᶜᵣ[EWG])
            end

            ## Re-normalise t̅ᶜ to the event duration for the Δtᶜ calculation
            t̅ᶜₑ = t̅ᶜ.*(Tₚ/nextpow(2,ΔTₑᵥ))
            s_t̅ᶜₑ = sort(t̅ᶜₑ)
            for EWG ∈ 1:lenT-1
                push!(allΔtᶜₑ,s_t̅ᶜₑ[EWG+1]-s_t̅ᶜₑ[EWG])
            end

            # linfit_β̃ = linear_fit(t̅ᶜ,β̃)
            linfit_β̃ = linear_fit(t̅ᶜᵣ,β̃)
            # linfit_β̃ = linear_fit(t̅ᶜₑ,β̃)
            if !isnan(linfit_β̃[2])
                push!(allcᵦ,linfit_β̃[1])
                push!(allβ̇,linfit_β̃[2])
            end

            T̅metric = push!(T̅metric, ΣT̅*Tₚ/ΔTₑᵥ)

            TotEvID += 1

            # Resulting Gaussian approximation of the envelope
            G̅ = gauss_fun(t̅, A̅ₒ, t̅ᶜ, T̅ₒ)
            allG[:,TotEvID] = G̅[:]

            # Linear spectrum
            cont_1st = parse_fxw(fid_eta1st, 0)     
            time_ev = cont_1st[:,1]
            eta1st = cont_1st[:,2]
            freq_1st, mag_1st,phi_1st,_ = one_side_asp(eta1st, time_ev)

            # Re-sampling spectrum
            itp_sp1 = interpolate(freq_1st, mag_1st, BSplineOrder(4))
            itp_mag_1st = itp_sp1.(fsp)
            # Re-sampling phase
            itp_phi = interpolate(freq_1st, unwrap(phi_1st), BSplineOrder(4))
            itp_phi_1st = itp_phi.(fsp)

            # JONSWAP peak spectral amplitude
            dfⱼ = fsp[2]-fsp[1]
            Ncut = Int(round((1/Tcut - fsp[2])/dfⱼ + 1))
            fⱼ,Sⱼ = spectrum(Hₛ,Tₚ,3.3,Tcut,1/fsp[2],Ncut) # Generate JONSWAP spectrum
            # dfⱼ = abs(fⱼ[end]-fⱼ[1])/(length(fⱼ)-1)
            η̂ = sqrt.(2*Sⱼ*dfⱼ)
            Amax = maximum(η̂)
            Aᴶ = η̂./Amax
            # Sᴶ = 5/16*1/(2π) * Hₛ^2 * Tₚ * exp(-5/4)*3.3*(1-0.287*log(3.3))
            # Aᴶ = sqrt(2*Sᴶ*(fsp[2]-fsp[1]))
            # Scale spectra to JONSWAP
            all_sp1[:, TotEvID] = itp_mag_1st[:]./Amax
            all_phi1[:, TotEvID] = itp_phi_1st[:]

            # Read 2nd minus spectrum
            cont_2nd = parse_fxw(fid_eta2nd, 0)     
            time_ev = cont_2nd[:,1]
            eta2nd = cont_2nd[:,2]
            freq_2nd, mag_2nd,phi_2nd,_ = one_side_asp(eta2nd, time_ev)

            # Re-sampling spectrum
            itp_sp2 = interpolate(freq_2nd, mag_2nd, BSplineOrder(4))
            itp_mag_2nd = itp_sp2.(fsp)
            # Re-sampling phase
            itp_phi = interpolate(freq_2nd, unwrap(phi_2nd), BSplineOrder(4))
            itp_phi_2nd = itp_phi.(fsp)

            # Scale spectra to JONSWAP
            all_sp2[:, TotEvID] = itp_mag_2nd[:]./Amax
            all_phi2[:, TotEvID] = itp_phi_2nd[:]
            fₚ = 1/Tₚ

            plot!(pltG, t̅, G̅, lab=:false, line=:dot, lc=:gray)
            plot!(pltGEE1, [T̅ₒ], [t̅ᶜ], [A̅ₒ], seriestype=:scatter)
            plot!(pltGEE2, [T̅ₒ], [A̅ₒ], seriestype=:scatter, xlim=(0,xlims(pltGEE1)[2]), ylim=(0,zlims(pltGEE1)[2]))
            plot!(pltGEE3, [t̅ᶜ], [T̅ₒ], seriestype=:scatter)
            plot!(pltGEE4, [t̅ᶜ], [A̅ₒ], seriestype=:scatter)
            plot!(pltGEE5, [t̅ᶜ], [β̃], seriestype=:scatter)
            # plot!(pltGEE5, [t̅ᶜ], [unwrap(β̃)], seriestype=:scatter)
            plot!(pltGEE6, TotEvID*ones(Int64,lenT-1), diff(sort(t̅ᶜ)), seriestype=:scatter)
            # plot!(pltGEE6, [TotEvID], [mean(diff(sort(t̅ᶜ)))], seriestype=:scatter)
            # plot!(pltGEE6, [ΔTₑᵥ], [std(diff(sort(t̅ᶜ)))], seriestype=:scatter)
            plot!(pltSP1, fsp./fₚ, itp_mag_1st./Amax, lab=:false, line=:dot, lc=:gray)
            plot!(pltPHI1, fsp./fₚ, itp_phi_1st, lab=:false, line=:dot, lc=:gray)
            plot!(pltSP2, fsp./fₚ, itp_mag_2nd./Amax, lab=:false, line=:dot, lc=:gray)
            plot!(pltPHI2, fsp./fₚ, itp_phi_2nd, lab=:false, line=:dot, lc=:gray)
        end
    end

    push!(ScatterPlots,pltGEE1)
    push!(ScatterPlots,pltGEE2)
    push!(ScatterPlots,pltGEE3)
    push!(ScatterPlots,pltGEE4)
    push!(ScatterPlots,pltGEE5)
    push!(ScatterPlots,pltGEE6)

    Lβ̇ = length(allβ̇)
    if Lβ̇ ≠ TotNoEv
        allβ̇ = [allβ̇; mean(allβ̇)*ones(TotNoEv-Lβ̇)]
        allcᵦ = [allcᵦ; mean(allcᵦ)*ones(TotNoEv-Lβ̇)]
    end

    # Critical Wave Events datasets
    CWE_datasets = [allΩ  allβ̇  allΔTₑᵥ allN maxAₒ]
    # Gaussian Elementary Envelopes' datasets
    GEE_datasets = [allAₒ allTₒ allTₒᵣ allTₒₑ alltᶜ alltᶜᵣ alltᶜₑ allβ]
    # Derivative datasets
    Δt_datasets = [allΔtᶜ allΔtᶜᵣ allΔtᶜₑ]
    # Other datasets
    other_datasets = [allωₚ allT₂₋]
    # θ-fit datasets
    θ_datasets = [allΩth allϕ̃]
    # NMSE
    NMSE = [allNMSEᵤ allNMSEₛ]

    # Mean envelope from all TotNoEv events
    Gmean = mean!(ones(Nₜ,1),allG[:,1:TotEvID])
    plot!(pltG,t̅, Gmean, lw=3, lab="Mean", lc=:red)
    push!(MeanPlots,pltG)

    # Mean spectrum of linear components
    sp1mean = mean!(ones(Nₛ₂,1),all_sp1[:,1:TotEvID])
    sp1mean = sp1mean[:,1]
    fₚᵐ = fsp[findmax(sp1mean)[2]]
    plot!(pltSP1, fsp./fₚᵐ, sp1mean, lw=3, lab="Mean", xlim=(0,4), lc=:red)
    plot!(pltSP1, fⱼ./fₚᵐ, Aᴶ, lw=2, lab="JONSWAP", lc=:green)
    # Mean phase angle of linear components
    phi1mean = mean!(ones(Nₛ₂,1),all_phi1[:,1:TotEvID])
    plot!(pltPHI1, fsp./fₚᵐ, phi1mean, lw=3, lab="Mean", xlim=(0,4), ylim=(-100,100), lc=:red)
    
    plt_FFT1 = plot(pltSP1, pltPHI1, layout = @layout[a b])
    push!(MeanPlots,plt_FFT1)
    # Peak period of mean linear spectrum
    T̅ᵖ₁ = 1/fsp[findmax(sp1mean)[2]] * fₚᵐ

    # Mean spectrum of 2nd- components
    sp2mean = mean!(ones(Nₛ₂,1),all_sp2[:,1:TotEvID])
    sp2mean = sp2mean[:,1]
    plot!(pltSP2, fsp./fₚᵐ, sp2mean, lw=3, lab="Mean", xlim=(0,2), lc=:red)
    # Mean phase angle of 2nd- components
    phi2mean = mean!(ones(Nₛ₂,1),all_phi2[:,1:TotEvID])
    plot!(pltPHI2, fsp./fₚᵐ, phi2mean, lw=3, lab="Mean", xlim=(0,2), ylim=(-100,100), lc=:red)

    plt_FFT2 = plot(pltSP2, pltPHI2, layout = @layout[a b])
    push!(MeanPlots,plt_FFT2)
    # Peak period of mean 2nd- spectrum
    T̅ᵖ₂₋ = 1/fsp[findmax(sp2mean)[2]] *fₚᵐ

    pltSP12 = plot(xlab = L"\overline{f}=\frac{f}{f_p}", ylab = L"A/A^J [-]", palette=[cb[11];cb[4];cb[11];cb[4]])
    plot!(pltSP12, fsp./fₚᵐ, sp1mean, lw=3, lab=L"1_{st}")
    plot!(pltSP12, fsp./fₚᵐ, sp2mean, lw=3, lab=L"2_{nd}^{-}")
    plot!(pltSP12,[1/T̅ᵖ₁ 1/T̅ᵖ₁],[0 maximum(sp1mean)], leg=:false, ls=:dash)
    plot!(pltSP12,[1/T̅ᵖ₂₋ 1/T̅ᵖ₂₋],[0 maximum(sp1mean)], lab=L"\overline{f}_{2^{-}}="*"$(1/T̅ᵖ₂₋)", ls=:dash, xlim=(0,2))
    push!(MeanPlots,pltSP12)

    # Reconstruction of 1st-order component via ifft based on the mean spectrum and phase angle
    H2 = Nₛ₂*sp1mean.*exp.(1im*phi1mean)
    # H2 = Nₛ₂*sp2mean.*exp.(1im*2π*rand(Nₛ₂))
    H2 = vcat(H2,0,conj(H2[end:-1:2]))
    η₁ = real(ifft(H2))
    η₁ = [η₁[Int(Nₜ/2):end]; η₁[1:Int(Nₜ/2-1)]]

    plt_eta1 = plot(t̅, η₁, xlab = L"\overline{t}", ylab = L"\eta_{1st} ~[m]", lw=2)
    # push!(MeanPlots,plt_eta1)

    # Reconstruction of 2nd- component via ifft based on the mean spectrum and phase angle
    H2 = Nₛ₂*sp2mean.*exp.(1im*phi2mean)
    # H2 = Nₛ₂*sp2mean.*exp.(1im*2π*rand(Nₛ₂))
    H2 = vcat(H2,0,conj(H2[end:-1:2]))
    η₂₋ = real(ifft(H2))
    η₂₋ = [η₂₋[Int(Nₜ/2):end]; η₂₋[1:Int(Nₜ/2-1)]]

    plt_eta2 = plot(t̅, η₂₋, xlab = L"\overline{t}", ylab = L"\eta_{2nd} ~[m]", lw=2)
    # push!(MeanPlots,plt_eta2)

    ## Scatter plots of datasets
    pltΩ = plot([allΩ], seriestype=:scatter, legend=:false ,xlab="Event", ylab=L"\Omega=\frac{\tilde{\omega}}{\omega_p}~[-]")
    push!(ScatterPlots,pltΩ)
    pltT2 = plot([allT₂₋], seriestype=:scatter, legend=:false ,xlab="Event", ylab=L"T_{2^-}~[s]")
    push!(ScatterPlots,pltT2)
    pltΔT = plot([allΔTₑᵥ], seriestype=:scatter, legend=:false ,xlab="Event", ylab=L"\overline{\Delta T}_{ev}")
    push!(ScatterPlots,pltΔT)
    pltN = plot([allN], seriestype=:scatter, legend=:false ,xlab="Event", ylab=L"\frac{No WGs}{\overline{\Delta T}_{ev}}")
    push!(ScatterPlots,pltN)
    pltNMSEu = plot([allNMSEᵤ], seriestype=:scatter, legend=:false ,xlab="Event", ylab=L"NMSE_u")
    push!(ScatterPlots,pltNMSEu)
    pltNMSEs = plot([allNMSEₛ], seriestype=:scatter, legend=:false ,xlab="Event", ylab=L"NMSE_s")
    push!(ScatterPlots,pltNMSEs)

    return CWE_datasets, GEE_datasets, Δt_datasets, other_datasets, θ_datasets, T̅ᵖ₂₋, allcᵦ, NMSE, ScatterPlots, MeanPlots
end

function tc_Atc_dist()
    # Just keeping this script here for future reference.
    # Trying the tᶜ-A*tᶜ distribution
    ## Remove tᶜ=0 values to avoid NaN results and also remove outliers
    alltᶜ_nz = Array{Float64}(undef,0)
    iz = Array{Int64}(undef,0)

    for i ∈ 1:length(alltᶜ)
        if alltᶜ[i] ≠ 0 && abs(alltᶜ[i]) < 3*std(alltᶜ)
            push!(alltᶜ_nz, alltᶜ[i])
            push!(iz, i)
        end
    end

    Aotc = allA[iz]./alltᶜ_nz

    Aotc_bins = range(minimum(Aotc), maximum(Aotc), length=Int(round(sqrt(length(Aotc)))))
    hist_Aotc = fit(Histogram, Aotc, Aotc_bins, closed=:right)
    p_Aotc = (hist_Aotc.weights / sum(hist_Aotc.weights))
    plot(Aotc_bins[1:end-1], p_Aotc)

    μᴬᵗ = mean(abs.(Aotc)); σᴬᵗ = std(abs.(Aotc))

    Aotc_fin, ifin = [], []
    for i ∈ 1:length(Aotc)
        if abs(Aotc[i]) < (Aotc_bins[2]-Aotc_bins[1])/2
            push!(Aotc_fin, Aotc[i])
            push!(ifin, i)
        end
    end

    Aotc_fin = Float64.(Aotc_fin)
    alltᶜ_fin = alltᶜ_nz[ifin]

    plot(alltᶜ_fin,Aotc_fin, seriestype=:scatter)#, ylim=(-1,1))
    plot!(sort(alltᶜ_fin), π/2*exp.(-abs.(sort(alltᶜ_fin))).*coth.(sort(alltᶜ_fin)), lw=2)
    # plot!(sort(alltᶜ_fin), exp(1) * sign.(sort(alltᶜ_fin)) .* exp.(-abs.(sort(alltᶜ_fin))), lw=2)
    # plot!(sort(alltᶜ_fin), sign.(sort(alltᶜ_fin)) .* exp.(-sqrt.(abs.(sort(alltᶜ_fin)))), lw=2)

    plot(alltᶜ,allA, seriestype=:scatter)
    plot!(alltᶜ_fin,Aotc_fin.*alltᶜ_fin, seriestype=:scatter)

    histogram2d(alltᶜ_fin,Aotc_fin, normalize=:pdf, show_empty_bins=true, color=:plasma, bins=:sqrt)
    histogram(Aotc_fin, normalize=:pdf, show_empty_bins=true, color=:plasma, bins=:sqrt)

    dataset = Aotc_fin;   dist_type = Cauchy;  Nbins = 2^9
    pdf_values, Aotc_Fit_fin, dist_params, samp_params, hst_plt, QQplt = dist_fit(dataset, dist_type, Nbins)
    plot!(hst_plt,  title="PDF - P(A̅ₒ/t̅ᶜ)",  xlab=L"\frac{\overline{A}_o}{\overline{t}_c}", ylab=L"P(\frac{\overline{A}_o}{\overline{t}_c})")
    FitPlot = plot(hst_plt, QQplt, layout = @layout[a; b])

    dataset = alltᶜ_fin;   dist_type = Normal;  Nbins = 2^9
    pdf_values, tᶜ_Fit_fin, dist_params, samp_params, hst_plt, QQplt = dist_fit(dataset, dist_type, Nbins)
    plot!(hst_plt,  title="PDF - P(t̅ᶜ)", xlab=L"\overline{t}^c", ylab=L"P(\overline{t}^c)")
    FitPlot = plot(hst_plt, QQplt, layout = @layout[a; b])

    JPD_tᶜAtc, Cop_tᶜAtc, plt_cop_tᶜAtc, plt_cop_tᶜAtc_OG = copula2d_fit_eval(GaussianCopula,alltᶜ_fin,Aotc_fin,tᶜ_Fit_fin,Aotc_Fit_fin,2^10,100)
    ### Add labels to the copula density plots
    plot!(plt_cop_tᶜAtc_OG, xlabel=L"\overline{t}^c", ylabel=L"\frac{\overline{A}_o}{\overline{t}_c}")
end

"""
    poly_from_maxima(x_coords, y_coords, zero_crossings)

Coefficients (constant term first) of a polynomial of degree 2n + 1, for n maxima, that
passes through each point (`x_coords[i]`, `y_coords[i]`) with zero slope and a second
derivative of −1 there, and is zero at the two `zero_crossings`.

The 3n + 2 conditions outnumber the 2n + 2 coefficients, so `A \\ B` returns the
least-squares solution: the conditions are met only approximately.
"""
function poly_from_maxima(x_coords::Vector{Float64}, y_coords::Vector{Float64}, zero_crossings::Vector{Float64})
    n = length(x_coords)
    @assert length(y_coords) == n "The number of x-coordinates and y-coordinates must be the same."

    degree = 2n + 1

    # Number of conditions: n for function values, n for first derivatives, n for second derivatives, and 2 for zero crossings
    num_conditions = 3n + 2

    # Initialize the matrix A and vector B
    A = zeros(Float64, num_conditions, degree + 1)
    B = zeros(Float64, num_conditions)

    # Fill the matrix A and vector B
    for i in 1:n
        x_i = x_coords[i]
        y_i = y_coords[i]

        # Function value conditions
        for j in 0:degree
            A[i, j + 1] = x_i^j
        end
        B[i] = y_i

        # Derivative conditions
        for j in 1:degree
            A[n + i, j + 1] = j * x_i^(j - 1)
        end

        # Second derivative conditions (for maxima)
        for j in 2:degree
            A[2n + i, j + 1] = j * (j - 1) * x_i^(j - 2)
        end
        B[2n + i] = -1  # Ensuring the second derivative is negative
    end

    # Fill the matrix A and vector B for zero-crossing conditions
    for (i, x_z) in enumerate(zero_crossings)
        # Zero-crossing conditions: f(x_z) = 0
        for j in 0:degree
            A[3n + i, j + 1] = x_z^j
        end
        B[3n + i] = 0
    end

    # Solve the system of equations
    coefficients = A \ B

    return coefficients
end

function quadratic_with_minimum(P1,P2)
    # We need a quadratic polynomial: ax^2 + bx + c
    # Conditions:
    # 1. f(x1) = y1
    # 2. f(x2) = y2

    x1, y1, x2, y2 = P1[1], P1[2], P2[1], P2[2]
    # Construct the system of equations
    # We need a third condition to determine the three coefficients uniquely.
    # We assume the vertex (minimum) is midway between x1 and x2 for simplicity.
    x_min = (x1 + x2) / 2

    # The derivative at x_min should be zero: f'(x_min) = 0
    # f'(x) = 2ax + b => 2a*x_min + b = 0

    # Construct the matrix A and vector B for the system of equations
    A = [
        x1^2 x1 1
        x2^2 x2 1
        2x_min 1 0
    ]

    B = [y1, y2, 0]

    # Solve the system of equations
    coefficients = A \ B
    a, b, c = coefficients

    # Define the polynomial
    f(x) = a*x^2 + b*x + c

    # Find the minimum point
    x_min_calculated = -b / (2a)
    y_min = f(x_min_calculated)

    return coefficients, x_min_calculated, y_min
end

"""
    fit_quadratic_polynomial(X, Y)

Coefficients `[a, b, c]` of a parabola a x² + b x + c that is zero at `X[1]` and `X[3]`,
equals `Y[2]` at `X[2]` and has zero slope there. `Y[1]` and `Y[3]` are not used.

Four conditions for three coefficients: the result is the least-squares solution, exact
only when `X[2]` is midway between `X[1]` and `X[3]`.
"""
function fit_quadratic_polynomial(X, Y)
    x1, x2, x3 = X
    y1, y2, y3 = Y

    # We need a quadratic polynomial: ax^2 + bx + c
    # Conditions:
    # 1. f(x1) = 0
    # 2. f(x2) = y2
    # 3. f(x3) = 0
    # 4. f'(x2) = 0 (since x2 is a maximum)

    # Construct the matrix A and vector B for the system of equations
    A = [
        x1^2 x1 1
        x2^2 x2 1
        x3^2 x3 1
        2x2 1 0
    ]

    B = [0, y2, 0, 0]

    # Solve the system of equations
    coefficients = A \ B
    a, b, c = coefficients

    return coefficients
end

"""
    moving_average(x, window)

Moving average of `x` over `window` consecutive samples (no padding).

Returns `result, position`: the n − window + 1 averages, and the index in `x` of the centre
of each window (rounded down for an even window).
"""
function moving_average(x::Vector, window::Int)
    n = length(x)
    result = Vector{Float64}(undef, n - window + 1)
    position = Vector{Int64}(undef, n - window + 1)
    for i in 1:(n - window + 1)
        result[i] = mean(x[i:i+window-1])
        position[i] = i + div(window - 1, 2)
    end
    return result, position
end

"""
    fourier_regression(t, x, top_N)

Intended to rebuild `x(t)` from its mean and its `top_N` largest Fourier components.

Returns `real.(ifft(…)), freqs, x_reconstructed`: the reconstruction, the FFT frequencies
[Hz] and the retained complex spectrum. See the known issues: the conjugate components are
not placed at the mirror frequencies, so the reconstruction is not correct in general.
[`fourier_approx`](@ref) does the same job correctly for real signals.
"""
function fourier_regression(t, x, top_N)
    X = fft(x)
    freqs = fftfreq(length(t), 1/(t[2] - t[1]))
    magnitudes = abs.(X)
    sorted_indices = sortperm(magnitudes, rev=true)
    dominant_indices = sorted_indices[2:top_N+1]  # Skip DC
    dominant_freqs = freqs[dominant_indices]

    # Reconstruct using only dominant frequencies
    x_reconstructed = zeros(ComplexF64, length(t))
    x_reconstructed[1] = X[1]  # DC component
    x_reconstructed[dominant_indices] = X[dominant_indices]
    x_reconstructed[end:-1:end-length(dominant_indices)+1] = conj.(X[dominant_indices])

    return real.(ifft(x_reconstructed)), freqs, x_reconstructed
end

"""
    string_to_distribution(dist_name, par1, par2)

Build a `Distributions.jl` distribution from its name and parameters, e.g. as stored in the
databases. Supported names: `Normal`, `Uniform`, `Gamma`, `Beta`, `Weibull`, `LogNormal`,
`InverseGaussian` (two parameters) and `Exponential`, `Rayleigh` (one parameter: `par2` is
ignored). Any other name is an error.
"""
function string_to_distribution(dist_name::String, par1::Float64, par2::Float64)
    if dist_name == "Normal"           return Normal(par1, par2)
    elseif dist_name == "Uniform"      return Uniform(par1, par2)
    elseif dist_name == "Gamma"        return Gamma(par1, par2)
    elseif dist_name == "Beta"         return Beta(par1, par2)
    elseif dist_name == "Weibull"      return Weibull(par1, par2)
    elseif dist_name == "LogNormal"    return LogNormal(par1, par2)
    elseif dist_name == "InverseGaussian" return InverseGaussian(par1, par2)
    elseif dist_name == "Exponential"  return Exponential(par1)
    elseif dist_name == "Rayleigh"     return Rayleigh(par1)
    else
        error("Distribution '$dist_name' not supported")
    end
end