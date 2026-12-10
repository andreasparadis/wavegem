using Plots, LaTeXStrings, DelimitedFiles, Dates, LinearAlgebra
using FFTW, DSP, Statistics, BSplineKit
using ContinuousWavelets
using CurveFit: linear_fit
import ColorSchemes.darkrainbow

gr(fontfamily = "Computer Modern", titlefont = (11, "New Century Schoolbook Bold"))
cb = darkrainbow

# Include necessary scripts for functions
include("func/text_process.jl");    include("func/directories.jl")
include("func/signal_processing.jl");   include("func/stat_process.jl");
include("func/jonswap.jl")
include("func/wave_theory.jl")
#############################################################################################
# Methods Definition
mutable struct Wave 
    f::Float64
    T::Float64
    ω::Float64
    λ::Float64
    κ::Float64
    υᶜ::Float64
end

# Global Variables
const ρ, g::Float64 = 1025.0, 9.81  # Water density [kg/m³], gravity [m/s²]
const Ldom, d::Float64 = 2000.0, 100.0  # [m] Domain length, Water depth
const γ::Float64 = 3.3  # JONSWAP peakedness
const Tcut, Tₑ::Float64 = 32/17, 2^5 # Cut-off period [s], Return period [s]

const pdir::String = "SE" # Parent directory in library folder
const case_str::String = "MaxFair" # Case directory name
const phi_id::Int8 = 0    # Phase shift for decomposition: 0, 1, 2 , 3 == rand(), +π/2, +π, +3π/2
const prb_id::Int8 = 4    # Probe id at phase focusing location
const x⁰, xᶠ, xᵃᶜ::Float64 = 0.0, 1000.0, 100.0  # Wavemaker, phase focus and amplitude correction locations [m]

# Flags
flong = true # Long simulation? Set true or false
fplot = true # Show all plots?

global Hₛ = 6.0
global Tₚ = 10.0
# global Hₛ = cases[i,1]
# global Tₚ = cases[i,2]

run_id, evID, correct::Int8 = 8, 2, 5

# Paths
GlobPaths = paths(pdir, run_id, phi_id, prb_id, flong)
global casedir = GlobPaths[3]
case_id, _, rundir = GlobPaths[2:4]
OW3Drdir, _, Decpath, _, DecFigs, postOFpath, _, OFASTpath = GlobPaths[7:end]
evdir = joinpath(Decpath,case_str,"EV$evID") # Target directory
RCTpath = joinpath(evdir,"RCT")
CorrPath = joinpath(RCTpath,"C$(correct)")
AmpCorrPath = joinpath(CorrPath,"x100")
PhaseCorrPath = joinpath(CorrPath,"x1000")

if !isdir(RCTpath)
    mkdir(RCTpath)
end
if !isdir(CorrPath)
    mkdir(CorrPath)
end

FigPath = joinpath(CorrPath,"Method_C","Input")
Øᵃⁿʸ = Array{Any}(undef,0)
plt_img_names = Array{String}(undef,0)
AllPlots = Øᵃⁿʸ[:]

# Define wavelet and scales
c = wavelet(Morlet(π), β=2)
fc = 0.8125
# Define frequency range of interest (in Hz)
f_min = 2^(-5)
f_max = 17/16
# Calculate corresponding scales
Δt = 0.125*2
a_min = floor(fc / (f_max * Δt))
a_max = floor(fc / (f_min * Δt))

#############################################################################################
# Read 1st order decomposition file
fid = joinpath(evdir,"event_lin") # Time series
fcont = parse_fxw(fid, 1)
time = fcont[:,1];  eta = fcont[:,2]  
nₜ = length(time)  # Original length of time vector
dt = (time[end]-time[1])/(nₜ-1)     # Time step
ω⁻, ω⁺, f⁻, f⁺ = 2π/Tₑ, 2π/Tcut, 1/Tₑ, 1/Tcut  

# Hilbert transform and envelope of surface elevation
u, θ, ωᴴ, ω̅ᵢₙₛₜ,_ = inst_freq_extra(eta,time)

expθ = exp.(1im*θ)
# expωᴴ = exp.(-1im*ωᴴ.*time)
expωᴴ = exp.(-1im*ω̅ᵢₙₛₜ.*time)
expϕ = expθ ./ expωᴴ           # exp(iϕ) = exp(iθ)/exp(-iωt) = exp(iθ)*exp(iωt)
ϕᴴ = real(-1im*log.(expϕ))
ϕᴴ = unwrap(ϕᴴ)

phi_fit = linear_fit(time,ϕᴴ)
ωᶠⁱᵗ = phi_fit[2]    # ϕ = ω⁺*t + β
βᶠⁱᵗ = phi_fit[1]
ω̃ = ωᶠⁱᵗ - ω̅ᵢₙₛₜ

ηᴴ = real.(u.*exp.(1im*(ϕᴴ.-ωᴴ.*time)))
# ηᴴ = real.(u.*exp.(1im*(ϕᴴ.-ω̅ᵢₙₛₜ.*time)))
# ηᴴ = u.*real.(exp.(1im*(ω̃*time.+βᶠⁱᵗ)))
# ηᴴ = real.(u.*expϕ.*expωᴴ)
# ηᴴ = real.(u.*expθ)

# η¹ = u.*real.(exp.(1im*(ω̃*time.+βᶠⁱᵗ)))

# plt_Htrick = plot(xlab="t [s]", ylab="η [m]", palette=[cb[8];cb[11]])
# plot!(time, eta, lab=L"\eta_{OG}")
# plot!(time, η¹, lab=L"\eta_{\tilde{\omega}}")
# push!(AllPlots,plt_Htrick);    push!(plt_img_names,"HilbertTrick")

# Low-pass filtering of envelope
# fcˡᵖ = f⁺
# fₛˡᵖ = round(1/dt)
# Ntaps = nextpow(2,fₛˡᵖ/fcˡᵖ)   # No of taps
# # u = low_pass_filter(uᵢ,fcˡᵖ,fₛˡᵖ,Ntaps)
# η = low_pass_filter(ηˡⁱⁿ,fcˡᵖ,fₛˡᵖ,Ntaps)

# η¹ = real.(u.*exp.(1im*θ))

# plt_env = plot(xlab="t [s]", ylab="η [m]", palette=[cb[8];cb[11]])
# plot!(time, ηⁱ, lab=L"\eta_{init}")
# plot!(time, η¹, lab=L"\eta_{H}")
# display(plt_env)

# Calculate recreation duration
short_wave = wave_qnts(Tcut,d)
υ⁻ = short_wave.υᶜ
κ⁺ = short_wave.κ
λ⁻ = short_wave.λ
max_kd = κ⁺*d

tₑ = nextpow(2,2*Ldom/υ⁻)   # [s] Simulation duration
Nₜ = Int(tₑ/dt)
𝚶⃗ₜ = zeros(Float32,Nₜ)

t, ηˡⁱⁿ, ηʷᵐ, ηʷᵐ₀₅, ηʷᵐ₁₀, ηʷᵐ₁₅, ηᶠ, ηᴼᴳ, ηₜ = (𝚶⃗ₜ[:] for _ = 1:9)
[t[i] = (i-1)*dt for i ∈ 1:Nₜ]

t_shift = Ldom/υ⁻
# t_shift = xᶠ/υ⁻
# t_shift = 2*Ldom/υ⁻
# t_shift = 0
i_shift = Int(round(t_shift/dt)+1)
ηˡⁱⁿ[i_shift:i_shift+nₜ-1] = eta[:]
# ηˡⁱⁿ[i_shift:i_shift+nₜ-1] = η¹[:]

#############################################################################################
# Definition of target spectrum
## Spectral analysis
FREQ0, Â0, ARG0, df, _, Nfft, _ = one_side_asp(ηˡⁱⁿ, t; norm=:padded)   # synthesised below as Σ a cos(ωt+ϕ)
ARG0 = unwrap(ARG0)
## Frequency limits
iₑ, icut = Int(round(f⁻/df)+1), Int(round(f⁺/df)) 
fₑ, fcut = FREQ0[iₑ], FREQ0[icut]
fⱼ = FREQ0[iₑ:icut];    Nₛ = length(fⱼ);    
Tⱼ, ωⱼ = 1 ./ fⱼ, 2π * fⱼ

𝚶⃗ₛ = zeros(Float32,Nₛ)

flow, fhigh = 1/Tₑ, 3*1/Tₚ
ilow, ihigh = Int(round(flow/df)+1), Int(round(fhigh/df))
Â0[1:ilow] = zeros(Float32,ilow)
Â0[ihigh:end] = zeros(Float32,length(FREQ0)-ihigh+1)

## Interpolation within defined frequency limits
itp_sp = interpolate(FREQ0, Â0, BSplineOrder(4))
itp_phi = interpolate(FREQ0, ARG0, BSplineOrder(4))

# Target spectrum and phase angle at focus location
aₜ = itp_sp.(fⱼ)
ϕₜ = itp_phi.(fⱼ)

for m ∈ 1:Nₛ
    θₜ = ωⱼ[m]*t .+ ϕₜ[m]
    csθₜ = cos.(θₜ)

    ηₜ[:] += aₜ[m] * csθₜ
end

FR, At, ARGt, dft, _, NFt, _ = one_side_asp(ηₜ, t; norm=:padded)
aₜ = At[iₑ:icut]
ϕₜ = unwrap(ARGt[iₑ:icut]) 

# Input spectrum and phase 
aᵢₙ, ϕᵢₙ = (𝚶⃗ₛ[:] for _ = 1:2)
if correct == 0
    aᵢₙ = aₜ[:]
    ϕᵢₙ = ϕₜ[:]
else
    fid = joinpath(RCTpath,"C$(correct-1)","a_in")
    aᵢₙ = readdlm(fid, '\n')
    fid = joinpath(RCTpath,"C$(correct-1)","phi_in")
    ϕᵢₙ = readdlm(fid, '\n')
end

#############################################################################################
# Definition of wavemaker signal
## Phase correction for wavemaker spectrum
κⱼ = 𝚶⃗ₛ[:]
for i ∈ 1:Nₛ
    wave_i = wave_qnts(Tⱼ[i],d)
    κⱼ[i] = wave_i.κ
end
Δϕ = κⱼ*(xᶠ-x⁰)
ϕʷᵐ = ϕᵢₙ .+ Δϕ
aʷᵐ = aᵢₙ[:]

## Time series at wavemaker and focus location
long_wave = wave_qnts(Tₑ,d)
υ⁺ = long_wave.υᶜ
λ⁺ = long_wave.λ

for m ∈ 1:Nₛ
    θʷᵐ = ωⱼ[m]*t .+ ϕʷᵐ[m]
    csθʷᵐ = cos.(θʷᵐ)
    θᶠ = ωⱼ[m]*t .+ ϕᵢₙ[m]
    csθᶠ = cos.(θᶠ)

    ηʷᵐ[:] += aʷᵐ[m] * csθʷᵐ
    ηʷᵐ₀₅[:] += aʷᵐ[m] * cos.(θʷᵐ.+π/2)
    ηʷᵐ₁₀[:] += aʷᵐ[m] * cos.(θʷᵐ.+π)
    ηʷᵐ₁₅[:] += aʷᵐ[m] * cos.(θʷᵐ.+3*π/2)
    ηᶠ[:] += aᵢₙ[m] * csθᶠ
end
# for m ∈ 1:length(FREQ0)
#     wave_i = wave_qnts(1/FREQ0[m],d)
#     κ = wave_i.κ
#     θᴼᴳ = 2π*FREQ0[m]*t .+ ARG0[m]
#     csθᴼᴳ = cos.(θᴼᴳ)
#     ηᴼᴳ[:] += Â0[m] * csθᴼᴳ
# end

Ff, Âf, ARGf, _ = one_side_asp(ηᶠ, t) 
Fwm, Âwm, ARGwm, _ = one_side_asp(ηʷᵐ, t) 

#############################################################################################
# Wavelet analysis of wavemaker signal 
cwt_result = cwt(ηʷᵐ, c)
amplitude = abs.(cwt_result)
power = amplitude.^2

## Convert scales to frequencies
scl = exp10.(range(log10(a_min), log10(a_max), length=size(power)[2]))
freqs = sort(fc ./ (scl * dt))

## Compute time-localized energy
power = power./scl'
energy = dropdims(sum(power, dims=2), dims=2)

hmap_wlet = heatmap(t, freqs, amplitude',
        xlabel="t [s]", ylabel="f [Hz]", 
        title="Wavelet Amplitude Spectrum",
        c=:jet, colorbar_title="Amplitude")

push!(AllPlots,hmap_wlet);    push!(plt_img_names,"WaveletHeatmap")

# Plot time-localized energy
plt_wlet_energy = plot(xlabel="t [s]", title="Time-Localized Energy", palette=[cb[11];cb[4];cb[8];cb[1]]) 
plot!(plt_wlet_energy, t, energy,  lab=L"\frac{E}{E_{max}}", lw=2)
push!(AllPlots,plt_wlet_energy);    push!(plt_img_names,"WaveletEnergy")

#############################################################################################
# Write OCW3D input
OCW3D_catdir = joinpath(OW3Drdir,case_str)
if !isdir(OCW3D_catdir)
    mkdir(OCW3D_catdir)
end
OCW3D_evdir = joinpath(OCW3D_catdir,"EV$evID")
if !isdir(OCW3D_evdir)
    mkdir(OCW3D_evdir)
end
OCW3D_corrdir = joinpath(OCW3D_evdir,"C$correct")
if !isdir(OCW3D_corrdir)
    mkdir(OCW3D_corrdir)
    mkdir(joinpath(OCW3D_corrdir,"0"))
    mkdir(joinpath(OCW3D_corrdir,"1"))
    mkdir(joinpath(OCW3D_corrdir,"2"))
    mkdir(joinpath(OCW3D_corrdir,"3"))
end

#############################################################################################
# Spatial discretisation for OCW3D simulation
## x-axis
dx = floor(λ⁻/2*10)/10  # dx = round(dt*υ⁺/Cr *10)/10
Cr = dt*υ⁺/dx
Nₓ = Int64(round(Ldom/dx))+1
dx = Ldom/(Nₓ-1)    # SR = λ⁻/dx
## z-axis   
dz = 2*dx;  Nz = Int64(round(d/dz))+1

#############################################################################################
# Write output files
if correct == 0
    ## Target spectrum and phase at focus location
    fid = "a_tgt" # File name
    open(joinpath(RCTpath,fid), "w")
    writedlm(joinpath(RCTpath,fid), aₜ, '\t')

    fid = "phi_tgt" # File name
    open(joinpath(RCTpath,fid), "w")
    writedlm(joinpath(RCTpath,fid), ϕₜ, '\t')
end

## Input spectrum

## Surface elevation for OW3D wave file input (no time column)
fid = "eta" # File name
fout = "OceanWave3D.inp"
### 0
head_o3d = ["# $(Hₛ)m_$(Tₚ)s_EV$(evID)_ϕ0" " "] # Output files header
open(joinpath(OCW3D_corrdir,"0",fid), "w")
writedlm(joinpath(OCW3D_corrdir,"0",fid), [head_o3d[1]; dt; ηʷᵐ], '\t')
write_ow3d_inp_alt(joinpath(OCW3D_corrdir,"0"), fid, Ldom, dx, Nz, tₑ, Nₜ, max_kd, λ⁺, fout)
### +π/2
head_o3d = ["# $(Hₛ)m_$(Tₚ)s_EV$(evID)_ϕ1" " "] # Output files header
open(joinpath(OCW3D_corrdir,"1",fid), "w")
writedlm(joinpath(OCW3D_corrdir,"1",fid), [head_o3d[1]; dt; ηʷᵐ₀₅], '\t')
write_ow3d_inp_alt(joinpath(OCW3D_corrdir,"1"), fid, Ldom, dx, Nz, tₑ, Nₜ, max_kd, λ⁺, fout)
### +π
head_o3d = ["# $(Hₛ)m_$(Tₚ)s_EV$(evID)_ϕ2" " "] # Output files header
open(joinpath(OCW3D_corrdir,"2",fid), "w")
writedlm(joinpath(OCW3D_corrdir,"2",fid), [head_o3d[1]; dt; ηʷᵐ₁₀], '\t')
write_ow3d_inp_alt(joinpath(OCW3D_corrdir,"2"), fid, Ldom, dx, Nz, tₑ, Nₜ, max_kd, λ⁺, fout)
### +3π/2
head_o3d = ["# $(Hₛ)m_$(Tₚ)s_EV$(evID)_ϕ3" " "] # Output files header
open(joinpath(OCW3D_corrdir,"3",fid), "w")
writedlm(joinpath(OCW3D_corrdir,"3",fid), [head_o3d[1]; dt; ηʷᵐ₁₅], '\t')
write_ow3d_inp_alt(joinpath(OCW3D_corrdir,"3"), fid, Ldom, dx, Nz, tₑ, Nₜ, max_kd, λ⁺, fout)

############################################################################################################
# PLOTS
plt1a= plot(xlab="f [Hz]", ylab="a [m]", palette=[cb[8];cb[11];cb[5]]) 
plot!(FREQ0[iₑ:icut], Â0[iₑ:icut], lab="Initial")
plot!(fⱼ, aₜ, ls=:dot, lw=2, lab="Target")
plot!(fⱼ, aʷᵐ, lab="Wavemaker")

plt1b = plot(xlab="f [Hz]", ylab="ϕ [rad]", palette=[cb[8];cb[11];cb[5]])
plot!(FREQ0[iₑ:icut], ARG0[iₑ:icut], lw=2, lab="Initial")
plot!(fⱼ, ϕₜ, ls=:dash, lab="Target")
plot!(fⱼ, ϕʷᵐ, lab="Wavemaker")

plt_spec = plot(plt1a, plt1b, layout = @layout [a ; b ])
push!(AllPlots,plt_spec);    push!(plt_img_names,"SpectralComparison")

plt2 = plot(xlab="t [s]", ylab="η [m]", palette=[cb[8];cb[11]])
plot!(t, ηʷᵐ, lab=L"\eta(x_0)")
plot!(t, ηᶠ, lab=L"\eta(x_f)")
push!(AllPlots,plt2);    push!(plt_img_names,"WavemakerVSFocusSignals")

plt3 = plot(xlab="t [s]", ylab="η [m]", palette=[cb[8];cb[11];cb[5]])
plot!(t, ηˡⁱⁿ, lab="Initial", lw=2)
# plot!(t, ηᴼᴳ, lab="Reconstruction", ls=:dot, lw=2)
plot!(t, ηᶠ, lab="LinRecon", ls=:dot, lw=2)
plot!(xlim=(ceil(t_shift)-50,round(t_shift+time[end])+50))
push!(AllPlots,plt3);    push!(plt_img_names,"PredictedFocusSignal")

plt4 = plot(xlab="t [s]", ylab="η [m]", palette=[cb[8];cb[11];cb[5];cb[2]])
plot!(t, ηʷᵐ)
plot!(t, ηʷᵐ₀₅)
plot!(t, ηʷᵐ₁₀)
plot!(t, ηʷᵐ₁₅)
# plot!(xlim=(750,1250))

push!(AllPlots,plt4);    push!(plt_img_names,"Wavemaker_4waves")

for i ∈ 1:length(AllPlots)
    display(AllPlots[i])
end

if fplot
    for i ∈ 1:length(AllPlots)  
        savefig(AllPlots[i],joinpath(FigPath,"$(plt_img_names[i]).png"))
        savefig(AllPlots[i],joinpath(FigPath,"$(plt_img_names[i]).svg"))
    end
end