using Plots, LaTeXStrings, DelimitedFiles, Dates, LinearAlgebra
using FFTW, DSP, Statistics, BSplineKit
import ColorSchemes.darkrainbow

gr(fontfamily = "Computer Modern", titlefont = (11, "New Century Schoolbook Bold"))
cb = darkrainbow

# Include necessary scripts for functions
include("func/text_process.jl");        include("func/directories.jl")
include("func/signal_processing.jl");   include("func/jonswap.jl")
include("func/wave_theory.jl");         include("func/stat_process.jl");

# Methods Definition
mutable struct Wave
    f::Float64
    T::Float64
    ω::Float64
    λ::Float64
    κ::Float64
    υᶜ::Float64
end

#############################################################################################
# Global Variables
const ρ, g::Float64 = 1025.0, 9.81  # Water density [kg/m³], gravity [m/s²]
const Ldom, d::Float64 = 2000.0, 100.0  # [m] Domain length, Water depth
const γ::Float64 = 3.3  # JONSWAP peakedness
const Tcut, Tₑ::Float64 = 32/17, 2^5 # Cut-off period [s], Return period [s]

const pdir::String = "SE" # Parent directory in library folder
const case_str::String = "MaxFair" # Case directory name
const phi_id::Int8 = 0    # Phase shift for decomposition: 0, 1, 2 , 3 == rand(), +π/2, +π, +3π/2
const prb_id::Int8 = 4    # Probe id at phase focusing location
const x⁰, xᵃᶜ, xᶠ::Float64 = 0.0, 500.0, 1000.0  # Wavemaker, amplitude correction and  phase focus locations [m]

global Hₛ, Tₚ = 6.0, 10.0

run_id, evID, correct ::Int8 = 8, 2, 4   # Run ID, Event ID, Correction Iteration
WG ::Int8 = 1    # Wave Group ID (doesn't matter for fWG false)

# Flags
fWG = true  # Individual Wave Group?
fHG = false # Recreate HG as sum of the corrected WGs (when true fWG must be false)
fsacl = false # Switch amplitude correction location to the focus location?   
fwout = true # Write output?
flong = true # Long simulation? Set true or false

# Paths
GlobPaths = paths(pdir, run_id, phi_id, prb_id, flong)
global casedir = GlobPaths[3]
case_id, _, rundir = GlobPaths[2:4]
OW3Drdir, _, Decpath, _, DecFigs, postOFpath, _, OFASTpath = GlobPaths[7:end]
evdir = joinpath(Decpath,case_str,"EV$evID") # Target directory
RCTpath = joinpath(evdir,"RCT")
CorrPath = joinpath(RCTpath,"C$(correct)")
MethodPath = joinpath(CorrPath,"HyperGroup")
TargetsPath = RCTpath[:]
if fWG
    CorrPath = joinpath(RCTpath,"WG$(WG)","C$(correct)")
    MethodPath = CorrPath[:]
    TargetsPath = joinpath(RCTpath,"WG$(WG)")
end
WaveMakerPath = joinpath(CorrPath,"x$(Int(x⁰))")
AmpCorrPath = joinpath(CorrPath,"x$(Int(xᵃᶜ))")
PhaseCorrPath = joinpath(CorrPath,"x$(Int(xᶠ))")
FigPath = joinpath(MethodPath,"Output")

if !isdir(FigPath)
    mkdir(FigPath)
end

Øᵃⁿʸ = Array{Any}(undef,0)
plt_img_names = Array{String}(undef,0)
AllPlots = Øᵃⁿʸ[:]

# Original Wave Event
## Nonlinear
fid = joinpath(evdir,"event") # Time series
fcont = parse_fxw(fid, 1)
time, ηⁿˡⁿ = fcont[:,1], fcont[:,2]  
## Linear
fid = joinpath(evdir,"event_lin") # Time series
fcont = parse_fxw(fid, 1)
ηˡⁱⁿ = fcont[:,2] 

## Wavemaker
fid = joinpath(WaveMakerPath,"eta0") # Time series
fcont = parse_fxw(fid, 1)
twm, ηʷᵐ = fcont[:,1], fcont[:,2]  

fwm, aʷᵐ, ϕʷᵐ, _ = one_side_asp(ηʷᵐ, twm);  ϕʷᵐ = unwrap(ϕʷᵐ)

#############################################################################################
# Amplitude correction location xᵃ - Surface elevation decomposition
sigf = ("eta0", "eta1", "eta2", "eta3") # Signal files for decomposition
fid = joinpath(AmpCorrPath,sigf[1]);  open(fid, "r")  # Reference signal
Xᵃ = readdlm(fid, '\t', Float64, '\n')
t00, A̅00 = Xᵃ[:,1], Xᵃ[:,2]

## Phase shifted signals
∅ = zeros(Float64, length(t00),3);     A̅ = ∅[:,:]
for i ∈ 1:3
    fid = joinpath(AmpCorrPath,sigf[i+1]);    open(fid, "r")
    cont = readdlm(fid, '\t', Float64, '\n');   A̅[:,i] = cont[:,2]
end
A̅05, A̅10, A̅15 = A̅[:,1], A̅[:,2], A̅[:,3]

## Zero pad elevation vectors up to the tstart instance
short_wave = wave_qnts(Tcut,d)
υ⁻, κ⁺, fcut = short_wave.υᶜ, short_wave.κ, 1/Tcut
tstart = round(xᵃᶜ/υ⁻)   # Time for shortest wave to reach the amplitude correction location xᵃᶜ
dt = t00[2]-t00[1]                  # t step
ibeg = Int64(round(tstart/dt))+1    # lower limit
nₜ= length(t00)
𝚶⃗ₜ = zeros(Float32,nₜ)
A̅00[1:ibeg], A̅05[1:ibeg], A̅10[1:ibeg], A̅15[1:ibeg] = (zeros(Float64,ibeg) for _ = 1:4)

# 3rd order decomposition of surface elevation at the amplitude correction location xᵃᶜ
SPEC0, AMPS, ARGS, sig_comps, sig_recon, L, fₚ, pltϕ = decomp_3rd(t00, A̅00, A̅05, A̅10, A̅15)
FR1, Â₀₀, ϕ₀₀ = SPEC0[:,1], SPEC0[:,2], SPEC0[:,3] # Spectral info of signal 0
df = (FR1[end]-FR1[1])/(L/2);   
flb = Int(round((1/Tₑ)/df)+1); fub = Int(round(fcut/df))
FREQ0 = FR1[flb:fub]  
Nₛ = length(FREQ0); 𝚶⃗ₛ = zeros(Float64,Nₛ)

aᵃᶜ = AMPS[flb:fub,1]
ϕᵃᶜ = unwrap(ARGS[flb:fub,1])
ηₐⁿˡⁿ = A̅00[:]            # Nonlinear surface elevation
ηₐˡⁱⁿ = sig_comps[:,1]    # 1st order component

#############################################################################################
# Phase focus location xᶠ - Surface elevation decomposition
sigf = ("eta0", "eta1", "eta2", "eta3") # Signal files for decomposition
fid = joinpath(PhaseCorrPath,sigf[1]);  open(fid, "r")  # Reference signal
Xᶠ = readdlm(fid, '\t', Float64, '\n')
t00, A̅00 = Xᶠ[:,1], Xᶠ[:,2]

## Phase shifted signals
∅ = zeros(Float64, length(t00),3);     A̅ = ∅[:,:]
for i ∈ 1:3
    fid = joinpath(PhaseCorrPath,sigf[i+1]);    open(fid, "r")
    cont = readdlm(fid, '\t', Float64, '\n');   A̅[:,i] = cont[:,2]
end
A̅05, A̅10, A̅15 = A̅[:,1], A̅[:,2], A̅[:,3]

## Zero pad elevation vectors up to the tstart instance
tstart = round(xᶠ/υ⁻)   # Time for shortest wave to reach the phase focus location xᶠ
ibeg = Int64(round(tstart/dt))+1    # lower limit
A̅00[1:ibeg], A̅05[1:ibeg], A̅10[1:ibeg], A̅15[1:ibeg] = (zeros(Float64,ibeg) for _ = 1:4)

# 3rd order decomposition of surface elevation at the focus location xᶠ
SPEC0, AMPS, ARGS, sig_comps, sig_recon, L, fₚ, pltϕ = decomp_3rd(t00, A̅00, A̅05, A̅10, A̅15)
aᶠ = AMPS[flb:fub,1]
ϕᶠ = unwrap(ARGS[flb:fub,1])
aₒᵤₜ_nln = SPEC0[1:fub,2]
ϕₒᵤₜ_nln = unwrap(SPEC0[1:fub,3]) 
ηₒⁿˡⁿ = A̅00[:]            # Nonlinear surface elevation at xᶠ
ηₒˡⁱⁿ = sig_comps[:,1]    # 1st order component at xᶠ

#############################################################################################
## Define same time vector for the original event to match frequency resolution
Lₜ = length(time)
ηₑˡⁱⁿ, ηₑⁿˡⁿ = (𝚶⃗ₜ[:] for _ = 1:2)
# Shift signals
Δtᵗ = xᶠ/υ⁻;     i_shift = Int(round(Δtᵗ/dt))
ηₑˡⁱⁿ[i_shift:i_shift+Lₜ-1] = ηˡⁱⁿ[:]
ηₑⁿˡⁿ[i_shift:i_shift+Lₜ-1] = ηⁿˡⁿ[:]
_, aₑⁿˡⁿ, ϕₑⁿˡⁿ, _ = one_side_asp(ηₑⁿˡⁿ, t00);  ϕₑⁿˡⁿ = unwrap(ϕₑⁿˡⁿ)

#############################################################################################
## Target - Original HyperGroup
fid_a = joinpath(TargetsPath,"a_tgt_HG")
fid_phi = joinpath(TargetsPath,"phi_tgt_HG")
fid_HG = joinpath(RCTpath,"etaHG") # Time series
fid_WG = joinpath(TargetsPath,"eta") # Time series
# fid_WG = joinpath(PhaseCorrPath,"eta0")
if fWG
    fid_a = joinpath(TargetsPath,"a_tgt")
    fid_phi = joinpath(TargetsPath,"phi_tgt")
elseif fHG
    fid_a = joinpath(TargetsPath,"a_tgt_CHG")
    fid_phi = joinpath(TargetsPath,"phi_tgt_CHG")
end
aₜ = readdlm(fid_a, '\n');      aₜ = aₜ[:]
ϕₜ = readdlm(fid_phi, '\n');    ϕₜ = ϕₜ[:]
# fcont = parse_fxw(fid_HG, 0);  ηᴴᴳ = fcont[1:end-1,2] 
fcont = readdlm(fid_WG, '\n');  ηᴴᴳ = fcont[1:end-1] 
ηₜᴴᴳ = ηᴴᴳ[:] 

# Output - Measured from OCW3D simulation 
aₒᵤₜ = aᵃᶜ[:]
if fsacl
    aₒᵤₜ = aᶠ[:]
end
ϕₒᵤₜ = ϕᶠ[:]

ma_window = 5
# a_ratio, i_fr_ma = moving_average(aₜ[:]./aₒᵤₜ[:], ma_window)
a_ratio, i_fr_ma = moving_average(log.(aₜ).-log.(aₒᵤₜ), ma_window)
FR2 = FREQ0[i_fr_ma]

itp_arat = interpolate(FR2, a_ratio, BSplineOrder(4))
aᵣ = itp_arat.(FREQ0)
aᵣ[1:i_fr_ma[1]], aᵣ[i_fr_ma[end]:end] = aᵣ[i_fr_ma[1]]*ones(Float64,i_fr_ma[1]), aᵣ[i_fr_ma[end]]*ones(Float64,Nₛ-i_fr_ma[end]+1)
aᵣ = exp.(aᵣ)

# Amplitude and phase correction
aᵢₙᵖ, ϕᵢₙᵖ = (𝚶⃗ₛ[:] for _ = 1:2)
if correct == 0
    aᵢₙᵖ = aₜ[:]
    ϕᵢₙᵖ = ϕₜ[:]
else
    fid = joinpath(TargetsPath,"C$(correct-1)","a_in")
    aᵢₙᵖ = readdlm(fid, '\n')
    fid = joinpath(TargetsPath,"C$(correct-1)","phi_in")
    ϕᵢₙᵖ = readdlm(fid, '\n')
end

aᵢₙ = aᵢₙᵖ .* aᵣ;   replace!(aᵢₙ, NaN => 0)
ϕᵢₙ = ϕᵢₙᵖ .+ (ϕₜ .- ϕₒᵤₜ)

## Input spectrum and phase at focus locations for next iteration
if fwout
    fid = "a_in" # File name
    open(joinpath(CorrPath,fid), "w")
    writedlm(joinpath(CorrPath,fid), aᵢₙ, '\t')

    fid = "phi_in" # File name
    open(joinpath(CorrPath,fid), "w")
    writedlm(joinpath(CorrPath,fid), ϕᵢₙ, '\t')
end

# Compare correction
## Time history
### Maximum wave height comparison
_, _, Hₜᴴᴳₘₐₓ, t⁻ₜᴴᴳₘₐₓ, tₜᴴᴳₘₐₓ, η⁻ᴴᴳₘₐₓ, η⁺ᴴᴳₘₐₓ, _ = max_wave_height(ηₜᴴᴳ,t00)
_, _, Hₒˡⁱⁿₘₐₓ, t⁻ₒˡⁱⁿₘₐₓ, tₒˡⁱⁿₘₐₓ, η⁻ˡⁱⁿₘₐₓ, η⁺ˡⁱⁿₘₐₓ, _ = max_wave_height(ηₒˡⁱⁿ,t00)
diff_max = (Hₒˡⁱⁿₘₐₓ-Hₜᴴᴳₘₐₓ)/Hₜᴴᴳₘₐₓ * 100  # Percentage difference of highest elevation peak
t_diff = tₜᴴᴳₘₐₓ-tₒˡⁱⁿₘₐₓ    # Time difference between waves
### Cosine Similarity
Na = sqrt(sum(ηₜᴴᴳ.^2));   Nb = sqrt(sum(ηₒˡⁱⁿ.^2))
CSₜ = dot(ηₜᴴᴳ, ηₒˡⁱⁿ) / (Na*Nb) 

## Amplitude spectrum
MSEₛ = sum((aᶠ.-aₜ).^2) / Nₛ
NMSEₛ = MSEₛ/var(aₜ)

## Phase angle
ifp = findmax(aₜ)[2]
fp = FREQ0[ifp]
ϕᵖₒ = mod(rad2deg(ϕₒᵤₜ[ifp]),360)
ϕᵖₜ = mod(rad2deg(ϕₜ[ifp]),360)
phi_err = (ϕᵖₒ-ϕᵖₜ)/ϕᵖₜ * 100

metrics = [t_diff;diff_max;CSₜ;NMSEₛ;phi_err]
println("DT [s], DHmax [%], CSₜ [-], NMSEₛ [-], phi_fp_err [%] =")
for i in 1:length(metrics) 
    println(metrics[i])
end
#############################################################################################
## PLOTS 
# 0: Amplitude spectra correction ratio - Interpolation
plt_ma = plot(xlab="f [Hz]", ylab=L"a_r=\frac{a_{tgt}}{a_{out}}[-]", title="Amplitude spectrum correction")
plot!(FREQ0, aₜ./aₒᵤₜ, lw=2, lab="Original")
# plot!(FR2, a_ratio, lw=2, lab="Moving average")
plot!(FREQ0, aᵣ, lw=2, lab="Interpolation")
push!(AllPlots,plt_ma);    push!(plt_img_names,"AmpCorrection")

# 1: Compare nonlinear surface elevations
plt_nln = plot(t00, ηₜᴴᴳ, lw=2.5, label = L"\eta_t", palette=[cb[8];cb[11]])
plot!(t00, ηₒⁿˡⁿ, lw=1.5, lab = L"\eta_f")
plot!(title = "Nonlinear surface elevation - C$correct", xlab = "t [s]", ylab = "η [m]")
plot!(xlim=(tₒˡⁱⁿₘₐₓ-Lₜ/2*dt,tₒˡⁱⁿₘₐₓ+Lₜ/2*dt))
# plot!(xlim=(0.9*Δtᵗ,1.1*Δtᵗ+Lₜ*dt))
push!(AllPlots,plt_nln);    push!(plt_img_names,"NLN_SEs")

plt_nln_diff = plot(t00, ηₜᴴᴳ.-ηₒⁿˡⁿ, lw=2, label = L"\eta-\eta_f", palette=[cb[5]])
plot!(xlab = "t [s]", ylab = "η [m]")
plot!(xlim=(tₒˡⁱⁿₘₐₓ-Lₜ/2*dt,tₒˡⁱⁿₘₐₓ+Lₜ/2*dt))
# plot!(xlim=(0.9*Δtᵗ,1.1*Δtᵗ+Lₜ*dt))

plt_nln_comp = plot(plt_nln, plt_nln_diff, layout = @layout [a{0.75h} ; b{0.25h}])
push!(AllPlots,plt_nln_comp);    push!(plt_img_names,"NLN_SEs_diff")

# 2: Linear
plt_lin = plot(t00, ηₜᴴᴳ, lw=2.5, xlab = "t [s]", ylab = "η [m]",  label = L"\eta_{t}", palette=[cb[8];cb[11];cb[11]])
plot!(t00, ηₒˡⁱⁿ, lw=1.5, lab = L"\eta_f^{1st}")
plot!(title = "Linear surface elevation - C$correct", ylab = "η [m]")
plot!(plt_lin, [t⁻ₒˡⁱⁿₘₐₓ; tₒˡⁱⁿₘₐₓ], [η⁻ˡⁱⁿₘₐₓ; η⁺ˡⁱⁿₘₐₓ], seriestype=:scatter, ms=3, lab=:false)
annotate!([t⁻ₒˡⁱⁿₘₐₓ-Tₚ], [1.05*η⁺ˡⁱⁿₘₐₓ], text(L"H^{max}="*"$(round(Hₒˡⁱⁿₘₐₓ*10)/10) m", :center, 7))
annotate!([t⁻ₒˡⁱⁿₘₐₓ-Tₚ], [0.9*η⁺ˡⁱⁿₘₐₓ], text(L"\Delta H="*"$(round(diff_max*10)/10) %", :center, 7))
plot!(xlim=(tₒˡⁱⁿₘₐₓ-Lₜ/2*dt,tₒˡⁱⁿₘₐₓ+Lₜ/2*dt))
# plot!(xlim=(0.9*Δtᵗ,1.1*Δtᵗ+Lₜ*dt))
push!(AllPlots,plt_lin);    push!(plt_img_names,"LIN_SEs")

plt_lin_diff = plot(t00, ηₜᴴᴳ.-ηₒˡⁱⁿ, lw=2, label = L"\eta_{tgt}-\eta_f^{1st}", palette=[cb[5]])
plot!(xlab = "t [s]", ylab = "η [m]")
plot!(xlim=(tₒˡⁱⁿₘₐₓ-Lₜ/2*dt,tₒˡⁱⁿₘₐₓ+Lₜ/2*dt))
# plot!(xlim=(0.9*Δtᵗ,1.1*Δtᵗ+Lₜ*dt))

plt_lin_comp = plot(plt_lin, plt_lin_diff, layout = @layout [a{0.75h} ; b{0.25h}])
push!(AllPlots,plt_lin_comp);    push!(plt_img_names,"LIN_SEs_diff")

# 3: Linear + Non-linear corrected run
plt_comp1 = plot(title = "Surface elevation - C$correct", ylab = "η [m]", palette=[cb[8];cb[11]])
plot!(t00, ηₜᴴᴳ, lw=2.5, label = L"\eta_t")
plot!(t00, ηₒˡⁱⁿ, lw=1.5, lab = L"\eta_f^{1st}")
plot!(xlim=(tₒˡⁱⁿₘₐₓ-Lₜ/2*dt,tₒˡⁱⁿₘₐₓ+Lₜ/2*dt))
# plot!(xlim=(0.9*Δtᵗ,1.1*Δtᵗ+Lₜ*dt))

plt_comp2 = plot(xlab = "t [s]", ylab = "η [m]", palette=[cb[8];cb[11]])
plot!(t00, ηₒⁿˡⁿ, lw=1.5, lab = L"\eta_f")
plot!(t00, ηₒˡⁱⁿ, lw=1.5, lab = L"\eta_f^{1st}")
plot!(xlim=(tₒˡⁱⁿₘₐₓ-Lₜ/2*dt,tₒˡⁱⁿₘₐₓ+Lₜ/2*dt))
# plot!(xlim=(0.9*Δtᵗ,1.1*Δtᵗ+Lₜ*dt))

plt_comp = plot(plt_comp1, plt_comp2, layout = @layout [a ; b ])
push!(AllPlots,plt_comp);    push!(plt_img_names,"nln_1st_comp")

# 4: Spectral decomposition
plt_sp = plot(FR1[1:fub], aₒᵤₜ_nln, lw=4, lab=L"A(\eta)", palette=[cb[8];cb[11];cb[5];cb[2];cb[9]])
plot!(FR1[1:fub], AMPS[1:fub,1], line =:solid, lw=3, label = L"\mathbf{1_{st}}")
plot!(FR1[1:fub], AMPS[1:fub,2], line =:solid, lw=2.5, label = L"\mathbf{2_{nd}^{-}}")
plot!(FR1[1:fub], AMPS[1:fub,3], line =:solid, lw=2.5, label = L"\mathbf{2_{nd}^{+}}")
plot!(FR1[1:fub], AMPS[1:fub,4], line =:solid, lw=1.5, label = L"\mathbf{3_{rd}}")
plot!(title = "Spectral Decomposition", ylab = L"A(f)~[m]")
plot!(yscale=:log10, legendcolumns=1)
plot!(ylim=(1e-6,1), minorgrid=true)

plt_args = plot(FR1[1:fub], ϕₒᵤₜ_nln, lw=4, palette=[cb[8];cb[11];cb[5];cb[2];cb[9]], leg=:false)
plot!(FR1[1:fub], unwrap(ARGS[1:fub,1]), line =:solid, lw=3, label = L"\mathbf{1_{st}}")
plot!(FR1[1:fub], unwrap(ARGS[1:fub,2]), line =:solid, lw=2.5, label = L"\mathbf{2_{nd}^{-}}")
plot!(FR1[1:fub], unwrap(ARGS[1:fub,3]), line =:solid, lw=2.5, label = L"\mathbf{2_{nd}^{+}}")
plot!(FR1[1:fub], unwrap(ARGS[1:fub,4]), line =:solid, lw=1.5, label = L"\mathbf{3_{rd}}")
plot!(xlab = L"f~[Hz]", ylab = L"ϕ(f)~[rad]")

plt_dec_spec = plot(plt_sp, plt_args, layout = @layout [a{0.75h} ; b{0.25h}])
# push!(AllPlots,plt_dec_spec);    push!(plt_img_names,"DecompSpec")
push!(AllPlots,plt_sp);    push!(plt_img_names,"DecompAmpSpec")

# 5: Spectral comparisons
# 5a: Nonlinear vs Target
plt_nln_sp = plot(ylab="a [m]", title="Spectral analysis - Nonlinear surface elevation - C$(correct)", palette=[cb[8];cb[11]]) 
plot!(FREQ0, aₜ, lw=2.5, lab="Target")
plot!(FR1[1:fub], aₒᵤₜ_nln, lw=1.5, lab=L"a_f")

plt_nln_arg = plot(xlab="f [Hz]", ylab="ϕ [rad]", palette=[cb[8];cb[11]]) 
plot!(FREQ0, ϕₜ, lw=2.5, lab="Target")
plot!(FR1[1:fub], ϕₒᵤₜ_nln, lw=1.5, lab=L"\phi_{out}")

plt_nln_spec = plot(plt_nln_sp, plt_nln_arg, layout = @layout [a ; b ])
push!(AllPlots,plt_nln_spec);    push!(plt_img_names,"NLN_Spec")

# 5b: Linear vs Target
plt_lin_sp = plot(ylab="a [m]", title="Spectral analysis - Linear component - C$(correct)", palette=[cb[8];cb[11]]) 
plot!(FREQ0, aₜ, lw=2.5, lab=L"a_t")
plot!(FR1[1:fub], AMPS[1:fub,1], lw=1.5, lab=L"a_f")

plt_lin_arg = plot(xlab="f [Hz]", ylab="ϕ [rad]", palette=[cb[8];cb[11]]) 
plot!(FREQ0, ϕₜ, lw=2.5, lab=L"\phi_{tgt}")
plot!(FR1[1:fub], unwrap(ARGS[1:fub,1]), lw=1.5, lab=L"\phi_{out}")

plt_lin_spec = plot(plt_lin_sp, plt_lin_arg, layout = @layout [a ; b ])
push!(AllPlots,plt_lin_spec);    push!(plt_img_names,"LIN_Spec")

# 5c: Linear vs Nonlinear
plt_linvsnln_a = plot(ylab="a [m]", title="Spectral analysis - Nonlinear vs Linear - C$(correct)", palette=[cb[8];cb[11]]) 
plot!(FR1[1:fub], aₒᵤₜ_nln, lw=2, lab=L"a_f")
plot!(FR1[1:fub], AMPS[1:fub,1], lw=1.5, lab=L"a_f^{1st}")

plt_linvsnln_b = plot(xlab="f [Hz]", ylab="ϕ [rad]", palette=[cb[8];cb[11]])
plot!(FR1[1:fub], ϕₒᵤₜ_nln, lw=2, lab=L"\phi_f")
plot!(FR1[1:fub], unwrap(ARGS[1:fub,1]), lw=1.5, lab=L"\phi_f^{1st}")

plt_linvsnln = plot(plt_linvsnln_a, plt_linvsnln_b, layout = @layout [a{0.75h} ; b{0.25h}])
push!(AllPlots,plt_linvsnln);    push!(plt_img_names,"spec_lin_nlin")

# 5d: Target vs In vs Out
plt_corr_sp = plot(ylab="a [m]", title="Amplitude correction and phase focusing", palette=[cb[8];cb[11];cb[5]]) 
plot!(FREQ0, aₜ, lw=3, lab=L"a_{tgt}")
plot!(FREQ0, aₒᵤₜ, lw=2, lab=L"a_{out}")
plot!(FREQ0, aᵢₙ, ls=:dot, lw=2, lab=L"a_{in}")

plt_corr_arg = plot(xlab="f [Hz]", ylab="ϕ [rad]", palette=[cb[8];cb[11];cb[5]]) 
plot!(FREQ0, ϕₜ, lw=3, lab=L"\phi_{tgt}")
plot!(FREQ0, ϕₒᵤₜ, lw=2, lab=L"\phi_{out}")
plot!(FREQ0, ϕᵢₙ, ls=:dot, lw=2, lab=L"\phi_{in}")

plt_corr_spec = plot(plt_corr_sp, plt_corr_arg, layout = @layout [a ; b ])
push!(AllPlots,plt_corr_spec);    push!(plt_img_names,"SpecCorrectA")

# 5e: Spectral difference in vs target
plt_correct_a = plot(ylab="a [m]", title="Corrections", palette=[cb[11]])
plot!(FREQ0, aᵢₙ.-aₜ, lab=L"a_{in}-a_{tgt}")
plt_correct_b = plot(xlab="f [Hz]", ylab="ϕ [rad]", palette=[cb[11]]) 
plot!(FREQ0, ϕᵢₙ.-ϕₜ, lab=L"\phi_{in}-\phi_{tgt}")

plt_correct = plot(plt_correct_a, plt_correct_b, layout = @layout [a ; b ])
push!(AllPlots,plt_correct);    push!(plt_img_names,"SpecCorrectB")

# 5f: Target vs focus vs in
plt_comp_sp = plot(ylab="a [m]", title="Amplitude correction and phase focusing", palette=[cb[8];cb[11];cb[5]]) 
plot!(FREQ0, aₜ, lw=3, lab=L"a_{tgt}")
plot!(FREQ0, aᶠ, lw=2, lab=L"a_{f}")
plot!(FREQ0, aᵢₙ, ls=:dot, lw=2, lab=L"a_{in}")

plt_comp_arg = plot(xlab="f [Hz]", ylab="ϕ [rad]", palette=[cb[8];cb[11];cb[5]]) 
plot!(FREQ0, ϕₜ, lw=3, lab=L"\phi_{tgt}")
plot!(FREQ0, ϕᶠ, lw=2, lab=L"\phi_{f}")
plot!(FREQ0, ϕᵢₙ, ls=:dot, lw=2, lab=L"\phi_{in}")

plt_comp_spec = plot(plt_comp_sp, plt_comp_arg, layout = @layout [a ; b ])
push!(AllPlots,plt_comp_spec);    push!(plt_img_names,"SpecCorrectC")

# 6: Comparison with original CWE - nonlinear surface elevations
plt_nln_comp_ev = plot(t00, ηₑⁿˡⁿ, lw=2.5, label = L"\eta_{ev}", palette=[cb[8];cb[11];cb[5]])
plot!(t00, ηₒⁿˡⁿ, lw=2, lab = L"\eta_f")
plot!(title = "Nonlinear surface elevations - C$correct", xlab = "t [s]", ylab = "η [m]")
# plot!(xlim=(0.9*Δtᵗ,1.1*Δtᵗ+Lₜ*dt))
plot!(xlim=(tₒˡⁱⁿₘₐₓ-Lₜ/2*dt,tₒˡⁱⁿₘₐₓ+Lₜ/2*dt))
push!(AllPlots,plt_nln_comp_ev);    push!(plt_img_names,"NLN_comp_OG_event")

# 7: Comparison with original CWE - nonlinear surface elevation and spectrum
plt_comp_ev_a = plot(t00, ηₑⁿˡⁿ, lw=2.5, label = "CWE", palette=[cb[8];cb[11];cb[5]])
plot!(t00, ηₒⁿˡⁿ, lw=2, lab = "CHG")
plot!(title = "Critical Wave Event vs Corrected Hyper-Group", xlab = "t [s]", ylab = "η [m]")
plot!(xlim=(0.9*Δtᵗ,1.1*Δtᵗ+Lₜ*dt))

plt_comp_ev_b = plot(xlab = "f [Hz]",ylab="a [m]", palette=[cb[8];cb[11]]) 
plot!(FR1[1:fub], aₑⁿˡⁿ[1:fub], lw=2.5, lab="CWE")
plot!(FR1[1:fub], aₒᵤₜ_nln, lw=1.5, lab=L"CHG")

plt_comp_ev = plot(plt_comp_ev_a, plt_comp_ev_b, layout = @layout [a ; b ])
push!(AllPlots,plt_comp_ev);    push!(plt_img_names,"NLN_CWEvsCHG")

# 8: Comparison with original CWE - linear surface elevations
plt_lin_comp_ev = plot!(title = "Linear surface elevations - C$correct", ylab = "η [m]", palette=[cb[4];cb[11]])
plot(t00, ηₑˡⁱⁿ, lw=2, ls=:dot, label = L"\eta_{og}")
plot!(t00, ηᴴᴳ, lw=2, lab = L"\eta_{HG}")
plot!(t00, ηₒˡⁱⁿ, lw=2.5, lab = L"\eta_f")
# plot!(xlim=(0.9*Δtᵗ,1.1*Δtᵗ+Lₜ*dt))
plot!(xlim=(tₒˡⁱⁿₘₐₓ-Lₜ/2*dt,tₒˡⁱⁿₘₐₓ+Lₜ/2*dt))

# plt_lin_comp_ev_a = plot(title = "Linear surface elevations - C$correct", ylab = "η [m]", palette=[cb[8];cb[1]])
# plot!(t00, ηₑˡⁱⁿ, lw=2.5, label = L"\eta_{ev}")
# plot!(t00, ηᴴᴳ, lw=1.5, lab = L"\eta_{t}")
# plot!(xlim=(0.95*Δtᵗ,1.05*Δtᵗ+Lₜ*dt))
# # plot!(xlim=(tₒˡⁱⁿₘₐₓ-Lₜ/2*dt,tₒˡⁱⁿₘₐₓ+Lₜ/2*dt))

# plt_lin_comp_ev_b = plot(xlab = "t [s]", ylab = "η [m]", palette=[cb[8];cb[11]])
# plot!(t00, ηₑˡⁱⁿ, lw=2.5, label = L"\eta_{ev}")
# plot!(t00, ηₒˡⁱⁿ, lw=1.5, lab = L"\eta_f")
# plot!(xlim=(0.95*Δtᵗ,1.05*Δtᵗ+Lₜ*dt))
# # plot!(xlim=(tₒˡⁱⁿₘₐₓ-Lₜ/2*dt,tₒˡⁱⁿₘₐₓ+Lₜ/2*dt))

# plt_lin_comp_ev = plot(plt_lin_comp_ev_a, plt_lin_comp_ev_b, layout = @layout [a ; b ])
push!(AllPlots,plt_lin_comp_ev);    push!(plt_img_names,"LIN_comp_OG_event")

for i ∈ 1:length(AllPlots)
    display(AllPlots[i])
end

if fwout
    for i ∈ 1:length(AllPlots)  
        savefig(AllPlots[i],joinpath(FigPath,"$(plt_img_names[i]).png"))
        savefig(AllPlots[i],joinpath(FigPath,"$(plt_img_names[i]).svg"))
    end
end
