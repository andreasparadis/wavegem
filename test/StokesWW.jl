using Plots, LaTeXStrings, LinearAlgebra, DelimitedFiles
using FFTW.AbstractFFTs,  DSP
using Statistics, Random, Distributions
import ColorSchemes.darkrainbow

gr(fontfamily = "Computer Modern", titlefont = (11, "New Century Schoolbook Bold"))
cb = darkrainbow

include("wave_theory.jl")
include("signal_processing.jl")
include("jonswap.jl")
include("peak_detect.jl")

const d, ρ, g::Float64 = 100.0, 1025.0, 9.81
const T₀ₛ, T₀ₚ, T₀ₕ::Float64 = 113.764, 26.253, 17.354 # FOWT eigenfrequencies (surge, pitch, heave)
Hₛ, Tₚ::Float64 = 8.0, 12.0    # Significant wave height [m], Peak wave period [m]

fwout = false

# A = median(Weibull(7.248,0.845)) * Hₛ
A = Hₛ
Ω = median(LogNormal(0.07, 0.082))
# A = 1 * Hₛ
# Ω = 1
T₂₁ = (T₀ₚ*Ω + Tₚ)/(T₀ₚ*Ω - Tₚ)

H₁, H₂ = A, A
T₁ = T₀ₚ/2 * (T₂₁-1)/T₂₁
T₂ = T₁ * T₂₁
print("T₁=$T₁ \n")
print("T₂=$T₂ \n")

ω₁ = 2π / T₁ 
λ₁⁰ = g/(2*π) * T₁^2
λ₁,_ = dispersion(T₁,d)
υ₁ = λ₁/T₁;     κ₁ = 2π/λ₁

ω₂ = 2π / T₂ 
λ₂⁰ = g/(2*π) * T₂^2
λ₂,_ = dispersion(T₂,d)   
υ₂ = λ₂/T₂;     κ₂ = 2π/λ₂

λw = 4π/(κ₁+κ₂)
Tw = 4π/(ω₁+ω₂)
λg = 4π/(κ₁-κ₂)
Tg = 4π/(ω₁-ω₂)
print("Tw=$Tw \n")
print("Tg=$Tg \n")

Nₜ = 2^12
tₑ = nextpow(2,6*Tg)
dt = tₑ/Nₜ
t = zeros(Float64,Nₜ)
[t[i] = (i-1)*dt for i ∈ 1:Nₜ]

η̂₁ = H₁/2
η̂₂ = H₂/2
θ₁ = -ω₁ * t
θ₂ = -ω₂ * t 

α₁ = coth(κ₁*d)
α₂ = coth(κ₂*d)
Cnum = (2*ω₁*ω₂*(ω₁-ω₂)*(1+α₁*α₂) + ω₁^3*(α₁^2-1) - ω₂^3*(α₂^2-1))*(ω₁-ω₂)*(α₁*α₂-1)
Cden = ω₁^2*(α₁^2-1) - 2*ω₁*ω₂*(α₁*α₂-1) + ω₂^2*(α₂^2-1) + (ω₁^2+ω₂^2) - ω₁*ω₂*(α₁*α₂+1) 
C = Cnum/Cden
Dnum = (2*ω₁*ω₂*(ω₁+ω₂)*(α₁*α₂-1) + ω₁^3*(α₁^2-1) + ω₂^3*(α₂^2-1))*(ω₁+ω₂)*(α₁*α₂+1)
Dden = ω₁^2*(α₁^2-1) - 2*ω₁*ω₂*(α₁*α₂+1) + ω₂^2*(α₂^2-1) - (ω₁^2+ω₂^2) + ω₁*ω₂*(α₁*α₂-1) 
D = Dnum/Dden

η₁ = zeros(Float64,Nₜ)
η₂ = zeros(Float64,Nₜ)
ηᵂᴳ = zeros(Float64,Nₜ)

η₁ = η₁ .+ η̂₁ * cos.(θ₁) .+ η̂₁^2 * κ₁/4 * cosh(κ₁*d)*(2+cosh(2κ₁*d))/sinh(κ₁*d)^3 * cos.(2*θ₁) 
η₂ = η₂ .+ η̂₂ * cos.(θ₂) .+ η̂₂^2 * κ₂/4 * cosh(κ₂*d)*(2+cosh(2κ₂*d))/sinh(κ₂*d)^3 * cos.(2*θ₂) 
η = η₁ .+ η₂ .+ α₁*α₂/(2*g) * (C*cos.(θ₁-θ₂) - D*cos.(θ₁+θ₂))
ηlin = (η̂₁+η̂₂) * cos.(2π/Tg *t).*cos.(2π/Tw *t)
ηᵂᴳ[Int(2^11-floor(2.75*Tg/dt)+50):Int(2^11+floor(2.75*Tg/dt)+50)] = ηlin[Int(2^11-floor(2.75*Tg/dt)+50):Int(2^11+floor(2.75*Tg/dt)+50)]

Nₓ = 2^12
x = collect(range(0,2*λ₁,Nₓ));
ϕ₁ = κ₁*x
η₁ˣ = zeros(Float64,Nₓ)

η₁ˣ = η₁ˣ .+ η̂₁ * cos.(ϕ₁) .+ η̂₁^2 * κ₁/4 * cosh(κ₁*d)*(2+cosh(2κ₁*d))/sinh(κ₁*d)^3 * cos.(2*ϕ₁) 

FR, MAG,_ = one_side_asp(η ,t)
FRlin, MAGlin,_ = one_side_asp(ηlin ,t)

𝓗 = hilbert(ηlin)        
u = abs.(𝓗)

display(plot(t, [η₁ η̂₁*cos.(θ₁)], lab=["Stokes" "Linear"]))
display(plot(t, [η₂ η̂₂*cos.(θ₂)], lab=["Stokes" "Linear"]))
display(plot(x, η, aspect_ratio=1))
display(plot(t, [η ηlin]))

display(plot(t, cos.(θ₁) .* cos.(θ₂)))
plot(FR, MAG, lw=2, lab="Stokes", yscale=:log10)
plot!(FRlin, MAGlin, lab="Linear", yscale=:log10)
display(plot!(xlim=(0,0.5)))

plt_main = plot(title="Idealised Wave Group", xlab="t [s]", ylab="η [m]", palette=[cb[1];cb[11];cb[4];cb[8]])
plot!(t, ηlin, lab="Wave Group", lw=2)
plot!(t, (η̂₁+η̂₂)*cos.(2π/Tg *t), lab = L"T_g", lw=2, ls=:dot)
plot!(t, cos.(2π/Tw *t), lab = L"T_w", lw=2, ls=:dot)
plot!(t,u,lw=2, ls=:dash, lab="Envelope")
display(plt_main)

plt_WG = plot(title="Idealised Wave Group", xlab="t [s]", ylab="η [m]", palette=[cb[1];cb[11];cb[4];cb[8]])
plot!(t, ηᵂᴳ, lab="Wave Group", lw=2)
plot!(t, (η̂₁+η̂₂)*cos.(2π/Tg *t), lab = L"T_g", lw=2, ls=:dot)
display(plt_WG)

if fwout
    wpath = joinpath(pwd(),"library","SE","TotStats","HyperGroup")
    fid = joinpath(wpath,"IWG_$(Int(Hₛ))_$(Int(Tₚ)).Elev")
    open(fid, "w")
    writedlm(fid, [t ηᵂᴳ], '\t')
end
