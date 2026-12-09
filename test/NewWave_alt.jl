# NewWave Design Wave Group (Corrected & Vectorized)
using Plots
using DataFrames
using LaTeXStrings
using LinearAlgebra
using DelimitedFiles
using FFTW
using Statistics

include("signal_processing.jl")
include("jonswap.jl")
include("wave_theory.jl")

# Hydrodynamic Parameters
Hₛ, Tₚ, Tᵢ, Tₑ, γ, g = 6.81, 11.94, 32/17, 32, 3.3, 9.81

# Time Vector
dt = 2^-3
tend = 256.0
t = 0.0:dt:tend
M = length(t)
t₀ = tend / 2

# Spectral Discretization
ω⁻ = 2π / Tₑ
ω⁺ = 2π / Tᵢ
dω = 2π / tend
Nₛ = Int(floor((ω⁺ - ω⁻) / dω))

# Target Deterministic Crest Height (e.g., 100-year wave or specific ratio)
# Set explicitly rather than tying to grid resolution N⛛
A_target = 1.86 * Hₛ / 2  # Example: Extreme crest height
# A_target = sqrt(2*m₀*log(Nₛ))

# Generate JONSWAP spectrum
fⱼ, Sⱼ = spectrum(Hₛ, Tₚ, γ, Tᵢ, Tₑ, Nₛ) 
df = fⱼ[2] - fⱼ[1]
ω = 2π .* fⱼ
k = (ω.^2) ./ g   # Deep water dispersion

# Calculate spectral variance m₀
m₀ = sum(Sⱼ .* df)

# Spatial Grid
ωₚ = 2π / Tₚ
kₚ = ωₚ^2 / g
λₚ = 2π / kₚ
c_p = λₚ / Tₚ # Phase speed at the spectral peak
x = range(0, 20*λₚ, length=M)
x₀ = x[end] / 2
χ = x .- x₀
τ = t .- t₀

# Vectorized NewWave Construction
# Time profile at x = x₀
η_t = (A_target / m₀) .* (cos.(-ω * τ')' * (Sⱼ .* df))

# Space profile at t = t₀
η_x = (A_target / m₀) .* (cos.(k * χ')' * (Sⱼ .* df))

# Verification: Crest at t=t₀ and x=x₀ must equal A_target
println("Target Crest Height: ", A_target)
println("Realized Peak (Time Domain): ", maximum(η_t))
println("Realized Peak (Space Domain): ", maximum(η_x))

# Plotting
plot(t, η_t, label=L"\eta(x_0, t)", xlabel=L"t\text{ [s]}", ylabel=L"\eta\text{ [m]}", lw=2)
plot!(x ./ c_p, η_x, label=L"\eta(x, t_0)", ls=:dash, lw=2)