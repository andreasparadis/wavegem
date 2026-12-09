using Plots, LaTeXStrings, LinearAlgebra
using FFTW, DSP, Random, BSplineKit
import ColorSchemes.darkrainbow

gr(fontfamily = "Computer Modern", titlefont = (11, "New Century Schoolbook Bold"))
cb = darkrainbow

# Include necessary scripts for functions
include("signal_processing.jl")

###########################################################################
tₑ = 10.0    # [s] Simulation duration
dtᵢ = 0.01
Nₜ = Int64(round(tₑ/dtᵢ))+1
tᵢ = zeros(Float64,Nₜ)
[tᵢ[i] = (i-1)*dtᵢ for i ∈ 1:Nₜ]

f₁ = 1.0;   ω₁ = 2π*f₁
f₂ = 3.0;   ω₂ = 2π*f₂
A₁ = 6.0;  A₂ = 2.0

# Define signal
xᵢ = A₁ * exp.(im*ω₁.*tᵢ) .+ A₂ * exp.(im*ω₂.*tᵢ)
ϕᵢ = angle.(xᵢ)
xᵢ = real(xᵢ)

# Re-sampling
fₛᵢ = 1/dtᵢ      # [Hz] Sampling frequency
Nf = nextpow(2,Int64(round(tₑ*fₛᵢ+1)))    # No of frequency components
fₛ = (Nf-1)/tₑ   # [Hz] Sampling frequency
dfᵢ = 1/tₑ       # Frequency resolution
fᶜ = fₛ/2       # [Hz] Cut-off frequency

dt = 1/fₛ
L = Int64(round(tₑ/dt))+1   # Length of the time signal
t = zeros(Float64,L)
[t[i] = (i-1)*dt for i ∈ 1:L]

itp_xᵢ = interpolate(tᵢ, xᵢ, BSplineOrder(4))
x = itp_xᵢ.(t)
ϕ = angle.(x)

# FFT
Nfft = nextpow(2,L)+1   # Length of FFT (power of 2)
y = zeros(Float64,Nfft) # Zero-padding of signal
y[1:L] = x[:]

H = fft(real(y))            # FFT of the signal
FR2 = fftfreq(Nfft,fₛ)    # frequency range
P2 = abs.(H)/Nfft           # Double-sided spectrum
ϕ₂ = angle.(H)

# Single sided spectrum 
Nfft1 = Int((Nfft-1)/2)
FR1 = range(0,fₛ/2,Nfft1)
FR1 = collect(FR1)
df = (FR1[end]-FR1[1])/(Nfft1-1)

P1 = P2[1:Nfft1]               # single sided spectrum 
P1[2:end-1] = 2*P1[2:end-1] # f > 0 
ϕ₁ = ϕ₂[1:Nfft1]               # Single-sided phase angle      

# Inverse FFT
H2 = Nfft1*P1.*exp.(1im*ϕ₁)
H2 = vcat(H2,0,conj(H2[end:-1:2]))
# X = real(ifft(H))
X = real(ifft(H2))

# Plots
# 1: Time signal 
plt_x = plot(xlab=L"t~[s]", ylab=L"A~[m]", palette=[cb[11];cb[4]], minorgrid=true)
plot!(t, x, lab=L"x(t)", lw=2)

# 2: Single-sided spectrum
plt_SP1 = plot(xlab=L"f~[Hz]", ylab=L"A~[m]", palette=[cb[11];cb[4]], minorgrid=true)
plot!(FR1,P1, lab="1-sided")
plot!(xlim=(0,fᶜ))

# 3: Double-sided spectrum
plt_SP2 = plot(xlab=L"f~[Hz]", ylab=L"A~[m]", palette=[cb[11];cb[4]], minorgrid=true)
plot!(FR2,P2, lab="2-sided")

# 4: Phase angles
plt_ϕ = plot(xlab=L"t~[s]", ylab=L"ϕ~[rad]", palette=[cb[11];cb[4]], minorgrid=true)
plot!(t,ϕ, lab="Signal phase")

plt_ϕ₁ = plot(xlab=L"f~[Hz]", ylab=L"ϕ~[rad]", palette=[cb[11];cb[4]], minorgrid=true)
plot!(FR1,unwrap(ϕ₁))
plot!(xlim=(0,fᶜ))

# 5: TIme signal through ifft
plt_ifft = plot(xlab=L"t~[s]", ylab=L"A~[m]", palette=[cb[11];cb[4]], minorgrid=true)
plot!(t, x, lab=L"x(t)", lw=2)
plot!(t, X, lab=L"X(t)", lw=2, line=:dash)

display(plt_x)
display(plt_SP2)
display(plt_SP1)
display(plt_ϕ)
display(plt_ϕ₁)
display(plt_ifft)


# pt = (3,9) #where to place the marker

# #Add a single point using marker formatted as desired:
# plot!([pt[1]],[pt[2]], markershape=:plus,
# 	markercolor=:grey, markerstrokecolor=:black, markerstrokewidth=3,
# 	markersize=10
# )

# #Annotate with x-value
# ptstr = string(pt)
# xvalstr = string(pt[1]) #Just x value
# annotate!((pt...,text(xvalstr, 14, :bottom, :left, :green)))