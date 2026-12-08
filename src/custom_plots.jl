using LaTeXStrings, Plots, PGFPlotsX, StatsPlots  # Extensions for Plots
import ColorSchemes.darkrainbow

# Plotting backend
# gr(
#     fontfamily = "Computer Modern", 
#     titlefont  = (16, "New Century Schoolbook Bold"),
#     guidefont  = 14,  
#     tickfont   = 12,
#     legendfont = 10
# )

pgfplotsx()

# Set global defaults for PGFPlotsX
default(
    # size = (500, 400),
    titlefontsize = 16,
    guidefontsize = 16,
    tickfontsize = 16,
    legendfontsize = 14,
    legend_position = :topright,
    fontfamily = "serif"
)

cb = darkrainbow

# Globals
const whichFOWT::Int8 = 3   # 1: OC4 semi-sub, 2: Mikes, 3: NREL OC4 semi-sub, 4: IEA Semi-sub
const depth::Int8 = 1    # depth [m]: 1 -> 100 m, 2 -> 200 m
const ρ, g::Float64 = 1025.0, 9.81  # Sea water density [kg/m³], Accel. of gravity [m/s²]

# Nominal JONSWAP Hs, Tp
cases_d100m = ([5.0 8.0], [6.0 8.0], [6.0 10.0], [7.0 10.0], [8.0 10.0], [7.0 12.0], [8.0 12.0],
                [6.0 12.0], [10.0 14.0], [12.0 16.0])  
cases_d200m = ([6.0 10.0], [6.0 12.0], [10.0 14.0], [12.0 16.0])
cases = (cases_d100m, cases_d200m) 
# Actual Hs, Tp (20-run medians)
actual_d100m = ([4.629 8.00], [5.338 8.00], [5.767 10.00], [6.616 10.00], [7.438 10.00], [6.811 12.00], [7.732 12.00],
                [5.863 12.0], [9.719 14], [12.075 16]) 
actual_d200m = ([5.789 10.00], [5.872 12.00], [9.829 14.00], [11.782 16.00])
actual = (actual_d100m, actual_d200m)

FOWTs = ("1_OC4Semi","2_Mikes","3_OC4Semi_OG","4_IEA_UMaineSemi")
T₀ₚ = (26.253, 26.944, 26.127, 28.323)

# From long simulations
## 99th case threshold of line tension from exponential fit of long simulations
case_F₉₉ₜₕ_OC4 =  (1.021e3, 1.145e3, 9.481e2, 1.057e3, 1.170e3, 1.084e3, 1.226e3,
                    9.720e2, 1.774e3, 2.483e3)
case_F₉₉ₜₕ_Mikes = (NaN, NaN, NaN, NaN, NaN, NaN, NaN)
case_F₉₉ₜₕ_OC4_OG = (1.431e3, 1.423e3, 2.252e3, 2.814e3)
case_F₉₉ₜₕ_IEA15MW =  (2.755e3, 2.678e3, 2.897e3, 3.043e3)
case_F₉₉ₜₕ = (case_F₉₉ₜₕ_OC4, case_F₉₉ₜₕ_Mikes, case_F₉₉ₜₕ_OC4_OG, case_F₉₉ₜₕ_IEA15MW)
Fᵢʳᵉᶠ = (611.389, NaN, 1108.576, 2417.5748)
F₉₉ₜₕ = case_F₉₉ₜₕ[whichFOWT]

# From DHG simulations
## F99th
gt_F99th_OC4 =  (85, 97, 69, 82, 102, 113, 117,
                    60, 44, 16)
gt_F99th_Mikes =  (NaN, NaN, NaN, NaN, NaN, NaN, NaN)
gt_F99th_OC4_OG =  (38, 39, 19, 9)
gt_F99th_IEA15MW =  (17, 30, 34, 28)

gt_F99th = (gt_F99th_OC4, gt_F99th_Mikes, gt_F99th_OC4_OG, gt_F99th_IEA15MW)

## E1_99th
gt_E1_99th_OC4 =  (198, 195, 186, 188, 185, 185, 193,
                    160, 160, 160)
gt_E1_99th_Mikes =  (NaN, NaN, NaN, NaN, NaN, NaN, NaN)
gt_E1_99th_OC4_OG =  (35, 34, 17, 7)
gt_E1_99th_IEA15MW =  (18, 24, 34, 22)

gt_E1_99th = (gt_E1_99th_OC4, gt_E1_99th_Mikes, gt_E1_99th_OC4_OG, gt_E1_99th_IEA15MW)
## false_pos
fp_OC4 =  (26, 33, 38, 33, 44, 36, 29,
            20, 20, 20)
fp_Mikes =  (NaN, NaN, NaN, NaN, NaN, NaN, NaN)
fp_OC4_OG =  (7, 8, 3, 1)
fp_IEA15MW =  (7, 3, 11, 7)

false_pos = (fp_OC4, fp_Mikes, fp_OC4_OG, fp_IEA15MW)

Nᴰᴴᴳᵢ = (200, NaN, 100, 100)

d = 0.0
if depth == 1
    d = 100.0
elseif depth == 2
    d = 200.0
else
    println("No cases at this depth.")
end
dstr = "d" * string(Int(d)) * "m"

F̅ⁱ₉₉ₜₕ = collect(F₉₉ₜₕ./Fᵢʳᵉᶠ[whichFOWT].-1)   # Normalised 99th threshold of sea-state case

## ###########################################################################################
Nᵉ = gt_E1_99th[whichFOWT]
Nᶠ = gt_F99th[whichFOWT]
Nᶠᵖ = false_pos[whichFOWT]
EL₀ = Nᶠ./Nᴰᴴᴳᵢ[whichFOWT] .* 100
ELₜ = (Nᵉ.-Nᶠᵖ)./Nᵉ .* 100 

plt_EL = plot(xlab= "Case", ylab="EL [%]", ylim=(0,100), palette=[cb[11];cb[8]])
plot!(plt_EL, collect(EL₀), lab=L"EL_0", st=:scatter)
plot!(plt_EL, collect(ELₜ), lab=L"EL_t", st=:scatter)

titles = ("OC4 5MW, d=100m", "Mikes 3.6MW, d=100m", "OC4 5MW, d=200m", "IEA UMaine 15MW, d=200m")
positions = 1:length(EL₀)
plot!(title=titles[whichFOWT])

if whichFOWT == 1
    plot!(plt_EL, 1:7, collect(EL₀[1:7]), lw=2, lab=:false)
    plot!(plt_EL, 1:7, collect(ELₜ[1:7]), lw=2, lab=:false)
    plot!(plt_EL, 7:10, collect(EL₀[7:end]), lw=2, ls=:dash, lab=:false)
    plot!(plt_EL, 7:10, collect(ELₜ[7:end]), lw=2, ls=:dash, lab=:false)
    labels = vcat(string.(1:7), ["N2", "N3", "N4"])   
else
    plot!(plt_EL, collect(EL₀), lw=2, lab=:false)
    plot!(plt_EL, collect(ELₜ), lw=2, lab=:false)
    labels = ["N1", "N2", "N3", "N4"]
end

plot!(xticks = (positions, labels))
display(plt_EL)

save_path = raw"C:\Users\andre\OneDrive - University of Cyprus\Desktop\WAVEGEM-ONISILOS\DISSEMINATION\Marine_Structures\Part_I\Figures\results"
savefig(plt_EL, joinpath(save_path, "eff_$whichFOWT.svg"))
