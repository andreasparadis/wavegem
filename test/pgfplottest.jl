using Plots, PGFPlotsX, LaTeXStrings

# 1. Fix the missing \text command
push!(PGFPlotsX.CUSTOM_PREAMBLE, "\\usepackage{amsmath}")

# 2. Select the backend
pgfplotsx()

# 3. Set the defaults
default(
    size = (630, 540),
    titlefontsize = 11,
    guidefontsize = 11,
    tickfontsize = 10,
    legendfontsize = 10,
    legendposition =:topright,
    fontfamily = "serif"
)

# 4. Create the plot
# Note: I used raw"" for the title to prevent Julia from misinterpreting backslashes
p = plot(1:10, sin.(1:10),
    title = L"\text{Success! } \int_0^\infty e^{-x^2} dx",
    xlabel = L"x",
    ylabel = L"\sin(x)",
    label = "Data")

p1 = plot(1:10, sin.(1:10),
    title = L"\text{Success! } \int_0^\infty e^{-x^2} dx",
    ylabel = L"\sin(x)",
    label = "Data")

p2 = plot(1:10, sin.(1:10),
    xlabel = L"x",
    ylabel = L"\sin(x)",
    label = "Data")

p0 = plot(p1,p2, layout = @layout [a;b])

# 5. Display and Save
display(p)
# savefig(p, "test_plot_630x270.tex")