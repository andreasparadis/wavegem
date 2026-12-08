using DelimitedFiles

include("func/directories.jl")
include("func/text_process.jl")

const pdir::String = "SE" # Parent directory in library folder
const phi_id::Int8 = 0    # Phase shift for decomposition: 0, 1, 2 , 3 == rand(), +π/2, +π, +3π/2
const prb_id::Int8 = 4    # ID No of probe from OW3D simulations
const γ::Float64 = 3.3  # JONSWAP peakedness
const Ldom, d::Float64 = 2000.0, 100.0    # [m] Domain length, Water depth
flong = true # Long simulation? Set true or false

whichFOWT::Int8 = 1   # 1: OC4 semi-sub, 2: Mikes, 3: NREL OC4 semi-sub, 4: IEA Semi-sub
FOWTs = ("1_OC4Semi","2_Mikes","3_OC4Semi_OG","4_IEA_UMaineSemi")

# cases = [5.0 8.0; 6.0 8.0; 6.0 10.0; 7.0 10.0; 8.0 10.0; 7.0 12.0; 8.0 12.0]
cases = [8.0 12.0]
Nc = size(cases)[1]
ConvCnt = 0
SumIter = 0
EvCnt = 0

libpath::String = joinpath(pwd(),"library") 
dstr = "d" * string(Int(d)) * "m" 

for i ∈ 1:Nc
    case_id = js_case(cases[i,1], cases[i,2], γ, flong) # Case of JONSWAP realisation
    for run_id ∈ 1:20
        global Parent = joinpath("$(pdir)","$(case_id)",dstr,"$(run_id)")
        global Decpath = joinpath(libpath,"$(pdir)","$(case_id)",dstr,"$(run_id)","Decomposition")
        postOFpath = joinpath(libpath, Parent,"$(phi_id)","postOFAST",FOWTs[whichFOWT])

        f_tinst = joinpath(postOFpath,"MaxFair_tinsts_1ptile")   # OpenFAST events timestamps
        cont_tinst = parse_fxw(f_tinst, 0)                        # Read timestamps file
        tinst = cont_tinst[:,1]                                   # Vector of time instances
        Nₑᵥ = length(tinst)
        global EvCnt += Nₑᵥ

        for n ∈ 1:Nₑᵥ
            evID = n
            global evID
            include("ERGEEs_V02.jl")
            import .ERGEEs_V02

            global SumIter += ERGEEs_V02.Lᵢₜₑᵣ
            if ERGEEs_V02.Lᵢₜₑᵣ ≥ 1e4
                println("The optimisation solver has reached the iteration limit.")
                global ConvCnt += 1
            end
        end
    end
end

AveNoIter = SumIter/EvCnt
println("Events with maximum number of iterations: $(ConvCnt)")
println("Average number of iterations: $(AveNoIter)")