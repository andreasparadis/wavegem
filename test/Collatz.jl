# Collatz Conjecture 
using Plots, FFTW

# Function to generate the Collatz sequence for a given integer n
function collatz_sequence(n::Int)
    sequence = [n]  # Initialize the sequence with the starting number
    while n != 1
        if iseven(n)
            n = div(n, 2)  # If n is even, divide by 2
        else
            n = 3 * n + 1  # If n is odd, multiply by 3 and add 1
        end
        push!(sequence, n)  # Append the new value to the sequence
    end
    return sequence
end

# Example usage
starting_number = Int64(round(rand()*1000))  # Change this number to test different starting values

sequence = collatz_sequence(starting_number)
Nst = length(sequence)

println("Starting number: ", starting_number)
println("Steps: ", Nst-1)

τ = range(1,Nst)
ϕ = rand(Float64,Nst)

H2 = Nst*sequence.*exp.(1im*ϕ)
H2 = vcat(H2,0,conj(H2[end:-1:2]))
# X = real(ifft(H))
X = real(ifft(H2))

display(plot(τ,sequence))

plot(range(1,Nst,length(X)),X)
