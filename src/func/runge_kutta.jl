# Functions implementing various implementations of Runge-Kutta methods of solution for ODEs
function RK4(x,y0,f, scheme)

    L = length(x)
    Δx = (x[end]-x[1])/(L-1)
    y = zeros(Float64,L)
    y[1] = y0

    ## Choose a specific scheme for the RK4 implementation
    if scheme == "Gill"
        ### Weight coefficients of specific scheme
        w = [1/6; 1/3*(1-1/sqrt(2)); 1/3*(1+1/sqrt(2)); 1/6]

        for i ∈ 1:L-1
            k₁ = Δx * f(x[i], y[i])
            k₂ = Δx * f(x[i]+Δx/2, y[i]+k₁)
            k₃ = Δx * f(x[i]+Δx/2, y[i] + (-1/2+1/sqrt(2))*k₁ + (1-1/sqrt(2))*k₂)
            k₄ = Δx * f(x[i+1], y[i] - 1/sqrt(2)*k₂ + (1+1/sqrt(2))*k₃)

            ### Calculate the value of the next step
            y[i+1] = y[i] + w[1]*k₁ + w[2]*k₂ + w[3]*k₃ + w[4]*k₄
        end
    else
        w = [1/6; 1/3; 1/3; 1/6]

        for i ∈ 1:L-1
            k₁ = Δx * f(x[i], y[i])
            k₂ = Δx * f(x[i]+Δx/2, y[i]+k₁/2)
            k₃ = Δx * f(x[i]+Δx/2, y[i]+k₂/2)
            k₄ = Δx * f(x[i+1], y[i]+k₃)

            y[i+1] = y[i] + w[1]*k₁ + w[2]*k₂ + w[3]*k₃ + w[4]*k₄
        end
    end

    return y
end

"""
    RK4_nln_sys(x, y0, f, ylb, yub, ϵₒ)

Integrate the system dy/dx = f(x, y) from `y0` with the classical 4th-order Runge–Kutta
scheme on the uniform grid `x`. Used as a fictitious-time steepest descent in the envelope
regressions, so it stops early once converged.

- **Stopping:** when the largest relative change of a component in one step is below `ϵₒ`,
  or at the end of `x`.
- **Bounds:** after each step, a component that falls below `ylb` is set to
  max(previous value, `ylb`), and one that exceeds `yub` to min(previous value, `yub`). The
  relative change is computed before this correction.
- Prints the iteration count every 1000 steps.

Returns `y_end, Y, ϵⱼ`: the final values, the history (one row per step taken) and the last
relative change of each component.
"""
function RK4_nln_sys(x,y0,f,ylb,yub, ϵₒ)
    L = length(x)
    W = length(y0)
    Δx = (x[end]-x[1])/(L-1)
    y = zeros(Float64,L,W)
    y[1,:] = y0

    w = [1/6; 1/3; 1/3; 1/6]

    ϵ = 1
    ϵⱼ = ones(Float64, W)
    i = 1
    while ϵ>ϵₒ && i<L
        k₁ = Δx * f(x[i], y[i,:])
        k₂ = Δx * f(x[i]+Δx/2, y[i,:].+k₁/2)
        k₃ = Δx * f(x[i]+Δx/2, y[i,:].+k₂/2)
        k₄ = Δx * f(x[i+1], y[i,:].+k₃)

        y[i+1,:] = y[i,:] + w[1]*k₁ + w[2]*k₂ + w[3]*k₃ + w[4]*k₄

        for j ∈ 1:W
            ϵⱼ[j] = abs((y[i+1,j]-y[i,j])/y[i,j])
           if y[i+1,j] < ylb
            y[i+1,j] = max(y[i,j],ylb)
           elseif y[i+1,j] > yub
            y[i+1,j] = min(y[i,j],yub)
           end 
        end

        ϵ = maximum(ϵⱼ)
        i = i + 1
        if mod(i,1000) == 0
            println("Iteration: $i")
        end
    end

    Y = y[1:i,:]

    return Y[end,:], Y, ϵⱼ
end

"""
    RK4_nln_sys_mod1(x, y0, f, ylb, yub, ϵₒ, A, tᶜ, u, t)

[`RK4_nln_sys`](@ref) with progress output for the Gaussian envelope regression: every 1000
steps it also prints the normalised mean square error of `gauss_fun(t, A, tᶜ, y)` against
the envelope `u`. `A`, `tᶜ`, `u` and `t` are used only for that print.

Returns `y_end, Y, ϵⱼ`, as `RK4_nln_sys`.
"""
function RK4_nln_sys_mod1(x,y0,f,ylb,yub, ϵₒ, A, tᶜ,u,t)

    L = length(x)
    W = length(y0)
    Δx = (x[end]-x[1])/(L-1)
    y = zeros(Float64,L,W)
    y[1,:] = y0

    w = [1/6; 1/3; 1/3; 1/6]

    ϵ = 1
    ϵⱼ = ones(Float64, W)
    i = 1
    while ϵ>ϵₒ && i<L
        k₁ = Δx * f(x[i], y[i,:])
        k₂ = Δx * f(x[i]+Δx/2, y[i,:].+k₁/2)
        k₃ = Δx * f(x[i]+Δx/2, y[i,:].+k₂/2)
        k₄ = Δx * f(x[i+1], y[i,:].+k₃)

        y[i+1,:] = y[i,:] + w[1]*k₁ + w[2]*k₂ + w[3]*k₃ + w[4]*k₄

        for j ∈ 1:W
            ϵⱼ[j] = abs((y[i+1,j]-y[i,j])/y[i,j])
           if y[i+1,j] < ylb
            y[i+1,j] = max(y[i,j],ylb)
           elseif y[i+1,j] > yub
            y[i+1,j] = min(y[i,j],yub)
           end 
        end

        ϵ = maximum(ϵⱼ)
        i = i + 1
        if mod(i,1000) == 0
            println("Iteration: $i")
            G = gauss_fun(t, A, tᶜ, y[i,:])
            MSEᵤ = sum((u.-G).^2) / length(t)
            NMSEᵤ = MSEᵤ/var(u)
            println("NMSEᵤ: $(NMSEᵤ)")
        end
    end

    Y = y[1:i,:]

    return Y[end,:], Y, ϵⱼ
end

# function RK4_nln_sys(x, y0, f, ylb, yub, ϵₒ)
#     L = length(x)
#     W = length(y0)

#     # Check for empty y0
#     if W == 0
#         error("y0 must not be empty.")
#     end

#     Δx = (x[end] - x[1]) / (L - 1)
#     y = zeros(Float64, L, W)
#     y[1, :] = y0

#     w = [1/6; 1/3; 1/3; 1/6]

#     # Track which variables have hit their bounds
#     at_bound = falses(W)  # Boolean vector: true if variable is at a bound

#     ϵ = 1.0
#     ϵⱼ = ones(Float64, W)
#     i = 1

#     while ϵ > ϵₒ && i < L
#         # Compute the derivative vector
#         dy = f(x[i], y[i, :])

#         # Zero out derivatives for variables at bounds
#         dy_active = dy .* .!at_bound

#         # Compute RK4 steps, but only for active variables
#         k₁ = Δx * dy_active

#         y_temp1 = y[i, :] + k₁ / 2
#         dy_temp1 = f(x[i] + Δx / 2, y_temp1)
#         k₂ = Δx * (dy_temp1 .* .!at_bound)

#         y_temp2 = y[i, :] + k₂ / 2
#         dy_temp2 = f(x[i] + Δx / 2, y_temp2)
#         k₃ = Δx * (dy_temp2 .* .!at_bound)

#         y_temp3 = y[i, :] + k₃
#         dy_temp3 = f(x[i + 1], y_temp3)
#         k₄ = Δx * (dy_temp3 .* .!at_bound)

#         # Update y[i+1, :]
#         y[i+1, :] = y[i, :] + w[1] * k₁ + w[2] * k₂ + w[3] * k₃ + w[4] * k₄

#         # Check bounds and update at_bound
#         for j ∈ 1:W
#             if y[i+1, j] < ylb
#                 y[i+1, j] = ylb
#                 at_bound[j] = true
#             elseif y[i+1, j] > yub
#                 y[i+1, j] = yub
#                 at_bound[j] = true
#             end
#             # If variable is at bound, set εⱼ to 0 (no further change)
#             ϵⱼ[j] = at_bound[j] ? 0.0 : abs((y[i+1, j] - y[i, j]) / y[i, j])
#         end

#         # Safely compute maximum ϵⱼ
#         ϵ = maximum(ϵⱼ)  # This is safe because W > 0 (checked earlier)

#         i += 1

#         if mod(i, 1000) == 0
#             println("Iteration: $i")
#         end
#     end

#     Y = y[1:i, :]
#     return Y[end, :], Y, ϵⱼ
# end

"""
    RK4_1V(x, y0, f, ylb, yub, ϵₒ)

Scalar version of [`RK4_nln_sys`](@ref): integrates dy/dx = f(x, y) from `y0` with RK4
until the relative change in one step is below `ϵₒ` or `x` ends, keeping y within
[`ylb`, `yub`] in the same way. Unlike the system version, the relative change is computed
after the bound correction. Prints the value every 1000 steps.

Returns `y_end, Y, ϵ`: the final value, the history and the last relative change.
"""
function RK4_1V(x, y0, f, ylb, yub, ϵₒ)
    L = length(x)
    Δx = (x[end] - x[1]) / (L - 1)
    y = zeros(Float64, L)
    y[1] = y0

    w = [1/6; 1/3; 1/3; 1/6]

    ϵ = 1.0
    ϵⱼ = 1.0
    i = 1

    while ϵ > ϵₒ && i < L
        k₁ = Δx * f(x[i], y[i])
        k₂ = Δx * f(x[i] + Δx/2, y[i] + k₁/2)
        k₃ = Δx * f(x[i] + Δx/2, y[i] + k₂/2)
        k₄ = Δx * f(x[i+1], y[i] + k₃)

        y[i+1] = y[i] + w[1]*k₁ + w[2]*k₂ + w[3]*k₃ + w[4]*k₄

        if y[i+1] < ylb
            y[i+1] = max(y[i],ylb)
        elseif y[i+1] > yub
            y[i+1] = min(y[i],yub)
        end

        ϵⱼ = abs((y[i+1] - y[i]) / y[i])
        ϵ = ϵⱼ
        i += 1

        if mod(i, 1000) == 0
            println("Iteration: $i, ϕ = $(y[i])")
        end
    end

    yend = y[i]
    Y = y[1:i]

    return yend, Y, ϵⱼ
end