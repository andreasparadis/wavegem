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
scheme on the uniform grid `x`, keeping y within [`ylb`, `yub`]. Used as a fictitious-time
steepest descent in the envelope regressions, so it stops early once converged.

- **Stopping:** when the largest relative rate |fⱼ(x, y)/yⱼ| of a free component is at most
  `ϵₒ`, or at the end of `x`. The rate does not depend on the step Δx, so neither does the
  converged result.
- **Bounds:** projected RK4, the stage states and the new state are clamped to
  [`ylb`, `yub`]. A component at a bound whose rate points outwards is not free: it has converged to
  the bound. It becomes free again if its rate turns inwards.
- `ylb` must be positive if yⱼ = 0 makes f undefined (e.g. Gaussian widths).
- Prints the iteration count every 1000 steps.

Returns `y_end, Y, ϵⱼ`: the final values, the history (one row per state, the first being
`y0`) and the relative rate of each component at `y_end` (0 for one held at a bound).
"""
function RK4_nln_sys(x,y0,f,ylb,yub, ϵₒ)
    L = length(x)
    W = length(y0)
    Δx = (x[end]-x[1])/(L-1)
    y = zeros(Float64,L,W)
    y[1,:] = y0

    w = [1/6; 1/3; 1/3; 1/6]
    ylb, yub = float(ylb), float(yub)   # e.g. π: Float64(π) < π, so the bound test would fail
    bnd(v) = clamp.(v, ylb, yub)

    ϵⱼ = ones(Float64, W)
    i = 1
    while true
        # Rate at the current state: convergence check, then k₁ of the step
        r = f(x[i], y[i,:])
        for j ∈ 1:W
            held = (y[i,j] <= ylb && r[j] < 0) || (y[i,j] >= yub && r[j] > 0)
            ϵⱼ[j] = (held || r[j] == 0) ? 0.0 : abs(r[j]/y[i,j])
        end
        (maximum(ϵⱼ) <= ϵₒ || i == L) && break

        k₁ = Δx * r
        k₂ = Δx * f(x[i]+Δx/2, bnd(y[i,:].+k₁/2))
        k₃ = Δx * f(x[i]+Δx/2, bnd(y[i,:].+k₂/2))
        k₄ = Δx * f(x[i+1], bnd(y[i,:].+k₃))

        y[i+1,:] = bnd(y[i,:] + w[1]*k₁ + w[2]*k₂ + w[3]*k₃ + w[4]*k₄)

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

Scalar version of [`RK4_nln_sys`](@ref), with the same stopping rule and bounds: integrates
dy/dx = f(x, y) from `y0` with projected RK4 within [`ylb`, `yub`] until the relative rate
|f(x, y)/y| is at most `ϵₒ` (0 when y is held at a bound by an outward rate) or `x` ends.
Prints the value every 1000 steps.

Returns `y_end, Y, ϵ`: the final value, the history and the relative rate at `y_end`.
"""
function RK4_1V(x, y0, f, ylb, yub, ϵₒ)
    L = length(x)
    Δx = (x[end] - x[1]) / (L - 1)
    y = zeros(Float64, L)
    y[1] = y0

    w = [1/6; 1/3; 1/3; 1/6]
    ylb, yub = float(ylb), float(yub)   # e.g. π: Float64(π) < π, so the bound test would fail
    bnd(v) = clamp(v, ylb, yub)

    ϵⱼ = 1.0
    i = 1

    while true
        # Rate at the current state: convergence check, then k₁ of the step
        r = f(x[i], y[i])
        held = (y[i] <= ylb && r < 0) || (y[i] >= yub && r > 0)
        ϵⱼ = (held || r == 0) ? 0.0 : abs(r / y[i])
        (ϵⱼ <= ϵₒ || i == L) && break

        k₁ = Δx * r
        k₂ = Δx * f(x[i] + Δx/2, bnd(y[i] + k₁/2))
        k₃ = Δx * f(x[i] + Δx/2, bnd(y[i] + k₂/2))
        k₄ = Δx * f(x[i+1], bnd(y[i] + k₃))

        y[i+1] = bnd(y[i] + w[1]*k₁ + w[2]*k₂ + w[3]*k₃ + w[4]*k₄)

        i += 1

        if mod(i, 1000) == 0
            println("Iteration: $i, ϕ = $(y[i])")
        end
    end

    yend = y[i]
    Y = y[1:i]

    return yend, Y, ϵⱼ
end