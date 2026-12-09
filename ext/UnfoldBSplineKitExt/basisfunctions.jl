
splinebasis(; τ, sfreq, nsplines, name) = Unfold.splinebasis(τ, sfreq, nsplines, name)
splinebasis(τ, sfreq, nsplines) =
    Unfold.splinebasis(τ, sfreq, nsplines, "basis_" * string(rand(1:10000)))



function splinebasis(τ, sfreq, nsplines, name::String)
    τ = Unfold.round_times(τ, sfreq)
    times = range(τ[1], stop = τ[2], step = 1 ./ sfreq)
    kernel = e -> splinekernel(e, times, nsplines - 2)

    shift_onset = round(Int, τ[1] * sfreq) # τ is on the sample grid; floor would turn -7.000000000000001 into -8
    colnames = spl_breakpoints(times, nsplines)
    return SplineBasis(kernel, colnames, times, name, shift_onset)
end




function spl_breakpoints(times, nsplines)
    # calculate the breakpoints, evenly spaced
    return collect(range(minimum(times), stop = maximum(times), length = nsplines))
end

function splinekernel(e, times, nsplines)
    breakpoints = spl_breakpoints(times, nsplines)
    basis = BSplineBasis(BSplineOrder(4), breakpoints)  # 4= cubic
    return sparse(splFunction(times, basis))
end

Unfold.width(b::SplineBasis) = length(b.colnames)
Unfold.shift_onset(b::SplineBasis) = b.shift_onset
