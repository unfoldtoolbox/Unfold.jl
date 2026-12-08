# misc functions
function epoch(; data, evts = nothing, tbl = nothing, τ, sfreq, kwargs...)
    @assert (isnothing(evts) | isnothing(tbl))
    evts = isnothing(evts) ? tbl : evts
    epoch(data, evts, τ, sfreq; kwargs...)
end



"""
    epoch(data::Array{T,1},evts::DataFrame,τ::Tuple/Vector,sfreq;kwargs...,

Basic function to epoch data; all input also available as kwargs.

Additional kwarg: `eventtime`=:latency, which defines the column in `evts` that is used to cut the data (in samples). For uneven sample-times we use `round()``

"""
function epoch(data::Array{T,1}, evts, τ, sfreq; kwargs...) where {T<:Union{Missing,Number}}
    data_r = reshape(data, (1, :))
    epoch(data_r, evts, τ, sfreq; kwargs...)
end

function epoch(data::Matrix, evts::DataFrame, τ::Vector, sfreq; kwargs...)
    return epoch(data, evts, (τ[1], τ[2]), sfreq; kwargs...)
end

function epoch(
    data::Matrix,
    evts::DataFrame,
    τ::Tuple{Number,Number},
    sfreq;
    eventtime::String = "latency",
)
    return epoch(data, evts, τ, sfreq; eventtime = Symbol(eventtime))
end


function epoch(
    data::Array{T,2},
    evts::DataFrame,
    τ::Tuple{Number,Number},
    sfreq;
    eventtime::Symbol = :latency,
) where {T<:Union{Missing,Number}}
    # data: channels x times

    # partial taken from EEG.jl

    numEpochs = size(evts, 1)
    τ = round_times(τ, sfreq)

    times = range(τ[1], stop = τ[2], step = 1 ./ sfreq)
    lenEpochs = length(times)
    numChans = size(data, 1)
    epochs = Array{Union{Missing,Float64}}(
        missing,
        Int(numChans),
        Int(lenEpochs),
        Int(numEpochs),
    )


    # User feedback
    @debug "Creating epochs: $numChans x $lenEpochs x $numEpochs"

    out_of_bounds_events = Int[]

    for si = 1:size(evts, 1)
        #eventonset = evts[si,eventtime] # in samples
        #d_start = eventonset
        d_start = Int(round(evts[si, eventtime]) + times[1] .* sfreq)
        d_end = Int(round(evts[si, eventtime]) + times[end] .* sfreq)

        # Check if event is completely out of bounds
        if d_end < 1 || d_start > size(data, 2)
            push!(out_of_bounds_events, si)
            continue
        end

        e_start = 1
        e_end = lenEpochs
        #println("d: $(size(data)),e: $(size(epochs)) | $d_start,$d_end,$e_start,$e_end | $(evts[si,eventtime])")
        if d_start < 1
            e_start = e_start + (-d_start + 1)
            d_start = 1
        end
        if d_end > size(data, 2)
            e_end = e_end - (d_end - size(data, 2))
            d_end = size(data, 2)
        end
        #println("d: $(size(data)),e: $(size(epochs)) | $d_start,$d_end,$e_start,$e_end | $(evts[si,eventtime])")
        epochs[:, e_start:e_end, si] = data[:, d_start:d_end]
    end

    # Warn about out of bounds events
    if !isempty(out_of_bounds_events)
        @warn "$(length(out_of_bounds_events)) event(s) at indices $(out_of_bounds_events) are completely out of bounds and result in epochs filled with missing values. This often happens when data was downsampled without adjusting event latencies. Consider: (1) adjusting event latencies to match the downsampled data, or (2) filtering out invalid events before epoching."
    end

    return (epochs, times)
end

function round_times(τ, sfreq)
    # function to round τ to sfreq samples. This specifies the epoch length.
    # its a function to be the same for epoch & timeexpanded analyses
    return round.(τ .* sfreq) ./ sfreq

end


"""
    [X,y] = drop_missing_epochs(X, y::Array)
Helper function to remove epochs of `y` that contain missings. Drops them from both `X` and  `y`. Often used in combination with `Unfold.epoch`

X can be anything that has two dimensions (Matrix, DataFrame etc)

"""
function drop_missing_epochs(X, y::AbstractArray{T,3}) where {T}
    @assert length(size(X)) == 2
    missingIx = .!any(ismissing.(y), dims = (1, 2))
    goodIx = dropdims(missingIx, dims = (1, 2))
    return X[goodIx, :], Array{Float64}(y[:, :, goodIx])
end


"""
$(SIGNATURES)
Flatten a 1D array from of a 2D/3D array. Also drops the empty dimension
"""
function linearize(x::AbstractArray{T,N}) where {T,N}
    # used in condense_long to generate the long format
    return x[:] #dropdims(reshape(x, :, 1), dims = 2)::AbstractArray{T,1}
end
function linearize(x::String)
    return x
end



"""
$(SIGNATURES)
Equates the length of data and designmatrix by cutting the shorter one

The reason we need this is because when generating the designmatrix, we do not know how long the data actually are. We only assume that event-latencies are synchronized with the data
"""
function equalize_size(
    X::AbstractMatrix,
    data::Union{AbstractMatrix{T},AbstractVector{T}},
) where {T<:Union{Missing,<:Number}}
    _get_data(data::AbstractMatrix, n) = @view data[:, 1:n]
    _get_data(data::AbstractVector, n) = @view data[1:n]

    n = min(size(X, 1), size(data)[end])

    X_v = X[1:n, :] # with view we got performance problems downstream, hotfixing this here
    data_v = _get_data(data, n)
    return X_v, data_v
end

function equalize_size(
    X::AbstractMatrix,
    data::AbstractArray{T,3},
) where {T<:Union{Missing,<:Number}}
    @debug("3d equalize_size")
    @assert size(X, 1) == size(data, 3) "Your events are not of the same size as your last dimension of data"

    return X, data
end
function clean_data(
    data::AbstractArray{T,2},
    winrej::AbstractArray{<:Number,2},
) where {T<:Union{Real,Missing}}
    data = Array{Union{T,Missing}}(data)
    for row = 1:size(winrej, 1)
        data[:, Int.(winrej[row, 1]:winrej[row, 2])] .= missing
    end
    return data
end


"""
    _foreach_chunk(f, n, multithreading)
Calls `f(chs)` on `1:n`. Multithreaded, `1:n` is split into one contiguous chunk per thread,
so `f` can set up per-thread scratch space once, and warm-start each item from the previous
one in its chunk.
"""
function _foreach_chunk(f, n, multithreading)
    (multithreading && n > 0) || return f(1:n)
    @sync for chs in Iterators.partition(1:n, cld(n, Threads.nthreads()))
        Threads.@spawn f(chs)
    end
end


poolArray(x) = PooledArray(x; compress = true)




function detectbad_peak_to_peak(signal::AbstractMatrix; kwargs...)
    sample_mask = falses(size(signal))
    for ch = 1:size(signal, 1)
        @views sample_mask[ch, :] = detectbad_peak_to_peak(signal[ch, :]; kwargs...)
    end
    return sample_mask
end


"""
        detectbad_peak_to_peak(signal::AbstractVector{<:Real}; threshold::Real=150.0, sfreq::Int, window::Real=0.2, stepsize=0.05)
        detectbad_peak_to_peak(signal::AbstractMatrix; kwargs...)

Detect moving-window peak-to-peak artifacts for EEG-like signals.

A window is marked as bad when `maximum(window) - minimum(window) > threshold`.
All samples within any offending window are set to `true` in the returned mask.

# Keyword arguments
- `threshold=150.0`: Peak-to-peak threshold in signal units.
- `sfreq`: Sampling frequency in Hz (needed to translate window/stepsize to samples).
- `window=0.2`: Sliding-window size in seconds.
- `stepsize=0.05`: Step size in seconds between consecutive windows. Values larger than one sample can, in principle, miss very short artifacts.

# Returns
- For 1D input (`samples`): a boolean vector mask of length `samples`.
- For 2D input (`channels x samples`): a boolean matrix mask of size `channels x samples`.

Function greatly inspired by the EegFun.jl toolbox (MIT licensed):
https://github.com/igmmgi/EegFun.jl/blob/main/src/analysis/processing/artifact_detection.jl
"""
function detectbad_peak_to_peak(
    signal::AbstractVector{<:Real};
    threshold::Real = 150.0, #µV
    sfreq::Int,
    window::Real = 0.2, #s
    stepsize = 0.05, #s
)
    @assert window > stepsize "We do not support stepsizes larger than the window size"
    window_samples = Int(round(sfreq*window))
    n = length(signal)
    mask = falses(n)
    w = max(1, window_samples)
    stepsize_samples = max(1, Int(round(stepsize*sfreq)))

    n < w && return mask # no full window fits
    # add a last window ending at the last sample, so the tail is checked too
    last_start = n - w + 1
    @inbounds for i in unique([1:stepsize_samples:last_start; last_start])
        w_view = view(signal, i:(i+w-1))
        if (maximum(w_view) - minimum(w_view)) > threshold
            mask[i:(i+w-1)] .= true
        end
    end
    return mask
end
