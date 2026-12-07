
"""
    fit(type::UnfoldModel,d::Vector{Pair},tbl::AbstractDataFrame,data::Array)
    fit(type::UnfoldModel,f::FormulaTerm,tbl::AbstractDataFrame,data::Array{T,3},times)
    fit(type::UnfoldModel,f::FormulaTerm,tbl::AbstractDataFrame,data::Array{T,2},basisfunction::BasisFunction)

Generates Designmatrix & fits model, either mass-univariate (one model per epoched-timepoint) or time-expanded (modeling linear overlap).

## keyword arguments
- `fit::Bool` (default: `true`) - fit the model after constructing the designmatrix. Setting this to `false` is sometimes helpful if you only want to inspect the designmatrix.
- `contrasts::Dict`: (default: `Dict()`) contrast to be applied to formula. Example: `Dict(:my_condition=>EffectsCoding())`. More information here: https://juliastats.org/StatsModels.jl/stable/contrasts/
- `eventcolumn::Union{Symbol,String}` (default `:event`) - the column in `tbl` to differentiate the basisfunctions as defined in `d::Vector{Pair}`
- `solver::function`: (default: `solver_default`). The solver used for `y=Xb`, e.g. `(X,y;kwargs...) -> solver_default(X,y;kwargs...)`. There are faster & alternative solvers available, see `solver_predefined` for a list of options, see `solver benchmark` in the online documentation. To use the GPU, you can provide the data as a `CuArray` after `using CUDA`. Please change the solver to e.g. `solver_predef(X,y;solver=:qr)` as lsmr+cuda => crash typically. It's worth though, speed increases >100x possible
- `show_progress::Bool` (default `true`) - show progress via ProgressMeter - passed to `solver`
- `eventfields::Array: (optional, default `[:latency]`) Array of symbols, representing column names in `tbl`, which are passed to basisfunction event-wise. First field of array always defines eventonset in samples.
- `show_warnings::Bool` (default `true`) - show some additional warnings; setting to false does deactivate some warnings but not all (use e.g. Suppressor.jl for this)

If a `Vector[Pairs]` is provided, it has to have one of the following structures:
For **deconvolution** analyses (use `Any=>(f,bf)` to match all rows of `tbl` in one basis functions). Assumes `data` is a continuous EEG stream, either a `Vector` or a `ch x time` `Matrix`
```julia
f1 = @formula(0~1+my_condition)
[
 :A=>(f1,firbasis((-0.1,1),128), # sfreq = 128Hz
 :B=>(f2,firbasis((-3,2),128)
]
```
for **mass-univariate** analyses without deconvolution. Assumes `data` to be cut into epochs already (see `Unfold.epoch`). Follows *eeglab* standard `ch x time x trials`:
```julia
timesvector = range(-0.1,3,step=1/100)
[
 :A=>(f1,timesvector),
 :B=>(f2,timesvector)
]
```

## Notes
- The `type` can be specified directly as well e.g. `fit(type::UnfoldLinearModel)` instead of relying on the automatic inference
- The data is reshaped if it is missing one dimension to have the first dimension then `1` "Channel".

## Examples
Mass Univariate Linear
```julia-repl
julia> data,evts = UnfoldSim.predef_eeg()
julia> data_e,times = Unfold.epoch(data=data,tbl=evts,τ=(-1.,1.9),sfreq=100) # cut the data into epochs. data_e is now ch x times x epoch

julia> f  = @formula 0~1+continuousA+continuousB
julia> model = fit(UnfoldModel,f,evts,data_e,times)
# or:
julia> model = fit(UnfoldModel,[Any=>(f,times)],evts,data_e)
```
Timexpanded Univariate Linear
```julia-repl
julia> basisfunction = firbasis(τ=(-1,1),sfreq=10)
julia> model = fit(UnfoldModel,f,evts,data,basisfunction)
# or
julia> model = fit(UnfoldModel,[Any=>(f,basisfunction],evts,data)
```

"""
function StatsModels.fit(
    UnfoldModelType::Type{T},
    f::FormulaTerm,
    tbl::AbstractDataFrame,
    data::AbstractArray,
    basisOrTimes::Union{BasisFunction,AbstractArray};
    kwargs...,
) where {T<:UnfoldModel}
    # old input format, sometimes convenient.Convert to list-based one
    fit(UnfoldModelType, [Any => (f, basisOrTimes)], tbl, data; kwargs...)
end

# deprecated Dict call
function StatsModels.fit(uf::Type{UnfoldModel}, design::Dict, args...; kwargs...)
    #@debug keys(design) .=> Tuple.(values(design))
    @warn "using `Dict(:A=>(@formula,times/basisfunction))` is deprecated, please use `[:A=>(@formula,times/basisfunction)]` from now on"
    fit(uf, collect(pairs(design)), args...; kwargs...)
end


function StatsModels.fit(
    UnfoldModelType::Type{<:UnfoldModel},
    design::Vector,
    tbl::AbstractDataFrame,
    data::AbstractArray{T};
    kwargs...,
) where {T}

    for k = 1:length(design)
        d_first = design[k]
        d_tuple = last(d_first)
        @assert typeof(first(d_tuple)) <: FormulaTerm "InputError in design(uf) - :key=>(FORMULA,basis/times), formula not found. Maybe formula wasn't at the first place?"
    end



    if UnfoldModelType == UnfoldModel
        @debug "autodetecting UnfoldModelType"
        UnfoldModelType = design_to_modeltype(design)
    end

    for k = 1:length(design)
        d_first = design[k]
        d_tuple = last(d_first)
        @assert (typeof(last(d_tuple)) <: AbstractVector) ⊻
                (SimpleTraits.istrait(Unfold.ContinuousTimeTrait{UnfoldModelType})) "InputError: Either a basis function was declared, but a UnfoldLinearModel was built, or a times-vector (and no basis function) was given, but a UnfoldLinearModelContinuousTime was asked for."
    end
    @debug "Check Data + Applying UnfoldModelType: $UnfoldModelType {$T}"
    data_r = check_data(UnfoldModelType, data)

    fit(UnfoldModelType{T}(design), tbl, data_r; kwargs...)
end


function StatsModels.fit(
    uf::UnfoldModel,
    tbl::AbstractDataFrame,
    data::AbstractArray{T};
    fit = true,
    show_warnings = true,
    kwargs...,
) where {T}
    @debug "adding desigmatrix!"
    designmatrix!(uf, tbl; show_warnings, kwargs...)
    if fit
        if show_warnings && T === Any
            @warn "Data is a $typeof(data) with eltype $T == Any. Likely this is not what you want, but you want to have Float-Numbers as data. We suggest to convert via e.g. `data = Float64.(data)` if possible"
        end
        fit!(uf, data; kwargs...)
    end

    return uf
end


# special case where designmatrix and data are provided directly without a design
function StatsModels.fit(
    UnfoldModelType::Type{UF},
    X::Vector{<:AbstractDesignMatrix{T}},
    data::AbstractArray;
    kwargs...,
) where {UF<:UnfoldModel,T}
    if UnfoldModelType == UnfoldModel
        error(
            "Can't infer model automatically, specify with e.g. fit(UnfoldLinearModel...) instead of fit(UnfoldModel...)",
        )
    end
    uf = UnfoldModelType{T}([:empty => ()], X)


    fit!(uf, data; kwargs...)

    return uf
end



"""
    prepare_solver_matrix(forms::AbstractVector{<:FormulaTerm}, X)
    prepare_solver_matrix(term, X, forms)

Hook that lets formula terms change the matrix handed to the solver, e.g. by
wrapping it in a type that carries extra information for a custom `solver_default` method.

`fit!` calls it once, right before the solver. `modelmatrix(uf)` is unaffected.
Every term of every formula is visited (including terms inside a `TimeExpandedTerm`).
By default, `X` is returned unchanged.

Packages extend the three-argument method for their own term type, for example
`Unfold.prepare_solver_matrix(::MyTerm, X::AbstractMatrix, forms) = MyAdapter(X, forms)`.
"""
function prepare_solver_matrix(forms::AbstractVector{<:FormulaTerm}, X)
    for f in forms
        X = prepare_solver_matrix(StatsModels.collect_matrix_terms(f.rhs), X, forms)
    end
    return X
end
prepare_solver_matrix(term, X, forms) = X
prepare_solver_matrix(t::StatsModels.MatrixTerm, X, forms) =
    foldl((X, s) -> prepare_solver_matrix(s, X, forms), t.terms; init = X)
prepare_solver_matrix(t::TimeExpandedTerm, X, forms) =
    prepare_solver_matrix(t.term, X, forms)

# main fitting function
function StatsModels.fit!(
    uf::UnfoldModel{T},
    data::AbstractArray{T};
    solver = (x, y) -> solver_default(x, y),
    kwargs...,
) where {T}
    @debug "fit!: $T, datasize: $(size(data))"

    @assert ~isempty(designmatrix(uf))


    # trait-based instead of isa(uf, UnfoldLinearModel), so that other non-continuous-time
    # subtypes of UnfoldModel dispatch through here as well
    if !SimpleTraits.istrait(ContinuousTimeTrait{typeof(uf)})
        @assert length(times(uf)[1]) == size(data, length(size(data)) - 1) "Times Vector does not match second last dimension of input data - forgot to cut into epochs?"
    end

    X = modelmatrix(uf)


    if !SimpleTraits.istrait(ContinuousTimeTrait{typeof(uf)})

        d = designmatrix(uf)

        # mass univariate with multiple events fitted at the same time

        modelfits = []
        for m = 1:length(X)
            # the main issue is, that the designmatrices are subsets of the event table - we have
            # to do the same for the data, but data and designmatrix dont know much about each other.
            # Thus we use parentindices() to get the original indices of the @view events[...] from desigmatrix.jl
            @debug typeof(X) typeof(events(d)[m])
            ev_ix = parentindices(events(d)[m])[1]
            # bychannel designs are a Vector with one designmatrix per channel - the solver
            # dispatches on it and fits each channel on its own designmatrix
            Xm = prepare_solver_matrix([formulas(uf)[m]], X[m])
            push!(modelfits, solver(Xm, @view data[:, :, ev_ix]))
        end

        _modelfits = typeof(modelfits[1])[modelfits...]
        #@debug [size(c.estimate) for c in coefs]
        uf.modelfit = _cat(_modelfits) # concatenate along new 4th dimension (the models)
        return # we are done here

        #        elseif isa(d.events, SubDataFrame)
        # in case the user specified an event to subset (and not any) we have to use the view from now on
        #            data = @view data[:, :, parentindices(d.events)[1]]
        #        end
    end


    X, data = equalize_size(X, data)
    X = prepare_solver_matrix(formulas(uf), X)
    #    @debug typeof(uf.modelfit), typeof(T), typeof(X), typeof(data)
    uf.modelfit = solver(X, data)
    return uf

end

function _cat(modelfits::AbstractArray{T}) where {T<:LinearModelFit}

    T(
        cat([c.estimate for c in modelfits]..., dims = 3),
        [c.info for c in modelfits],
        cat([c.standarderror for c in modelfits]..., dims = 3),
    )
end
function _cat(modelfits::AbstractArray{T}) where {T<:LinearModelFitCV}

    T(
        cat([c.estimate for c in modelfits]..., dims = 3),
        [c.info for c in modelfits],
        cat([c.standarderror for c in modelfits]..., dims = 3),
        [c.folds for c in modelfits],
    )
end



# (time,trial) => (1 x time x trial)
@traitfn function check_data(
    uf::Type{UF},
    data::AbstractMatrix{T},
) where {T,UF<:UnfoldModel;!ContinuousTimeTrait{UF}}
    @debug(" !ContinuousTimeTrait: data array is size (X,Y), reshaping to (1,X,Y)")
    data_r = reshape(data, 1, size(data)...)
    return data_r
end

# (time) => (1 x time)

@traitfn check_data(
    uf::Type{UF},
    data::AbstractVector{T},
) where {T,UF<:UnfoldModel;ContinuousTimeTrait{UF}} = reshape(data, 1, :)



check_data(type, uf::Type{<:UnfoldModel}, data) = data


# (ch, time,trial) => error
@traitfn check_data(
    uf::Type{UF},
    data::AbstractArray{T,3},
) where {T,UF<:UnfoldModel;ContinuousTimeTrait{UF}} = error(
    "A continuous-time model was request, but the data provided have 3 dimensions. Did you maybe provide epoched data instead of continuous data?",
)
# (ch, time,trial) => error
@traitfn check_data(
    uf::Type{UF},
    data::AbstractVector{T},
) where {T,UF<:UnfoldModel;!ContinuousTimeTrait{UF}} = error(
    "A mass-univariate model on epoched data was request, but the data provided has only 1 dimensions. Did you maybe provide continuous data instead of epoched data?",
)

function design_to_modeltype(design)
    #@debug design
    # autoDetect
    tmp = last(design[1])
    f = tmp[1] # formula
    t = tmp[2] # Vector or BasisFunction
    design_to_modeltype(f, t)
end

"""
 !!! Important:
    this is an ugly hack dating back to the time where UnfoldMixedModels was still an extension. We are overloading this function in UnfoldMixedModels.jl with a more specific type, to switch between MixedModels-Unfold types and not...
 """
design_to_modeltype(f, t::BasisFunction) = UnfoldLinearModelContinuousTime
design_to_modeltype(f, t::AbstractVector) = UnfoldLinearModel
