using FileIO
using JLD2
using StatsModels
using Unfold

"""
    _modelcols(forms::Vector,events::Vector)
A wrapper around StatsModels.modelcols that is only needed for easy multiple dispatch
"""
function _modelcols(forms::Vector, events::Vector)
    @assert length(forms) == length(events)
    return _modelcols.(forms, events)
end


"""
    _modelcols(form::FormulaTerm, events)
"""
_modelcols(form::FormulaTerm, events) = modelcols(form.rhs, events)


"""
    FileIO.save(file, uf::T; compress=false, sessioninfo=false) where {T<:UnfoldModel}

Save UnfoldModel in a (by default uncompressed) .jld2 file.

For memory efficiency the designmatrix is set to missing.
If needed, it can be reconstructed when loading the model.

A `uf_metadata` entry with the Unfold, Julia & JLD2 versions is stored alongside the model.
Additionally all loaded package versions are stored under `uf_sessioninfo` (disable with `sessioninfo=false`).
"""
function FileIO.save(file, uf::T; compress = false, sessioninfo = true) where {T<:UnfoldModel}
    jldopen(file, "w"; compress = compress) do f
        f["uf"] = T(
            design(uf),
            [
                typeof(uf.designmatrix[k])(
                    Unfold.formulas(uf)[k],
                    empty_modelmatrix(designmatrix(uf)[k]),
                    Unfold.events(uf)[k],
                ) for k = 1:length(uf.designmatrix)
            ],
            uf.modelfit,
        )
        f["uf_metadata"] = (
            unfold = string(something(pkgversion(Unfold), "unversioned")),
            julia = string(VERSION),
            jld2 = string(pkgversion(JLD2)),
        )
        sessioninfo && (f["uf_sessioninfo"] = _session_info())
    end
end

# compact list of all loaded package versions, as a poor man's Pkg.status()
function _session_info()
    pkgs = sort!(collect(Base.loaded_modules); by = p -> string(p.second))
    return join(["$(m) v$(something(pkgversion(m), "?"))" for (_, m) in pkgs if pkgversion(m) !== nothing], ", ")
end

# `metadata` is `nothing` for files saved before `uf_metadata` existed
function _report_metadata(metadata)
    metadata === nothing && return
    saved = string(get(metadata, :unfold, "unknown"))
    current = string(something(pkgversion(Unfold), "unversioned"))
    saved != current && @info "The loaded model was saved with Unfold $saved, you are running Unfold $current"
end

"""
    empty_modelmatrix(d::AbstractDesignMatrix)
returns an empty modelmatrix of the type DesignMatrix type of `d`
"""
function empty_modelmatrix(d::AbstractDesignMatrix)
    return typeof(d)().modelmatrix
end


"""
    FileIO.load(file, ::Type{<:UnfoldModel}; generate_Xs=true)

Load UnfoldModel from a .jld2 file.

By default, the designmatrix is reconstructed. If it is not needed set `generate_Xs=false`
which improves time-efficiency.

If the file contains `uf_metadata` (written by `FileIO.save`), an `@info` is printed when it was
saved with a different Unfold version than the running one.
"""
function FileIO.load(file, ::Type{<:UnfoldModel}; generate_Xs = true)
    uf, metadata = jldopen(file, "r") do f
        meta = haskey(f, "uf_metadata") ? f["uf_metadata"] : nothing
        return f["uf"], meta
    end
    _report_metadata(metadata)

    form = formulas(designmatrix(uf))
    events = Unfold.events(designmatrix(uf))

    @debug typeof.(form) typeof.(events) size(form) size(events)
    # potentially don't generate Xs, but always generate it for LinearModels as it is small + cheap + we actually need it for many functions
    if generate_Xs || uf isa UnfoldLinearModel
        X = _modelcols(form, events)
    else
        #nd = length(size(modelmatrix(designmatrix(uf)[1])))
        #@debug typeof.(designmatrix(uf))
        #X = [sparse(Array{eltype(uf)}(undef, repeat([0], nd)...)) for k = 1:length(form)]
        X = [empty_modelmatrix(designmatrix(uf)[k]) for k = 1:length(form)]

    end

    modelfit =
        if isa(uf.modelfit, JLD2.ReconstructedMutable{Symbol("Unfold.LinearModelFit")})
            @warn "old Unfold Model detected, trying to 'upgrade' uf.modelfit"
            mf = uf.modelfit
            T = typeof(mf.estimate)
            if isempty(mf.standarderror)
                LinearModelFit(mf.estimate, mf.info)
            else
                LinearModelFit(mf.estimate, mf.info, T(mf.standarderror))
            end
        else
            uf.modelfit
        end

    @debug typeof(uf) typeof(form) typeof(X) typeof(events) size(form) size(X) size(events)
    # reintegrate the designmatrix
    return typeof(uf)(uf.design, typeof(designmatrix(uf)[1]).(form, X, events), modelfit)
end
