data, evts = loadtestdata("test_case_3a") #
f = @formula 0 ~ 1 + conditionA + continuousA # 1

# prepare data
data_r = reshape(data, (1, :))
data_r = vcat(data_r, deepcopy(data_r))#add second channel

#--------------------------#
# Mass Univariate Linear ##
#--------------------------#
data_e, times = Unfold.epoch(data = data_r, tbl = evts, τ = (-1.0, 1.9), sfreq = 20) # cut the data into epochs


@testset "Float32" begin
    evts_nomiss, dat_nomiss = Unfold.drop_missing_epochs(evts, data_e)
    uf = fit(UnfoldModel, f, evts_nomiss, Float32.((dat_nomiss)), times)
    @test typeof(uf) == UnfoldLinearModel{Float32}
    @test eltype(coef(uf)) == Float32
    uf = fit(UnfoldModel, f, evts_nomiss, Float16.((dat_nomiss)), times)
    @test eltype(coef(uf)) == Float16

    # continuos case
    basisfunction = firbasis(τ = (-1, 1), sfreq = 20)
    uf = fit(UnfoldModel, [Any => (f, basisfunction)], evts_nomiss, Float32.(data_r))
    @test typeof(uf) == UnfoldLinearModelContinuousTime{Float32}
    @test eltype(coef(uf)) == Float32
end
#---
@testset "test manual pathway" begin
    uf = UnfoldLinearModel{Union{Float64,Missing}}([Any => (f, times)])
    designmatrix!(uf, evts; eventcolumn = "type")
    fit!(uf, data_e)


    @test typeof(uf.modelfit) == Unfold.LinearModelFit{Union{Missing,Float64},3}
    @test !isempty(coef(uf.modelfit))

end

@testset "epoched auto multi-event" begin

    evts_local = deepcopy(evts)
    evts_local.type .= repeat(["A", "B"], nrow(evts) ÷ 2)

    uf = fit(UnfoldModel, ["A" => (f, times)], evts_local, data_e; eventcolumn = "type")
    @test size(coef(uf)) == (2, 59, 3)
    uf_2events = fit(
        UnfoldModel,
        ["A" => (f, times), "B" => (@formula(0 ~ 1), times)],
        evts_local,
        data_e;
        eventcolumn = "type",
    )
    @test size(coef(uf_2events)) == (2, 59, 4)

    c = coeftable(uf)
    c2 = coeftable(uf_2events)
    @test c2[c2.eventname .== "A", :] == c

    # Symbol event names
    evts_local.type_sym = Symbol.(evts_local.type)
    uf_sym = fit(
        UnfoldModel,
        [:A => (f, times), :B => (@formula(0 ~ 1), times)],
        evts_local,
        data_e;
        eventcolumn = "type_sym",
    )
    @test coeftable(uf_sym).eventname == Symbol.(c2.eventname)

    e_uf = effects(Dict(:condtionA => [0, 1]), uf)
    e_uf2 = effects(Dict(:condtionA => [0, 1]), uf_2events)

end

@testset "test Autodetection" begin
    @test Unfold.design_to_modeltype([Any => (@formula(0 ~ 1), 0:10)]) == UnfoldLinearModel
    @test Unfold.design_to_modeltype([Any => (@formula(0 ~ 1 + A), 0:10)]) ==
          UnfoldLinearModel
    @test Unfold.design_to_modeltype([
        Any => (@formula(0 ~ 1 + A), firbasis(τ = (-1, 1), sfreq = 20)),
    ],) == UnfoldLinearModelContinuousTime


end

@testset "Bad Input" begin
    # check that if UnfoldLinearModel or UnfoldLinearModelContinuousTime is defined, that the design is appropriate
    basisfunction = firbasis(τ = (-1, 1), sfreq = 20)
    @test_throws "AssertionError" fit(
        UnfoldLinearModel,
        [Any => (@formula(0 ~ 1), basisfunction)],
        evts,
        data_r,
    )
    @test_throws "AssertionError" fit(
        UnfoldLinearModel,
        [Any => (@formula(0 ~ 1), basisfunction)],
        evts,
        data_e,
    )
    @test_throws "AssertionError" fit(
        UnfoldLinearModelContinuousTime,
        [Any => (@formula(0 ~ 1), 0:0.1:1)],
        evts,
        data_r,
    )


end

@testset "automatic, non-vector call;missings" begin
    times = -1.0:0.05:1.9
    m_mul = coeftable(fit(UnfoldLinearModel, f, evts, data_e, times))

    @test m_mul[(m_mul.channel .== 1) .& (m_mul.time .== 0.1), :estimate] ≈ [2, 3, 4]



    data_e_noreshape, times =
        Unfold.epoch(data = data, tbl = evts, τ = (-1.0, 1.9), sfreq = 20) # cut the data into epochs
    m_mul_noreshape = coeftable(fit(UnfoldLinearModel, f, evts, data_e_noreshape, times))

    @test m_mul_noreshape[
        (m_mul_noreshape.channel .== 1) .& (m_mul_noreshape.time .== 0.1),
        :estimate,
    ] ≈ [2, 3, 4]
    @test size(m_mul_noreshape)[1] == size(m_mul)[1] / 2
    # test 2D call for UnfoldLinearModel
    m_mul_autoreshape =
        coeftable(fit(UnfoldLinearModel, f, evts, data_e_noreshape[1, :, :], times))
    m_mul_autoreshape == m_mul_noreshape
    # Add Missing in Data
    data_e_missing = deepcopy(data_e)
    #data_e_missing[1, 25:end, :] .= missing
    m_mul_missing = Unfold.fit(UnfoldLinearModel, f, evts, data_e_missing, times)

    _evts, _data_e = Unfold.drop_missing_epochs(evts, data_e)
    m_mul_nomissing = Unfold.fit(UnfoldLinearModel, f, _evts, _data_e, times)

    @test all(isapprox.(coef(m_mul_missing), coef(m_mul_nomissing)))

    # Special solver solver_lsmr_se with Standard Error
    se_solver = solver = (x, y) -> Unfold.solver_default(x, y; stderror = true)
    m_mul_se =
        coeftable(Unfold.fit(UnfoldModel, f, evts, data_e, times; solver = se_solver))
    @test all(m_mul_se.estimate .≈ m_mul.estimate)
    @test !all(isnothing.(m_mul_se.stderror))

    # robust solver
    #ext = Base.get_extension(Unfold, :UnfoldRobustModelsExt)
    rob_solver = (x, y) -> Unfold.solver_robust(x, y)#,rlmOptions=(initial_coef=zeros(3 *length(times)),))
    data_outlier = copy(data_e)
    data_outlier[:, 31, 1] .= 1000
    m_mul_rob = coeftable(
        Unfold.fit(UnfoldModel, f, evts, data_outlier, times, solver = rob_solver),
    )
    ix = findall(m_mul_rob.time .≈ 0.5)
    @test all(m_mul_rob.estimate[ix] .≈ m_mul.estimate[ix])

    m_mul_outlier = coeftable(Unfold.fit(UnfoldModel, f, evts, data_outlier, times))
end

@testset "standard-errors solver" begin
    data, evts = UnfoldSim.predef_eeg(; noiselevel = 10, return_epoched = true)
    data = reshape(data, 1, size(data)...)
    f = @formula 0 ~ 1 + condition + continuous
    # generate ModelStruct
    se_solver = (x, y) -> Unfold.solver_default(x, y, stderror = true)
    fit(
        UnfoldModel,
        [Any => (f, range(0, length = size(data, 2), step = 1 / 100))],
        evts,
        data;
        solver = se_solver,
    )
end


#---------------------------------#
## Timexpanded Univariate Linear ##
#---------------------------------#
basisfunction = firbasis(τ = (-1, 1), sfreq = 20)

@testset "timeexpanded univariate linear+missings" begin

    m_tul = coeftable(fit(UnfoldModel, f, evts, data_r, basisfunction))

    @test isapprox(
        m_tul[(m_tul.channel .== 1) .& (m_tul.time .== 0.1), :estimate],
        [2, 3, 4],
        atol = 0.01,
    )

    # test without reshape, i.e. 1 channel vector e.g. size(data) = (1200,)
    m_tul_noreshape = coeftable(fit(UnfoldModel, f, evts, data, basisfunction))
    @test size(m_tul_noreshape)[1] == size(m_tul)[1] / 2

    # Test under missing data
    data_missing = Array{Union{Missing,Float64}}(undef, size(data_r))
    data_missing .= deepcopy(data_r)
    data_missing[4500:4600] .= missing

    m_tul_missing = coeftable(fit(UnfoldModel, f, evts, data_missing, basisfunction))

    @test isapprox(m_tul_missing.estimate, m_tul.estimate, atol = 1e-4)  # higher tol because we remove stuff


    ## Test multiple basisfunctions
    b1 = firbasis(τ = (-1, 1), sfreq = 20)
    b2 = firbasis(τ = (-1, 1), sfreq = 20)

    f1 = @formula 0 ~ 1 + continuousA # 1
    f2 = @formula 0 ~ 1 + continuousA # 1

    # Fast-lane new implementation
    res = coeftable(
        fit(
            UnfoldModel,
            [0 => (f1, b1), 1 => (f2, b2)],
            evts,
            data_r,
            eventcolumn = "conditionA",
        ),
    )

    # slow manual
    X1 = designmatrix(
        UnfoldLinearModelContinuousTime,
        f1,
        filter(x -> (x.conditionA == 0), evts),
        b1,
    )
    X2 = designmatrix(
        UnfoldLinearModelContinuousTime,
        f2,
        filter(x -> (x.conditionA == 1), evts),
        b2,
    )
    # vector (not Dict) so the event order matches X1 + X2 on all Julia versions
    # (Julia 1.13 changed key hashing, JuliaLang/julia#59691, which reordered Dicts)
    uf = UnfoldLinearModelContinuousTime([0 => (f1, b1), 1 => (f2, b2)], X1 + X2)
    @time fit!(uf, data_r)
    tmp = coeftable(uf)

    # test fast way & slow way to be identical
    @test all(tmp.estimate .== res.estimate)

end

@testset "runtime tests" begin

    # runntime tests - does something explode?
    for k = 1:4
        local f
        if k == 1
            f = @formula 0 ~ 1
        elseif k == 2
            f = @formula 0 ~ 1 + conditionA
        elseif k == 3
            f = @formula 0 ~ 0 + conditionA
        elseif k == 4
            f = @formula 0 ~ 1 + continuousA
        end

        fit(UnfoldModel, f, evts, data_e, times)
        fit(UnfoldModel, f, evts, data, basisfunction)
    end
end

@testset "automatic, non-dictionary call" begin
    m_mul = coeftable(fit(UnfoldLinearModel, f, evts, data_e, times))

    @test m_mul[(m_mul.channel .== 1) .& (m_mul.time .== 0.1), :estimate] ≈ [2, 3, 4]
end


@testset "Special solver solver_lsmr_se with Standard Error" begin
    se_solver = solver = (x, y) -> Unfold.solver_default(x, y, stderror = true)
    m_tul_se =
        coeftable(fit(UnfoldModel, f, evts, data_r, basisfunction, solver = se_solver)) #with
    m_tul = coeftable(fit(UnfoldModel, f, evts, data_r, basisfunction)) #without
    @test all(m_tul_se.estimate .== m_tul.estimate)
    @test !all(isnothing.(m_tul_se.stderror))

    #m_mul_se,m_mul_se = fit(UnfoldLinearModel,f,evts,data_e.+randn(size(data_e)).*5,times,solver=se_solver)
    #plot(m_mul_se[m_mul_se.channel.==1,:],se=true)
    #m_tul_se,m_tul_se = fit(UnfoldLinearModel,f,evts,data_r.+randn(size(data_r)).*5,basisfunction,solver=se_solver)
    #plot(m_tul_se[m_tul_se.channel.==1,:],se=true)

end



@testset "non-integer fir no interpolation #200" begin

    data, evts = UnfoldSim.predef_eeg()
    evts.latency .= evts.latency + rand(length(evts.latency))
    f = @formula 0 ~ 1 + condition + continuous
    # generate ModelStruct
    m = fit(UnfoldModel, [Any => (f, firbasis([-0.111, 0.2312], 100))], evts, data;)
end

@testset "missing data modelfit" begin

    data, evts = UnfoldSim.predef_eeg()
    data = allowmissing(data)
    data[500:600] .= missing

    f = @formula 0 ~ 1 + condition + continuous
    # generate ModelStruct
    m = fit(UnfoldModel, [Any => (f, firbasis([-0.111, 0.2312], 100))], evts, data;)
end


@testset "check_data" begin
    uf_l = UnfoldLinearModel
    uf_cl = UnfoldLinearModelContinuousTime

    data_1 = rand(10)
    data_2 = rand(2, 10)
    data_3 = rand(2, 10, 20)
    @test length(size(Unfold.check_data(uf_l, data_3))) == 3 # returns dims 3
    @test_throws ErrorException Unfold.check_data(uf_l, data_1) # should error
    @test length(size(Unfold.check_data(uf_l, data_2))) == 3 # returns dims 3
    @test length(size(Unfold.check_data(uf_cl, data_1))) == 2 # returns dims 2
    @test length(size(Unfold.check_data(uf_cl, data_2))) == 2 # returns dims 2
    @test_throws ErrorException Unfold.check_data(uf_cl, data_3) # cannot exist

end


@testset "warn if evts::Any" begin
    data, evts = UnfoldSim.predef_eeg()

    evts.condition = convert(Vector{Any}, (evts.condition))

    f = @formula 0 ~ 1 + condition + continuous
    # generate ModelStruct
    @test_warn "Careful, in your `evts`" fit(
        UnfoldModel,
        [Any => (f, firbasis([-0.111, 0.2312], 100))],
        evts,
        data;
        fit = false,
    )




end

@testset "char eventnames" begin
    @testset "massunivariate" begin

        data, evts = UnfoldSim.predef_eeg(return_epoched = true)

        f = @formula 0 ~ 1

        evts.event = convert(Vector{Char}, map(x -> x[1], evts.condition))
        times = 1:size(data, 1)
        m = fit(UnfoldModel, ['c' => (f, times), 'f' => (f, times)], evts, data)
        @test size(coef(m), 3) == 2
        predict(m; overlap = true)
    end


    @testset "deconv" begin

        data, evts = UnfoldSim.predef_eeg()

        f = @formula 0 ~ 1
        basis = firbasis((-0.1, 1), 100)
        evts.event = convert(Vector{Char}, map(x -> x[1], evts.condition))

        m = fit(UnfoldModel, ['c' => (f, basis), 'f' => (f, deepcopy(basis))], evts, data)
        @test size(coef(m), 2) == 222
        predict(m; overlap = true) # bug reported by rené
    end


end

@testset "multithreaded solvers match single-threaded" begin
    # the X'X solvers used to share one X'y buffer between threads
    Threads.nthreads() > 1 || @info "run tests with `julia -t 4` to exercise this testset"
    rng = StableRNG(1)
    X = randn(rng, 2000, 30)
    data = randn(rng, 32, 2000)
    for solver in (:qr, :pinv, :cholesky, :intern, :cg)
        ref = Unfold.solver_predefined(X, data; solver, show_progress = false).estimate
        mt = Unfold.solver_predefined(
            X,
            data;
            solver,
            multithreading = true,
            show_progress = false,
        ).estimate
        @test mt ≈ ref atol = 1e-6 # :cg is iterative and warm-started single-threaded; the race gave errors ~0.1
    end
end

@testset "standard errors use n - p degrees of freedom" begin
    rng = StableRNG(2)
    n, p = 20, 5
    X = hcat(ones(n), randn(rng, n, p - 1))
    y = randn(rng, 1, 1, n)
    b = X \ y[1, 1, :]
    se_ols = sqrt.(diag(inv(X' * X)) .* sum(abs2, y[1, 1, :] .- X * b) ./ (n - p))
    se = Unfold.solver_default(X, y; stderror = true, show_progress = false).standarderror
    @test vec(se) ≈ se_ols

    # 2D (continuous-time) path
    y2 = randn(rng, 1, n)
    b2 = X \ y2[1, :]
    se2_ols = sqrt.(diag(inv(X' * X)) .* sum(abs2, y2[1, :] .- X * b2) ./ (n - p))
    se2 = Unfold.solver_default(X, y2; stderror = true, show_progress = false).standarderror
    @test vec(se2) ≈ se2_ols
end

@testset "standard errors with a missing sample in one channel" begin
    rng = StableRNG(3)
    X = hcat(ones(200), randn(rng, 200))
    data = Array{Union{Missing,Float64}}(randn(rng, 2, 200))
    data[1, 10] = missing
    m = Unfold.solver_default(X, data; stderror = true, show_progress = false)
    @test size(m.standarderror) == (2, 2)
    @test !any(ismissing, m.standarderror)
end

@testset "solver history per channel and timepoint" begin
    rng = StableRNG(4)
    X = randn(rng, 30, 2)
    m3 = Unfold.solver_default(X, randn(rng, 2, 4, 30); show_progress = false)
    @test size(m3.info[3]) == (2, 4)
    @test all(isassigned.(Ref(m3.info[3]), eachindex(m3.info[3])))
    m2 = Unfold.solver_predefined(X, randn(rng, 2, 30); solver = :cg, show_progress = false)
    @test m2.info[3] isa Vector && length(m2.info[3]) == 2
end

@testset "lsmr history does not keep maxiter-sized buffers (#405)" begin
    rng = StableRNG(6)
    X = hcat(ones(50_000), randn(rng, 50_000))
    data = randn(rng, 2, 50_000)
    m = Unfold.solver_default(X, data; show_progress = false)
    h = m.info[3]
    @test all(x -> x.isconverged, h)
    @test Base.summarysize(h) < sizeof(data) / 10 # was ~3x sizeof(data)
end

@testset "X'X solvers on 3D (epoched) data" begin
    rng = StableRNG(5)
    X = hcat(ones(200), randn(rng, 200, 3))
    data = randn(rng, 2, 5, 200)
    ref = Unfold.solver_default(X, data; show_progress = false).estimate
    for solver in (:qr, :pinv, :cholesky, :intern, :cg)
        est = Unfold.solver_predefined(X, data; solver, show_progress = false).estimate
        @test est ≈ ref atol = 1e-6
    end
end
