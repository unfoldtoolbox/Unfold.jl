
@testset "FIR" begin
    firbase = firbasis((-1, 1), 10)

    # test optional call
    @test Unfold.kernel(firbase, 1) == Unfold.kernel(firbasis((-1, 1), 10), 1)

    @test typeof(Unfold.name(firbase)) <: String
    # test basics of basisfunction
    @test length(collect(Unfold.colnames(firbase))) == 21
    @test unique(Unfold.kernel(firbase, 1)) == [1.0, 0.0]

    # test length consistency
    @test length(Unfold.colnames(firbase)) == size(Unfold.kernel(firbase, 3.1))[2]
    @test length(Unfold.times(firbase)) == size(Unfold.kernel(firbase, 3.1))[1]

    # testing the non-sampling rate samples

    # test the interpolate / true false
    firbase_off = firbasis((-1, 1), 10; interpolate = false)
    firbase_on = firbasis((-1, 1), 10; interpolate = true)

    @test Unfold.kernel(firbase_off, 0.5)[1:3, 1:3] == [1 0 0; 0 1 0; 0 0 1]
    @test Unfold.kernel(firbase_on, 0.5)[1:3, 1:3] ==
          [0.5 0.0 0.0; 0.5 0.5 0.0; 0.0 0.5 0.5]

    # defining a firkernel with a duration = 1 sample, should be equal to the non-duration one
    f_dur = Unfold.firkernel([103.3; 1], range(-0.1, step = 0.01, stop = 0.31))
    f_fir = Unfold.firkernel(103.3, range(-0.1, step = 0.01, stop = 0.31))
    @test f_dur == f_fir

    # shift_onset must match the number of negative samples, even if τ * sfreq is not exactly integer (-0.07 * 100 = -7.000000000000001)
    for (τ1, shift) in ((-0.07, -7), (-0.57, -57), (-0.1, -10), (0.29, 29))
        @test Unfold.shift_onset(firbasis((τ1, 0.5), 100)) == shift
    end
end

@testset "FIR duration" begin
    firbase = firbasis((-1, 1), 10, scale_duration = true)
    # test duration for samples = 4
    f_dur = Unfold.kernel(firbase, [1, 4])
    @test all(sum(f_dur, dims = 1) .== 4)

end

@testset "FIR scaled " begin
    fb = firbasis(τ = (-1, 2), sfreq = 5, scale_duration = Interpolations.Linear())
    @test Unfold.width(fb) == 5 * 3 + 1
    # Unfold.height(fb) - kind of undefiend; where do we really need it?
    @test size(Unfold.kernel(fb, [0, 16])) == (16, 16)
    @test size(Unfold.kernel(fb, [0, 20])) == (20, 16)
    @test size(Unfold.kernel(fb, [0, 2])) == (2, 16)
end

@testset "Fir scaled fit tests" begin
    dat, evts = UnfoldSim.predef_eeg(sfreq = 10, n_repeats = 10)
    evts.duration = repeat(1:20, 10)
    b1 = firbasis(τ = (-1, 2), sfreq = 10, scale_duration = Interpolations.Linear())
    b1a = firbasis(τ = (-1, 2), sfreq = 10, scale_duration = false)


    m = fit(
        UnfoldModel,
        ["car" => (@formula(0 ~ 1), b1)],
        evts,
        dat,
        eventcolumn = :condition,
        eventfields = [:latency, :duration],
    )
    @test size(coef(m)) == (1, 31)
    evts.duration[evts.condition .== "face"] .= 1 # don't duration scale other predictors
    m = fit(
        UnfoldModel,
        [
            "car" => (@formula(0 ~ 1), b1)
            "face" => (@formula(0 ~ 1), b1a)
        ],
        evts,
        dat,
        eventcolumn = :condition,
        eventfields = [:latency, :duration],
    )
    @test unique(modelmatrix(m)[1:100, (end÷2+1):end]) == [0.0, 1.0] # test that the duration of "1" is used
    @test size(coef(m)) == (1, 31 * 2)

end

@testset "BOLD" begin

    boldbase = hrfbasis(2.0, name = "test")

    @test Unfold.name(boldbase) == "test"
    @test Unfold.kernel(boldbase, 0) == Unfold.kernel(boldbase, 1)
    @test Unfold.kernel(boldbase, 0.1) != Unfold.kernel(boldbase, 1) # testing fractional kernel generation
    @test findmax(Unfold.kernel(boldbase, 0.3))[2][1] == 4


end

@testset "timespline" begin
    splinebase = Unfold.splinebasis(τ = (-1, 1), sfreq = 20, nsplines = 10, name = "car")

    @test length(Unfold.colnames(splinebase)) == size(Unfold.kernel(splinebase, 3.1))[2]
    @test length(Unfold.times(splinebase)) == size(Unfold.kernel(splinebase, 3.1))[1]

    # Use the basis in an actual model fit/predict cycle.
    dat, evts = UnfoldSim.predef_eeg(sfreq = 20, n_repeats = 5)
    m = fit(
        UnfoldModel,
        ["car" => (@formula(0 ~ 1), splinebase)],
        evts,
        dat,
        eventcolumn = :condition,
    )

    yhat = predict(m)
    @test size(modelmatrix(m), 2) == size(coef(m), 2)


end
