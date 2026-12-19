using TsyganenkoModels: inputs, fill_gaps!, t01_g, ts05_w, ta16_inputs

@testset "Driven models" begin
    t = DateTime(2001, 1, 1, 2, 3, 4)
    r = GSM(-5.1, 0.3, 2.8)
    param = (; pdyn = 2.0, dst = -87.0, byimf = 2.0, bzimf = -5.0)
    @test (Driven(T96, _ -> param) + IGRF())(r, t) == (T96(param) + IGRF())(r, t)

    wind = (; pdyn = 2.0, symhc = -30.0, xind = 0.8, byimf = 3.0, vgse = [-420., -35., 5.])
    @test Driven(TA16, _ -> wind)(r, t) == TA16(wind)(r, t)
    @test Driven(TA16, _ -> wind)(GEO(-5.1, 0.3, 2.8), t) == TA16(wind)(GEO(-5.1, 0.3, 2.8), t)

    x = [NaN, 1.0, NaN, NaN, 4.0, NaN, NaN, NaN, 8.0, NaN]
    @test isequal(fill_gaps!(x; maxgap = 2), [NaN, 1, 2, 3, 4, NaN, NaN, NaN, 8, NaN])

    # Tsyganenko (2002b) §3.1: V = 400 km/s, By = 0, Bz = -5 nT gives G1 ≈ 6, G2 = 10
    n = 4000
    v, by, bz = fill(400.0, n), zeros(n), fill(-5.0, n)
    @test collect(t01_g(v, by, bz, n)) ≈ [400 * 0.125^2 / 1.125, 10]

    # Driving functions S_k = 1 (density 5/1.16, 400 km/s, Bs = 5 nT) held steady: W_k → 1
    den = fill(5 / 1.16, n)
    @test all(w -> isapprox(w, 1; rtol = 0.05), ts05_w(den, v, bz)[n])
    # Memory carries across a gap: a missing sample counts as no driving
    gappy, northward = copy(bz), copy(bz)
    gappy[n - 100] = NaN
    northward[n - 100] = 1
    w = ts05_w(den, v, gappy)
    @test w[n] == ts05_w(den, v, northward)[n]
    @test all(isnan, w[n - 100])

    # TA16 Newell index: By = -3, Bz = -4 nT has sin²(θ/2) = 0.9
    p = ta16_inputs(ones(40), zeros(40), fill(400.0, 40), fill(-3.0, 40), fill(-4.0, 40), 20)
    @test p.xind ≈ 1.0e-4 * 400^(4 / 3) * 5^(2 / 3) * 0.9^(4 / 3)
    # Trailing window: 5-min By of 2015-02-28 03:10–03:40 and ⟨By⟩ = -0.71 at 03:40 from Tsyganenko's
    # 2015_OMNI_5m_with_GEO_RBF_TA17_drivers.dat; 6-sample windows give -1.10 or -0.37.
    by = [1.58, 1.17, 1.17, -0.68, -2.53, -2.91, -2.79, 0, 0, 0]
    @test ta16_inputs(ones(10), zeros(10), fill(400.0, 10), by, zeros(10), 7).byimf ≈ -0.71 atol = 0.005
end

using CDAWeb

@testset "OMNI windows" begin
    ext = Base.get_extension(TsyganenkoModels, :TsyganenkoModelsCDAWebExt)
    day = Date(2001, 1, 1)  # synthetic data, not fetched
    try
        k = Float64.((1 - ext.PAD):(ext.PER_DAY + ext.PAD))
        n = length(k)
        pdyn = 100 .+ k
        pdyn[ext.PAD + 2] = NaN
        ext.HOURLY[(day, "KP")] = fill(30.0, 24)
        ext.HOURLY[(day, "KP")][2] = NaN
        ext.HOURLY[(day, "DST")] = collect(1.0:24)
        t = DateTime(day)
        @test inputs(Driven(T89), t).iopt === 4
        @test_throws ArgumentError inputs(Driven(T89), t + Hour(1))
        @test !haskey(ext.OMNI_DAYS, day)
        ext.OMNI_DAYS[day] = ext.OMNIDay(pdyn, 400 .+ k, zeros(n), zeros(n), fill(-5.0, n), k)
        ext.TS04_W[day] = [(x, x, x, x, x, x) for x in 1.0:ext.PER_DAY]
        ext.TA16_OBS[day] = ext.TA16Obs(zeros(n), zeros(n), fill((-400.0, 0.0, 0.0), n))
        for minutes in (59, 60, 1439)
            h = minutes ÷ 60 + 1
            p = inputs(Driven(T96), t + Minute(minutes))
            @test p.pdyn ≈ (h == 1 ? 100 + 76 / 11 : 100 + 12h - 5.5)
            @test p.dst == h
        end
        for minutes in (0, 1439)
            sample = minutes ÷ 5 + 1
            p = inputs(Driven(T01), t + Minute(minutes))
            @test (p.pdyn, p.dst) == (100 + sample, sample)
            @test p.g2 ≈ 0.025 * (400 + sample - 5.5)
            @test inputs(Driven(TS04), t + Minute(minutes)).w6 == sample
        end
        @test_throws ArgumentError inputs(Driven(T01), t + Minute(5))
        for minutes in (0, 1439)
            sample = minutes ÷ 5 + 1
            p = inputs(Driven(TA16), t + Minute(minutes))
            valid = filter(!=(2), collect((sample - 3):(sample + 3)))
            @test p.symhc ≈ sum(0.8j - 13sqrt(100 + j) for j in valid) / length(valid)
        end
    finally
        foreach(c -> delete!(c, day), (ext.OMNI_DAYS, ext.TS04_W, ext.TA16_OBS))
        foreach(name -> delete!(ext.HOURLY, (day, name)), ("KP", "DST"))
    end
end

@testset "OMNI live" begin
    using GeoCotrans: GSW, at, rotation
    t = DateTime(2017, 9, 8, 12, 2)  # Kp = 8- storm
    @test inputs(Driven(T89), t).iopt == 7
    r = (-5.1, 0.3, 2.8)
    for M in (T96, T01, TS04)
        m = Driven(M)
        @test m(GSM(r), t) == Tilted(M(inputs(m, t)), dipole_tilt(t))(GSM(r))
    end
    p = inputs(Driven(TA16), t)
    f = GSW(p.vgse)
    R = rotation(GSM => f, t)
    field = Tilted(TA16(; p...), dipole_tilt(t, f))
    B = GSM(R' * Vector(field(f(R * collect(r)))))
    @test Driven(TA16)(GSM(r), t) ≈ B
    @test at(Driven(TA16), t)(GSM(r)) ≈ B
    # Pdyn of Tsyganenko's 2015_OMNI_5m_with_GEO_RBF_TA17_drivers.dat at 2015-04-15 07:05
    @test inputs(Driven(TA16), DateTime(2015, 4, 15, 7, 7)).pdyn ≈ 8.27 atol = 0.005
end
