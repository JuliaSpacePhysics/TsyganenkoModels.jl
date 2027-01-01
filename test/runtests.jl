# Reference: https://github.com/tsssss/geopack/blob/master/geopack/test_geopack1.md

using TsyganenkoModels
using Test
using Dates

@testset "Code quality (Aqua.jl)" begin
    using Aqua
    Aqua.test_all(TsyganenkoModels; persistent_tasks = false)
end

@testset "Dynamic pressure" begin
    for pdyn in (NaN, Inf, 0.0, -1.0)
        for M in (T96, T01, TS04)
            @test_throws DomainError M(; pdyn, dst = -10, byimf = 0, bzimf = 0)
        end
        @test_throws DomainError TA16(; pdyn, symhc = -30, xind = 0.8, byimf = 3)
    end
end

@testset "External magnetic fields" begin
    using GeoCotrans: GSW, rotation
    time = DateTime(2001, 1, 1, 2, 3, 4)
    xyz = [-5.1, 0.3, 2.8]
    r = GSM(xyz)
    ps = -0.533585131
    model = T89(iopt = Int32(2))
    B_true = GSM(20.77213175686351, -0.6465547428023687, -15.071641970338984)
    @test model(r, time) ≈ B_true rtol = 1.0e-4
    @test_throws ArgumentError model(r, ps)

    field = Tilted(model, ps)
    @test field(r) == B_true
    later = time + Month(6)
    R = rotation(GSM => GEO, later)
    @test field(GEO(R * xyz), later) ≈ GEO(R * Vector(B_true))

    param = (; pdyn = 2.0, dst = -87.0, byimf = 2.0, bzimf = -5.0)

    t96 = Tilted(T96(param), ps)
    t01 = Tilted(T01(param), ps)
    @test t96(r) ≈ GSM(61.17831041891597, -1.4611958991749145, -40.44973158310239)
    @test t01(r) ≈ GSM(46.972663449207076, 1.5442350206329172, -31.3541847716317) rtol = 1.0e-6
    @test Tilted(TS04(param), ps)(r) ≈ GSM(25.835474201385036, 1.5987724615979861, -18.1054945348421)

    # TA16_RBF.f (11/23/2021) compiled with gfortran; agrees to ~1e-9 as it truncates π and the degree-to-radian factor
    vgse = (-400.0, 30.0, 0.0)
    gsw = GSW(vgse)
    quiet = TA16(; pdyn = 2.0, symhc = -30.0, xind = 0.8, byimf = 3.0, vgse)
    storm = TA16(pdyn = 6.0, symhc = -120.0, xind = 1.8, byimf = -7.0)
    wind = Tilted(quiet, ps)
    @test_throws ArgumentError wind(r)
    @test wind(gsw(xyz)) ≈ gsw(36.193199414830254, 2.4386939542793806, -19.349898119812217) rtol = 1.0e-8
    @test Tilted(storm, 0.4)(GSM(8.0, -3.0, 1.0)) ≈ GSM(54.775603850148237, -3.0340767211959898, 26.967360173238905) rtol = 1.0e-8

    @testset "near magnetopause and outside magnetosphere" begin
        # intermediate sigma case (S0 - DSIG < sigma < S0 + DSIG)
        @test t96(GSM(-6.5, 13, 13.0)) ≈ GSM(10.64621818721388, -0.8896267128450983, 1.9983159012100993)
        @test t01(GSM(-6.5, 10, 13.0)) ≈ GSM(33.90299388160385, -3.7496216888652825, -4.16584515175392) rtol = 1.0e-6
        @test t01(GSM(-6.5, 10, 23.0)) ≈ GSM(-0.281726292169127, 3.0187227770015053, -0.45328468009496703) rtol = 1e-14
    end
end


@testset "Magnetopause" begin
    using GeoCotrans: at, rotation
    time = DateTime(2015, 3, 17, 17)
    param = (; pdyn = 2.0, dst = -20.0, byimf = 2.0, bzimf = -5.0)
    ψ = 0.3
    is_ext(f, r, q0) = (B = Vector(f(GSM(r))) .+ TsyganenkoModels.dipole(ψ, r...; q0); abs(B[1]) < 1.0e-9 && abs(B[2] * param.bzimf - B[3] * param.byimf) < 1.0e-9)
    for (M, q0) in ((T96, 30574.0), (T01, 30115.0), (TS04, 30115.0)), u in ([1, 0, 0], [-0.6, 0, 0.8])
        field = Tilted(M(param), ψ)
        lo, hi = 5.0, 40.0
        for _ in 1:12; mid = (lo + hi) / 2; inside_magnetopause(field, GSM(mid * u)) ? (lo = mid) : (hi = mid); end
        @test is_ext(field, 1.1 * hi * u, q0) && !is_ext(field, 0.9 * lo * u, q0)
    end
    r = [7.0, 5.0, 1.0]
    model = Driven(TS04, _ -> param) + IGRF()
    for s in (1, 2)
        rgeo = rotation(GSM => GEO, time) * (s * r)
        @test inside_magnetopause(model, GEO(rgeo), time) == (s == 1)
        @test inside_magnetopause(at(model, time; from = GEO), rgeo) == (s == 1)
        @test inside_magnetopause(at(model, time; from = GSM), GEO(rgeo)) == (s == 1)
    end
    @test inside_magnetopause(T96(param), GSM(r))
    @test_throws ArgumentError inside_magnetopause(T01(param), GSM(r))
    @test_throws ArgumentError inside_magnetopause(T89(2) + IGRF(), GSM(r), time)
end

@testset "Composite magnetic fields" begin
    using Dates
    using TsyganenkoModels: at
    time = DateTime(2001, 1, 1, 2, 3, 4)
    r_gsm = GSM(-5.1, 0.3, 2.8)
    model = T89(3) + IGRF()
    B_true = GSM(289.34552144342604, -20.162245780356457, -68.44100172746695)
    @test model(r_gsm, time) ≈ B_true
    calls = Ref(0)
    source = _ -> (calls[] += 1; (; iopt = 3))
    bound = at(Driven(T89, source) + IGRF(), time)
    @test bound(r_gsm) ≈ model(r_gsm, time)
    @test bound(GSM(-4.0, 0.5, 1.0)) ≈ model(GSM(-4.0, 0.5, 1.0), time)
    @test calls[] == 1
end

@testset "External magnetic fields - Components" begin
    @test TsyganenkoModels.r2inner(1, 2, 3) == (-10.166350217481673, 16.22849226559209, -4.448363653306496)
    @test collect(TsyganenkoModels.r2sheet(1, 2, 3)) ≈ [9.453799383727832, 2.8367547754153284, 0.8914493552029839]

    # Geopack.geopack.t96.birk1shld(1,2,3,4)
    @test collect(TsyganenkoModels.shlcar(TsyganenkoModels.BIRK1_SHLD, Val(4), 1, 2, 3, 4)) ≈ [2.525027295079125, 0.05065465250867974, 0.12243989839075299]

    # Geopack.geopack.t96.birk1tot_02(1,2,3,-0.46)
    @test collect(TsyganenkoModels.birk1tot_02(1, 2, 3, -0.46)) ≈ [-4.138521384351386, 1.7274528180037634, -1.957000062050696]

    ps = -0.46049650108726486
    @test collect(TsyganenkoModels.dipole_shield(1, 2, 3, ps)) ≈ [-6.624367426893622, 0.5530405783442072, 19.261862546642284]

    @test collect(TsyganenkoModels.rc_symm(0, 0, 1)) ≈ [0.0, 0.0, -15.875017940770613] rtol = 1.0e-6
    @test collect(TsyganenkoModels.prc_quad(0, 0, 1)) ≈ [-38.33420080986639, 0.0, 0.0] rtol = 1.0e-6
end

@testset "Field line tracing" begin
    using Dates
    using GeoCotrans
    using OrdinaryDiffEqTsit5

    # Test case from https://github.com/tsssss/geopack/blob/master/geopack/test_geopack1.md
    # geopack dir=-1 = parallel to B (geopack sign convention is opposite to GeoCotrans dir=1)
    time = DateTime(2001, 1, 1, 2, 3, 4)
    r_gsm = GSM(-5.1, 0.3, 2.8)
    param = (; pdyn = 2.0, dst = -87.0, byimf = 2.0, bzimf = -5.0)

    # Geopack reference footpoints (parallel to B, r0=1.1 RE, w1-w6=0)
    # ~1% systematic offset vs geopack expected: geopack uses fixed-step RK4 (ds=0.5 RE, ~8 steps)
    # compared to our more accurate fully converged Tsit5
    footpoints = (;
        T89 = GSM(-0.7169607888154808, 0.03270815651368241, 0.8251160327006916),
        T96 = GSM(-0.7231220043155986, 0.03524984007351079, 0.818160665907448),
        T01 = GSM(-0.7206908533178673, 0.039122906017394675, 0.8206093486807777),
        TS04 = GSM(-0.7147665538572625, 0.035790564238260165, 0.8271336967350074),
    )

    models = (;
        T89 = T89(2) + IGRF(),
        T96 = T96(param) + IGRF(),
        T01 = T01(param) + IGRF(),
        TS04 = TS04(param) + IGRF(),
    )

    for name in keys(models)
        sol = trace(r_gsm, time, Tsit5(); model = models[name], dir = 1, rmin = 1.1, rmax = 10.0)
        footpoint = GSM(sol.u[end]...)
        @test footpoint ≈ footpoints[name] rtol = 1.0e-2
    end
end

include("driven.jl")
