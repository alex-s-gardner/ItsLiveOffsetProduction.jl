# The correlator's per-sensor settings: the displacement filter and the image filter.

using AutoriftItsLiveProduction: dispfilt, DISPFILT_STRICT, DISPFILT_OPTICAL, SPARSE_DISPFILT, correlator_filter, Job,
                                 SceneSource, WALLIS, HIGHPASS, WALLIS_FILL, NO_FILTER
using AutoriftItsLiveProduction.AutoRIFT: GardnerFilter
import AutoriftItsLiveProduction

job(platform, ref, sec) = Job(platform, platform, SceneSource(ref, ref, "", "", ""),
                              SceneSource(sec, sec, "", "", ""), ref * "_X_" * sec, "")

@testset "each sensor's displacement filter" begin
    for p in ("S2", "S1-SLC", "S1-BURST")
        @test dispfilt(p) == DISPFILT_STRICT
    end
    for p in ("L4", "L5", "L7", "L8", "L9", "AST", "NISAR-L1", "NISAR-L2")
        @test dispfilt(p) == DISPFILT_OPTICAL
    end
    @test (DISPFILT_STRICT.mad_scale, DISPFILT_STRICT.agree_tolerance) == (3.0, 0.15)
    @test (DISPFILT_OPTICAL.mad_scale, DISPFILT_OPTICAL.agree_tolerance) == (4.0, 0.15)
    # A sensor without its own entry gets the optical filter.
    @test dispfilt("RADARSAT-1") == DISPFILT_OPTICAL
    # The sparse search's filter is as loose as every fine filter in both coefficients.
    @test (SPARSE_DISPFILT.mad_scale, SPARSE_DISPFILT.agree_tolerance) == (4.0, 0.25)
    for f in (DISPFILT_STRICT, DISPFILT_OPTICAL)
        @test SPARSE_DISPFILT.mad_scale >= f.mad_scale && SPARSE_DISPFILT.agree_tolerance >= f.agree_tolerance
    end
    # The coefficients not set per sensor are AutoRIFT's defaults.
    d = GardnerFilter()
    for f in (DISPFILT_STRICT, DISPFILT_OPTICAL, SPARSE_DISPFILT)
        @test (f.window, f.iterations, f.min_agree_fraction) == (d.window, d.iterations, d.min_agree_fraction)
    end
end

@testset "the image filter each pair is correlated with" begin
    s2 = "S2A_MSIL1C_20200626T204021_N0209_R014_T07VEG_20200626T235742"
    @test correlator_filter(job("S2", s2, s2)) === WALLIS
    l8 = "LC08_L1TP_009011_20200703_20200913_02_T1"
    l9 = "LC09_L1TP_009011_20220706_20230408_02_T1"
    @test correlator_filter(job("L8", l8, l8)) === WALLIS
    @test correlator_filter(job("L9", l9, l8)) === WALLIS
    # Landsat 7 before the Scan Line Corrector failed, alone or against Landsat 8, is Wallis-filtered as it is
    # read and so reaches the correlator filtered.
    pre = "LE07_L1TP_009011_20010703_20200917_02_T1"
    @test correlator_filter(job("L8", l8, pre)) === NO_FILTER
    @test correlator_filter(job("L7", pre, "LE07_L1TP_009011_20010719_20200917_02_T1")) === NO_FILTER
    a = "AST_L1T_00407292018202515_20250828145835"
    @test correlator_filter(job("AST", a, a)) === WALLIS
    # Radar is high-passed.
    s1 = "S1A_IW_SLC__1SDV_20200102T024533_20200102T024600_030614_0381E1_6A72"
    @test correlator_filter(job("S1-SLC", s1, s1)) === HIGHPASS
    @test correlator_filter(job("L7", l8, "LE07_L1TP_061018_20120428_20200909_02_T1")) === WALLIS_FILL
    @test correlator_filter(job("L5", "LT05_L1TP_060018_19851028_20200918_02_T1", l8)) === NO_FILTER
end

@testset "a product names the version that made it" begin
    v = AutoriftItsLiveProduction.app_version()
    # Unbuilt, the checkout's `git describe`: a tag, the commits since it, and the commit.
    @test occursin(r"^v\d+\.\d+\.\d+(-\d+-g[0-9a-f]+)?(-dirty)?$", v)
end
