# The surge search: a short pair's search ranges raised to a floor where the parameter files search.

using AutoriftItsLiveProduction: SurgeSearch, surge_search!, parse_args, Job, GEOMETRY_PARAMS
using ImagePairGeometry: GeometryInputs, searchrange_scale, scaled_searchrange

const SL8A = "LC08_L1TP_021248_20210507_20210517_02_T1"
const SL8B = "LC08_L1TP_021248_20220611_20220617_02_T1"

# Inputs whose x and y search ranges are `srx` and `sry`, m/yr, the other rasters flat.
function surge_inputs(srx, sry)
    z = zeros(size(srx))
    return GeometryInputs(; dem = copy(z), dhdx = copy(z), dhdy = copy(z), vx = copy(z), vy = copy(z),
                          srx = Float64.(srx), sry = Float64.(sry))
end

@testset "the surge search is off unless both options are given" begin
    a = parse_args([SL8A, SL8B])
    @test (a.surge.dt_max, a.surge.search_range) == (0.0, 0.0)
    a = parse_args([SL8A, SL8B, "--surge-dt-max", "16", "--surge-search-range", "30"])
    @test (a.surge.dt_max, a.surge.search_range) == (16.0, 30.0)
    @test Job("L8", SL8A, SL8B; a.surge).surge === a.surge
    # HyP3 passes a parameter it has no value for as `None` (#47).
    a = parse_args([SL8A, SL8B, "--surge-dt-max", "None", "--surge-search-range", "None"])
    @test (a.surge.dt_max, a.surge.search_range) == (0.0, 0.0)
    @test_throws "--surge-dt-max and --surge-search-range are given together, but only one of them is" parse_args(
        [SL8A, SL8B, "--surge-dt-max", "16"])
    @test_throws "--surge-search-range needs a positive number, got -3" parse_args(
        [SL8A, SL8B, "--surge-dt-max", "16", "--surge-search-range", "-3"])
    @test_throws "--surge-dt-max needs a positive number, got x" parse_args(
        [SL8A, SL8B, "--surge-dt-max", "x", "--surge-search-range", "30"])
    # The geogrid clamps every search range to 20000 m/yr; a wider target could not be searched.
    @test_throws "--surge-search-range is at most 54.8 m/day, the widest search the geogrid gives a cell, got 60.0" SurgeSearch(16, 60)
    @test SurgeSearch(16, 54.7).search_range == 54.7
end

@testset "a short pair is searched at least the surge range where the parameter files search" begin
    day = 86400.0
    dt = 12day
    scale = searchrange_scale(GEOMETRY_PARAMS.scaling, dt)
    # Cells: not searched (0), slow (100 m/yr), already wider than the floor, nodata (32767).
    srx = [0.0 100.0; 20000.0 32767.0]
    sry = [0.0 50.0; 15000.0 32767.0]
    inp = surge_search!(surge_inputs(srx, sry), SurgeSearch(16, 30), dt)
    floor = 30 * 365 / scale
    @test inp.srx == [0.0 floor; 20000.0 32767.0]
    @test inp.sry == [0.0 floor; 15000.0 32767.0]
    # As the geogrid inflates and clamps them, the slow cell searches the target, the others their own range.
    searched(v) = scaled_searchrange(GEOMETRY_PARAMS.scaling, v, scale)
    @test searched(inp.srx[1, 2]) ≈ 30 * 365
    @test searched(inp.srx[2, 1]) == searched(20000.0)
    # The widest target allowed is the clamp itself, and survives it.
    @test searched(surge_search!(surge_inputs(srx, sry), SurgeSearch(16, 20000 / 365), dt).srx[1, 2]) ≈ 20000
    # A pair longer than dt_max, and the default, leave the ranges as the parameter files give them.
    @test surge_search!(surge_inputs(srx, sry), SurgeSearch(16, 30), 17day).srx == srx
    @test surge_search!(surge_inputs(srx, sry), SurgeSearch(), dt).srx == srx
    @test surge_search!(surge_inputs(srx, sry), SurgeSearch(16, 30), 16day).srx[1, 2] > 100.0
end
