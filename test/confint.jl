@testset verbose=true "Confidence intervals" begin
    @test confint === LocalPoly.confint === StatsBase.confint

    x = range(0, 2π, length=200) |> collect
    grid = linear_binning(x, sin.(x); nbins=50)
    ci = confint(grid)
    @test length(ci) == length(gridnodes(grid))
    @test all(i -> first(i) <= last(i), ci)
end
