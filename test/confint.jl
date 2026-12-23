@testset verbose=true "Confidence intervals" begin
    @test confint === LocalPoly.confint === StatsBase.confint

    x = range(0, 2π, length=200)
    y = sin.(x)
    grid = linear_binning(collect(x), collect(y); nbins=50)
    ci = confint(grid)
    @test length(ci) == length(gridnodes(grid))
    @test all(first.(ci) .<= last.(ci))
end
