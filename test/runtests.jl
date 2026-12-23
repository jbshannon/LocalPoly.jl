using LocalPoly
using StatsBase
using Test

@testset verbose=true "LocalPoly.jl" begin

    # @testset verbose=true "Design matrix" begin
    #     # Check that design matrix function works as planned
    #     y = zeros(3)
    #     x = [1, 2, 3]
    #     M = LocalPoly.RegressionData(y, x, 1)
    #     X = LocalPoly._polybasis(x, 0, 2)
    #     @test all(X .== hcat(x .^0, x, x .^2))

    #     LocalPoly._polybasis!(X, x, 1)
    #     x̂ = x .- 1
    #     @test all(X .== hcat(x̂ .^0, x̂, x̂ .^2))
    # end

    include("kernels.jl")
    include("binning.jl")
    include("regressions.jl")

    @testset verbose=true "Confidence intervals" begin
        @test confint === LocalPoly.confint === StatsBase.confint

        x = range(0, 2π, length=200)
        y = sin.(x)
        grid = linear_binning(collect(x), collect(y); nbins=50)
        ci = confint(grid)
        @test length(ci) == length(gridnodes(grid))
        @test all(first.(ci) .<= last.(ci))
    end
end
