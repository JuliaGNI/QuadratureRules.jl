using QuadratureRules
using Test

import FastGaussQuadrature

@testset "$(rpad("Radial Gauss-Jacobi",80))" begin
    @testset "$(rpad("nodes, weights and order",60))" begin
        for T in (Float32, Float64, BigFloat), N in (1, 2, 3, 8, 20)

            quad = GaussJacobiRadialQuadrature(T, N)

            @test quad isa QuadratureRule{T, N}
            @test order(quad) == 2N
            @test length(nodes(quad)) == length(weights(quad)) == N
            @test all(0 < sᵢ < 1 for sᵢ in nodes(quad))
            @test issorted(nodes(quad); lt = ≤)
            @test all(bᵢ > 0 for bᵢ in weights(quad))
        end

        quad = GaussJacobiRadialQuadrature(1)
        @test nodes(quad) == [2 / 3]
        @test weights(quad) == [1 / 2]

        # computed in BigFloat and rounded once at the end
        for T in (Float32, Float64), N in (1, 2, 3, 8, 20)

            exact = GaussJacobiRadialQuadrature(BigFloat, N)
            @test nodes(GaussJacobiRadialQuadrature(T, N)) == T.(nodes(exact))
            @test weights(GaussJacobiRadialQuadrature(T, N)) == T.(weights(exact))
        end

        @test isequal(GaussJacobiRadialQuadrature(3), GaussJacobiRadialQuadrature(Float64, 3))

        # Rational types go through BigFloat, so the rule is not exact: Rational{Int} cannot
        # hold the rounded BigFloat values, and Rational{BigInt} holds them verbatim
        # ast-grep-ignore: test-throws-bare-type
        @test_throws InexactError GaussJacobiRadialQuadrature(Rational{Int}, 1)
        exact = GaussJacobiRadialQuadrature(BigFloat, 1)
        quad = GaussJacobiRadialQuadrature(Rational{BigInt}, 1)
        @test quad isa QuadratureRule{Rational{BigInt}, 1}
        @test nodes(quad) == Rational{BigInt}.(nodes(exact))
        @test weights(quad) == Rational{BigInt}.(weights(exact))
        @test nodes(quad) != [2 // 3]
        @test weights(quad) != [1 // 2]
    end

    # an independent computation: the Gauss rule for the weight 1 + x on [-1,+1]
    @testset "$(rpad("FastGaussQuadrature",60))" begin
        for N in (1, 2, 3, 8, 20, 64)
            x, w = FastGaussQuadrature.gaussjacobi(N, 0, 1)
            @test nodes(GaussJacobiRadialQuadrature(N)) ≈ (x .+ 1) ./ 2 atol = 1e-14
            @test weights(GaussJacobiRadialQuadrature(N)) ≈ w ./ 4 atol = 1e-14
        end
    end

    # the integral of s * s^k over [0,1] is 1/(k+2), so for k = 0 the weights sum to 1/2
    @testset "$(rpad("exactness",60))" begin
        for N in (1, 2, 3, 8, 20)
            for T in (Float32, Float64)
                quad = GaussJacobiRadialQuadrature(T, N)
                for k in 0:(2N - 1)
                    @test quad(s -> s^k) ≈ one(T) / (k + 2) atol = 4 * eps(T)
                end
            end

            quad = GaussJacobiRadialQuadrature(BigFloat, N)
            for k in 0:(2N - 1)
                @test quad(s -> s^k) ≈ 1 / big(k + 2) atol = 1e-70
            end

            # the order is sharp
            @test abs(quad(s -> s^(2N)) - 1 / big(2N + 2)) > 1e-30
        end
    end

    @testset "$(rpad("arguments",60))" begin
        # the phrases of the two guards, so that no error from inside the rule passes for one
        invalid_number = r"^ArgumentError: the number of nodes must be positive"
        invalid_type = r"^ArgumentError: the element type must be concrete"

        for N in (0, -1)
            @test_throws invalid_number GaussJacobiRadialQuadrature(N)
            @test_throws invalid_number GaussJacobiRadialQuadrature(Float32, N)
        end

        for T in (Int, Bool, Real, AbstractFloat, Any), N in (1, 3)

            @test_throws invalid_type GaussJacobiRadialQuadrature(T, N)
        end

        for N in (Int32(3), UInt(3), big(3))
            @test isequal(GaussJacobiRadialQuadrature(N), GaussJacobiRadialQuadrature(3))
        end
    end
end
