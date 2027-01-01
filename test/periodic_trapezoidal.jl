using QuadratureRules
using Test

@testset "$(rpad("Periodic trapezoidal",80))" begin
    @testset "$(rpad("nodes, weights and order",60))" begin
        for T in (Float32, Float64, BigFloat), N in (1, 2, 3, 8, 33, 64)

            quad = PeriodicTrapezoidalQuadrature(T, N)

            @test quad isa QuadratureRule{T, N}
            @test order(quad) == 1
            @test nodes(quad) == [T(i) / T(N) for i in 0:(N - 1)]
            @test weights(quad) == fill(one(T) / T(N), N)
        end

        @test isequal(PeriodicTrapezoidalQuadrature(3), PeriodicTrapezoidalQuadrature(Float64, 3))
        @test PeriodicTrapezoidalQuadrature(1) == RiemannQuadratureLeft()

        # the nodes and weights are fractions, so a rational rule is exact
        quad = PeriodicTrapezoidalQuadrature(Rational{Int}, 3)
        @test quad isa QuadratureRule{Rational{Int}, 3}
        @test nodes(quad) == [0, 1 // 3, 2 // 3]
        @test weights(quad) == [1 // 3, 1 // 3, 1 // 3]
    end

    # cospi and sinpi reduce their argument exactly, so that the error is that of the rule and
    # not that of the rounding of 2π * k * x
    @testset "$(rpad("trigonometric polynomials",60))" begin
        for T in (Float32, Float64, BigFloat), N in (1, 2, 3, 8, 33, 64)

            quad = PeriodicTrapezoidalQuadrature(T, N)

            for k in 0:(N - 1)
                @test quad(x -> cospi(2k * x)) ≈ (k == 0 ? 1 : 0) atol = N * eps(T)
                @test quad(x -> sinpi(2k * x)) ≈ 0 atol = N * eps(T)
            end

            # the mode N equals one at every node and is taken for the constant
            @test quad(x -> cospi(2N * x)) ≈ 1 atol = N * eps(T)
        end
    end

    # The mean of exp(cos(2πx)) is the modified Bessel function I₀(1), and the coefficient of
    # the mode k is I_k(1), which falls faster than any geometric sequence.
    @testset "$(rpad("smooth periodic function",60))" begin
        I₀ = Float64(sum(1 / (big(4)^k * factorial(big(k))^2) for k in 0:30))
        quads = PeriodicTrapezoidalQuadrature.(2:2:14)
        errors = [abs(quad(x -> exp(cospi(2x))) - I₀) for quad in quads]

        @test all(errors[i + 1] < errors[i] / 20 for i in 1:5)
        @test errors[end] < 1e-14
    end

    # the order 1 is sharp: the rule gives (N-1)/2N for the integral 1/2 of x
    @testset "$(rpad("polynomials",60))" begin
        for N in (1, 2, 3, 8)
            quad = PeriodicTrapezoidalQuadrature(Rational{Int}, N)
            @test quad(x -> one(x)) == 1
            @test quad(identity) == 1 // 2 - 1 // 2N
        end
    end

    @testset "$(rpad("arguments",60))" begin
        # the phrases of the two guards, so that no error from inside the rule passes for one
        invalid_number = r"^ArgumentError: the number of nodes must be positive"
        invalid_type = r"^ArgumentError: the element type must be concrete"

        for N in (0, -1)
            @test_throws invalid_number PeriodicTrapezoidalQuadrature(N)
            @test_throws invalid_number PeriodicTrapezoidalQuadrature(Float32, N)
        end

        for T in (Int, Bool, Real, AbstractFloat, Any), N in (1, 3)

            @test_throws invalid_type PeriodicTrapezoidalQuadrature(T, N)
        end

        for N in (Int32(3), UInt(3), big(3))
            @test isequal(PeriodicTrapezoidalQuadrature(N), PeriodicTrapezoidalQuadrature(3))
        end
    end
end
