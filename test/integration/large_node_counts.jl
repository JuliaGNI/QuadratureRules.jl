using QuadratureRules
using Test

import FastGaussQuadrature

# The coefficients of the Legendre polynomials in the monomial basis grow exponentially with
# the degree and alternate in sign, so an algorithm that goes through them loses all digits of
# any fixed working precision to cancellation once the number of nodes is large enough. The
# rules must keep their accuracy independently of the number of nodes.

@testset "$(rpad("Large node counts",80))" begin
    radau_left(T, s; kwargs...) = RadauLegendreQuadrature(T, s, Val(:left); kwargs...)
    radau_right(T, s; kwargs...) = RadauLegendreQuadrature(T, s, Val(:right); kwargs...)

    function radau_right_reference(s)
        x, w = FastGaussQuadrature.gaussradau(s)
        -reverse(x), reverse(w)
    end

    RULES = ((GaussLegendreQuadrature, FastGaussQuadrature.gausslegendre, 2),
        (LobattoLegendreQuadrature, FastGaussQuadrature.gausslobatto, 2),
        (radau_left, FastGaussQuadrature.gaussradau, 3),
        (radau_right, radau_right_reference, 3))

    # worst violation of the moment conditions over the whole degree of exactness; the terms
    # are all positive, so the sum itself does not cancel
    function moment_error(c, b, degree)
        cᵏ = one.(c)
        error = zero(eltype(c))
        for k in 0:degree
            error = max(error, abs(sum(b .* cᵏ) - 1 / big(k+1)))
            cᵏ = cᵏ .* c
        end
        error
    end

    for (rule, reference, p) in RULES, s in (20, 50, 85, 100, 128, 200)

        x, w = reference(s)

        q = rule(BigFloat, s)
        c, b = nodes(q), weights(q)

        @test issorted(c, lt = <=)
        @test all(0 ≤ cᵢ ≤ 1 for cᵢ in c)
        @test all(bᵢ > 0 for bᵢ in b)

        # the independent reference is accurate to double precision only
        @test maximum(abs.(2 .* c .- 1 .- x)) < 1E-14
        @test maximum(abs.(2 .* b .- w) ./ w) < 1E-11

        # exactness pins the rule down to the working precision
        @test moment_error(c, b, order(q) - 1) < 1E-70

        # the Float64 rule is the BigFloat rule, rounded once
        @test nodes(rule(Float64, s)) == Float64.(c)
        @test weights(rule(Float64, s)) == Float64.(b)

        # computing in double precision throughout is accurate up to accumulated round-off.
        # Near the endpoints 1 - x^2 = O(1/s^2), so an O(eps) node error gives O(s^2 eps)
        # relative weight error for Gauss and Lobatto. For Radau the free node next to the
        # unprescribed endpoint also has P_{s-1}(x) = O(1/s) while P'_{s-1}(x) = O(s^2), so
        # its relative weight error scales as O(s^3 eps).
        d = rule(Float64, s; IT = Float64)
        @test maximum(abs.(nodes(d) .- c)) < 1E-13
        @test maximum(abs.(weights(d) .- b) ./ b) < 10 * s^p * eps(Float64)
    end

    # the accuracy follows the precision of BigFloat
    setprecision(BigFloat, 512) do
        for (rule, _, _) in RULES
            q = rule(BigFloat, 100)
            @test moment_error(nodes(q), weights(q), order(q) - 1) < 1E-145
        end
    end
end
