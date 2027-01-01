# fatou-ignore docstring-argument-mismatch
@doc raw"""
    GaussJacobiRadialQuadrature([T = Float64,] N)

The Gauss rule with `N` nodes for the weight ``s`` on ``[0,1]``: `quad(p)` approximates
``\int_0^1 s \, p(s) \, ds`` and not ``\int_0^1 p(s) \, ds``,

```math
\int_0^1 s \, p(s) \, ds \approx \sum_{i=1}^{N} b_i \, p(s_i) .
```

The factor ``s`` is that of the area element ``s \, ds \, d\theta`` in polar coordinates. It is
contained in the weights, so the integrand is passed without it, and the weights sum to
``\int_0^1 s \, ds = 1/2``.

The rule is exact for every polynomial ``p`` of degree at most ``2N-1`` and fails for some
polynomial of degree ``2N``, so its **order is ``2N``**. All nodes lie strictly between ``0``
and ``1``, so ``p`` is not evaluated at the axis ``s = 0``. All weights are positive.

It follows from the left Radau-Legendre rule with ``N+1`` nodes ``c_0 = 0 < c_1 < \dots < c_N``
and weights ``\beta_j``, which is exact up to degree ``2N``. Applied to ``s \, p(s)``, its node
``0`` contributes nothing, which leaves

```math
s_i = c_i , \qquad b_i = c_i \, \beta_i , \qquad i = 1, \dots, N .
```

The ``s_i`` are the roots of the Jacobi polynomial ``P^{(0,1)}_N (2s-1)``, which gives the rule
its name.

# Arguments
- `T`: element type of the nodes and weights. For a numeric `T` they are computed in `BigFloat`
  and rounded to `T`, cf. [`QuadratureRules._default_arithmetic`](@ref). A `Rational`
  type gives no exact rule: `Rational{BigInt}` holds the rounded `BigFloat` values, and
  `Rational{Int}` throws an `InexactError`, because it cannot hold them.
- `N`: number of nodes.

Throws an `ArgumentError` if `N` is not positive, or if `T` is not concrete or is an integer
type.

```jldoctest
julia> GaussJacobiRadialQuadrature(1)
QuadratureRule{Float64, 1}(2, [0.6666666666666666], [0.5])

julia> GaussJacobiRadialQuadrature(2)(s -> s^3) ≈ 1/5     # ∫₀¹ s⋅s³ ds
true

julia> 2π * GaussJacobiRadialQuadrature(3)(s -> 1 - s^2) ≈ π/2     # over the unit disc
true
```

On an interval ``[0,a]`` the substitution ``r = a s`` gives the factor ``a^2``:

```jldoctest
julia> a = 2.0;

julia> a^2 * GaussJacobiRadialQuadrature(3)(s -> (a * s)^2) ≈ a^4 / 4     # ∫₀ᵃ r⋅r² dr
true
```

See also [`RadauLegendreQuadrature`](@ref), [`GaussLegendreQuadrature`](@ref) and
[`PeriodicTrapezoidalQuadrature`](@ref).
"""
function GaussJacobiRadialQuadrature(::Type{T}, N::Integer) where {T}
    n = _checked_nnodes(T, N)

    x, w = _radau_legendre(n + 1, Val(:left), _default_arithmetic(T))
    s = shift_nodes(x[2:end])

    QuadratureRule(2n, s, s .* scale_weights(w[2:end]), T)
end

GaussJacobiRadialQuadrature(N::Integer) = GaussJacobiRadialQuadrature(Float64, N)
