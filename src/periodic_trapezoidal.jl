# The number of nodes as an `Int`, once the arguments of a rule for the element type `T` are
# checked. The periodic trapezoidal and the radial Gauss-Jacobi rules share it.
function _checked_nnodes(::Type{T}, N::Integer) where {T}
    N > 0 || throw(ArgumentError("the number of nodes must be positive, got $N"))
    isconcretetype(T) && !(T <: Integer) ||
        throw(ArgumentError("the element type must be concrete and not an integer type, got $T"))

    Int(N)
end

# fatou-ignore docstring-argument-mismatch
@doc raw"""
    PeriodicTrapezoidalQuadrature([T = Float64,] N)

The trapezoidal rule with `N` equidistant nodes for functions of period one,

```math
\int_0^1 f(x) \, dx \approx \frac{1}{N} \sum_{i=1}^{N} f(c_i) ,
\qquad c_i = \frac{i-1}{N} .
```

The period makes ``f(0) = f(1)``, so the two halves of the weight that the composite
trapezoidal rule puts on the endpoints are joined in the node ``0``, and ``1`` is no node.

The rule integrates ``\cos(2 \pi k x)`` and ``\sin(2 \pi k x)`` exactly for
``0 \le k \le N-1``. It gives ``1`` in place of ``0`` for ``\cos(2 \pi N x)``, which equals one
at every node. For a smooth periodic function the error falls faster than any power of
``1/N``.

Its **order is 1**, because [`order`](@ref) counts polynomials on ``[0,1]``, and the rule is
exact for constants only: ``x`` is not periodic. The order says nothing about the accuracy for
periodic functions. For a smooth function with ``f(0) \ne f(1)`` the error is
``\mathcal{O}(1/N)``.

# Arguments
- `T`: element type of the nodes and weights. The fractions are rounded to `T`, and they are
  exact for a `Rational` type.
- `N`: number of nodes.

Throws an `ArgumentError` if `N` is not positive, or if `T` is not concrete or is an integer
type.

```jldoctest
julia> PeriodicTrapezoidalQuadrature(4)
QuadratureRule{Float64, 4}(1, [0.0, 0.25, 0.5, 0.75], [0.25, 0.25, 0.25, 0.25])

julia> PeriodicTrapezoidalQuadrature(4)(x -> sinpi(2x)^2)
0.5

julia> nodes(PeriodicTrapezoidalQuadrature(Rational{Int}, 3)) == [0, 1//3, 2//3]
true

julia> PeriodicTrapezoidalQuadrature(1) == RiemannQuadratureLeft()
true
```

For a function ``g`` of period ``L``, rescale the argument and multiply by the period, for
instance with ``L = 2\pi`` for an angle:

```jldoctest
julia> 2π * PeriodicTrapezoidalQuadrature(8)(ξ -> cos(2π * ξ)^2) ≈ π
true
```

See also [`TrapezoidalQuadrature`](@ref) and [`GaussJacobiRadialQuadrature`](@ref).
"""
function PeriodicTrapezoidalQuadrature(::Type{T}, N::Integer) where {T}
    n = _checked_nnodes(T, N)

    QuadratureRule(1, T[i // n for i in 0:(n - 1)], fill(T(1 // n), n))
end

PeriodicTrapezoidalQuadrature(N::Integer) = PeriodicTrapezoidalQuadrature(Float64, N)
