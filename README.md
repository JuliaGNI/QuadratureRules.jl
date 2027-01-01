# QuadratureRules.jl

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://juliagni.github.io/QuadratureRules.jl/stable)
[![Latest](https://img.shields.io/badge/docs-latest-blue.svg)](https://juliagni.github.io/QuadratureRules.jl/latest)
[![PkgEval Status](https://juliaci.github.io/NanosoldierReports/pkgeval_badges/Q/QuadratureRules.svg)](https://juliaci.github.io/NanosoldierReports/pkgeval_badges/Q/QuadratureRules.html)
[![Build Status](https://github.com/JuliaGNI/QuadratureRules.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/JuliaGNI/QuadratureRules.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/JuliaGNI/QuadratureRules.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/JuliaGNI/QuadratureRules.jl)
[![DOI](https://zenodo.org/badge/doi/10.5281/zenodo.4310382.svg)](https://doi.org/10.5281/zenodo.4310382)

*QuadratureRules.jl* provides one-dimensional numerical quadrature rules on the reference interval $[0, 1]$, with direct node and weight generators on $[0, 1]$ and $[-1, +1]$. It defines a unified `QuadratureRule` interface for pre-tabulated rules and on-the-fly Legendre, radial Gauss–Jacobi, Chebyshev, Clenshaw–Curtis, periodic trapezoidal, and tanh-sinh rules in arbitrary precision, double precision, and exact or symbolic element types.

## Installation

*QuadratureRules.jl* requires Julia 1.12 or later. Install it from the Julia REPL:

```julia
]add QuadratureRules
```

## Documentation

Full documentation is hosted on GitHub Pages in both [stable](https://juliagni.github.io/QuadratureRules.jl/stable) and [latest](https://juliagni.github.io/QuadratureRules.jl/latest) versions:

- [Numerical Quadrature](https://juliagni.github.io/QuadratureRules.jl/stable/quadrature/) — theory, reference-interval rescaling, arbitrary-precision computation, and [Exact and symbolic arithmetic](https://juliagni.github.io/QuadratureRules.jl/stable/quadrature/#Exact-and-symbolic-arithmetic)
- [Quadrature Rules](https://juliagni.github.io/QuadratureRules.jl/stable/rules/) — derivations and properties of every tabulated and generated rule
- [Library](https://juliagni.github.io/QuadratureRules.jl/stable/library/) — complete API reference
- [References](https://juliagni.github.io/QuadratureRules.jl/stable/references/) — bibliography

## Basic Usage

Load `QuadratureRules` and construct a `QuadratureRule{T, N}` using any rule constructor:

```julia
julia> using QuadratureRules

julia> quad = TrapezoidalQuadrature()
QuadratureRule{Float64, 2}(2, [0.0, 1.0], [0.5, 0.5])
```

A `QuadratureRule{T, N}` stores three fields:

- `order::Int`: the order $p$ of the rule,
- `nodes::Vector{T}`: the $N$ nodes $c_i \in [0, 1]$,
- `weights::Vector{T}`: the $N$ weights $b_i$.

Each `QuadratureRule` is callable and approximates $\int_0^1 f(x) \, dx$:

```julia
julia> quad(x -> x^2)
0.5
```

Accessor, iteration, type, and comparison methods operate on any `QuadratureRule`:

- `nnodes(quad)` — number of nodes $N$ (encoded in the type parameter)
- `nodes(quad)` — vector of nodes
- `order(quad)` — order $p$
- `weights(quad)` — vector of weights
- `eachindex(quad)` — index iterator over nodes and weights
- `eltype(quad)` — element type `T` of the nodes and weights
- `==`, `isequal`, `isapprox` (`≈`) — value equality, value-and-type equality, and approximate equality across precisions or backends

All rules are defined on the reference interval $[0, 1]$, and their weights sum to $1$ (up to truncation error for `TanhSinhQuadrature`). The one exception is `GaussJacobiRadialQuadrature`, which approximates $\int_0^1 x \, f(x) \, dx$ and whose weights sum to $1/2$. An interpolatory rule of order $p$ integrates polynomials of degree $\le p - 1$ exactly.

### Integration over a general interval $[a, b]$

An integral over an arbitrary interval $[a, b]$ follows by affine rescaling,
$\int_a^b f(x) \, dx = (b - a) \int_0^1 f(a + (b - a)\,\xi) \, d\xi$:

```julia
julia> a, b = 0.0, 2.0;

julia> quad = GaussLegendreQuadrature(8);

julia> (b - a) * quad(ξ -> exp(a + (b - a) * ξ))   # ∫₀² exp(x) dx = e² - 1
6.38905609893065

julia> exp(2) - 1
6.38905609893065
```

## Quadrature Rules

Pre-tabulated rules:

- `RiemannQuadratureLeft`
- `RiemannQuadratureRight`
- `MidpointQuadrature`
- `TrapezoidalQuadrature`

On-the-fly rule generators for arbitrary node counts (or refinement levels for tanh-sinh):

- `ChebyshevQuadrature` (kind `1` or `2`)
- `ClenshawCurtisQuadrature`
- `GaussChebyshevQuadrature`
- `GaussJacobiRadialQuadrature` (for the weight $x$ of polar coordinates)
- `GaussLegendreQuadrature`
- `LobattoChebyshevQuadrature`
- `LobattoLegendreQuadrature`
- `PeriodicTrapezoidalQuadrature` (for functions of period one)
- `RadauLegendreQuadrature` (`:left` or `:right`)
- `TanhSinhQuadrature`

### Precision, `fast=true`, and exact or symbolic arithmetic

Each generated rule accepts the number of nodes `s` (or a refinement level `n` for `TanhSinhQuadrature`) and, optionally, the target element type `T` (defaulting to `Float64`). Two constructors require an additional selector argument — passed directly for `Float64` and wrapped in `Val(...)` when specifying `T`: `RadauLegendreQuadrature(s, :left)` / `RadauLegendreQuadrature(T, s, Val(:left))` (or `:right`), and `ChebyshevQuadrature(s, 1)` / `ChebyshevQuadrature(T, s, Val(1))` (or `2`). Nodes and weights are computed in an internal working precision controlled by the keyword argument `IT` (defaulting to `BigFloat` for numeric element types) and converted to `T` at the end. `GaussJacobiRadialQuadrature` and `PeriodicTrapezoidalQuadrature` take no keyword argument. For double-precision Legendre rules where high-precision intermediate refinement is unnecessary, pass `fast=true` to use [FastGaussQuadrature.jl](https://github.com/JuliaApproximation/FastGaussQuadrature.jl) directly:

```julia
julia> GaussLegendreQuadrature(2)
QuadratureRule{Float64, 2}(4, [0.2113248654051871, 0.7886751345948129], [0.5, 0.5])

julia> eltype(GaussLegendreQuadrature(BigFloat, 2))
BigFloat

julia> eltype(RadauLegendreQuadrature(BigFloat, 2, Val(:right)))
BigFloat

julia> eltype(ChebyshevQuadrature(BigFloat, 4, Val(1)))
BigFloat

julia> GaussLegendreQuadrature(5) ≈ GaussLegendreQuadrature(5; fast=true)
true
```

For an element type outside the numeric tower that does not round — such as a symbolic type from [SymPy.jl](https://github.com/JuliaPy/SymPy.jl) or [SymPyPythonCall.jl](https://github.com/jverzani/SymPyPythonCall.jl) — `IT` defaults to `T` itself and the rule is computed exactly in closed form (via companion-matrix eigenvalues for Legendre rules and exact $\pi$ for Chebyshev and Clenshaw–Curtis rules). `TanhSinhQuadrature` accepts floating-point element types only. See [Exact and symbolic arithmetic](https://juliagni.github.io/QuadratureRules.jl/stable/quadrature/#Exact-and-symbolic-arithmetic) in the documentation for details.

### Tanh-sinh quadrature

`TanhSinhQuadrature` is the trapezoidal rule after a double-exponential change of variables. It takes a refinement level `n` rather than a node count, reports `order` as `0`, and keeps all nodes strictly inside $(0, 1)$, making it suitable for integrands singular at either endpoint:

```julia
julia> TanhSinhQuadrature(3)(log) ≈ -1
true
```

## Nodes and Weights

Nodes and weights are also available directly without constructing a `QuadratureRule`. Each of the following families provides `*_nodes` and `*_weights` functions:

- `chebyshev_nodes`, `chebyshev_weights` (kind `1` or `2`)
- `clenshaw_curtis_nodes`, `clenshaw_curtis_weights`
- `gauss_chebyshev_nodes`, `gauss_chebyshev_weights`
- `gauss_legendre_nodes`, `gauss_legendre_weights`
- `lobatto_chebyshev_nodes`, `lobatto_chebyshev_weights`
- `lobatto_legendre_nodes`, `lobatto_legendre_weights`
- `radau_legendre_nodes`, `radau_legendre_weights` (`:left` or `:right`)
- `tanh_sinh_nodes`, `tanh_sinh_weights`

Each function accepts an `interval::QuadratureInterval` keyword argument: `UnitInterval()` (the default) maps to $[0, 1]$ with weights summing to $1$, and `SymmetricInterval()` maps to $[-1, +1]$ with weights summing to $2$ (up to truncation error for tanh-sinh):

```julia
julia> gauss_legendre_nodes(2)
2-element Vector{Float64}:
 0.2113248654051871
 0.7886751345948129

julia> gauss_legendre_weights(2)
2-element Vector{Float64}:
 0.5
 0.5

julia> gauss_legendre_nodes(2; interval = SymmetricInterval())
2-element Vector{Float64}:
 -0.5773502691896257
  0.5773502691896257
```

`SymmetricInterval` describes the interval rather than node symmetry; Radau nodes are asymmetric on either interval and require `:left` or `:right` to select the prescribed endpoint, while `chebyshev_nodes` and `chebyshev_weights` require kind `1` or `2`. As with the rule constructors, pass the selector directly for `Float64` and wrap it in `Val(...)` when specifying `T`:

```julia
julia> radau_legendre_nodes(2, :right)
2-element Vector{Float64}:
 0.3333333333333333
 1.0

julia> eltype(radau_legendre_nodes(BigFloat, 2, Val(:right)))
BigFloat

julia> chebyshev_nodes(3, 1)
3-element Vector{Float64}:
 0.06698729810778067
 0.5
 0.9330127018922193

julia> eltype(chebyshev_nodes(BigFloat, 3, Val(1)))
BigFloat
```

## Ecosystem Integration

*QuadratureRules.jl* is part of the [JuliaGNI](https://github.com/JuliaGNI) ecosystem for geometric numerical integration. It extends `nnodes`, `nodes`, `order`, and `weights` from [GeometricBase.jl](https://github.com/JuliaGNI/GeometricBase.jl) so that variational integrators, finite element methods, and downstream packages such as [RungeKutta.jl](https://github.com/JuliaGNI/RungeKutta.jl) share a single generic quadrature interface.

## References

If you use *QuadratureRules.jl* in your work, please cite:

```bibtex
@misc{Kraus:2020:QuadratureRules,
  title={QuadratureRules.jl: A Collection of Quadrature Rules in Julia},
  author={Kraus, Michael},
  year={2020},
  howpublished={\url{https://github.com/JuliaGNI/QuadratureRules.jl}},
  doi={10.5281/zenodo.4310382}
}
```

## Contributing

Contributions are welcome. See [CONTRIBUTING.md](CONTRIBUTING.md) for development setup and git hooks.
