# Changelog

All notable changes to QuadratureRules.jl are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the
project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html) with the usual
Julia reading of `0.x`: a bump of the *minor* version may break.

## [0.2.4] – 2027-01-02

### New Features

- **`PeriodicTrapezoidalQuadrature([T,] N)` integrates functions of period one.** It has the
  nodes `(i-1)/N` and the weights `1/N`, and it is exact for the trigonometric modes up to
  `N-1`. Its `order` is 1, because the order counts polynomials.
- **`GaussJacobiRadialQuadrature([T,] N)` integrates with the weight `s` of polar coordinates.**
  `quad(p)` approximates the integral of `s * p(s)` over `[0,1]`, exactly for polynomials `p` of
  degree at most `2N-1`. It is the one rule of the package whose weights sum to 1/2 and not to 1.

### Bug Fixes

- **The Gauss-, Lobatto- and Radau-Legendre rules are accurate for any number of nodes.** They
  were computed from the coefficients of Legendre polynomials in the monomial basis, which
  cancel at the default 256 bits of `BigFloat`, with no error or warning. The Gauss weights were
  wrong in `Float64` from about 90 nodes on: their sum was off by 6e-7 at 100 nodes and by 1.5e14
  at 128. At 200 nodes the nodes of all three families were wrong as well, by 4.5e-6 (Gauss),
  3.7e-4 (Lobatto) and 5.3e-5 (Radau), and with them the Lobatto and Radau weights. `BigFloat`
  results lost digits at much smaller node counts. Now `P_s` and `P_s'` are evaluated by their
  recurrences, and the Gauss weights by `2 / ((1 - x^2) P_s'(x)^2)`. With the default
  `IT = BigFloat`, `Float64` results for up to 60 nodes do not change by a single bit, and
  symbolic rules stay exact.
- **`IT = Float64` and `IT = Float32` give accurate Gauss-Legendre rules.** For 2 to 8 nodes the
  moment conditions of the `Float64` rule hold to about 2 `eps`, where the error was over 400
  `eps`.

### Changed

- **The header of the `Symbolic.yml` workflow is correct again.** It named an installer script
  that does not exist and the directories of a local checkout, and it gave the job name as the
  reason that the job is not a required check. It now says that `CI.yml` is a byte-identical
  copy of the ResearchHarness template, that `harness workflows --apply` leaves `Symbolic.yml`
  alone, and that the job is not required because the repository has no `test/ci-groups.toml`.
  Comments only; the workflow does not change.
- **The test environment raises two floors and adds a third, so that `Project.toml` and
  `test/Project.toml` resolve together at their lower bounds and the tests pass there**, as the
  CI Downgrade job checks. The package's own `[compat]` does not change.
  - `PythonCall = "0.9.37"` is a new test dependency that only sets a floor; the tests reach
    PythonCall through SymPyPythonCall. Below 0.9.37, PythonCall cannot find the Python library
    of the conda-forge Python that CondaPkg installs, which no longer bundles libpython, so
    SymPyPythonCall fails to load.
  - `Documenter = "1.11.2"` (from `"1"`). PythonCall 0.9.37 requires CondaPkg 0.2.38, which
    requires JSON 1, and Documenter accepts JSON 1 from 1.11.1. Documenter 1.11.1 then fails to
    precompile with JSON 1 (a function as a `Dict` key); 1.11.2 fixes that.
  - `Aqua = "0.8.14"` (from `"0.8"`). Aqua 0.8.14 adapts to the method-table changes of
    Julia 1.12; below it, the piracy check errors on Julia 1.12.

## [0.2.3] – 2026-10-24

### Changed

- **Julia 1.12 is the floor** (`[compat] julia = "1.12"`, from 1.11). A patch release, because no
  API changes: a caller on Julia 1.11 can no longer install this version.
  The `julia` bound of `Project.toml` and `test/symbolic/Project.toml` is `"1.12"`. The package
  had no version-conditional code and no test bound justified by a Julia 1.11 measurement, so
  nothing in the code or the tests changes.
- **CI uploads coverage from the `Julia 1 - ubuntu-latest` job, and a test job saves the Julia
  cache only when it succeeds.** Coverage used to come from the `Julia min` job. A cancelled or
  failed job no longer saves a partial cache that the next run restores.
- `Pkg.test()` no longer runs the doctests. `test/quality/doctests.jl` is now the group
  `doctests`, which an empty `ARGS` does not run; `Pkg.test(test_args = ["doctests"])` runs it.
  In CI the Doctests job stays their runner, so the test matrix no longer runs them a second
  time.
- **Three test files leave the top level of `test/`.** `test/gauss_chebyshev.jl` becomes
  `test/chebyshev.jl`, which tests `src/chebyshev.jl`; `test/lobatto_chebyshev.jl` moves to
  `test/integration/lobatto_chebyshev.jl`, because `test/chebyshev.jl` is taken and it also
  tests the Clenshaw-Curtis rule; and `test/test_symbolic.jl`, which tests every family, moves
  to `test/integration/test_symbolic.jl`. The test convention keeps a test file at the top
  level of `test/` only where it mirrors `src/<name>.jl`. The symbolic CI job and
  `test/symbolic/Project.toml` name the new path.

## [0.2.2] – 2026-10-01

### Changed

- **Julia 1.11 and GeometricBase 0.15.0 are the new floors.** GeometricBase 0.15 declares its
  stubs public and requires Julia 1.11. The `julia` bound of `Project.toml` and
  `test/symbolic/Project.toml` is `"1.11"`, and the GeometricBase bound is `"0.15.0"`.
- **The explicit-imports guard runs every check.** `test/quality/explicit_imports.jl` calls
  `test_explicit_imports(QuadratureRules)` with no keyword argument, so an implicit import, or
  an explicit import or qualified access of a name that is not public, fails the tests. The
  four names imported from GeometricBase (`nnodes`, `nodes`, `order`, `weights`) are public
  from GeometricBase 0.15.
- **Test suite reorganized to shared layout.** Test dependencies move to `test/Project.toml`,
  test files are renamed after the source files they test (test_X.jl -> X.jl; order and
  precision under test/integration/), and `runtests.jl` groups them with `SafeTestsets`
  into core and slow groups. `Pkg.test()` now runs `test/test_symbolic.jl` in the slow group
  and so installs SymPyPythonCall and its Python stack. Code quality checks added:
  `test/quality/aqua.jl` (core) and `test/quality/doctests.jl` (slow). Random draws in two
  files are seeded for reproducibility.
- **`test/Project.toml` no longer bounds the package's own dependencies.** Its `[compat]`
  entries for FastGaussQuadrature and GeometricBase are removed. The test environment contains
  QuadratureRules, so the root `Project.toml` bounds already apply there; a second copy can only
  narrow them, and the tests would then run on versions narrower than the package claims.
  Test-only bounds are unchanged.
- **Explicit-imports guard.** `test/quality/explicit_imports.jl` (core) runs
  `ExplicitImports.test_explicit_imports` on the package, so that a stale explicit import fails
  the tests. Seven `# fatou-ignore docstring-argument-mismatch` comments suppress a fatou false
  positive: fatou does not see that a `::Type{T}` argument binds the documented `T`.

## [0.2.1] – 2026-08-13

A documentation release, with one performance fix. Nothing about the API changes, and every
node and weight the package returns is identical bit for bit to 0.2.0. The manual and the
docstrings now state the node and weight closed forms on the unit interval, the way the
Runge-Kutta literature gives them, alongside the symmetric-interval forms they were stated in
before; and the Legendre recurrence no longer evaluates itself exponentially often.

### Added

- **The nodes and weights are now documented on the unit interval as well as the symmetric
  one.** Every closed form was stated only in the `SymmetricInterval` variable ``x_i``, even
  though `UnitInterval` is the default, so a reader who knows a node family from the
  Runge-Kutta literature — where it is given on ``[0,1]`` — could not match it against the
  text. The `*_nodes` docstrings and the manual now also give the shifted characterisations
  ``P_s(2x-1)`` (Gauss), ``d^{s-2}/dx^{s-2}((x-x^2)^{s-1})`` (Lobatto) and
  ``d^{s-1}/dx^{s-1}(x^s(x-1)^{s-1})`` / ``d^{s-1}/dx^{s-1}(x^{s-1}(x-1)^s)`` (Radau left and
  right), and the `*_weights` docstrings the corresponding closed forms in the unit-interval
  nodes ``c_i``. The Lobatto form is in fact simpler there, the halving cancelling the
  numerator. The Radau expressions are documentation only: the implementation still reflects
  the left nodes rather than evaluating the mirrored polynomial, so that the two variants stay
  exact mirror images.
- **The Rodrigues formula for the Legendre polynomial** is documented alongside the three-term
  recurrence, in both `QuadratureRules._legendre` and the manual, with the reason the
  recurrence is used for evaluation instead. It is what identifies the derivative form of the
  Lobatto nodes as an antiderivative of ``P_{s-1}``, a step the manual previously asserted
  without stating the identity it rests on. The Rodrigues formula for the Jacobi polynomial
  ``P^{(0,1)}_{s-1}`` is now stated in the Radau section for the same reason: it is what the
  unit-interval Radau polynomials rest on, and it makes explicit that the differentiated
  product is its *numerator*, the division by ``1+x`` being what removes the prescribed
  endpoint.
- **The moment conditions are described as a construction, not only as a test.** For a
  prescribed node set they are a transposed-Vandermonde system in the weights; the manual now
  says so, notes that this package uses closed forms instead because that system is badly
  conditioned for larger `s`, and mentions that the Runge-Kutta literature defines several
  families through exactly these conditions under the name of the simplifying assumption
  ``B(s)``.

### Fixed

- **`QuadratureRules._legendre` now carries the three-term recurrence upwards in a loop.** It
  recursed on ``j-1`` and ``j-2``, so it re-evaluated the same ``P_k`` exponentially often —
  a degree ``30`` polynomial cost almost three million calls — which made building the node
  polynomial the dominant cost for larger `s`. The arithmetic is unchanged and performed in
  the same order, so every node and weight the package returns is identical bit for bit.

## [0.2.0] – 2026-08-13

The first release since the package was substantially reworked. It is **breaking**: the
accessors are renamed, three rules report a different order, one returns different weights,
and four functions are now GeometricBase generics. Each change is listed below with the
reason and, where numbers moved, what they moved from and to.

### ⚠️ Breaking

- **The interval is now a keyword argument, not part of the function name.** The `*_points`
  and `*_point_weights` functions are gone. Each family provides one node function and one
  weight function, both taking an `interval` keyword argument:

  ```julia
  gauss_legendre_nodes(2)                                    # [0,1], as before
  gauss_legendre_nodes(2; interval = SymmetricInterval())     # was gauss_legendre_points(2)
  gauss_legendre_weights(2; interval = SymmetricInterval())   # was gauss_legendre_point_weights(2)
  ```

  `interval` takes the new exported singletons `UnitInterval()` for ``[0,1]``, the default and
  the interval of `QuadratureRule`, or `SymmetricInterval()` for ``[-1,+1]``, both subtypes of
  the new abstract type `QuadratureInterval`. What used to be encoded by two different words —
  *point* versus *node*, neither of which names an interval — is now an argument that says
  which interval it is. `SymmetricInterval` describes the interval, not the node set: a Radau
  rule has deliberately asymmetric nodes on either interval. The keyword is annotated
  `::QuadratureInterval`, so anything else — a bare `:symmetric`, say — is a `TypeError`
  naming the keyword, never a silent fallback to `[0,1]`.

  This drops 16 exported names and matches how the package already selects the Radau endpoint
  and the Chebyshev kind. The 16 removed functions map to keyword calls mechanically:
  `symmetric_X_nodes(args...)` becomes `X_nodes(args...; interval = SymmetricInterval())`, and
  likewise for the weights. There is no deprecation path; the old names were public for a
  single patch release, and `*_point_weights` was never released at all.

- **`LobattoChebyshevQuadrature` returns different weights.** It combined two different
  point sets: its nodes were the Chebyshev points of the second kind, which include the
  endpoints, but its weights were the Fejér-2 weights for the *interior* points
  ``\cos(i\pi/(s+1))``. The resulting rule was exact only for linear functions, at every
  `s`. For `s = 3` it returned the weights `[1/3, 1/3, 1/3]` on the nodes `[0, 1/2, 1]`,
  where the correct interpolatory weights are Simpson's `[1/6, 2/3, 1/6]`. It now delegates
  to `ClenshawCurtisQuadrature`, with which it shares its nodes.

- **The reported `order` changed for three rules.** `GaussChebyshevQuadrature` implements
  Fejér's first rule for the unweighted integral; its weights were correct, but it reported
  order `2s`, which is the exactness of the *weighted* Gauss-Chebyshev rule for
  ``\int f(x)/\sqrt{1-x^2} \, dx`` rather than of the rule actually evaluated. The sharp
  orders are now reported:

  | rule | before | after |
  | --- | --- | --- |
  | `GaussChebyshevQuadrature` | `2s` | `isodd(s) ? s+1 : s` |
  | `LobattoChebyshevQuadrature` | `2s` | `isodd(s) ? s+1 : s` |
  | `ClenshawCurtisQuadrature` | `s` | `isodd(s) ? s+1 : s` |

  The Legendre orders are unchanged (`2s`, `2s-2`, and `2s-1` for the new Radau rules).
  `TanhSinhQuadrature` reports `order == 0` by design, being exact for no polynomial.

- **`nnodes`, `nodes`, `order` and `weights` are now GeometricBase generics.** They are
  imported from `GeometricBase` and extended rather than defined here, so that the packages
  of the ecosystem share one generic function per accessor instead of one per package. They
  are still exported. Code that defined its own methods on `QuadratureRules.nodes` now
  extends a different function object. This adds a hard dependency on
  `GeometricBase = "0.14.8"`.

- **The default working precision now depends on the element type.** The `IT` keyword
  defaults to `_default_arithmetic(T)` instead of a hard-coded `BigFloat`: `BigFloat` for
  the numeric tower (`AbstractFloat`, `Rational`, `Integer`, `Complex`) and `T` itself for
  anything else, on the assumption that such a type does its own arithmetic exactly.
  Behaviour for `Float64` and `BigFloat` is unchanged; element types outside the numeric
  tower now compute in themselves. `IT=BigFloat` recovers the old behaviour for them.
  `TanhSinhQuadrature` keeps a literal `IT=BigFloat`, since it needs a type that rounds.

- **The `@big` macro and the `_big` helpers are removed** from `src/utils.jl`, replaced by
  threading the working precision `IT` explicitly. They were unexported, but were listed
  among the documented internals.

### Added

- `QuadratureInterval`, `UnitInterval` and `SymmetricInterval`, described above.

- **Tanh-sinh quadrature**: `TanhSinhQuadrature` together with `tanh_sinh_nodes` and
  `tanh_sinh_weights`. The rule for integrands with endpoint singularities, converging
  double-exponentially. It differs from the other families in three ways: it takes a *level*
  `n` rather than a node count, the number of nodes following from where they cease to be
  resolvable in `T`; it is computed on ``[0,1]`` in the logistic form, which yields the
  outermost nodes without cancellation; and it accepts floating point element types only,
  throwing an `ArgumentError` for anything else.

- **Radau-Legendre quadrature**: `RadauLegendreQuadrature` together with
  `radau_legendre_nodes` and `radau_legendre_weights`. Prescribes one endpoint
  and leaves the rest free, for order `2s-1`. Which endpoint is prescribed is a further
  positional argument, `:left` (Radau IA) or `:right` (Radau IIA), deliberately without a
  default, as the two variants are not interchangeable. The right variant is obtained by
  reflecting the left one, which makes the two exact mirror images of each other.

- **Weights accessors for every family**, i.e. the eight `*_weights` functions. Previously
  only the nodes were available without constructing the rule.

- **Nodes and weights on symbolic element types.** For an element type outside the numeric
  tower the roots are computed exactly, as the eigenvalues of the companion matrix, and the
  closed forms are evaluated in the type itself, ``\pi`` included. A symbolic `T` therefore
  yields nodes and weights in closed form — `gauss_legendre_nodes(typeof(Sym(1)), 2)` gives
  `1/2 ± sqrt(3)/6` — rather than `BigFloat` values wrapped in symbolic clothing. Exercised
  by a separate CI job against SymPyPythonCall, in the environment of
  `test/symbolic/Project.toml`.

- An `IT` keyword throughout, including `GaussChebyshevQuadrature`, which previously ignored
  the keywords it was given.

- `unscale_weights`, the inverse of `scale_weights` (unexported).

- **Documentation**: new pages on the theory of quadrature (`quadrature.md`), on the rules
  one by one (`rules.md`) and a bibliography (`references.md`, via `DocumenterCitations`).
  The Clenshaw-Curtis derivation is documented with its sources and its convergence, and
  verified against the literature.

- New test suites for the working precision across `(T, IT)` combinations, for the reported
  orders, and for the Radau, tanh-sinh and symbolic paths.

### Changed

- The Legendre nodes are computed once per rule construction rather than twice, the
  constructors sharing the closed form for the weights with the accessors.

### Fixed

- `ClenshawCurtisQuadrature` honours its `IT` keyword. The `@big` macro inside the weight
  sum forced `BigFloat` regardless of `IT`, so the weights came out `BigFloat` while the
  nodes followed `IT`, and the constructor rejected the mismatched element types: every
  `IT` other than `BigFloat` threw a `MethodError`. `LobattoChebyshevQuadrature`, which
  forwards `IT`, was affected in the same way.
- Several docstring and manual corrections: the sign of the node pair in the tanh-sinh back
  end, the Jacobi weight of the Radau nodes, the Lobatto weights cross-references, and two
  over-broad claims about tanh-sinh exactness.

## [0.1.10] – 2026-08-12

### Added

- `*_points` and `*_nodes` accessors for all rules, so that nodes can be obtained without
  constructing a rule. (Folded into the `interval` keyword in the unreleased changes above.)

### Changed

- The `fast` keyword is accepted by the quadrature constructors only, no longer by the node
  functions.

## [0.1.9] – 2026-08-12

### Changed

- Simplified the quadrature evaluation and the computation of the Clenshaw-Curtis weights.
- Julia 1.10 is now the minimum supported version; compat entries updated.

## [0.1.8] – 2026-08-12

### Removed

- The `GenericLinearAlgebra` dependency.

### Changed

- Added `.JuliaFormatter.toml`; updated the GitHub Actions workflows to `setup-julia` v3.

## [0.1.7] – 2026-03-27

### Changed

- CI runs on Julia 1.11, 1.12 and 1.13; support for 1.6 dropped.
- `GenericLinearAlgebra 0.4` compat.

## [0.1.6] – 2023-10-09

### Fixed

- A typo and a bug in the Clenshaw-Curtis quadrature.

### Changed

- `FastGaussQuadrature 1` compat.

## [0.1.5] – 2023-09-20

### Changed

- `Polynomials 4` compat; explicit Julia compat entry; CI and Documenter updates.

## [0.1.4] – 2022-11-18

### Changed

- `FastGaussQuadrature 0.5` compat; added the Register workflow.

## [0.1.3] – 2022-03-09

### Changed

- Julia 1.4 is now the minimum supported version.
- `Polynomials 2`, then `3`, and `GenericLinearAlgebra 0.3` compat; CI on Julia 1.6–1.8.

## [0.1.2] – 2020-12-17

### Removed

- The `SpecialPolynomials` dependency.

## [0.1.1] – 2020-12-15

### Added

- The `GenericLinearAlgebra` dependency.

## [0.1.0] – 2020-12-07

Initial release: the `QuadratureRule` type and its functor, the tabulated rules (left and
right Riemann, midpoint, trapezoidal), and the Clenshaw-Curtis, Chebyshev and Legendre
rules.

[Unreleased]: https://github.com/JuliaGNI/QuadratureRules.jl/compare/v0.2.1...HEAD
[0.2.1]: https://github.com/JuliaGNI/QuadratureRules.jl/compare/v0.2.0...v0.2.1
[0.2.0]: https://github.com/JuliaGNI/QuadratureRules.jl/compare/v0.1.10...v0.2.0
[0.1.10]: https://github.com/JuliaGNI/QuadratureRules.jl/compare/v0.1.9...v0.1.10
[0.1.9]: https://github.com/JuliaGNI/QuadratureRules.jl/compare/v0.1.8...v0.1.9
[0.1.8]: https://github.com/JuliaGNI/QuadratureRules.jl/compare/v0.1.7...v0.1.8
[0.1.7]: https://github.com/JuliaGNI/QuadratureRules.jl/compare/v0.1.6...v0.1.7
[0.1.6]: https://github.com/JuliaGNI/QuadratureRules.jl/compare/v0.1.5...v0.1.6
[0.1.5]: https://github.com/JuliaGNI/QuadratureRules.jl/compare/v0.1.4...v0.1.5
[0.1.4]: https://github.com/JuliaGNI/QuadratureRules.jl/compare/v0.1.3...v0.1.4
[0.1.3]: https://github.com/JuliaGNI/QuadratureRules.jl/compare/v0.1.2...v0.1.3
[0.1.2]: https://github.com/JuliaGNI/QuadratureRules.jl/compare/v0.1.1...v0.1.2
[0.1.1]: https://github.com/JuliaGNI/QuadratureRules.jl/compare/v0.1.0...v0.1.1
[0.1.0]: https://github.com/JuliaGNI/QuadratureRules.jl/releases/tag/v0.1.0
