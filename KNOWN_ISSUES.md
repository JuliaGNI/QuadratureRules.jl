# Known issues

What is known to be broken or incomplete and is not fixed yet. Delete an entry when its issue is
fixed; the fix goes in `CHANGELOG.md`.

### K1 · The comment of `test/symbolic/Project.toml` compares it with `docs/Project.toml`, which resolves the package differently

- location: `test/symbolic/Project.toml:9`
- evidence: the comment says that `Pkg.develop(PackageSpec(path=pwd()))` adds QuadratureRules
  "from the checkout, as it does for docs/Project.toml". `docs/Project.toml` has
  `[sources] QuadratureRules = {path = ".."}`, so the docs environment does not need that
  `Pkg.develop`.
- kind: docs
- found: 2026-10-01

### K2 · The Legendre rules accept `s::Integer` but raise a `MethodError` for an integer type other than `Int`

- location: `src/utils.jl` `function _legendre(j::Int, x::T) where {T}`
- evidence: `GaussLegendreQuadrature(Int32(3))` and `RadauLegendreQuadrature(Int32(3), :left)`
  raise a `MethodError`, because the internal recurrences `_legendre` and
  `_legendre_and_derivative` take `j::Int`. `LobattoLegendreQuadrature(Int32(3))` works, because
  `s - 1` promotes to `Int`; with `big(3)` it fails as well.
- kind: defect
- found: 2026-12-26
