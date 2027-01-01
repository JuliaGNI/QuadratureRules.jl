```@meta
CurrentModule = QuadratureRules
```

# Quadrature Rules

This page describes how each of the rules provided by the package is derived and
computed. All rules live on the reference interval $[0,1]$ and are returned as a
[`QuadratureRule`](@ref); see [Numerical Quadrature](@ref) for the underlying theory and
for the meaning of the reported order.

Two groups can be distinguished. The *tabulated* rules have a fixed, small number of
nodes and are written out explicitly. The *generated* rules are computed on the fly for
an arbitrary number of nodes `s` and in arbitrary precision. Both are interpolatory, with one
exception: [`PeriodicTrapezoidalQuadrature`](@ref) is generated, but made for periodic
functions and not for polynomials.
[`TanhSinhQuadrature`](@ref) stands outside this division and is treated last: it is not
interpolatory but the trapezoidal rule after a change of variables, and it is parameterised
by a refinement level rather than by a number of nodes.

All rules but one approximate $\int_0^1 f(x) \, dx$. The exception is
[`GaussJacobiRadialQuadrature`](@ref), which approximates $\int_0^1 x \, f(x) \, dx$.


## Tabulated rules

These are the classical low-order rules. Each is the interpolatory rule for its node set,
so its weights are the integrals of the corresponding Lagrange basis functions over
$[0,1]$.

### Riemann sums

Sampling at a single endpoint and integrating the resulting constant gives the left and
right Riemann sums,

```math
\int_0^1 f(x) \, dx \approx f(0) ,
\qquad
\int_0^1 f(x) \, dx \approx f(1) .
```

Both reproduce constants and nothing more, so their order is 1.

```@repl rules
using QuadratureRules
RiemannQuadratureLeft()
RiemannQuadratureRight()
```

### Midpoint rule

Sampling at the centre of the interval instead,

```math
\int_0^1 f(x) \, dx \approx f \big( \tfrac{1}{2} \big) ,
```

also integrates the constant interpolant, but the symmetry of the node about the centre
buys an extra degree: the error term for a linear function is odd about $x = 1/2$ and
integrates to zero. The midpoint rule is therefore exact for linear functions and has
order 2, despite using only one node. It is in fact the one-node Gauss-Legendre rule.

```@repl rules
MidpointQuadrature() == GaussLegendreQuadrature(1)
```

### Trapezoidal rule

Interpolating linearly between the two endpoints and integrating gives

```math
\int_0^1 f(x) \, dx \approx \tfrac{1}{2} \, f(0) + \tfrac{1}{2} \, f(1) ,
```

which is exact for linear functions and thus of order 2. It is the two-node
Lobatto-Legendre rule.

```@repl rules
TrapezoidalQuadrature() == LobattoLegendreQuadrature(2)
```


## Gauss-Legendre quadrature

[`GaussLegendreQuadrature`](@ref) is the rule of maximal degree of exactness: with `s`
nodes it integrates polynomials up to degree $2s-1$ exactly, so its order is $2s$.

### Nodes

The nodes are the roots of the Legendre polynomial $P_s$, mapped from $[-1,+1]$ to
$[0,1]$. Equivalently, on $[0,1]$ they are the roots of the *shifted* Legendre polynomial
$P_s (2x-1)$, which is how they are usually stated in the Runge-Kutta literature. The
polynomial itself is built from the three-term recurrence

```math
j \, P_j (x) = (2j-1) \, x \, P_{j-1} (x) - (j-1) \, P_{j-2} (x) ,
\qquad P_0 = 1 , \quad P_1 = x ,
```

which is implemented by [`QuadratureRules._legendre`](@ref). Its derivative is carried along
by $P_j' = P_{j-2}' + (2j-1) \, P_{j-1}$, cf.
[`QuadratureRules._legendre_and_derivative`](@ref). Both are evaluated directly at the point
$x$. The coefficients of $P_j$ in the monomial basis are never formed in floating point
arithmetic: they grow exponentially with $j$ and alternate in sign, so evaluating $P_j$ from
them would lose all digits of any fixed precision once $j$ is large enough. Only for element
types with exact arithmetic, such as symbolic ones, is $P_j$ constructed as a `Polynomial`, by
starting the recurrence from the polynomial $x$ instead of a scalar. The equivalent Rodrigues formula

```math
P_j (x) = \frac{1}{j! \, 2^j} \, \frac{d^j}{dx^j} \big( x^2 - 1 \big)^j
```

is not used for evaluation — it would build and differentiate a polynomial of degree $2j$
where the recurrence costs $O(j)$ operations — but it is what identifies the derivative form
of the Lobatto nodes below as an antiderivative of $P_{s-1}$.

Its roots have no closed form. They are obtained by taking the double precision values
from `FastGaussQuadrature.gausslegendre` — which for small `s` computes them by the
Golub-Welsch eigenvalue algorithm [golub1969](@cite) — as initial guesses, and refining
them with Newton's method in the working precision `IT`
([`QuadratureRules._newton_roots`](@ref)), which iterates until the correction stops
decreasing. This yields nodes accurate to `BigFloat` precision, up to accumulated round-off,
for any number of nodes.

### Weights

The weight $w_i$ is the integral of the squared Lagrange basis polynomial
$P_s(x) / \big( P_s'(x_i) \, (x - x_i) \big)$ belonging to $x_i$, whose degree $2s-2$ the rule
integrates exactly. The implementation uses the closed form of that integral,

```math
w_i = \frac{2}{\big( 1 - x_i^2 \big) \, \big[ P_s' (x_i) \big]^2} ,
```

with $P_s'$ evaluated by its recurrence in the arithmetic `IT`. Finally the nodes are shifted
and the weights halved to move the rule to $[0,1]$.

In terms of the $[0,1]$ nodes $c_i$ the same weights read

```math
b_i = \frac{1}{c_i \, (1 - c_i) \, \big[ P' (c_i) \big]^2} ,
      \qquad P(x) = P_s (2x-1) ,
```

since $1 - x_i^2 = 4 c_i (1 - c_i)$ and $P'(c_i) = 2 P_s'(x_i)$.

```@repl rules
quad = GaussLegendreQuadrature(3)
quad(x -> x^5)     # exact up to degree 5
```

Passing `fast=true` bypasses this construction and takes both nodes and weights straight
from FastGaussQuadrature.jl in double precision. The result is accurate to about
`Float64` precision and agrees with the default path to that tolerance.

```@repl rules
GaussLegendreQuadrature(5) ≈ GaussLegendreQuadrature(5; fast=true)
```


## Lobatto-Legendre quadrature

[`LobattoLegendreQuadrature`](@ref) constrains both endpoints of the interval to be
nodes. Only $s-2$ nodes remain free, so the degree of exactness drops to $2s-3$ and the
order to $2s-2$. At least two nodes are required; `s == 1` throws an `ErrorException`.

### Nodes

The interior nodes are the roots of $P_{s-1}'$, together with the endpoints $\pm 1$. The
whole node set therefore consists of the $s$ roots of $(1 - x^2) \, P_{s-1}'(x)$. In floating
point arithmetic the implementation evaluates this product by the recurrences of $P_{s-1}$
and $P_{s-1}'$, and its derivative from Legendre's differential equation,

```math
\frac{d}{dx} \Big( \big( 1 - x^2 \big) \, P_{s-1}' (x) \Big) = - s \, (s-1) \, P_{s-1} (x) .
```

For element types with exact arithmetic it forms the same polynomial, up to a constant factor,
as

```math
D(x) = \frac{d^{\,s-2}}{dx^{\,s-2}} \, \big( 1 - x^2 \big)^{s-1}
```

with `Polynomials.derivative`. By Rodrigues' formula for the Jacobi polynomials,

```math
P^{(1,1)}_{s-2} (x) \; \propto \; \big( 1 - x^2 \big)^{-1} \,
    \frac{d^{\,s-2}}{dx^{\,s-2}} \, \big( 1 - x^2 \big)^{s-1} ,
```

and $P_{s-1}' \propto P^{(1,1)}_{s-2}$, so $D$ has the $s-2$ interior Lobatto points among
its roots — *and*, from the factor $(1-x^2)$ it retains, the two endpoints as well. $D$ has
degree $s$ and its $s$ roots are therefore exactly the $s$ Lobatto points, which is why the
whole node set is recovered from this single polynomial.

The roots are again Newton-refined from the double precision guesses of
`FastGaussQuadrature.gausslobatto`, all `s` of them at once. Since the endpoints are known
exactly, they are set
to $\mp 1$ afterwards rather than left to the root finder, so that
[`lobatto_legendre_nodes`](@ref) returns exactly `0` and `1` at the ends.

On $[0,1]$ the same polynomial reads

```math
\frac{d^{\,s-2}}{dx^{\,s-2}} \, \big( (x - x^2)^{s-1} \big) ,
```

since $x - x^2 = (1 - \xi^2)/4$ under $x = (\xi+1)/2$ and a constant factor does not move
roots. This is the form in which the Lobatto nodes are usually stated in the Runge-Kutta
literature.

### Weights

For the Lobatto family the weights are available in closed form,

```math
w_i = \frac{2}{s \, (s-1) \, \big[ P_{s-1} (x_i) \big]^{2}} ,
```

a formula which is valid at the endpoints as well as at the interior nodes. Evaluating
$P_{s-1}$ through the same recurrence used for the nodes and rescaling to $[0,1]$
completes the rule. In terms of the $[0,1]$ nodes $c_j$ the halving cancels the numerator,
leaving the tabulated form

```math
b_j = \frac{1}{s \, (s-1) \, \big[ P_{s-1} (2 c_j - 1) \big]^{2}} .
```

```@repl rules
LobattoLegendreQuadrature(3)      # Simpson's rule
LobattoLegendreQuadrature(3)(x -> x^3)
```

As for the Gauss rule, `fast=true` selects the double precision path through
FastGaussQuadrature.jl.


## Radau-Legendre quadrature

[`RadauLegendreQuadrature`](@ref) constrains exactly one endpoint of the interval to be a
node, so it sits between the Gauss rules, which constrain none, and the Lobatto rules,
which constrain both. With $s-1$ free nodes the degree of exactness is $2s-2$ and the order
$2s-1$. Unlike the Lobatto rules it is defined for `s == 1`, where the single node is the
prescribed endpoint carrying the whole weight, so the rule degenerates into a Riemann sum.

Which endpoint is prescribed changes the rule, so it is not defaulted but passed explicitly
as `:left` (the node $-1$, or $0$ after rescaling) or `:right` (the node $+1$, or $1$). The
two variants are mirror images of one another. They are the node families underlying the
Radau IA and Radau IIA collocation methods respectively; the asymmetry is the point, since
prescribing the right endpoint is what makes an implicit Runge-Kutta method stiffly
accurate. The rules go back to [radau1880](@citet); see [gautschi2000](@citet) for the
modern treatment of the Jacobi-weighted case and [hairer1996](@citet) for their use in the
numerical solution of stiff and differential-algebraic equations.

### Nodes

The left Radau points are the $s$ roots of

```math
R(x) = P_{s-1} (x) + P_s (x) ,
```

one of which is exactly $-1$, since $P_k(-1) = (-1)^k$ makes the two terms cancel there. To
see that the remaining $s-1$ roots are the right ones, note that

```math
\frac{P_{s-1} (x) + P_s (x)}{1 + x} \; \propto \; P^{(0,1)}_{s-1} (x) ,
```

the Jacobi polynomial for the weight $1+x$ on $[-1,+1]$. Its roots are precisely the free
nodes of the Gauss rule for that weight, which is what remains after the factor $1+x$ has
absorbed the prescribed endpoint — exactly the construction
`FastGaussQuadrature.gaussradau` performs, and the reason $R$ recovers the whole node set
from a single polynomial, as $D$ does in the Lobatto case.

Its Rodrigues formula, the $(\alpha,\beta) = (0,1)$ case of the Jacobi one already used for
$P^{(1,1)}_{s-2}$ above, reads

```math
P^{(0,1)}_{s-1} (x) \; \propto \; \frac{1}{1+x} \,
    \frac{d^{\,s-1}}{dx^{\,s-1}} \big( (1-x)^{s-1} (1+x)^{s} \big) ,
```

so that the differentiated product alone — of degree $s$, one higher than the Jacobi
polynomial, the difference being the factor $1+x$ that carries the prescribed endpoint — is
proportional to $R$ itself.

The roots are Newton-refined from the double precision guesses of
`FastGaussQuadrature.gaussradau` and the prescribed endpoint is then set to $-1$ exactly, so
that [`radau_legendre_nodes`](@ref) returns exactly `0` there. The right points are obtained
by reflection, $x \mapsto -x$, which makes the two variants exact mirror images rather than
two independent root finds.

Feeding that differentiated product through the map to $[0,1]$, under which $1 - \xi = 2(1-x)$
and $1 + \xi = 2x$ for $\xi = 2x - 1$, gives the form in which the Radau nodes are usually
stated in the Runge-Kutta literature: on $[0,1]$ they are the roots of

```math
\frac{d^{\,s-1}}{dx^{\,s-1}} \big( x^s (x - 1)^{s-1} \big)
\qquad \text{(left)} , \qquad
\frac{d^{\,s-1}}{dx^{\,s-1}} \big( x^{s-1} (x - 1)^s \big)
\qquad \text{(right)} ,
```

each of degree $s$, and mirror images of one another under $x \mapsto 1-x$ just as the node
sets are. Note that these are stated for reference only: the implementation deliberately
reflects the left nodes rather than evaluating the mirrored polynomial, because the recurrence
for $P_{s-1}(-x)$ does not reproduce $P_{s-1}(x)$ bit for bit.

```@repl rules
radau_legendre_nodes(3, :left; interval = SymmetricInterval())
radau_legendre_nodes(3, :right; interval = SymmetricInterval())
```

### Weights

The weights, too, are available in closed form,

```math
w_i = \frac{1 \mp x_i}{s^2 \, \big[ P_{s-1} (x_i) \big]^{2}} ,
```

with the upper sign for the left variant and the lower one for the right. As in the Lobatto
case the single formula covers the prescribed endpoint as well: there
$\big[ P_{s-1} (\mp 1) \big]^2 = 1$, so it collapses to the familiar $2/s^2$. In terms of the
$[0,1]$ nodes $c_i$ this reads

```math
b_i = \frac{1 \mp (2 c_i - 1)}{2 \, s^2 \, \big[ P_{s-1} (2 c_i - 1) \big]^{2}} ,
```

so that the prescribed endpoint carries $1/s^2$.

```@repl rules
RadauLegendreQuadrature(2, :right)
RadauLegendreQuadrature(3, :right)(x -> x^4)      # exact, degree 4 = 2s-2
RadauLegendreQuadrature(3, :right)(x -> x^5)      # not exact, degree 5
RadauLegendreQuadrature(1, :left) == RiemannQuadratureLeft()
```

As for the Gauss and Lobatto rules, `fast=true` selects the double precision path through
FastGaussQuadrature.jl.


## Radial Gauss-Jacobi quadrature

[`GaussJacobiRadialQuadrature`](@ref) is the Gauss rule for the weight $s$ on $[0,1]$. With
$N$ nodes $s_i$ and weights $b_i$ it approximates

```math
\int_0^1 s \, p(s) \, ds \approx \sum_{i=1}^{N} b_i \, p(s_i) .
```

The problem comes from polar coordinates, where the area element is $s \, ds \, d\theta$. The
factor $s$ is contained in the weights, so the integrand passed to the rule is $p$ alone. The
weights sum to $\int_0^1 s \, ds = 1/2$, and not to one as for every other rule.

### Derivation from the left Radau rule

Take the left [Radau-Legendre rule](@ref "Radau-Legendre quadrature") with $N+1$ nodes
$0 = c_0 < c_1 < \dots < c_N < 1$ and weights $\beta_j$. It is exact for polynomials of degree
at most $2(N+1) - 2 = 2N$. Let $p$ be a polynomial of degree at most $2N-1$. Then $s \, p(s)$
has degree at most $2N$, so that

```math
\int_0^1 s \, p(s) \, ds
= \sum_{j=0}^{N} \beta_j \, c_j \, p(c_j)
= \sum_{i=1}^{N} c_i \, \beta_i \, p(c_i) ,
```

because the term $j = 0$ has the factor $c_0 = 0$. The nodes and weights are therefore

```math
s_i = c_i , \qquad b_i = c_i \, \beta_i , \qquad i = 1, \dots, N ,
```

and the rule is exact up to degree $2N-1$. It fails for one polynomial of degree $2N$: for
$p(s) = \prod_i (s - s_i)^2$ the sum is zero and the integral is positive. Its order, counted
for $p$, is thus exactly $2N$. Since all $c_i$ and $\beta_i$ with $i \ge 1$ are positive, so are
the weights.

The nodes are the roots of the Jacobi polynomial $P^{(0,1)}_N (2s-1)$, as shown for the free
Radau nodes above. This is the orthogonal polynomial for the weight $1 + x$ on $[-1,+1]$,
which is $2s$ under $x = 2s - 1$. Inserting the closed form of the Radau weights with $N+1$
nodes, $\beta_i = (1 - c_i) / \big( (N+1)^2 \, [ P_N (2 c_i - 1) ]^2 \big)$, gives

```math
b_i = \frac{s_i \, (1 - s_i)}{(N+1)^2 \, \big[ P_N (2 s_i - 1) \big]^2} .
```

For a numeric `T`, the implementation computes $c_i$ and $\beta_i$ in `BigFloat`, multiplies
them there, and rounds the nodes and weights to `T` once at the end. This includes the
`Rational` types, for which the rule is therefore not exact. For an element type from outside
the numeric tower, such as a symbolic one, all steps are carried out in that type.

```@repl rules
quad = GaussJacobiRadialQuadrature(3)
sum(weights(quad))
quad(s -> s^5) - 1/7     # exact up to degree 5: the integral of s⋅s⁵ is 1/7
quad(s -> s^6) - 1/8     # not exact, degree 6
```

### Error of the radial rule

Let $E_n^*$ be the error of the best approximation of $p$ on $[0,1]$ by a polynomial of degree
$n$, in the maximum norm, and $q$ that polynomial for $n = 2N-1$. The rule is exact for $q$, so
only $p - q$ contributes to the error. Since the integral of the weight and the sum of the
positive $b_i$ are both $1/2$,

```math
\Bigg| \int_0^1 s \, p(s) \, ds - \sum_{i=1}^{N} b_i \, p(s_i) \Bigg|
\le \Big( \tfrac{1}{2} + \tfrac{1}{2} \Big) \, E_{2N-1}^* = E_{2N-1}^* .
```

For a function $p$ that is analytic on $[0,1]$ the error therefore falls geometrically with
$N$. Where $p$ has a power-type singularity, such as $\sqrt{s}$ at the axis, $E_{2N-1}^*$ falls
only algebraically, and so does the bound.

### Integration over a disc

With the [periodic trapezoidal rule](@ref "Periodic trapezoidal quadrature") in the angle, the
two rules integrate over the unit disc,

```math
\int_0^{2\pi} \! \int_0^1 f(s, \theta) \, s \, ds \, d\theta
\approx 2 \pi \sum_{i=1}^{N} b_i \, \frac{1}{M} \sum_{j=1}^{M} f \big( s_i , 2 \pi c_j \big) .
```

For $f = e^{x}$ with $x = s \cos \theta$ the exact value is $2 \pi I_1 (1)$, with the modified
Bessel function $I_1 (1) = \sum_k 1 / \big( 2^{2k+1} \, k! \, (k+1)! \big)$:

```@example rules
using Printf
I₁ = sum(1 / (2.0^(2k+1) * factorial(k) * factorial(k+1)) for k in 0:12)

for N in 1:6
    radial, angular = GaussJacobiRadialQuadrature(N), PeriodicTrapezoidalQuadrature(2N)
    disc = 2π * radial(s -> angular(ξ -> exp(s * cospi(2ξ))))
    @printf("N = %d, M = %2d   error %.1e\n", N, 2N, abs(disc - 2π * I₁))
end
```

On a disc of radius $a$ the substitution $r = a s$ gives $r \, dr = a^2 \, s \, ds$, hence a
factor $a^2$ and not $a$.


## Chebyshev points

The Chebyshev-based rules all sample at points that are known in closed form, so no root
finding is needed. [`chebyshev_nodes`](@ref) provides the two kinds, on the symmetric
interval $[-1,+1]$ or, by default, on $[0,1]$.

The points of the **first kind** are the roots of the Chebyshev polynomial $T_s$,

```math
x_i = \cos \left( \frac{(2i-1) \, \pi}{2s} \right) ,
\qquad i = 1, \dots, s ,
```

and lie strictly inside the interval. The implementation evaluates the algebraically
equivalent form $\sin \big( (s-2i+1) \pi / 2s \big)$, which is more accurate near the
ends of the interval, where the cosine is flat and loses relative precision.

The points of the **second kind** are the extrema of $T_{s-1}$,

```math
x_i = \cos \left( \frac{(i-1) \, \pi}{s-1} \right) ,
\qquad i = 1, \dots, s ,
```

and include both endpoints, which makes them the Chebyshev analogue of a Lobatto node
set. They require $s \ge 2$.

Both are generated in reverse index order so that the resulting vectors are ascending,
and both are evaluated in the working precision `IT`, `BigFloat` by default, before being
converted to `T`.

```@repl rules
chebyshev_nodes(5, 1; interval = SymmetricInterval())
chebyshev_nodes(5, 2; interval = SymmetricInterval())
```

### Deriving the weights

For both kinds the weights follow from expanding the integrand in a Chebyshev series
instead of the Lagrange basis. Writing $x = \cos\theta$ turns the interpolation problem
into a trigonometric one — the correspondence between Chebyshev and Fourier series that
underlies spectral methods generally [boyd2001](@cite) — the coefficients of the series
follow from the sampled values by a discrete cosine transform, and the series is integrated
term by term using

```math
\int_{-1}^{+1} T_{2j} (x) \, dx = - \frac{2}{4 j^2 - 1} ,
\qquad
\int_{-1}^{+1} T_{2j+1} (x) \, dx = 0 .
```

Only the even-order Chebyshev polynomials contribute, and each contributes a term with
denominator $4j^2-1$. This is the common origin of the weight formulae below.

### Three variants

Which node set is used distinguishes three classical rules [trefethen2008](@cite):

| nodes | rule | provided by |
|---|---|---|
| Chebyshev roots, in $(-1,1)$ | Fejér's first rule [fejer1933](@cite) | [`GaussChebyshevQuadrature`](@ref) |
| Chebyshev extrema, in $(-1,1)$ | Fejér's second rule [fejer1933](@cite) | — |
| Chebyshev extrema, in $[-1,1]$ | Clenshaw-Curtis [clenshaw1960](@cite) | [`ClenshawCurtisQuadrature`](@ref) |

The first and third are also called the *classical* and *practical* Clenshaw-Curtis
formulae. Fejér's second rule uses the extrema of $T_{s+1}$ *excluding* the endpoints and
is **not** provided by this package. Note that its weights are not interchangeable with
those of Clenshaw-Curtis: applying the Fejér-2 weight formula to the endpoint-inclusive
Chebyshev points gives a rule that is exact only for linear functions, regardless of `s`.


## Gauss-Chebyshev quadrature (Fejér's first rule)

[`GaussChebyshevQuadrature`](@ref) is the interpolatory rule on the `s` Chebyshev points
of the first kind. Carrying out the term-by-term integration described above gives

```math
w_i = \frac{2}{s} \left( 1 - 2 \sum_{j=1}^{\lfloor s/2 \rfloor}
      \frac{\cos ( 2 j \theta_i )}{4 j^2 - 1} \right) ,
      \qquad \theta_i = \frac{(2i-1) \, \pi}{2s} ,
```

with a further factor $1/2$ for the move to $[0,1]$. This rule is classically known as
**Fejér's first rule**. All its weights are positive and all its nodes are interior.

Being interpolatory on `s` nodes, it is exact for polynomials of degree $\le s-1$. For
odd `s` it gains one further degree, the monomial of degree `s` being odd about the
midpoint of the interval, so its order is `s` for even `s` and `s+1` for odd `s`. With one
node it reduces to the midpoint rule.

!!! warning "Not the weighted Gauss-Chebyshev rule"
    The name Gauss-Chebyshev is also used for the rule that approximates the *weighted*
    integral $\int_{-1}^{+1} f(x) \, (1-x^2)^{-1/2} \, dx$ with the equal weights
    $\pi / s$, and which is exact to degree $2s-1$. The rule implemented here shares its
    nodes with that rule but approximates the *unweighted* integral
    $\int_0^1 f(x) \, dx$, which is what a [`QuadratureRule`](@ref) evaluates. Its degree
    of exactness is correspondingly only $s-1$.

```@repl rules
quad = GaussChebyshevQuadrature(5)
order(quad)
quad(x -> x^4)
```

Its weight sum is $O(s^2)$ just as for Clenshaw-Curtis, so the same `IT=Float64` remark
applies; see [Cost](@ref) below.


## Clenshaw-Curtis quadrature

[`ClenshawCurtisQuadrature`](@ref) is the interpolatory rule on the `s` Chebyshev points
of the second kind. With $n = s-1$ and $\vartheta_k = 2 \pi k / n$, the same term-by-term
integration gives

```math
w_k = \frac{c_k}{n} \left( 1 - \sum_{j=1}^{\lfloor n/2 \rfloor}
      \frac{b_j}{4 j^2 - 1} \cos ( j \vartheta_k ) \right) ,
```

where $c_k = 1$ at the two endpoints and $2$ otherwise, and $b_j = 2$ except for the
final term of an even-length sum, where it is $1$. These two factors are the boundary
corrections of the underlying cosine transform: the endpoints are shared by only one
half-period, and the highest mode of an even-length transform is not duplicated. As
always, a factor $1/2$ maps the rule to $[0,1]$.

The rule is exact for polynomials of degree $\le s-1$, with one bonus degree for odd `s`,
so its order is `s` for even `s` and `s+1` for odd `s`. All weights are positive
[imhof1963](@cite). It requires $s \ge 2$. With three nodes it is Simpson's rule and
therefore equal, order included, to the three-node Lobatto-Legendre rule.

This is the explicit closed form derived in [reid2014](@citet), which is the form the
implementation follows; the rule itself goes back to [clenshaw1960](@citet). Comparing the
symbols with the code in `src/clenshaw_curtis.jl`: `n = s-1` is Reid's $N$, `c(k,n)` is
$c_k$, `b(j,n)` is $b_j$, and `ϑ(k,n)` is $\vartheta_k$.

```@repl rules
ClenshawCurtisQuadrature(3)          # Simpson's rule again
ClenshawCurtisQuadrature(9)(x -> exp(x)) - (exp(1) - 1)
```

!!! warning "The factor $b_j$ is easy to lose"
    Some presentations, including the sample tables in [reid2014](@citet), omit the factor
    $b_j = 1$ on the final term of an even-length sum — equivalently, they do not halve the
    last Chebyshev coefficient $a_N$. This matters only for even $N$, because the
    coefficients of odd order integrate to zero anyway, but there it costs a degree of
    exactness. For $N = 4$ the correct weights on $[-1,+1]$ are
    $(\tfrac{1}{15}, \tfrac{8}{15}, \tfrac{12}{15}, \tfrac{8}{15}, \tfrac{1}{15})$, exact
    to degree 5, whereas dropping the factor gives
    $(0.05, 0.5667, 0.7667, 0.5667, 0.05)$, exact only to degree 3. Both sets sum to 2, so
    the usual sanity check does not catch the difference. This package includes the factor
    and is verified against Reid's explicit formula in the test suite.

### Convergence

Because all the weights are positive and the rule is interpolatory, the error is bounded
by the best polynomial approximation error $E_n^*$ of degree $n = s-1$,

```math
| I - I_n | \le 4 \, E_n^* ,
```

which by the Weierstrass approximation theorem implies convergence for *every* continuous
integrand [trefethen2008](@cite). Gauss-Legendre satisfies the same bound with
$E_{2n+1}^*$, reflecting its doubled degree of exactness, and this is the origin of the
folklore that Clenshaw-Curtis is "half as good".

In practice it is not — an observation reported as early as [ohara1968](@citet), though it
took a long time to become widely known. For an integrand whose $k$-th derivative has
bounded variation, Clenshaw-Curtis obeys the *same* algebraic bound as Gauss, with $2n$
rather than $n$ [trefethen2008](@cite):

```math
| I - I_n | \le \frac{32 \, V}{15 \, \pi \, k \, (2n+1-k)^{k}} .
```

The mechanism is aliasing. On the Chebyshev grid $T_{n+p}$ and $T_{n-p}$ are
indistinguishable, so the rule returns $I(T_{n-p})$ when handed $T_{n+p}$; since
$I(T_{n-p})$ is itself $O(n^{-2})$ small, the error contributed by the first Chebyshev
coefficients beyond the exactness limit is far smaller than a naive count of exact degrees
suggests. Gauss quadrature has a decisive advantage only when $f$ is analytic in a sizable
neighbourhood of the interval, where it converges like $\rho^{-2n}$ against
$\rho^{-n}$ — and there both methods reach machine precision so quickly that the
difference rarely matters.

The following reproduces the comparison of [trefethen2008](@citet), Figure 2, for three
integrands of decreasing smoothness. The last column is the ratio of the Clenshaw-Curtis
error to the Gauss-Legendre error at the same number of nodes:

```@example rules
using Printf
symmetric(quad, f) = 2 * quad(ξ -> f(2ξ - 1))     # [0,1] rule applied on [-1,+1]

#                                                  exact value of ∫₋₁¹ f(x) dx
cases = [("1/(1+16x^2)", x -> 1/(1+16x^2),         atan(4)/2),
         ("exp(-1/x^2)", x -> x == 0 ? zero(x) : exp(-1/x^2),
                                                   2*(exp(-1) - sqrt(π)*0.15729920705028513)),
         ("|x|^3",       x -> abs(x)^3,            0.5)]

for (name, f, exact) in cases, n in (8, 16, 24)
    eg = abs(symmetric(GaussLegendreQuadrature(n+1; fast=true), f) - exact)
    ec = abs(symmetric(ClenshawCurtisQuadrature(n+1; IT=Float64), f) - exact)
    @printf("%-12s n=%-3d Gauss %.2e   Clenshaw-Curtis %.2e   ratio %5.2f\n",
            name, n, eg, ec, ec/eg)
end
```

For $1/(1+16x^2)$, analytic but with poles at $\pm i/4$ close to the interval, the ratio
sits at a little over two. For the two non-analytic integrands it hovers around one, and
for $\exp(-1/x^2)$ Clenshaw-Curtis is at times the more accurate of the two. Individual
entries are noisy — the $n = 24$ row for $\exp(-1/x^2)$ catches the Gauss error at a
particularly favourable point — so it is the trend rather than any single ratio that
matters. Nowhere does the asymptotic factor of two in the degree of exactness translate
into a factor of two in accuracy.

That factor becomes visible only for polynomials and entire functions: $x^{20}$ is
integrated exactly by Gauss from $n \ge 10$ but by Clenshaw-Curtis only from $n \ge 20$,
and for $e^x$ both reach machine precision well before $n = 16$.

### Cost

The weight sum above is evaluated directly, at a cost of $O(s^2)$ operations, and by
default in `BigFloat`. Lowering the working precision with `IT=Float64` is one to two
orders of magnitude faster:

```@repl rules
ClenshawCurtisQuadrature(Float64, 64; IT=Float64) ≈ ClenshawCurtisQuadrature(64)
```

`BigFloat` is nevertheless the default, and deliberately so. The weights are a sum of
$O(s)$ cosine terms, and every term contributes round-off; evaluating the closed forms in
`BigFloat` and rounding only at the end delivers nodes and weights correct to the full
precision of `T`, whereas a lower working precision merely comes close. This is what the
package is for — the coefficients of a high-order integrator have to satisfy their order
conditions to full precision, and a rule that is a few units in the last place off will not
do. Lower `IT` only when the cost matters and that accuracy does not.

Computing the weights through a fast cosine transform instead reduces the cost to
$O(s \log s)$; see [gentleman1972](@citet) and [waldvogel2006](@citet). That is not done
here, because the package's priority is arbitrary-precision accuracy for moderate node
counts rather than throughput at large $s$.


## Lobatto-Chebyshev quadrature

[`LobattoChebyshevQuadrature`](@ref) is the interpolatory rule on the Chebyshev points of
the second kind — but those are exactly the Clenshaw-Curtis nodes, and an interpolatory
rule is uniquely determined by its nodes. The two rules are therefore identical, and the
implementation delegates accordingly:

```@repl rules
LobattoChebyshevQuadrature(6) == ClenshawCurtisQuadrature(6)
lobatto_chebyshev_nodes(6) == clenshaw_curtis_nodes(6)
```

The separate name is retained because it is the natural counterpart to
[`GaussChebyshevQuadrature`](@ref) within the Chebyshev family, mirroring the
Gauss/Lobatto distinction of the Legendre family.


## Umbrella constructor

[`ChebyshevQuadrature`](@ref) selects between the two Chebyshev rules by the kind of the
underlying points, in the same way that [`chebyshev_nodes`](@ref) does:

```@repl rules
ChebyshevQuadrature(4, 1) == GaussChebyshevQuadrature(4)
ChebyshevQuadrature(4, 2) == LobattoChebyshevQuadrature(4)
```


## Periodic trapezoidal quadrature

[`PeriodicTrapezoidalQuadrature`](@ref) integrates a function of period one over its period.
The composite trapezoidal rule on $N$ equal subintervals has the weight $1/N$ at the interior
nodes and $1/(2N)$ at $0$ and at $1$. For a periodic function $f(0) = f(1)$, so the two
half-weights are joined at the node $0$:

```math
\int_0^1 f(x) \, dx \approx Q_N (f) = \frac{1}{N} \sum_{j=0}^{N-1} f \Big( \frac{j}{N} \Big) .
```

### Discrete orthogonality

Apply the rule to the exponentials $e_k (x) = e^{2 \pi i k x}$ with an integer $k$, and write
$\omega = e^{2 \pi i k / N}$. If $N$ divides $k$, then $\omega = 1$ and every term of the sum is
one. Otherwise $\omega \ne 1$, and the geometric sum vanishes because
$\omega^N = e^{2 \pi i k} = 1$. Together,

```math
Q_N (e_k) = \frac{1}{N} \sum_{j=0}^{N-1} \omega^j =
\begin{cases}
1 & \text{if } N \text{ divides } k , \\[0.3em]
\dfrac{1}{N} \, \dfrac{\omega^N - 1}{\omega - 1} = 0 & \text{otherwise} .
\end{cases}
```

The integral of $e_k$ over the period is one for $k = 0$ and zero otherwise. The rule is
therefore exact for $|k| \le N-1$, that is, for $\cos (2 \pi k x)$ and $\sin (2 \pi k x)$ with
$0 \le k \le N-1$. It fails for $\cos (2 \pi N x)$, which equals one at every node. The product
of two modes up to $K$ holds modes up to $2K$, so its integral is exact for $N \ge 2K+1$.

```@repl rules
quad = PeriodicTrapezoidalQuadrature(4)
quad(x -> cospi(6x))     # exact, k = 3
quad(x -> cospi(8x))     # not exact, k = 4 = N
```

### Aliasing error

Let $f = \sum_k \hat{f}_k \, e_k$ with an absolutely convergent Fourier series. The rule may
then be applied term by term, and by the discrete orthogonality only the multiples of $N$
remain. The term $k = 0$ is the integral, so that

```math
Q_N (f) - \int_0^1 f(x) \, dx = \sum_{m \ne 0} \hat{f}_{m N} .
```

The modes $mN$ are *aliased*: on the nodes they cannot be distinguished from the constant. The
error is thus governed by the decay of the Fourier coefficients alone.

- If $f$ has $r \ge 2$ continuous periodic derivatives, integrating by parts $r$ times gives
  $|\hat{f}_k| \le \| f^{(r)} \|_\infty / (2 \pi |k|)^r$, and the error is at most
  $2 \, \zeta (r) \, \| f^{(r)} \|_\infty / (2 \pi N)^r$ with the Riemann zeta function $\zeta$.
- If $f$ is analytic in the strip $|\operatorname{Im} x| < a$ and $|f| \le M$ there, shifting
  the path of integration towards the edge of the strip gives
  $|\hat{f}_k| \le M e^{-2 \pi a |k|}$. Summing the geometric series,

```math
\Bigg| Q_N (f) - \int_0^1 f(x) \, dx \Bigg| \le \frac{2 M}{e^{2 \pi a N} - 1} .
```

See [trefethen2014](@citet) for a survey of this exponential convergence. For
$f(x) = e^{\cos (2 \pi x)}$ the coefficients are $\hat{f}_k = I_{|k|} (1)$ with the modified
Bessel functions, the integral is $I_0 (1)$, and the leading term of the error is
$2 I_N (1)$:

```@example rules
using Printf
I(n) = Float64(sum(1 / (big(2)^(2k+n) * factorial(big(k)) * factorial(big(k+n))) for k in 0:30))

for N in 2:2:12
    err = PeriodicTrapezoidalQuadrature(N)(x -> exp(cospi(2x))) - I(0)
    @printf("N = %2d   error %8.1e   2 I_N(1) %8.1e\n", N, err, 2I(N))
end
```

### Functions that are not periodic

The two bounds do not apply when $f(0) \ne f(1)$. The rule then differs from the composite
trapezoidal rule by $\big( f(0) - f(1) \big) / (2N)$, and its error is $\mathcal{O} (1/N)$ for
a smooth $f$. For $f(x) = x$ the sum is $(N-1)/(2N)$ in place of $1/2$. The rule is thus exact
for constants only, and its [`order`](@ref) is 1 for every $N$. The order counts polynomials
on $[0,1]$ and says nothing about the accuracy for periodic functions.

```@repl rules
PeriodicTrapezoidalQuadrature(10)(x -> x) - 1/2
PeriodicTrapezoidalQuadrature(1) == RiemannQuadratureLeft()
```


## Tanh-Sinh quadrature

[`TanhSinhQuadrature`](@ref) is the odd one out. It is not an interpolatory rule on a
prescribed node set but the trapezoidal rule applied after a change of variables, the
*double-exponential formula* of [takahasi1974](@citet). See
[Variable transformations and the double-exponential formula](@ref) for why that is a good
idea at all; this section covers how it is computed.

### The substitution

Setting

```math
x = \tanh \left( \frac{\pi}{2} \sinh t \right) , \qquad t \in \mathbb{R} ,
```

turns $\int_{-1}^{+1} f(x) \, dx$ into an integral over the whole real line, to which the
trapezoidal rule with step $h$ is applied at the abscissae $t = k h$:

```math
\int_{-1}^{+1} f(x) \, dx \approx h \sum_{k \in \mathbb{Z}} w_k \, f(x_k) ,
\qquad
x_k = \tanh \left( \frac{\pi}{2} \sinh (k h) \right) ,
\qquad
w_k = \frac{\tfrac{\pi}{2} \cosh (k h)}{\cosh^2 \big( \tfrac{\pi}{2} \sinh (k h) \big)} .
```

The weights are just $dx/dt$ evaluated at the abscissae. Since $dx/dt$ decays like
$\exp ( - \tfrac{\pi}{2} e^{|t|} )$, the sum can be truncated after a modest number of
terms.

### The logistic form

Mapping to $[0,1]$ turns the transformation into the logistic sigmoid,

```math
c_k = \frac{1 + x_k}{2} = \frac{1}{1 + e^{-\pi \sinh (k h)}} ,
\qquad
1 - c_k = \frac{1}{1 + e^{+\pi \sinh (k h)}} ,
```

and this, not $(1 + \tanh u)/2$, is what the implementation evaluates. The reason is
cancellation: the whole point of the outermost nodes is *how close they are to the
endpoints*, and $1 - \tanh u$ loses all its significant digits for large $u$, whereas
$1/(1 + e^{2u})$ delivers the small number directly. The rule is assembled from these
offsets in symmetric pairs about the centre node $c_0 = 1/2$, so that the weight vector
comes out symmetric to the last bit and the nodes ascending by construction.

### Levels and nesting

The parameter of the rule is not a node count but a **level** `n`, which fixes the step size
$h = 2^{-n}$. Halving $h$ retains every previous abscissa and inserts one new one between
each pair, so the levels are nested — a property inherited from the trapezoidal rule and the
reason the classical implementations refine level by level, reusing all previous integrand
values:

```@repl rules
issubset(tanh_sinh_nodes(2), tanh_sinh_nodes(3))
nnodes.(TanhSinhQuadrature.(1:5))
```

Because the truncation criterion below is a threshold in $t$ that all levels share, the node
set of level `n` is simply the multiples of $2^{-n}$ below that threshold, and the
implementation can generate it in a single loop at the finest step instead.

The nesting holds while the rule is still resolving, which is the range worth using anyway.
Past it the pairwise merge described below folds the outermost nodes of consecutive levels
together, and the inclusion fails — from level 5 in `Float32` and from level 6 in `Float64`.

### Truncation

Where to stop is decided by the target type `T`, not by a tolerance. The sum is truncated at
the first `k` whose weight rounds to zero in `T` or whose node rounds to an endpoint — of
either $[0,1]$ or $[-1,+1]$, since the latter carries one bit less next to the endpoints and
would otherwise degenerate. Should a pair still be indistinguishable in `T` from its
predecessor, its weight is folded into that predecessor rather than added as a new node,
which leaves the quadrature sum untouched and keeps the nodes strictly increasing.

The upshot is that **no node ever coincides with an endpoint**, which is precisely what
allows an integrand singular there to be handed over as it stands:

```@repl rules
quad = TanhSinhQuadrature(3);
extrema(nodes(quad))
quad(x -> 1 / sqrt(x * (1 - x))) - π      # ∫₀¹ dx/√(x(1-x)) = π
```

### No degree of exactness

The truncated sum integrates no polynomial exactly, not even a constant — its weights sum to
one only up to the truncation error — so [`order`](@ref) reports `0`. The order of tanh-sinh
says nothing about its accuracy:

```@repl rules
order(TanhSinhQuadrature(3))
sum(weights(TanhSinhQuadrature(BigFloat, 2))) - 1
```

### Doubling of digits per level

What describes the accuracy instead is the convergence rate
$\mathcal{O} ( e^{-cN/\log N} )$, which in practice means that each level roughly doubles the
number of correct digits until the precision of `T` is exhausted:

```@example rules
using Printf

#                                                    exact value of ∫₀¹ f(x) dx
cases = [("exp(x)",     exp,                          exp(big(1)) - 1),
         ("log(x)",     log,                          big(-1)),
         ("√x·log(1/x)", x -> sqrt(x) * log(1/x),     big(4)//9)]

for (name, f, exact) in cases
    errs = [Float64(abs(TanhSinhQuadrature(BigFloat, n)(f) - exact)) for n in 1:5]
    @printf("%-12s %s\n", name, join((@sprintf("%9.2e", e) for e in errs), " "))
end
```

The first column is level 1 and the last level 5; the final entries are at the `BigFloat`
round-off level and no longer measure the rule. Note that the logarithmic singularity at
$x = 0$ costs nothing at all — it is integrated just as accurately as $e^x$.

### Comparison with Gauss-Legendre

At an equal number of nodes the two rules are good at opposite things:

```@example rules
for (level, N) in ((1, 13), (3, 51))
    ts = TanhSinhQuadrature(level)
    gl = GaussLegendreQuadrature(N; fast=true)

    for (name, f, exact) in [("exp(x)",    exp,            exp(1) - 1),
                             ("log(x)",    log,            -1.0),
                             ("1/sqrt(x)", x -> 1/sqrt(x),  2.0)]
        @printf("%2d nodes  %-12s tanh-sinh %8.2e   Gauss-Legendre %8.2e\n",
                N, name, abs(ts(f) - exact), abs(gl(f) - exact))
    end
end
```

For an integrand analytic up to and including the endpoints, Gauss-Legendre is far ahead: at
13 nodes it has already reached machine precision on $e^x$, where tanh-sinh is still at
$10^{-5}$, because 13 nodes buy Gauss exactness to degree 25 while tanh-sinh has spent most of
its nodes resolving the ends of an interval where nothing interesting happens. As soon as
there is an endpoint singularity the comparison reverses, and not by a small margin.
Gauss-Legendre is left with about four correct digits on $\log x$ and barely two on
$x^{-1/2}$ even at 51 nodes, and adding nodes helps it only algebraically, because polynomial
approximation of those integrands near the origin is hopeless. Tanh-sinh reaches machine
precision on the first and its intrinsic limit on the second.

The rule of thumb follows: use [`GaussLegendreQuadrature`](@ref) unless the integrand
misbehaves at an endpoint, and tanh-sinh when it does.

### The `√eps(T)` limit

That limit deserves a closer look, because it is the one thing that must be understood before
relying on the rule. A node of type `T` cannot come closer to an endpoint than about
`eps(T)`, so the tail of the transformed integrand beyond the last node is not negligible if
$f$ grows there. For $f(x) = x^{-1/2}$ it is of size $\sqrt{\texttt{eps(T)}}$, and no
further level helps:

```@example rules
for T in (Float32, Float64, BigFloat)
    errs = [Float64(abs(TanhSinhQuadrature(T, n)(x -> 1/sqrt(x)) - 2)) for n in 3:6]
    @printf("%-9s %s   √eps = %8.2e\n", T,
            join((@sprintf("%8.2e", e) for e in errs), " "), sqrt(eps(T)))
end
```

The remedy is not more nodes but more precision — 8 correct digits in `Float64`, 39 at the
default `BigFloat` precision, 78 at twice that. This is the mechanism behind the use of
tanh-sinh as the workhorse of high-precision quadrature [bailey2005](@cite), and the
clearest illustration of what this package computes in arbitrary precision *for*.

A logarithmic singularity, by contrast, is integrated to full precision at any type, as the
convergence table above shows: the tail it leaves behind is of size
$\texttt{eps(T)} \, \log \texttt{eps(T)}$, which is negligible.

### The useful range of levels

Each level doubles the number of nodes, so the node count grows like $2^n$ while the
attainable accuracy stops improving once the precision of `T` is reached. There is no point
in going beyond level 3 for `Float64` or level 5 at the default `BigFloat` precision, and the
tables above are the evidence. Constructing the rule costs one `sinh`, `cosh` and `exp` per
node in the working precision `IT`; unlike the Chebyshev rules there is no summation, so
`IT=BigFloat` is comparatively cheap and there is little reason to lower it.


## Summary

| rule | nodes | endpoints included | order | requires |
|---|---|---|---|---|
| [`RiemannQuadratureLeft`](@ref) | $0$ | one | 1 | |
| [`RiemannQuadratureRight`](@ref) | $1$ | one | 1 | |
| [`MidpointQuadrature`](@ref) | $1/2$ | no | 2 | |
| [`TrapezoidalQuadrature`](@ref) | $0, 1$ | both | 2 | |
| [`GaussLegendreQuadrature`](@ref) | roots of $P_s$ | no | $2s$ | |
| [`LobattoLegendreQuadrature`](@ref) | roots of $P_{s-1}'$ and $\pm 1$ | both | $2s-2$ | $s \ge 2$ |
| [`RadauLegendreQuadrature`](@ref) | roots of $P_{s-1} + P_s$ | one | $2s-1$ | |
| [`GaussJacobiRadialQuadrature`](@ref) | roots of $P^{(0,1)}_s$ | no | $2s$ | |
| [`GaussChebyshevQuadrature`](@ref) | Chebyshev, first kind | no | $s$ / $s+1$ | |
| [`ClenshawCurtisQuadrature`](@ref) | Chebyshev, second kind | both | $s$ / $s+1$ | $s \ge 2$ |
| [`LobattoChebyshevQuadrature`](@ref) | Chebyshev, second kind | both | $s$ / $s+1$ | $s \ge 2$ |
| [`PeriodicTrapezoidalQuadrature`](@ref) | $(i-1)/s$ | one | 1 | |
| [`TanhSinhQuadrature`](@ref) | $\tanh \big( \tfrac{\pi}{2} \sinh (k h) \big)$, $h = 2^{-n}$ | no | — | $n \ge 1$ |

The two orders quoted for the Chebyshev-based rules are for an even and an odd number of
nodes respectively; these rules integrate one additional degree exactly when `s` is odd.
Every order in the table is sharp, so rules that coincide agree in their order too:
`ClenshawCurtisQuadrature(3) == LobattoLegendreQuadrature(3)`,
`GaussChebyshevQuadrature(1) == MidpointQuadrature()` and
`RadauLegendreQuadrature(1, :left) == RiemannQuadratureLeft()`.

The nodes of the Radau rule are stated for the left variant; the right variant is its
reflection, and which one is meant is selected by the `endpoint` argument rather than
defaulted.

The order of the radial Gauss-Jacobi rule counts the polynomials $p$ in
$\int_0^1 x \, p(x) \, dx$, the integral that this rule approximates. The order of the
periodic trapezoidal rule counts polynomials as for the other rules; for periodic functions,
the rule is exact for the trigonometric polynomials up to the mode $s-1$.

The dash in the last row is not an omission. Tanh-sinh is the one rule here with no degree of
exactness whatever, so [`order`](@ref) reports `0` and its accuracy is described by the
convergence rate discussed above instead. It also differs in taking a level `n` rather than a
node count `s`; the number of nodes follows from the truncation and grows like $2^n$.

Not provided: Fejér's second rule, the interpolatory rule on the Chebyshev extrema
*excluding* the endpoints.
