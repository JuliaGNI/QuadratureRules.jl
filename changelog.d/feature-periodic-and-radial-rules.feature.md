- **`PeriodicTrapezoidalQuadrature([T,] N)` integrates functions of period one.** It has the
  nodes `(i-1)/N` and the weights `1/N`, and it is exact for the trigonometric modes up to
  `N-1`. Its `order` is 1, because the order counts polynomials.
- **`GaussJacobiRadialQuadrature([T,] N)` integrates with the weight `s` of polar coordinates.**
  `quad(p)` approximates the integral of `s * p(s)` over `[0,1]`, exactly for polynomials `p` of
  degree at most `2N-1`. It is the one rule of the package whose weights sum to 1/2 and not to 1.
