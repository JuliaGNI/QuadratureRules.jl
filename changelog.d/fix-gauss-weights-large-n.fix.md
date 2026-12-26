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
