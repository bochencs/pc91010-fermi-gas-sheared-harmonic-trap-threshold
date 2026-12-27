# PC91010. The unrestricted high-temperature threshold

For every real even Schwartz displacement \(c\) with
\(\|c'\|_\infty<1\), set \(V_c(X+c(X))=X^2/2\) and
\(H_c=-\partial_x^2/2+V_c(x)\) on the line. At inverse temperature
\(\beta>0\) and fugacity \(z>0\), let
\[
 \Omega_{\beta,z}(c)=-\beta^{-1}\operatorname{Tr}\log(1+ze^{-\beta H_c}).
\]
Let \(z_*\) be the first positive zero of
\[
 S(z)=\frac1{\sqrt{\pi}}\int_0^\infty
  \frac{ze^{-v}(1-ze^{-v})}{(1+ze^{-v})^3}\frac{dv}{\sqrt v},
 \qquad a_*=\sqrt{5/8}.
\]

**Theorem.** For each fixed \(a<a_*\) there is a \(\beta_a>0\)
such that whenever \(0<\beta<\beta_a\) and \(0<z\le z_*e^{a\beta}\),
\[
       \Omega_{\beta,z}(c)>\Omega_{\beta,z}(0)
\]
for every nonzero displacement in the stated class. In particular
\[
 z_G(\beta)=\inf\{z>0:\exists c,\ \Omega_{\beta,z}(c)<\Omega_{\beta,z}(0)\}
   =z_*(1+a_*\beta+o(\beta)).
\]
The displacement may depend on both parameters. There is no common
support, derivative bound beyond the stated condition, or margin
below slope one.

## Proof

Use the thermal coordinates of [TOOLS](TOOLS.md).
In these coordinates write \(h=\beta\), and subtract the average of
the rescaled shear on \([1,2]\) from the shear everywhere. This only
translates the Hamiltonian. Denote the resulting function by \(c\).
It is constant everywhere only if the original Schwartz displacement
was zero. Set
\[
 A=1000\sqrt{\log(1/h)},\qquad d(X)=h^{20}(1+|X|)^{-20}.
\]

1. If \(|c(X)|\le d(X)\) for \(|X|\le A\), apply [SMALL](SMALL.md).
   In the globally small case (S1)–(S2) give a strictly positive
   pressure deficit for nonzero \(c\). If the inequality fails
   later, §3 gives strict positivity even when the first departure
   radius grows faster than any prescribed function of \(1/h\).
   The comparison takes place at the Gaussian weight of that radius.
2. If the smallness condition fails already on \([-A,A]\), apply
   [CELLS](CELLS.md). The assumption of a nonpositive difference
   first gives the a priori modulus (T1). The exact identity (C5)
   integrates shear transport in each interval with a constant
   field. The resulting Fourier inequality and the inner-window
   estimate (C7) give (C9). The exterior comparison (C11) then
   contradicts the sign in both cases of §6.

Both alternatives use the same fixed \(a\). They exhaust the
class and prove the strict lower assertion. For every fixed
\(a>a_*\), the negative oscillator response at \(z=z_*e^{a\beta}\)
in Zhang and Cui, §7, is attained for small \(\beta\) by the
direction \(\exp(-\sqrt{5/2}\,X^2)\) in the **original** variables.
Symmetry makes the first derivative zero. A sufficiently small
nonzero multiple thus gives a strict improvement and has slope below
one. The two bounds squeeze \(\log(z_G/z_*)/\beta\) to \(a_*\).

## Earlier results used

* Xinglang Zhang and Zhiqing Cui, [the original proposal #9025](https://github.com/DelicateNorman/fermi-shear-threshold/blob/33d5871d648ae6456a395843476d837d3cf39122/proof.tex).
  Sections 2–7 give the first crossing and the sharp infinitesimal
  result. [SMALL §1](SMALL.md) spells out the uniform margin extracted
  from their compactness argument. The first crossing can also be
  checked without numerical constants by [this argument](audit/TOOLS_REVIEW.md).
* Yohtaro Soga, [A uniform finite-shear threshold on expanding windows, #9919](https://github.com/OpenRSI-Foundation/physics-commons/issues/9919).
  The Appendix and §§3–4 treat support \(O(\beta^{-1/2+\epsilon})\)
  for each fixed \(0<\epsilon<1/2\). [CELLS §3](CELLS.md) uses
  \(\epsilon=.002\) and derives the precise coercive estimate
  needed here from that argument.

The new lower bound uses both results. The thermal-scale localization,
the positive comparison beyond the cut, and the treatment of tiny
remote perturbations address the unrestricted support and amplitude
in the original question.
