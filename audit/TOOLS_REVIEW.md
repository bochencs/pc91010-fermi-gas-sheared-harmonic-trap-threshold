# PC91010. Independent check of the thermal estimates

I checked [TOOLS](../TOOLS.md), §§1–4,
against the thermal scaling in PC91010. In this note every shear
is even, as in the original question. The argument allows arbitrary
translations of the potential and does not require a uniform bound
away from slope one. I find (T1)–(T7) valid. Section 4 below gives
a stronger locality estimate.

## 1. The first zero and the modulus

The simple crossing can be checked without a numerical root enclosure.
Use the transformation in [Zhang and Cui, §2](https://github.com/DelicateNorman/fermi-shear-threshold/blob/33d5871d648ae6456a395843476d837d3cf39122/proof.tex).
For \(y=z/(1+z)\), expand \(S(z)/y=\sum_{n\ge1}b_n y^{n-1}\).
For \(n\ge3\) the binomial difference gives
\[
 b_n=\frac1{\Gamma(-3/2)}
 \int_0^\infty e^{-t}(1-e^{-t})^{n-1}t^{-5/2}\,dt.
\]
Indeed the constant and linear Taylor subtractions in the Laplace
formula for \((1+j)^{3/2}\) cancel in differences of order at least
two. These positive coefficients are bounded by \(b_3\), giving
convergence on \(0<y<1\) and strict convexity. The transformed series
agrees near zero by the geometric expansion, then everywhere by
analyticity. Its value at zero is one.

For \(F(u)=e^u/(1+e^u)\) set
\[
 R(u)=\frac1{\sqrt\pi}\int_0^\infty F'(u-t)t^{-1/2}\,dt.
\]
This function is positive and \(R'(u)=S(e^u)\).
For large positive \(u\), the part \(t<u/2\) is
\(O(\sqrt u\,e^{-u/2})\), and the other part is \(O(u^{-1/2})\)
by integrability of \(F'\). Thus \(R\) decreases somewhere.
The transformed convex series is negative at some interior point.
The secant to that point gives a strictly negative derivative at
the first zero. This proves the crossing estimate used in (T2).

For (T2), the weight is the right-sided fractional integral of order
\(1/2\) applied to \(-f_z'''\). Composition with the order \(5/2\)
integral gives \(f_z\) with the stated gamma factor. The
Lieb–Thirring bound has the correct scale. Factoring out \(h^2/2\)
from the operator leaves the multiplier \(\sqrt2/h\) on the
sharp \(3/16\) bound for the squared potential. Extending a Dirichlet
half-line by zero enlarges the comparison form domain as required.

Since \(R_\mu(P)\le C\mu^{5/2}/h\), the possible negative part
in (T2) costs \(O(zh^{7/2})\). Put \(q=h^{4/9}\). The part
below \(q\) in \(D_B\) costs \(O(q^{7/2}/h)\), and the upper
part costs \(O(h/q)\) by (T2) and the oscillator bound. Both are
\(O(h^{5/9})\).

In the real heat trace, opposite times of the bridge differ by a
normal displacement of variance \(h^2/4\). The averaged two-point
Jensen remainder is exactly the quadratic expression bounding
\(D_B\) from below in §1. On either branch compare length \(h\)
intervals at separation at most \(4h\). When the inner point lies
within \(h\) of the minimum, one of the two branches supplies such
an interval with potential at most \(h^2/2\), since the total sublevel
length is \(2h\). If the outer point is also below that energy, the
difference is already \(O(h^2)\). Otherwise the outward interval
and the low interval give a modulus \(O(\sqrt{D_B}+h^2)\).
These comparisons and chaining give the exponent \(5/18\).

## 2. Cuts and the second variation

For each eigenvalue increase \(E\to E'\) under the two Dirichlet
cuts, \(0\le g_z(E')-g_z(E)\le z^2(e^{-2E}-e^{-2E'})/2\).
The two cut locations cost at most two bridge diameters of starting
points. Their scaled diameter has a fixed Gaussian tail. On each
exterior half-line, the remaining classical heat loss is bounded by
two bridge diameters times the maximal Boltzmann weight there,
followed by the free density normalization. This gives (T3) with
constants independent of the inverse slope.

In thermal coordinates \(h=\beta\), differentiating the inverse map
at \(x=x_\tau(X)\) gives
\[
 \partial_\tau P_\tau(x)=-P_\tau'(x)c(X),\qquad
 P_\tau'(x)\,dx=X\,dX .
\]
After one derivative of the trace difference the integral is
\(-\int Xc(X)\rho(x_\tau(X))dX\). In the next derivative the kernel
acts on \(P_\tau'(y)(c(Y)-c(X))\), using translation for the term
from moving \(x_\tau(X)\). Symmetrizing with the outer minus sign
gives \(XY(c(X)-c(Y))^2/2\), then Taylor integration gives (T4).
There are no residual inverse slopes in this expression.
The first derivative at zero vanishes by evenness. Heat-kernel
estimates at a fixed shear justify the differentiations, for which
the inverse slope can depend on that shear.

## 3. Uniform opposite-sign bound

For opposite signs, physical separation at parameter \(\tau\) is at
least \(w\) by linear interpolation at the cut, and at least \(2Y_0\)
by evenness and the Lipschitz bound. Here \(X_0\ge Y_0\ge0\)
are the ordered absolute thermal coordinates. Put \(u=1-\tau\).
From the larger point, reaching level \(X_0/2\) requires physical
travel at least \(uX_0/2\). A Brownian motion during \(u/8\)
therefore gives suppression \(e^{-c u X_0^2/h^2}\) on exit,
and the potential gives \(e^{-c u X_0^2}\) on survival.
In either case the free density bounds the remaining time
of the longer kernel. On a fixed first quarter of that kernel the
outward half-line occupation gives the independent bound
\(C/(1+X_0)\) after integration against the arcsine density.
Both estimates are in addition to the common \(C/h\) factor.

Taking the geometric mean with the free displacement bound retains
a Gaussian in \(w/h,Y_0/h\). Integrating \(u e^{-cuX_0^2}\) costs
\(O((1+X_0)^{-4})\). The resulting large-coordinate integrand is
bounded by \(C X_0^3(1+X_0)^{-4-1/3}\), which is integrable.
The small-coordinate factor \(Y_0\) is integrable against its
Gaussian. This checks the uniformity of (T5), even for very
compressed tails.

## 4. A quantitative locality version of (T6)

For \(L\ge h\) let \(P,Q\ge0\) agree on \((x-4L,x+4L)\).
For \(|x-y|\le L\), the proof gives
\[
 |I_f^P(x,y)-I_f^Q(x,y)|
 \le C z h^{-2}\exp\{-c(L/h)^{2/3}\}.
\]
The off-diagonal estimate has the same form with \(L=|x-y|\).
For \(|P-p|\le\epsilon\le1\) in this interval, \(p\ge0\), one has
\[
 |I_f^P(x,y)-I_f^p(x-y)|\le C z h^{-2}
 \left(e^{-p}\epsilon e^{-c(|x-y|/h)^{2/3}}
       + e^{-c(L/h)^{2/3}}\right).
\]
For the constant kernel itself and its \(p\)-derivative use just
the first term with \(\epsilon=1\). Replace \(z\) by 1 for \(B\).

To verify this, take \(b=\Re s_0/2\), \(w_0=s_0-b\),
\(\theta=|\arg w_0|\). The harmonic measure in the shifted quadrant
of the specified boundary interval is exactly
\[
 \pi^{-1}\arctan((3/5)\cot\theta)\ge (3/(5\pi))\cos\theta
\]
for \(0<\theta<\pi/2\). Square the quadrant after scaling by
\(|w_0|\) to get the angle of the segment \([1,4]\) at \(e^{2i\theta}\).
At angle zero the real free bound suffices. Applying the maximum
principle to the logarithm of the bounded analytic kernel gives the
complex Gaussian estimate in TOOLS.

Shift the occupation contour past the residue at 1 to the line
\(\Re\xi=3/2\). Use the whole line, which keeps the factor \(e^{-p}\)
for the constant field. On a gap \(s=v\xi\), the commutator with the
cutoff has a first derivative and coefficient \(O(h^2/L)\) in
the bilinear form. Either heat factor may carry the derivative.
At the intermediate fraction \(a\), the derivative has spatial
\(L^2\) norm at most \(C h^{-3/2}(av)^{-3/4}\).
The other factor on the annulus has norm at most
\[
 C L^{1/2}h^{-1}((1-a)v)^{-1/2}
             \exp(-cL^2/(h^2|\xi|^2)).
\]
The roles of \(a,1-a\) can be interchanged. Including \(v|\xi|\)
from Duhamel gives \(C h^{-1}\sqrt{h/L}\,v^{-1/4}|\xi|\)
times the exponential, after integration in \(a\). The other
gap in \(I_\xi\) costs \(C h^{-1}(1-v)^{-1/2}\).
These exponents are integrable in \(v\).

For freezing, first replace \(P\) by \(p\) outside the agreement
interval, then subtract \(p\). The residual potential has modulus
at most \(\epsilon\). A Duhamel insertion costs \(\epsilon v|\xi|\).
Convolving the two Gaussian bounds costs at most
\(C h^{-1}v^{-1/2}|\xi|\) times
\(\exp(-c|x-y|^2/(v h^2|\xi|^2))\). The possible negative
potential costs only \(e^{3/2}\) by shifting by \(\epsilon\).
In the two-gap product, restoring \(p\) gives \(e^{-p\Re\xi}\).
The convolution estimate follows by completing the square with
the two relative time fractions \(a\) and \(1-a\). For a constant
field the \(p\)-derivative costs only another factor \(|\xi|\).

Finally, for \(r\ge0\) one has
\[
 (\pi/2)|\Im\xi|+cr^2/|\xi|^2\ge c' r^{2/3}-C
\]
on the shifted line. The remaining contour exponential controls
every fixed polynomial factor. The real residue has Gaussian decay.
This proves the stated version and hence (T6) with the planned
weaker exponent \(1/3\) or the original polynomial bound.

At a constant field, the Fourier transform of the Gaussian product
gives \(\xi^{1/2}e^{-\xi(p+h^2k^2v(1-v)/2)}/(h\sqrt{2\pi})\).
Subtracting the two multipliers and integrating the derivative
in the shifted energy gives (T7). Integrate on \(1/4<v<3/4\)
and over \(0\le r\le\min(1,3h^2k^2/32)\) for the lower bound.
The sign of the rest follows from the first crossing, since
\(p\ge h^{1/50}\) dominates the allowed positive logarithmic
fugacity increment of order \(h\).

This review concerns the thermal estimates only. It does not
by itself establish the full threshold for arbitrary shears.
