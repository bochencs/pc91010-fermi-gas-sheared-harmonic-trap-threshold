# PC91010. Thermal coordinates and comparison estimates

Fix \(a<\sqrt{5/8}\), \(0<z\le z_*e^{ah}\), \(h=\beta\downarrow0\).
Use \(x=\sqrt\beta\, x_{\rm old}\), \(X=\sqrt\beta\, X_{\rm old}\) and
\(c(X)=\sqrt\beta\,c_{\rm old}(X/\sqrt\beta)\). Write
\[
 U=X^2/2,\quad x_\tau(X)=X+\tau c(X),\quad
 P_\tau(x_\tau(X))=U(X),\quad H_P=-h^2\partial^2/2+P .
\]
All shears in the pressure comparison are even. Write \(P=P_1\).
Adding a constant to \(c\) translates the trap. We allow
such translations and continuous piecewise smooth shears of Lipschitz
constant strictly below one, constant beyond a finite radius.
The original Schwartz class is included separately.
Put \(B(E)=e^{-E},\, f_z(E)=\log(1+ze^{-E}),\,g_z=f_z-zB\) and
\[
 D_f(P)=\frac1{2\pi h}\iint f(p^2/2+P(x))\,dx\,dp-\operatorname{Tr}f(H_P),
 \qquad \Delta_f(c)=D_f(P)-D_f(U).
\]
The first term does not depend on the shear. Thus
\(\Delta_{f_z}(c)=\beta(\Omega_{\beta,z}(c_{\rm old})-\Omega_{\beta,z}(0))\).
All constants below are uniform in the shear. We use \(O(h^\infty)\)
for a bound \(O_N(h^N)\) for every fixed \(N\).

## 1. An a priori modulus from the Riesz means

Suppose \(\Delta_{f_z}(c)\le0\). Then
\[
 D_B(P)\le C h^{5/9},\qquad
 |e^{-P(x)/2}-e^{-P(y)/2}|\le C h^{5/18}(1+|x-y|/h)
 \tag{T1}
\]
on either monotone branch, also across the minimum.

Indeed \(R_\mu(P)=D_{(\mu-E)_+^{3/2}}(P)\ge0\), also on a half-line
with a Dirichlet endpoint. This is the one-dimensional sharp Lieb–Thirring
bound. To see it directly replace \(P-\mu\) by its negative part and
extend that part by zero to the line, enlarging the form domain.
For \(-\partial^2+v\), \(v\) smooth compactly supported, remove the
lowest negative eigenvalue \(-k^2\) with the positive ground state.
Its logarithmic derivative \(w\) equals \(k,-k\) at the two ends.
The partners \(v=w^2+w'-k^2,\ \tilde v=w^2-w'-k^2\) have the same
remaining negative eigenvalues by applying \(\partial-w\) and its
adjoint. The reciprocal ground state is not square integrable.
Their squared integrals differ by
\(4[w^3/3-k^2w]_{-\infty}^\infty=16k^3/3\).
Iteration, approximation in \(L^2\) and min-max on any fixed finite
trial space give the bound \(3\int v^2/16\).
Scaling gives \(3\sqrt2\int(\mu-P)_+^2/(16h)\), exactly the phase integral.

Abel inversion gives
\[
 D_{f_z}(P)=\Gamma(5/2)^{-1}\int_0^\infty S(ze^{-\mu})R_\mu(P)\,d\mu .
 \tag{T2}
\]
For the scalar identity insert the defining integral for \(S\) and
use the beta integral followed by three integrations by parts. Equivalently
it is the half-integral of \(-f_z'''\). The same formula for \(B\)
has weight \(e^{-\mu}\), and for \(g_z\) the weight has modulus at most
\(Cz^2 e^{-2\mu}\). All interchanges follow from exponential decay and
the classical bound. For shears, \(R_\mu\le C\mu^{5/2}/h\).
By the simple first crossing proved by Zhang and Cui, the weight in
(T2) is bounded below by \(c z e^{-\mu}\min(\mu,1)\) for \(\mu\ge C_a h\),
and by \(-C z h\) elsewhere. The negative part costs \(O(zh^{7/2})\).
The oscillator has \(|D_{f_z}(U)|\le Czh\) by midpoint quadrature at
\(h(n+1/2)\) using \(|f_z''(E)|\le C z e^{-E}\). Splitting \(D_B\)
at \(\mu=h^{4/9}\) gives the first bound in (T1).

For the second, use the real heat trace and average a Brownian loop's
potential in opposite pairs of times. Jensen gives
\[
 D_B(P)\ge \frac1{2\sqrt{2\pi}h}\iint
   G_{h/2}(x-y)\big(e^{-P(x)/2}-e^{-P(y)/2}\big)^2\,dx\,dy,
\]
where \(G_b\) is the normal density of standard deviation \(b\).
For two points at distance \(\le h\) on one branch, use the length
\(h\) interval outward from the outer point and an inward interval
of length \(h\) from the inner point. If the inner point is within \(h\)
of the minimum, use a low interval instead. The two branches together
have sublevel length \(2h\) at energy \(h^2/2\). At least one contains
a length \(h\) interval entirely at that energy or below. Compare
this interval to the outward interval by the same estimate, unless
the outer point itself has energy at most \(h^2/2\), in which case
the difference is already \(O(h^2)\). Chaining and splitting at the minimum
give (T1).

## 2. Two cuts for the higher Fermi terms

Let \(t\ge1\). Compare two shears agreeing for \(|X|\le t\).
Suppose the two physical cut points at \(X=\pm t\) are each surrounded
by an interval of radius \(w>0\) where both potentials are at least
\(p\le t^2/2\). Then
\[
 |\Delta_{g_z}(c)-\Delta_{g_z}(\tilde c)|
 \le C z^2\big(e^{-2p}+e^{-c_1 w^2/h^2}\big).                 \tag{T3}
\]
Impose Dirichlet conditions at the two points. By min-max and
\(|g_z'|\le z^2 e^{-2E}\) the trace change is bounded by \(z^2/2\)
times the corresponding heat trace change at time two.
By Feynman–Kac the latter counts loops hitting a cut. For a bridge
of displacement diameter \(d\) the possible base points have length at
most \(2d\), and \(d/h\) has Gaussian tails. If \(d\le w\), the loop's
weight is at most \(e^{-2p}\). This proves the stated bound for the cuts.
The middle pieces agree. On each exterior half-line (T2) and positivity
for Dirichlet conditions bound \(|D_{g_z}|\) by \(Cz^2 D_{B^2}\).
There \(D_{B^2}\le C e^{-t^2}\). Indeed a bridge staying in that half-line
has weight at least \(e^{-2P(x+d)}\) in outward coordinates. Integrate
for base distances \(x\ge d\) and use monotonicity. The missed classical
length is at most \(2d\), which costs the asserted bound after averaging.

## 3. Response in shear coordinates

Use \(K_s^P\) for the heat kernel. Put
\[
 I_\xi^P(x,y)=\xi\int_0^1 K_{\xi v}^P(x,y)K_{\xi(1-v)}^P(x,y)\,dv,
 \quad I_B^P=I_1^P,\quad I_{f_z}^P={1\over2\pi i}
 \int_{\Re\xi=1/2}{\pi z^\xi I_\xi^P\over\sin\pi\xi}\,d\xi .
\]
For \(f=B,f_z\),
\[
 \Delta_f(c)=\frac12\int_0^1(1-\tau)
 \iint X Y (c(X)-c(Y))^2
 I_f^{P_\tau}(x_\tau(X),x_\tau(Y))\,dX\,dY\,d\tau .       \tag{T4}
\]
In particular the same-sign pairs in the heat case are nonnegative.
To verify (T4), write \(\rho(x)=(-f')(H_{P_\tau})(x,x)\).
The first derivative is \(-\int X c(X)\rho(x_\tau(X))\,dX\)
and vanishes at zero. The derivative of \(\rho\) in a potential
direction \(v\) equals \(-\int I_f^{P_\tau}(x,y)v(y)\,dy\)
by Duhamel, using Mellin inversion of the occupation for \(f_z\).
Taking \(v=P_\tau'\) gives the spatial derivative by translation.
Taking \(v=-P_\tau' c\circ x_\tau^{-1}\) and symmetrizing proves (T4).
For justification at a fixed shear, the inverse slope is bounded,
the first variations grow at most linearly and the traps dominate a
translated quadratic uniformly in \(\tau\). Heat trace differentiation
can first use bounded perturbations and then truncation. Complex-time
products are absolutely integrable after the contour weight, by the
bounds below and the oscillator bound on the real diagonal at the
longer time. More explicitly Cauchy–Schwarz gives a kernel bound
by the geometric mean of the two real diagonal kernels at the real
part of the time. For a gap of length at least \(1/2\) in the simplex
this gives Gaussian decay in both spatial arguments. The shorter gap
costs only \(C/(h\sqrt{\min(v,1-v)})\).
These estimates also justify limits from bounded smooth shears constant
at infinity to the stated classes by cutoff, convolution, and translation.
Alternatively the chain rule at a kink applies almost everywhere, since
all slopes in a fixed approximation can use the same strict bound.

For later use, whenever \(\min_{\pm}|x_1(\pm t)-x_1(0)|\ge w\) and
\(0<w\le t\), the contribution to (T4) for \(B\) from opposite signs
with \(\max(|X|,|Y|)\ge t\) has modulus at most
\[
 C h^{-2}\exp(-c_2 w^2/h^2).                                  \tag{T5}
\]
Indeed take \(X_0=\max(|X|,|Y|)\), \(Y_0=\min(|X|,|Y|)\).
Physical distance is at least \(w\) and at least \(2Y_0\) by the
Lipschitz condition. The longer real heat kernel is bounded by \(C/h\)
times each of
\[
 e^{-c(w^2+Y_0^2)/h^2},\quad e^{-c(1-\tau)X_0^2},
 \quad (1+X_0)^{-1}.
\]
For the second bound, start at the larger level. During the first
\((1-\tau)/8\) time either the field stays above \(X_0^2/8\), or
the Brownian path moves at least \((1-\tau) X_0/2\). The remaining
kernel is bounded by \(C/h\). For the third bound use the first
quarter of time and the potential lower bound \(X_0^2/2\) on the
outward half-line. The Brownian occupation fraction of this half-line
has density \(1/(\pi\sqrt{s(1-s)})\) by the arcsine law, giving the bound
after integration. Take the geometric mean of the three estimates.
The shorter gap has the integrable free prefactor. The \(X_0\)-integral
converges uniformly after using
\(\int_0^1 u e^{-cu X_0^2}\,du\le C(1+X_0)^{-4}\) with \(u=1-\tau\),
since \(XY(c(X)-c(Y))^2\) in modulus is at most \(4X_0^3 Y_0\).

## 4. Freezing the field

Set \(H=h^{99/100}\), \(J(u)=\exp(-c_0 |u|^{1/3})\), with \(c_0>0\) small.
For the kernels in (T4), the following estimates hold for arbitrary
nonnegative potentials. In the heat case replace \(z\) by one.
For all \(x,y\), \(|I_f^P|\le C z h^{-2} J((x-y)/h)\), in particular
\(z\,O(h^\infty)\) for \(|x-y|>H\).
If two potentials agree on \((x-4H,x+4H)\), their kernels differ
by at most \(z\,O(h^\infty)\) for \(|x-y|\le H\).
If \(|P-p|\le\epsilon\le1\) on this interval, \(p\ge0\), then
\[
 |I_f^P(x,y)-I_f^p(x-y)|
 \le C z e^{-p}\epsilon h^{-2}J((x-y)/h)+z\,O(h^\infty),
 \qquad
 |I_f^p(u)|\le C z e^{-p}h^{-2}J(u/h).                      \tag{T6}
\]
For fixed field \(p\) the last estimate holds for its \(p\) derivative too.

Here are details of the locality estimates. For complex \(s\) with
\(\Re s>0\) one has
\[
 |K_s^P(x,y)|\le {C\over h\sqrt{\Re s}}\,
       \exp\!\left[-{c|x-y|^2\Re s\over h^2 |s|^2}\right].
\]
One proof uses the bounded analytic function \(K_s\) in
\(\Re s>\Re s_0/2=b\), bounded there by \(C/(h\sqrt b)\)
from the real diagonal. On the ray \(s=b+t\), \(t>0\), the bound
has the additional free factor \(\exp[-|x-y|^2/(2h^2(b+t))]\).
Use the shifted quadrant
\(s=b+w\), \(0\le\arg w\le\pi/2\). The harmonic measure at
\(w_0=s_0-b\) of the real interval \([|w_0|,2|w_0|]\) is at least
\(c\,\Re w_0/|w_0|\), by squaring the quadrant and the Poisson kernel
(the boundary limit at angle zero is understood). On that interval the
logarithmic gain is at least \(c|x-y|^2/(h^2|w_0|)\). This gives the
displayed estimate, and reflection covers negative angles.

In the contour we may use the residue at one plus the line \(\Re\xi=3/2\).
For locality alone one may truncate this line at \(|\Im\xi|\le\log^2(1/h)\), paying
\(z O(h^\infty)\) by the absolute diagonal bound. The same estimates
apply at \(\xi=1\). For locality choose a smooth cutoff equal to one on
\(|u-x|\le2H\), zero at \(|u-x|\ge3H\), and derivatives of orders
one and two bounded by \(C H^{-1},C H^{-2}\).
For the difference of the two kernels insert the commutator with this
cutoff by Duhamel. The integrand is supported on the intervening
annulus. Each product has at most one spatial derivative, by integration
by parts. The \(L^2\) norm of such a derivative on a gap \(s\) is at most
\(C h^{-1}(\Re s)^{-1/2}(h\sqrt{\Re s})^{-1/2}\), using the form
bound and half the real time for the point source. The undifferentiated
factor on the annulus has an \(O(h^\infty)\) gain by the preceding
kernel estimate. Both gap powers are integrable. This proves locality,
including when the total gap is a small fraction of \(\xi\).
The two exponents \(-3/4,-1/2\) and the time differential give
at worst a power \(-1/4\) before integration in (T4).

For (T6), replace the field away from the indicated interval by the
constant \(p\), at the cost just proved. Subtract \(p\) everywhere.
The remaining potential has modulus at most \(\epsilon\).
A single Duhamel insertion against the free heat kernel gives a factor
\(C\epsilon |s|\), with harmless powers of \(|\xi|\) from convolution
of the complex Gaussian bounds. Here the shifted lower bound
\(-\epsilon\) costs at most \(e^{3/2}\) by the real time factor.
In the product, restoring \(p\) gives \(e^{-p\Re\xi}\).
Use the entire shifted line here and for the global off-diagonal bound.
With \(R=|x-y|/h\), the real Gaussian gain for each kernel or its
convolution and half the contour decay satisfy
\[
 c R^2/|\xi|^2 +(\pi/2)|\Im\xi|\ \ge\ c' R^{2/3}-C .
\]
The remaining contour decay absorbs the polynomial factors. The
residue at one has Gaussian decay. This gives the stated bound with
\(J\), also after differentiating the constant formula at the cost
of one more factor \(|\xi|\).

With the multiplier convention \(\widehat I(k)=\int I(u)e^{-iku}du\),
\[
 \widehat I_{f_z}^p(0)-\widehat I_{f_z}^p(k)=
 {1\over h\sqrt{2\pi}}\int_0^1\!\int_0^{h^2k^2 v(1-v)/2}
             S(ze^{-p-r})\,dr\,dv .                            \tag{T7}
\]
Indeed the free Gaussian transform gives the Mellin integrand
\(\xi^{1/2}e^{-\xi(p+h^2 k^2 v(1-v)/2)}\), apart from the
prefactor. For \(B\) use \(e^{-p-r}\) instead of \(S\).
For \(p\ge h^{1/50}\), (T7) dominates
\(c z e^{-p}\min(p,1)h^{-1}\min(h^2k^2,1)\) by (T2)'s weight bound.
For \(B\) the factor \(\min(p,1)\) can be omitted.
