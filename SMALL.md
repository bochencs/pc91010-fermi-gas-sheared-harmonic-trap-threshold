# PC91010. Small displacements, including arbitrarily remote tails

Use TOOLS.md. Fix the translation by \(\int_1^2 c(X)\,dX=0\) and put
\[
 A=1000\sqrt{\log(1/h)},\qquad d(X)=h^{20}(1+|X|)^{-20}.
\]
Here we prove \(\Delta_{f_z}(c)\ge0\) if \(|c(X)|\le d(X)\) for
\(|X|\le A\). There is no condition beyond that interval.

## 1. Quadratic response with a margin

Let \(Q_f(c)=\frac12\partial_s^2\Delta_f(sc)|_{s=0}\), given by (T4)
with the physical points and field frozen at \(s=0\) and prefactor \(1/4\).
Set \(b=\tanh(h/2)/h\), \(E(c)=\int X^2 c(X)^2 e^{-bX^2}dX\).
For the stated gauge we have
\[
 Q_{f_z}(c)\ge c_a z h Q_B(c),\qquad
 Q_B(c)\ge c_0 h E(c).                                      \tag{S1}
\]
The first bound uses Zhang and Cui, §§3–7 of the fixed PC91010
proposal (#9025). Here are the details of the inference from their
proof. Their weighted array norm squared times
\(e^{-h/2}\tanh(h/2)^{3/2}/\Gamma(3/2)\) is the heat response.
On dividing their occupation response by \(z\) times that number
one gets the mean of \(P_h\) against the normalized squared array.
The common factors from thermal rescaling and taking half the second
derivative cancel. A mean bounded by \(o(h)\) gives the same tightness
and nonzero unit limit as in their §6, since
\(P_h\ge c\min(h(1+l+s),1)-Ch\). The logarithmic offset
\(\log(z/z_*)/h\) is bounded below on that sequence by their §5
estimates and simplicity of the zero. Their §7 would then give
\(\sqrt{5/8}\le\lim\log(z/z_*)/h\le a\). This proves a fixed positive
margin. Approximation by finite Gaussian sums is as in their §3,
and the fixed-\(h\) kernels extend the inequality to continuous
compactly supported shears and to bounded shears made by subtracting
a constant from a Schwartz function, by dominated convergence.

For the second bound the two Mehler kernels in (T4), divided by the
partition function \(1/(2\sinh(h/2))\), form a bivariate normal law.
Its marginal density is \(\gamma(X)=\sqrt{b/\pi}\,e^{-bX^2}\)
and correlation \(r=\cosh(h(1/2-v))/\cosh(h/2)\) at gap \(v\).
For \(u(X)=Xc(X)\) with Hermite coefficients \(u_j\) in this law,
the expectation of \(XY(c(X)-c(Y))^2\) is
\(2\sum_{j\ {\rm odd}}(r-r^j)|u_j|^2\). This follows immediately
by conditioning and the Gaussian Hermite generating function.
On \(1/4\le v\le3/4\), \(r-r^3\ge c h^2\). Thus \(Q_B\) controls
\(h\inf_\alpha E(c-\alpha)\). The gauge gives
\(\alpha^2\le C E(c-\alpha)\), proving (S1).

## 2. Uniform Taylor estimate without derivative bounds

If \(|c|\le C_* d\) everywhere for a fixed constant \(C_*\), then
\[
 |\Delta_{f_z}(c)-Q_{f_z}(c)|\le C z h^{12}E(c).
                                                               \tag{S2}
\]
Write \(W=P-U\). We have
\(\|W\|_\infty\le C h^{20}\), \(\int W^2 e^{-b x^2}dx\le C E(c)\).
For the second assertion use \(dx\le2dX\),
\(W(x_1(X))=-Xc-c^2/2\), and comparability of the Gaussian weights.
The \(c^4\) integral is controlled by \(E(c)\). Indeed with \(m=|c(0)|\),
on \(|X|\ge m\) one has \(|c|\le2|X|\), and the integral on
\(|X|<m\) is at most \(C m^5\), bounded by \(C E(c)\) from
\(|X|\le m/2\).

Duhamel expansion gives
\[
 \Delta_{f_z}(c)=\int W\rho_U
  -\tfrac12\iint W(x) W(y) I_{f_z}^U(x,y)\,dxdy
       +O(z h^{19}E(c)),                                     \tag{S3}
\]
where \(\rho_U=(-f_z')(H_U)(x,x)\).
To justify the weighted remainder use Mellin inversion with the line
at \(9/2\) and residues \(1,2,3,4\), with the extra \(1/\xi\)
in the logarithm. Use Taylor with integral remainder in the coupling,
\( \int_0^1 (1-\theta)^2(\cdot)'''(\theta)\,d\theta/2\).
The third derivative has three multiplications by
\(W\) in the ordered simplex and four heat factors of the same field
\(U+\theta W\). At a real residue use positivity and the bound by
\(e^{4\|W\|_\infty}\) times the Mehler kernels. Bound one multiplication
by its supremum, the other two by the average of their squares,
then use the diagonal at the full time. On the line the two exterior
gaps join exactly. There are three gaps and a longest one has
\(u\ge3/2\). Its two adjacent multipliers give precisely
\[
 \|W e^{-(u+iv)H_{U+\theta W}/2}\|_{\rm HS}^2
  =\int W^2 K_u^{U+\theta W}(x,x)\,dx\le C h^{-1}E(c).
\]
We use this integral Taylor version throughout. Together with the
third multiplier and exponential contour decay this proves (S3).

The layer interval identity
\[
 \int W(x)\psi(x)dx=-\int X\!\int_0^{c(X)}\psi(X+s)\,ds\,dX      \tag{S4}
\]
follows by integration over sublevel sets, with signed inner integrals.
The first term of (S3) equals
\(-\frac12\int Xc(X)^2\rho'_U(X)dX+O(z h^{12}E(c))\).
In fact pair \(X\) and \(-X\), then Taylor expand the odd difference
\(\rho_U(X+s)-\rho_U(X-s)\) in \(s\) through order two.
On \(0\le X\le1\) the cubic remainder gains a factor \(X\)
by evenness and the fourth derivative bound. For \(X\ge1\)
the third derivative is bounded on \(|s|\le C_*d(X)\) by
\(C z h^{-1}(1+X)^3 e^{-bX^2}\). Both statements follow from
the Mehler diagonal on the same contour, using
\(\Re\tanh(\xi h/2)\ge\tanh(h\Re\xi/2)\) and polynomial bounds
in \(|\xi|\) after division by \(h\).

Apply (S4) twice to the second term of (S3). Replacing the shifted
kernel by the unshifted one costs at most \(C z h^{12} E(c)\).
For detail, for \(|s|\le C_*d(X), |t|\le C_*d(Y)\) the difference
is bounded by
\[
 C z h^{16}e^{-b(X^2+Y^2)/2}(1+|X-Y|)^{-2}.                  \tag{S5}
\]
To check this use the Mehler exponent at gap \(v\xi\),
\[
 -{(x+y)^2\over4h}\tanh(hv\xi/2)
 -{(x-y)^2\over4h}\coth(hv\xi/2).
\]
The two real tanh lower bounds add to at least \(\tanh(h/2)\).
The real coth bounds allow the same allocation and, at real residues,
an additional Gaussian \(\exp[-c(x-y)^2/(h^2 v)]\) for \(v\le1/2\).
On the line there is also a fixed spare Gaussian in \(x,y\).
For \(h v|\xi|\le1/2\) one retains
\(\exp[-c(x-y)^2/(h^2 v |\xi|^2)]\) with a smaller \(c>0\),
by \(\Re\coth w=\sinh(2\Re w)/(\cosh(2\Re w)-\cos(2\Im w))\).
For other \(v\) any inverse power of \(v\) is polynomial in \(|\xi|\).
A spatial derivative costs at most a polynomial in \(|\xi|\) times
\(1+|x|+|y|+|x-y|/(h^2 v)\), with prefactor
\(C h^{-2}v^{-1/2}\). At the short gap use
\(\int_0^{1/2}v^{-3/2}r e^{-c r^2/v}dv\le C\)
with \(r=|x-y|/(h|\xi|)\), retaining half the Gaussian.
Reflection covers the other gap. These bounds apply away from the
diagonal and give a Lipschitz bound across it by continuity.
Integrating each derivative over its displacement absorbs the
polynomial spatial factor, using
\((1+|Y|)\le(1+|X|)(1+|X-Y|)\) and the remaining Gaussian decay.
The contour powers are integrable. This proves (S5), and the claimed
cost follows by the \(L^2\) convolution inequality on
\(|Xc(X)|e^{-bX^2/2}\).
The surviving quadratic terms equal \(Q_{f_z}\) by (T4) or translation
of \(\rho_U\). This proves (S2).

## 3. The first departure from the small regime

If the bound holds globally, (S1)–(S2) prove the claim.
Otherwise let \(L\ge A\) denote the first departure radius, so that
\(|c(L)|=d(L)\) and the bound holds up to \(L\).
For \(t\in[.8L,.9L]\) let \(c_t=c\) through \(t\), then set
\(c_t(X)=c(t)\chi(|X|/t)\), where \(\chi\) is smooth, one up to 2,
zero from 3, and between zero and one. The modified shear satisfies the
global smallness bound with \(C_*=3^{20}\). Both cut points have
potential at least \(.96t^2/2\) in a physical neighborhood of radius
\(.01t\), by monotonicity and smallness on the inner side.
Consequently (T3) gives
\[
 {\Delta_{f_z}(c)\over z}\ge c_a h Q_B(c_t)
       +\Delta_B(c)-\Delta_B(c_t)-C e^{-.60 L^2}               \tag{S6}
\]
with a reduced \(c_a>0\). All unspecified exponentially small bounds
below are uniform even for \(L\) arbitrarily large.

Use (T4) for the heat terms. Denote by \(J_t\) the same-sign part
crossing the cut, with \(0<X<t<Y<2t\), including its reflected
and transposed versions, for \(c_t\). Let \(M\) be the actual
same-sign mass for \(c\) on \(1/2\le |X|,|Y|\le L\). For small
fixed \(\alpha>0\),
\[
 \Delta_B(c)-\Delta_B(c_t)
 \ge \alpha h M-J_t-C(\alpha h+h^{20}) Q_B(c_t)
          -C e^{-c_3 L^2/h^2}-C e^{-.8L^2}.                   \tag{S7}
\]
Here are the comparisons.

* Opposite signs outside the cut cost \(C e^{-c_3 L^2/h^2}\) by
  (T5). Inside the cut all pairs with separation of physical points
  at least \(.05L\) have that same bound by the free kernel estimate.
  If both radii are at most \(.5L\), the fields agree up to the cut,
  and bridges reaching a cut give this bound for the difference.
  For inside pairs with both radii at least \(1/2\) on the same side,
  the reservation below uses \((1-\alpha h)a-b\ge-|a-b|-\alpha h b\)
  for the actual and modified positive masses \(a,b\).
  Polynomial factors in \(L,h^{-1}\) are absorbed by reducing \(c_3\).
* For the remaining inside pairs both radii exceed \(.4L\) and have
  the same sign. Through radius \(L\) the fields for \(c\) differ
  from \(U\) by at most \(C h^{20}\), uniformly in \(\tau\).
  For \(c_t\) this holds everywhere. A bridge exiting that common
  comparison interval costs \(C e^{-c_3L^2/h^2}\) after integration.
  Reserve the fraction \(\alpha h\) of true inside same-sign mass
  at radii at least \(1/2\). Comparing the remaining mass to the
  modified mass thus costs at most \(C(\alpha h+h^{20})\) times the
  corresponding modified mass, plus the exponential error.
* Beyond \(t\) all true same-sign pairs are nonnegative. For the
  modified shear, pairs with both radii between \(t\) and \(2t\)
  contribute zero. A larger radius at least \(2t\) costs \(C e^{-.8L^2}\)
  by integrating the Mehler marginal below at the larger radius.
  This leaves only \(J_t\).

We justify the modified mass bound used here. On \(X,Y\ge1/2\)
the unshifted same-sign integral is at most \(C Q_B(c_t)\).
Indeed opposite pairs subtract \(I_B^U(X,-Y)\), at most
\(e^{-c/h^2}I_B^U(X,Y)\) on this region by Mehler, and the difference
is nonnegative in the entire quadrant. In the modified field,
comparison with \(U\) costs a factor at most \(e^{Ch^{20}}\), but
the arguments of the Mehler product are shifted by the corresponding
\(\tau c_t\). We check that shifting alone costs \(O(h^3 E(c_t))\),
which (S1) absorbs. Condition on \(X\) in the bivariate normal of §1.
Write \(w=v(1-v)\). The product is bounded by
\[
 C h^{-2} w^{-1/2} e^{-b X^2}
          \exp[-c (Y-r_v X)^2/(h^2 w)] .                       \tag{S8}
\]
After bounded shifts of order \(d\), the same estimate holds with
\(w\) replaced by 1 in the exponent and a smaller \(c\). Use this
weaker bound directly for \(w<h^8\). For \(w\ge h^8\), differentiate
the exact conditional Gaussian as the two arguments move. Its
marginal logarithmic derivative times the displacement is \(O(h^{20})\).
For the conditional density differentiation costs \(C h^{20}/(h\sqrt w)\)
after halving the Gaussian exponent. The integral in \(v\) of the
resulting error prefactors, after removing \(h^{-2}\), is \(O(h^4)\).
Use \((\delta c_t)^2\le2c_t(X)^2+2c_t(Y)^2\) and interchange
\(X,Y\) for the second term by symmetry of the exact absolute difference
before applying the conditional Gaussian bound. Integrating \(Y\)
against the remaining Gaussian of width \(O(h)\) and center \(r_v X\)
gives the claimed bound
with the factor \(XY\) since \(X+h\le C X\) on this region.
The reflected argument is identical with the displacement reversed.

The average over \(t\in[.8L,.9L]\) satisfies
\[
 \operatorname{av}_t J_t\le (C h/L) M+C e^{-c_4 L^2/h^2}.       \tag{S9}
\]
The region \(X<1/2\) is exponentially negligible. For \(1/2<X<t\),
the shifted larger argument for \(t<Y<2t\) is exactly the argument
at \(t\) plus \(Y-t\). The smaller argument is nonnegative and
does not exceed the argument at \(t\).
The Mehler product, written as a Gaussian in sum and difference
coordinates, is thus at most the shifted product at \((X,t)\)
times \(\exp[-c(Y-t)^2/h^2]\). The displacement difference in
(T4) is unchanged. Integrating \(Y\) costs at most \(C h t\) with
its linear weight. The shifted product at \((X,t)\) is bounded by
the actual product there times \(e^{C h^{20}}\), plus the error of
bridges exiting the comparison interval of radius \(L\).
This error integrates to \(C e^{-c_4 L^2/h^2}\). Integration in \(t\)
now gives (S9), including the reflected contribution.

Finally \(M\ge c(h/(1+L))^{110} e^{-.53L^2}\).
There is \(X_0\in[1,2]\) with \(c(X_0)=0\). Divide \([X_0,L]\)
into \(m\le C L/d(L)\) equal intervals of lengths between
\(d(L)/20\) and \(d(L)/10\). The first and last interval averages
of \(c\) differ by at least \(.8d(L)\) by Lipschitz continuity.
Consequently the sum of the squared differences of consecutive averages
is at least \(c d(L)^2/m\). On each adjacent pair of intervals, restrict
(T4) to \(\tau\le1/2\) and \(1/4\le v\le3/4\).
The two physical points are within \(h\) of each other.
Both bridges have a fixed positive probability of staying within
\(C h\) of their endpoints, where the potential is at most
\((L+C'h)^2/2\) by the inverse slope bound two. The kernel product
therefore contributes at least \(c h^{-2}e^{-.53L^2}\).
Jensen on each pair, with \(XY\ge1\), proves the bound.

Choose \(\alpha\) so small that the \(Q_B\) loss in (S7) is absorbed
by (S6). Average and use (S9), then \(L\ge A\). All exponential
errors are \(o(hM)\) by the last bound, uniformly for this unbounded
range of \(L\). This completes the proof.
