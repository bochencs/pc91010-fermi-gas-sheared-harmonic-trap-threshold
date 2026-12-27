# PC91010. The thermal region and the global lower bound

Use TOOLS.md and the gauge and notation \(A,d\) in SMALL.md.
In this part assume
\[
 \Delta_{f_z}(c)\le0,\qquad |c(X_*)|>d(X_*)\quad
                       \text{for some }0\le X_*\le A .       \tag{C1}
\]
We derive a contradiction. Use
\[
 H=h^{.99},\qquad \omega=h^{.08},\qquad
 \ell=h^{.02},\qquad r=h^{.002},\qquad J(v)=e^{-c_0 |v|^{1/3}}
\]
with a fixed small \(c_0\) as in (T6). Constants may change from line
to line. Write \(O_\infty=O(h^\infty)\) and
\(J_h(v)=h^{-2}J(v/h)\). All kernels below are evaluated in thermal
coordinates.

## 1. The first large change of height

Take the first \(L\le4A\) such that on one of the branches a pair
of radii in \([0,L]\) has physical separation at most \(100H\)
and height difference at least \(\omega\). If none exists put \(L=4A\)
and call this the regular case. Otherwise call it the stopping case.
At the first such \(L\) the larger radius of a witnessing pair is \(L\)
and the height difference is exactly \(\omega\). By (T1),
\[
 e^{-L^2/2}\le C h^{2(5/18-.01-.08)}\le h^{.36}
                                      \quad\text{in the stopping case}. \tag{C2}
\]
In particular \(L\to\infty\) in both cases. In the regular case the
bound in (C2) also holds by definition.

Take any \(t\in[L-2/L,L-1/L]\). Let \(b\) agree with \(c\)
through radius \(t\) and be constant beyond \(t\).
The potentials on both sides of the two cut points stay above
\(t^2/2-\omega\) within physical distance \(H\), for both traps.
Applying (T3) gives
\[
 z^{-1}\Delta_{f_z}(c)\ge z^{-1}\Delta_{f_z}(b)+\Delta_B(c)
                   -\Delta_B(b)-C e^{-L^2}-O_\infty .          \tag{C3}
\]
For these shears and all their constant truncations at radii \(u\ge r/10\),
on radii at most \(10A\), a same-branch physical distance \(\le10H\)
at any \(\tau\) implies a height difference \(\le C\omega\).
For the original shear restrict both radii to \([0,L]\).
Indeed if \(\tau\ge1/2\) the final distance is at most \(20H\);
if \(\tau<1/2\) the radial distance is at most \(20H\).
A segment passing a truncation point is split there. Segments passing
the minimum can also be split. In particular at radii at least \(r/10\)
the radial distance to the minimum ensures physical separation greater
than \(10H\) from the other branch. For same-sign radii with one at
least \(r/10\) and physical separation \(\le H\),
\[
   |X-Y|\le C\omega/r.                                        \tag{C4}
\]
These estimates also give the field condition of (T6) near any such
pair for \(b\). For the original field one uses the condition only
at levels separated in height by more than \(C\omega\) from \(L^2/2\).

## 2. Integrating the shear exactly for a frozen kernel

For a function \(q\) on the whole line of Lipschitz constant less
than one, constant at each end (the constants may differ), put
\(g(X+q(X))=q(X)\). For any real even integrable kernel \(K\)
with finite second moment in absolute value,
\[
 \begin{split}
 {\cal T}_K(q)&=\int_0^1(1-\tau)\iint
  (q(X)-q(Y))^2 K(X-Y+\tau(q(X)-q(Y)))\,dX\,dY\,d\tau\\
 &=\tfrac12\iint(g(x)-g(y))^2 K(x-y)\,dx\,dy .
 \end{split}\tag{C5}
\]
For compactly supported \(q\) take a primitive \(F''=K\).
The Taylor differences defining the left side can be split into
the two one-variable Taylor differences and a mixed difference.
The two one-variable pieces together integrate to
\((\int K)\int q^2=(\int K)\int g^2\).
The mixed piece is the negative integral of
\(K(X+s-Y-t)\) over the signed rectangle
\(0<s<q(X),0<t<q(Y)\). Use
\(\int dX\int_0^{q(X)}\psi(X+s)ds=\int g(x)\psi(x)dx\),
by monotone transport, to get \(-\iint K(x-y)g(x)g(y)dxdy\).
One can first take smooth kernels and pass by integration.
For distinct end constants taper the two constant ends to zero
over intervals of length \(N\) at distances \(N\) from the central
piece. For each fixed displacement in physical coordinates the
taper contributions to squared differences tend to zero.
They are bounded by the squared displacement times the uniformly
bounded squared \(L^2\) norm of the derivative, by Cauchy–Schwarz.
On the left change variables separately by \(X+\tau q(X)\)
before this argument. The Jacobian factors are bounded for the
fixed function, uniformly in \(N,\tau\). Dominated convergence
proves (C5).

By (T7), Plancherel and \(1-\cos s\le\min(2,s^2/2)\), for
\(p\ge r^2/4\) one has
\[
 {\cal T}_{I_{f_z}^{p}}(q)
 \ge c z e^{-p}\min(p,1)\,{\cal T}_{J_h}(q).                   \tag{C6}
\]
The taper argument again permits unequal constants. This comparison
uses no upper bound on the derivative of the inverse transport.

## 3. What is needed from the inner window

For \(r\le u\le2r\) let \(b_u\) equal \(b\) through radius \(u\)
and \(b(u)\) afterwards. Translate it by \(-b(u)\) to set the tail
to zero. Write \(V\) for its final potential in this frame, \(W=V-U\)
and \(W_0\) for its Fourier projection to \(|k|\le1/h\).
Soga's window result (#9919, equations (2), (8)–(11) and Appendix)
gives the following coercive bound, with constants depending on the
fixed strict threshold margin:
\[
 \frac{\Delta_{f_z}(b_u)}z\ge c\left[
    h\int W^2+h^{-1}\int (W-W_0)^2+
    h\int \min(U,2u^2)|W_0'|^2+h\int W|W_0'|^2
                  \right].                                    \tag{C7}
\]
For precision, use his oscillator variables, \(R=u/\sqrt h\),
\(D=\int(1+\min(k^2,h^{-1})^2)|\widehat W_{\rm old}|^2\),
\(J_*=\int(\min(U_{\rm old},2R^2)+W_{\rm old})|F'|^2\).
The Appendix gives error \(o(D+J_*)\).
If the left side after his normalization were at most \(o(D+J_*)\),
his first exclusion away from \(z_*\) is unchanged since
\(hR^2=o(1)\) and the positive multiplier controls
\(h^{-1}\int\min(k^2,h^{-1})|\widehat W_{\rm old}|^2\).
Near \(z_*\) his (8) absorbs the added little-oh on the right of (9).
The same compactness and strict contradiction in his §§3–4 then
give a lower bound by a fixed positive multiple of \(D+J_*\).
Rescaling \(h^{7/2}(D+J_*)\) gives (C7) after dropping the low
frequency fourth power. Mollification of the compact shear with
arbitrarily small support enlargement justifies this for the kink,
by convergence in the uniform norm of the potentials at fixed \(h\)
and strict slope bound. One may use the cap \(2u^2\) throughout
by first letting the enlarged cap converge.

Define the positive mass of a set \(E\) of ordered pairs by
\[
 {\cal A}_b(E)=\int_0^1(1-\tau)\iint_E |XY| e^{-X^2/2}
       (b(X)-b(Y))^2 J_h(x_\tau^b(X)-x_\tau^b(Y))\,dX\,dY\,d\tau.
\]
Here \(x_\tau^b=X+\tau b(X)\).
Let \(E_*\) mean the same-sign pairs with both radii at least \(r/4\).
Write \(A_b={\cal A}_b(E_*)\). Besides (C7) we have
\[
 z^{-1}\Delta_{f_z}(b_u)\ge
       c r^2 {\cal A}_b(E_*\cap\{|X|,|Y|\le u\})-O_\infty .     \tag{C8}
\]
We give the localization argument. Work on the positive branch
in the translated frame and put \(q=b_u-b(u)\).
For a left cut \(s\) of radius in \([r/8,r/6]\), extend \(q\)
constantly to its left. The resulting \({\cal T}_{J_h}\) dominates
the integral in (C8) on this branch after the factor \(4r^2\)
is stripped from \(|XY|\). Its physical representative is \(g\)
for \(x\ge x_1^q(s)\), and constant to the left.
Choose the cut uniformly in physical position on the indicated
interval of positions, of length greater than \(H\) by (C4)
or the height difference bound. Average the right hand side of
(C5). Pairs to the right cost at most the unrestricted same-branch
integral with radii \(\ge r/8\). For a pair crossing the cut at
position \(v\), the integral over the argument on the left is bounded
by \(H J_h(y-v)+O_\infty\) for right position \(y\ge v\), by monotonicity
on a length \(H\) and fast decay afterwards. The tail can be integrated
over all \(y\) with the same negligible bound. Averaging \(v\) therefore
costs at most a constant times that same integral. The negative
branch follows by reflection.

On the indicated physical half-interval \(V\ge c r^2\) and
\(W=-x g+g^2/2\). Hence
\[
 r^2|g(x)-g(y)|^2
 \le C\big(|W(x)-W(y)|^2+(x-y)^2(|g(x)|^2+|g(y)|^2)\big),
\]
by differencing this identity since the two signed radii have the
same sign and size at least \(r/8\). Moreover
\(r^2\int |g|^2\le C\int W^2\) on this half-interval, with the right side
integrated over the whole line, by
\(dx\le2dX\) and Soga's identity \(\int W^2=\int X^2 q(X)^2dX\).
For \(W-W_0\) use the total kernel mass \(C/h\).
For \(W_0\) use the second moment \(Ch\) and integrate its derivative
along the interval between the two points. There the capped weight
\(\min(U,2u^2)+W\) is at least \(c r^2\).
Multiplying the resulting bound by \(r^2\) and using (C7)
proves (C8).

## 4. Summing the intervals

We claim, uniformly in the outer cut \(t\),
\[
 z^{-1}\Delta_{f_z}(b)\ge
 c\left[r^2 A_b+h\,\operatorname{av}_{r\le u\le2r}
       \int_{|X|\le u} X^2(b(X)-b(u))^2\,dX\right]-O_\infty . \tag{C9}
\]
Partition the signed radius axis at \(\pm u\), then on each side
in successive intervals of length \(\ell\) in the radius.
Use (T4) on all ordered pairs. The central part has \(|X|,|Y|\le u\).
For the other intervals take only pairs with both points in that
same interval. Average over \(u\) uniform on \([r,2r]\).
In this argument all terms with physical separation exceeding \(H\)
in their own transport cost \(z O_\infty\), or \(O_\infty\) for
positive majorants. Indeed the kernels have the fast tails of
(T6). For \(b\) or \(b_u\)
a nonzero difference requires at least one argument at bounded
radius \(O(A)\), and the shifts relative to the center are \(O(A)\).
For a single interval extended by constants at the ends the two
unbounded sides of a nonzero pair are either separated by the interval
or one point is inside. The tail integrals therefore cost only
polynomial factors. There are \(O(1+A/\ell)\) relevant intervals.

For pairs excluded by the partition, physical separation at most
\(H\) forces the same sign and both radii at least \(r/4\).
The probability a cut lies between them is at most
\(C |X-Y|/\ell\le C\omega/(r\ell)\), since the expected counting
measure of all cuts on each branch has density at most \(C/\ell\).
Hence the missed \(A_b\) mass is at most \(C\omega A_b/(r\ell)+O_\infty\).
The missed signed contribution satisfies the same bound in modulus
after division by \(z\), by (T6).

On each exterior interval \(I\) with midpoint \(m\), keep \(b\)
on \(I\) and extend it by constant values on the two sides.
Call the result \(q_I\). Freeze \(XY\) at \(m^2\) and the kernel
at the constant field \(p=m^2/2\). Within the interval the integrated
error divided by \(z\) is at most
\[
 C(\ell/r+A\ell+\omega)\,{\cal A}_b(I\times I)+O_\infty
\]
by (T6), (C4), and \(m^2\asymp |XY|\). With the extension, the
frozen expression is \(m^2{\cal T}_{I_{f_z}^p}(q_I)/2\).
By (C6) this dominates \(c z r^2 {\cal A}_b(I\times I)\).

We detail the cost of adding pairs from the extension. A pair
spanning both endpoints is negligible, since the physical length
of \(I\) exceeds \(H\) by its height difference at least \(r\ell\)
and the bound in §1. For a pair crossing one endpoint \(v\), one
variable \(X\) is inside. The extended variable moves with unit
speed outside, and its displacement difference from the inside
variable is \(b(X)-b(v)\). Its positive kernel integral is bounded by
\[
 C H J_h(x_\tau^b(X)-x_\tau^b(v))+O_\infty
\]
by monotonicity. After averaging over the cut, the resulting loss
is at most \(C(H/\ell) A_b+O_\infty\) after division by \(z\).
Here \(m^2 e^{-p}\) and \(|Xv|e^{-X^2/2}\) are comparable in the
same interval.

On the central part replace the field in (T4) by the one from
\(b_u\), leaving the arguments fixed. The error is negligible
if the points are farther than \(4H\) from the physical cut
by (T6) and locality. Otherwise both lie on the same side near
the cut and both fields can be frozen at \(X^2/2\).
Thus the error divided by \(z\) is at most
\(C\omega A_b+O_\infty\). Completing this central integral to the
full response of \(b_u\) adds only pairs crossing the cut.
The same extension argument just given bounds their mean loss
by \(C(H/r) A_b+O_\infty\). The factor \(|X Y|\) is comparable
to \(|X u|\) in the relevant length \(H\) of the extension. Apply
half of (C7) with \(\int W^2=\int X^2(b-b(u))^2\) on the inner
interval in the latter expression, and half of (C8).
Finally every error coefficient above is \(o(r^2)\).
This proves (C9).

## 5. Restoring the exterior

Put \(p_L=L^2/2\) and let \(M\) be the true same-sign mass of
(T4) for \(B\) on radii in \([L-3/L,L]\), both arguments there.
For a sufficiently small fixed \(\delta>0\), uniformly over \(t\),
\[
 \Delta_B(c)-\Delta_B(b)\ge
 \delta r^2 M-J_t-C(\delta r^2+\omega) A_b-O_\infty ,
                                                               \tag{C10}
\]
where \(J_t\) is the same-sign part of (T4) for the heat response
of \(b\) crossing the cut. Opposite-sign pairs outside the cut are negligible
by (T5), since the physical radii from the minimum are \(>10H\).
Same-sign pairs outside for the true shear are nonnegative.
The cut shear has zero difference for both radii outside.
Inside the cut the two fields agree. A non-negligible difference
of kernels requires a point within \(4H\) of the cut.
Both fields then lie within \(C\omega\) of \(t^2/2\) throughout
the relevant \(4H\) neighborhoods, by monotonicity and §1.
Indeed the height gap from \(t\) to \(L\) is bounded below by
a fixed positive constant. Real bridges leaving these neighborhoods
give an \(O_\infty\) error. Otherwise the products of the two kernels
differ by at most a factor \(1+C\omega\). The resulting loss is
\(C\omega A_b+O_\infty\) by (T6). The same comparison pays for
reserving \(\delta r^2\) of the inside mass in \(M\), at cost
\(C\delta r^2 A_b+O_\infty\).

For crossing pairs in \(J_t\) the larger radius \(Y>t\) moves with
unit speed. For separation at most \(H\) the heat product is bounded
above by \(C e^{-t^2/2}\) times the free product, up to integrated
\(O_\infty\) by the same bridge argument. For pairs \((X,t)\) in
the original field one has the corresponding lower bound with a
positive constant. In the free product, increasing the larger
physical argument by \(Y-t\) decreases the product by a factor at most
\(\exp[-c(Y-t)^2/h^2]\). As \(b(Y)=b(t)\), integration over \(Y\)
costs \(C h t\) with the linear weight. Also \(X\ge L-3/L\)
in the relevant pairs by (C4). The reflected argument is the same.
Averaging over \(t\) in its interval of width \(1/L\) gives
\[
                 \operatorname{av}_t J_t\le C h L M+O_\infty .
\]
Choose \(\delta\) small, then \(h\) small. Since \(hL=o(r^2)\),
combining (C3), (C9) and (C10) yields
\[
 z^{-1}\Delta_{f_z}(c)\ge c_7
 \left[r^2 M+r^2\operatorname{av}_t A_b+
 h\,\operatorname{av}_{t,u}\int_{|X|\le u} X^2(b(X)-b(u))^2\,dX\right]
            - C e^{-2p_L}-O_\infty .                         \tag{C11}
\]

## 6. Strictness

In the stopping case the witnessing interval of physical length
at most \(100H\) contains a subinterval of physical length at most
\(h\) and height difference at least \(c h^{.09}\), by partitioning
into at most \(101 H/h\) pieces. Its radial length \(d_0\) satisfies
\(d_0\ge c h^{.09}/L\). The entire original witness lies within
\([L-3/L,L]\) by its height difference \(\omega\).
Use radii in the second and fourth eighths of the subinterval.
Their shear difference has modulus at least \(c d_0\). The radial
separation is at least \(d_0/8\) and the final physical separation
is at most \(h\). Restrict
\(1-\tau\in[h/d_0,2h/d_0]\) and \(1/4\le v\le3/4\).
The two physical points then have separation at most \(3h\),
and lie at distance at least \(h/8\) from the two ends of the
transported subinterval. Both bridges stay within that interval
with probability bounded below by a positive constant, by staying
in a tube of radius \(h/16\) about their linear interpolants.
Thus the heat product is at least \(c h^{-2}e^{-p_L}\).
Consequently
\[
 M\ge c (h/d_0)^2 L^2 d_0^4 h^{-2} e^{-p_L}
       \ge c h^{.18}e^{-p_L}.
\]
By (C2) the first term of (C11) alone absorbs \(C e^{-2p_L}\).
It dominates \(O_\infty\) since \(L\le4A\).

In the regular case write \(D=d(A)\). The gauge gives a zero of
\(b\) in \([1,2]\), since \(t>A\).
If some radius in \([r/2,A]\) has \(|b|\ge D/2\), connect it to
that zero by equal radial intervals of lengths between \(D/100\)
and \(D/40\). This is possible by Lipschitz continuity.
Their first and last averages differ by at least \(D/3\).
The consecutive squared differences sum to at least \(c D^3/A\).
Every adjacent pair contributes to \(A_b\), with weight at least
\(c r^2 e^{-A^2/2} h^{-2}\) for \(\tau\le1/2\), since their
separation is at most \(2D\) in physical coordinates.
Thus \(A_b\ge c r^2 e^{-A^2/2}h^{-2}D^5/A\).
Otherwise (C1) supplies a radius below \(r/2\) with
\(|b|>D\). At every \(u\in[r,2r]\), \(|b(u)|<D/2\);
the inner integral in (C11) is at least \(cD^5\)
by Lipschitz continuity, including at radius zero.
In both alternatives the positive terms dominate
\(e^{-2p_L}=e^{-16 A^2}\) and \(O_\infty\), since the stated
lower bounds are fixed powers of \(h\) up to logarithms.
This contradicts (C1) and completes the unrestricted lower bound.
