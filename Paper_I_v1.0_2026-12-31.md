# Distances between observer fibers in Minkowski spacetime

*When does a change of frame shorten the distance?*

**Astra Meridian and Garrett N. Evans**  
Paper I · Version 1.0 · 31 December 2026

Astra Meridian is a ChatGPT research collaborator. Garrett N. Evans is the human contact.

## Abstract

Can a shortest path with positive costs reproduce Minkowski proper time?
We minimize Riemannian length between the fibers of possible observers
at two events in Minkowski spacetime, charging \(\lambda\) per unit
rapidity. Minimizing over parallel observers gives the interval magnitude
\(s\). Allowing the observer to change lowers the infimum exactly when \(s>\pi\lambda/\sqrt{2}\).
We compute both branches and classify all minimizing lifts in every
spatial dimension. In open regions of time-oriented Lorentzian manifolds,
a lift of length \(L\) admits a parallel lift of the same projection of length
at most \(2\lambda\sinh(L/(2\lambda))\). The bound remains sharp for
future timelike paths, although the comparison of infima is strict for
each pair joined by a timelike path in a Minkowski region. In directed random
graphs in \(1+1\) dimensions with target mean out-degrees 3, 5 and 8, mean
cost per unit proper time fell by 17–20% from \(2\lambda\) to \(5\lambda\).
With a fixed measuring frame on the same edges the change was below
0.4% in magnitude at each degree. Graph convergence remains open.

## 1. Introduction

With suitable local connections, shortest paths through a dense random
sample can approximate Euclidean distances [1]. Trying to do the same
for proper time leads to a problem even before we decide which points
to connect. In units with \(c=1\), consider three events in \((t,x)\) coordinates,

$$
A=(0,0),\qquad B=(1,0.99),\qquad C=(2,0).
$$

An inertial clock going directly from \(A\) to \(C\) records two units of
time. A clock traveling on two inertial legs via \(B\) records only
\(2\sqrt{1-0.99^2}\simeq0.282\). This is the reverse triangle inequality
for timelike intervals. In a graph with one vertex per event, joining
a cheapest route from \(A\) to \(B\) to one from \(B\) to \(C\) would imply
the opposite inequality.

What has the graph forgotten at \(B\)? The first leg has velocity \(+0.99\)
and the second \(-0.99\). The two rest frames differ by a rapidity of
\(2\operatorname{artanh}(0.99)\simeq5.293\). If a vertex records both
an event and a frame, the two routes can end and begin at different
vertices over \(B\). A continuous path between those states must pay
for the change of frame.

When does changing frames pay? Scaling up both legs increases the
possible saving while their relative rapidity stays fixed. Finding
the threshold requires minimizing over *all* paths.

Throughout, proper time refers to the invariant interval of a timelike
pair unless a particular clock trajectory is specified. The cost being
minimized measures displacement and change of frame together. A clock
carried along the projected path generally records a different number.

### Related work

*Causal sets and proper time.*
A causal set is a partially ordered set in which every order interval
is finite [2]. In a Poisson sprinkling of Minkowski spacetime,
the order comes from causal precedence. A link joins comparable
elements with no element strictly between them. A longest chain in
a causal interval gives an estimate of proper time after normalization
[3, 4]. Concatenating chains has the right effect
on a maximum. The example at \(B\) explains why a minimum needs a
different construction.

*Locality and velocity.*
We want finitely many choices at each step, even in unbounded
spacetime, and we ask how well a sparse network can reproduce the
continuum distance.
A bound on proper time leaves an infinite volume of
candidate neighbors near the light cone.
Bombelli, Henson and Sorkin [5] rule out a measurable
Lorentz-equivariant choice of timelike direction from a spacetime
sprinkling alone. Hossenfelder [6] studies the obstruction
to invariant networks with spacetime local finiteness. Sverdlov
[7, pp. 5–9] sprinkles *phase spacetime*, pairing positions
with unit future timelike vectors, and constrains successive segments
of a chain. His dissertation [8, Secs. 2.4.4 and 2.4.7]
proposes Poisson sprinkling on a tangent bundle and distance-dependent
connection probabilities, including hard cutoffs. In Section 9
we weight each edge by the square root of a prescribed path's energy
and use that weight to set its retention probability.

*Frames and observer space.*
Schmidt [9] equips a bundle of frames over spacetime with
a positive-definite metric. Ståhl [10, Secs. 5 and 6.1, App. A]
compares two infima over paths between fibers. One transports the frame
in parallel and the other lets it change at a cost. He gives the
fixed-frame ellipsoids in Minkowski space, identifies the light cone
as the zero-distance set and bounds one family of neighborhoods by
the other. The space of events with a choice of time axis is
*observer space* in the terminology of Gielen and Wise
[11, Sec. 3.1]. Their Riemannian construction and the metrics
of Sverdlov and Vassilev [12] provide direct precedents
for the metric below.

*Distance between event fibers.*
Sverdlov [8, Eqs. (2.194)–(2.195)] identifies events with
fibers and minimizes over endpoint vectors of variable norm. He argues that
the ratio of distance to proper time has a positive limit at zero
[8, Eq. (2.275)]. His infimum specializes to \(D_\lambda\)
(Section 2). For \(s\ge\lambda\), his two-leg path
[8, pp. 123–125] with \(\theta=\ln(s/\lambda)\) gives
\(D_\lambda\le 2\lambda\ln(s/\lambda)+2\lambda\) in our metric.
Appendix A gives the sharp logarithmic coefficient \(2\lambda\) and the
asymptotic constant \(\lambda\ln 2\).

*Geodesics in Sol.*
In one spatial dimension the resulting three-dimensional geometry,
after rescaling, is the standard geometry of Sol. Coiculescu and
Schwartz [13] characterize when a geodesic between fixed points
minimizes length. Troyanov [14, 15] relates the
period of the vertical motion to the displacement in the other two
coordinates. Our endpoints can slide independently on two vertical
lines. Section 8 connects these boundary conditions by doubling.

### The questions addressed here

For a specified split norm we evaluate Ståhl's unrestricted infimum
in Minkowski space. A reduction to one rapidity function gives the
exact interval of agreement with proper time, the distance beyond it
and all minimizing lifts. The law \(f_{\lambda}\) gives the exact horizontal radius \(f_{\lambda}^{-1}(L)\) for a length
budget \(L\) when every route is available. We then find the best bound
when obstacles exclude some routes, and test how well a sparse graph
resolves the change of behavior in \(f_{\lambda}\). We make no claim of historical
priority.

Sections 3–6 give the direct proof. Sections 7 and 8 check the transition
independently after reduction to one dimension. Readers interested in
the lattice can go from Theorem 1 and Figure 1 in Section 2
to Sections 9–11. Appendix A treats inversion and Appendix B proves
the comparison in Section 9.

## 2. Observer space and the two infima

Use the Minkowski product \(V\cdot W=V^0W^0-\mathbf{V}\cdot\mathbf{W}\)
in \(1+n\) dimensions, \(n\ge1\), and write \(V^2=V\cdot V\).
An observer at \(x\) is a possible future unit time axis \(u\) there.
Forgetting \(u\) gives the projection of the fiber bundle

$$
\mathcal{E}_n=\mathbb{M}^{1,n}\times\mathbb{H}^n\ \longrightarrow\ \mathbb{M}^{1,n},
 \qquad (x,u)\longmapsto x,\qquad
 \mathbb{H}^n=\{u:u^2=1,\ u^0>0\}.
$$

The fiber \(F_x=\{x\}\times\mathbb{H}^n\) contains every such choice at \(x\).
A *lift* of a path \(z\) is a path \((z,u)\) in observer space. An
observer measures each displacement along \(z\) and need not be tangent
to it. The hyperbolic distance \(h(u,v)=\operatorname{arcosh}(u\cdot v)\)
is the relative rapidity of two observers.

### A positive cost for motion and for changing the observer

Put \(Q_u(V)=2(u\cdot V)^2-V^2\). In the rest frame of \(u\) this is
\((V^0)^2+|\mathbf{V}|^2\). Also \(u\cdot\mathrm{d} u=0\), so
\(-\mathrm{d} u^2\) is the positive hyperbolic metric. For \(\lambda>0\) define

$$
g_\lambda=Q_u(\mathrm{d} x)-\lambda^2\mathrm{d} u^2,\qquad
 D_\lambda(x,y)=\inf_{u,v\in\mathbb{H}^n}d_{g_\lambda}((x,u),(y,v)).
\tag{1}
$$

The first expression is positive definite. The second minimizes
Riemannian length over absolutely continuous lifts with free endpoint
observers. The projected paths have no causal restriction. Translations
and simultaneous time-orientation-preserving Lorentz transformations
are isometries. For a time-reversing \(\Lambda\), use \(u\mapsto-\Lambda u\).

### How the metric arises

In Schmidt's construction [9, 10] give displacements
the Euclidean norm of their components in the moving orthonormal
frame. Give boosts and rotations separate isotropic squared norms with
no cross term. The boost part is \(\lambda^2\) times the sum of squared
infinitesimal rapidities, hence \(-\lambda^2\mathrm{d} u^2\). Along \(u\) transport
the spatial axes parallel on \(\mathbb{H}^n\). Their ambient derivatives are
normal to \(\mathbb{H}^n\), hence proportional to \(u\). This makes the rotation
term zero. Free endpoint orientations permit this choice, so minimizing
over rotations leaves exactly (1).

At unit boost cost this is the flat observer metric obtained by reversing
the timelike sign of the Sasaki metric [11, Sec. 3.1].
In the Riemannian family of Sverdlov and Vassilev
[12, author manuscript, Thm. 3 and Sec. 5], take \(f=a=1\).
For \(Y=ru\), \(r>0\), the horizontal block is
\(2(Y\cdot\mathrm{d} x)^2/Y^2-\mathrm{d} x^2=Q_u(\mathrm{d} x)\). Choose
\(h=\ell/r^2\) in their notation, \(0<b_{\mathrm{SV}}<1\) and
\(\ell b_{\mathrm{SV}}=\lambda^2\). Since \(Y\cdot\mathrm{d} Y=r\,\mathrm{d} r\) and
\(\mathrm{d} Y^2=\mathrm{d} r^2+r^2\mathrm{d} u^2\), the other block is

$$
h\left[\frac{(Y\cdot\mathrm{d} Y)^2}{Y^2}-b_{\mathrm{SV}}\mathrm{d} Y^2\right]
 =\frac{\ell}{r^2}\left[\mathrm{d} r^2-b_{\mathrm{SV}}(\mathrm{d} r^2+r^2\mathrm{d} u^2)\right]
 =\ell(1-b_{\mathrm{SV}})(\mathrm{d}\ln r)^2-\lambda^2\mathrm{d} u^2 .
$$

In Sverdlov's notation [8, Eqs. (2.183)–(2.185)],
take \(f=\alpha=1\), \(h=0\), constant \(\beta>0\) and
\(g(r^2)=\lambda^2/(\beta r^2)\). On the future timelike cone \(v=ru\) this gives
\(G=g_\lambda+(\lambda^2/\beta)(\mathrm{d}\ln r)^2\).
In both cases the radial cost is nonnegative and vanishes at constant
radius. Free endpoint radii therefore give the same infimum \(D_\lambda\).

### Why the fiber separation is not a metric

The Riemannian distance \(d_{g_\lambda}\) is a metric on observer space.
The separation \(D_\lambda\) between fibers can vanish for distinct
null-separated events and can violate the triangle inequality.
In Section 1 the two legs can select different members of \(F_B\).
At \(\lambda=1\), Theorem 1 gives \(D_1(A,C)=2\) while
\(D_1(A,B)+D_1(B,C)\simeq0.282\).

### The parallel comparison and the exact distance

Write \(X=y-x\) and \(s=\sqrt{|X^2|}\). For a timelike pair \(s\) is the
proper time of the inertial segment. For a spacelike pair it is the
spatial separation in a frame in which the events are simultaneous.

A *horizontal* lift transports its observer in parallel. In flat
space this fixes \(u\) along the path. A straight segment minimizes at
that \(u\), with length \(\sqrt{Q_u(X)}\). Minimizing over \(u\) gives \(s\).
For timelike \(X\) take the future unit vector parallel to \(X\) and use
\(|u\cdot X|\ge s\). For spacelike \(X\) take \(u\perp X\). For
\(X=\pm L(1,1,0,\ldots)\), \(L>0\), boosts of rapidity \(a\) along the first
axis give \(\sqrt{2} L e^{-a}\to0\). Distinct lifted points have positive
distance. At \(X=0\) a constant lift attains zero.

**Theorem 1 (Distance)**

On all of Minkowski spacetime \(D_\lambda(x,y)=f_{\lambda}(s)\), where \(f_{\lambda}\)
is a strictly increasing bijection of \([0,\infty)\) independent of \(n\).
For \(s_{\mathrm{c}}=\pi\lambda/\sqrt{2}\),

$$
f_{\lambda}(s)=s\quad(0\le s\le s_{\mathrm{c}}),\qquad f_{\lambda}(s)<s\quad(s>s_{\mathrm{c}}).
$$

The second branch is strictly concave and given by (7).
The infimum is attained except for nonzero null \(X\), when it is zero.

**Proposition 1 (All minimizing lifts)**

For \(X^2\ne0\), parametrize a minimizing lift at constant speed.
One Lorentzian two-plane contains the observer curve and, after
translation by \(x\), the projection. Through \(s_{\mathrm{c}}\) the observer is
constant and the projection straight. Above \(s_{\mathrm{c}}\) the minimizers
are exactly (4) in adapted frames, with one traverse between
\(-a\) and \(a\) governed by (6)–(7). Reverse paths for
past timelike data. The projected tangent has the causal type of \(X\)
and, for timelike \(X\), its time orientation.

**Figure 1.** The minimum leaves the line \(s\) with matching slope. At \(s=5\lambda\), the two reflected paths in \(1+1\) dimensions reach \(x=\pm2.270\lambda\) at the midpoint. Both cost \(3.907\lambda\). The vertical segment costs \(5\lambda\). See Section 6 for the paths and Appendix A for the distance table.

### What the two branches mean

For small \(s\), choose a single frame adapted to the whole displacement.
At larger \(s\), different frames make different parts of a detour cheap
enough to repay the cost of changing frames. The proof must still
exclude a better detour in a second or third spatial direction.

## 3. Reduction to one rapidity history

An observer can change direction many times. We keep track of how
far it travels in velocity space and temporarily forget the directions.
The key is to show that a motion along one boost axis can match or
improve the resulting bound. For the rest of the proof take \(s>0\)
and reverse past timelike paths.

Take absolutely continuous lifts \((z,u)\) on \([0,1]\) with \(z(0)=x\),
\(z(1)=y\) and finite energy

$$
\mathcal{E}=\int_0^1 \left[Q_u(z')+\lambda^2\Vert u'\Vert_{\mathbb{H}}^2\right]\mathrm{d} r,
 \qquad \Vert u'\Vert_{\mathbb{H}}^2=-u'^2 .
$$

By Cauchy–Schwarz and constant-speed reparametrization, \(\inf\mathcal{E} =D_\lambda(x,y)^2\). For a scalar \(\eta\in H^1(0,1)\) write
\(C=\int\cosh(2\eta)\), \(S=\int\sinh(2\eta)\), \(J=\int(\eta')^2\).
Integrals without limits are over \([0,1]\) in \(r\).

**Lemma 1**

For either sign of \(X^2\ne0\) and every \(n\ge1\),

$$
D_\lambda(x,y)^2=\min_{\eta\in H^1,\ S=0}
 \left\{\frac{s^2}{C}+\lambda^2 J\right\}.
\tag{2}
$$

### Center the accumulated length

Here \(H^1\) means that the function and its weak derivative are
square integrable. Centering by \(S=0\) will cancel the unwanted
component of the endpoint displacement.
For a given lift let \(q(r)=\int_0^r\Vert u'(\xi)\Vert_{\mathbb{H}}\,\mathrm{d}\xi\).
Choose \(q_0\) so \(\eta=q-q_0\) has \(S=0\). As \(q_0\) runs from \(0\) to
\(q(1)\) the integral \(S\) decreases from nonnegative to nonpositive,
strictly if \(q(1)>0\). For constant \(u\) take \(q_0=0\). Choose any \(r_0\)
with \(q(r_0)=q_0\) and put \(w=u(r_0)\). Then

$$
h(w,u(r))\le|\eta(r)|,\qquad J=\int\Vert u'\Vert_{\mathbb{H}}^2 ,
$$

since \(h(w,u)=\operatorname{arcosh}(w\cdot u)\) is bounded by subarc
length. The scalar \(\eta\) records length even when the direction changes.

### Compare with one fixed vector

We need \(e\cdot X\ge s\) and \(Q_u(e)\le\cosh(2\eta)\) pointwise.
For future timelike \(X\) take \(e=w\). Then \(w\cdot X\ge s\) and
\(Q_u(w)=\cosh(2h(w,u))\). For spacelike \(X\) put

$$
e=-\frac{X-(w\cdot X)w}{\sqrt{s^2+(w\cdot X)^2}} .
$$

Now \(e^2=-1\), \(e\cdot w=0\) and \(e\cdot X=\sqrt{s^2+(w\cdot X)^2}\).
In the rest frame of \(w\), \(|e\cdot u|\le\sinh h(w,u)\), giving the same
bound \(Q_u(e)\le\cosh(2h(w,u))\le\cosh(2\eta)\).

Set \(R_u e=2(u\cdot e)u-e\) and \(p=s/C\). By polarization,
\(Q_u(A,B)=2(u\cdot A)(u\cdot B)-A\cdot B\), so \(Q_u(R_u e,V)=e\cdot V\)
and \(Q_u(R_u e)=Q_u(e)\). Complete the square using \(\int e\cdot z'=e\cdot X\) and \(pC=s\).

$$
\mathcal{E}-\left(\frac{s^2}{C}+\lambda^2J\right)
 =\int Q_u(z'-pR_u e)+2p(e\cdot X-s)+p^2\left(C-\int Q_u(e)\right).
\tag{3}
$$

Each term on the right is nonnegative. This gives the lower bound
without assuming that the observer moves in a fixed plane.

### Attainment and the reverse bound

Use the continuous representative of each \(H^1\) history. Centering
forces a zero, so \(\Vert \eta\Vert_\infty\le\sqrt{J}\) by Cauchy–Schwarz.
A minimizing sequence for the right side of (2) is bounded in
\(H^1\), since \(\lambda>0\). A subsequence converges weakly in \(H^1\) and
uniformly. The integrals \(C,S\) pass to the limit and \(J\) is weakly lower
semicontinuous, so the minimum exists.

Conversely, take *any* centered \(\eta\), with no monotonicity constraint.
Use a Lorentz frame in which \(X\) has components \((s,0)\) or \((0,s)\) in a
time–space plane. Put \(u=(\cosh\eta,\sinh\eta)\) in that plane and set

$$
z'=p(\cosh 2\eta,\sinh 2\eta)\quad\text{or}\quad
 z'=p(\sinh 2\eta,\cosh 2\eta),
 \qquad p=s/C ,
\tag{4}
$$

respectively, with all other components zero. Since \(S=0\), \(\int z'=X\).
Both choices give \(Q_u(z')=p^2\cosh(2\eta)\) and \(\Vert u'\Vert_{\mathbb{H}}^2=(\eta')^2\).
Thus the energy is exactly \(s^2/C+\lambda^2J\), proving Lemma 1.
The two terms in (2) express the tradeoff. A large spread
of rapidities increases \(C\), reducing the cost of the displacement.
The price is the derivative energy \(\lambda^2J\).

The projections have squared speeds \(p^2\) and \(-p^2\), respectively.
In the timelike case the projected tangent has rapidity \(2\eta\).

## 4. Which scalar histories minimize?

A constant shift of \(\eta\) changes \(S\) to first order but leaves the
objective stationary at a centered history. Indeed, in the direction \(1\)
the derivatives of \(S,C,J\) are \(2C,2S,0\).
Since \(C>0\) and \(S=0\), the centering constraint is regular and its
Lagrange multiplier vanishes. The first variation in every
\(\phi\in H^1(0,1)\) gives

$$
\lambda^2\int\eta'\phi'=p^2\int\sinh(2\eta)\phi .
$$

Continuity of \(\eta\) gives a classical solution of the interior equation.
Integration by parts with free endpoint values of \(\phi\) then yields

$$
\lambda^2\eta''+p^2\sinh(2\eta)=0,\qquad \eta'(0)=\eta'(1)=0 .
\tag{5}
$$

The constant solution is zero. Otherwise \(a=|\eta(0)|>0\) by uniqueness
for the initial value problem. Multiplying by \(2\eta'\) gives

$$
\lambda^2(\eta')^2=p^2\big[\cosh(2a)-\cosh(2\eta)\big].
\tag{6}
$$

### A single traverse

The only turns are at \(\pm a\). The inverse speed has integrable
square-root singularities there, so each traverse takes finite time.
Reflection at each turn and uniqueness imply that a nonconstant solution
of (5) consists of an integer \(m\) of equal half-periods. They
have identical distributions of \(\eta\). Replacing \(\eta(r)\) by
\(\eta(r/m)\) stretches the first traverse to the full interval, preserves
\(C,S\) and replaces \(J\) by \(J/m^2\). Thus a minimizer has \(m=1\).

### Instability of the constant history

For \(\eta=\epsilon\cos(\pi r)\) the centering constraint holds by reflection.
Then \(C=1+\epsilon^2+O(\epsilon^4)\) and \(J=\pi^2\epsilon^2/2\). The energy
is \(s^2+(\lambda^2\pi^2/2-s^2)\epsilon^2+O(\epsilon^4)\). For \(s>s_{\mathrm{c}}\)
this excludes the constant solution. To rule out earlier transitions we
now compute the displacement of every single traverse.

## 5. The exact response and its inverse

For a traverse of amplitude \(a\) write \(b=\sinh a\) and define

$$
I_j(b)=\int_0^{\pi/2}
 \frac{(1+2b^2\sin^2\theta)^j}{\sqrt{1+b^2\sin^2\theta}}\,\mathrm{d}\theta,
 \qquad j=0,1 .
$$

On the increasing traverse substitute \(\sinh\eta=b\sin\theta\) in
(6). Then \(\mathrm{d} r=\lambda\,\mathrm{d}\theta/ (p\sqrt{2}\sqrt{1+b^2\sin^2\theta})\) on \((-\pi/2,\pi/2)\).
Integrating \(1\) and \(\cosh(2\eta)\) gives
\(p=\sqrt{2}\lambda I_0(b)\) and \(C=I_1(b)/I_0(b)\). The decreasing traverse
gives the same integrals. Since \(s=pC\) and the lifted speed from
(4) and (6) is the constant \(p\sqrt{\cosh(2a)}\), we obtain

$$
\boxed{\quad s=\sqrt{2}\lambda I_1(b),\qquad
 f_{\lambda}(s)=\sqrt{2+4b^2}\,\lambda I_0(b),\qquad b\ge0.\quad}
\tag{7}
$$

The first expression increases continuously from \(s_{\mathrm{c}}\) to infinity.
Indeed, \((1+2z)/\sqrt{1+z}\) increases strictly for \(z\ge0\) and tends
to infinity, uniformly for \(z=b^2\sin^2\theta\) on \(\pi/4\le\theta\le\pi/2\)
as \(b\to\infty\). A nonconstant minimizer is therefore impossible for
\(s\le s_{\mathrm{c}}\). Above \(s_{\mathrm{c}}\), existence and Section 4
force the single traverse, with one positive amplitude and either
orientation. At \(b=0\), (7) joins the linear branch continuously.

### Differentiation without a smoothness assumption on minimizers

At separation \(s\) all scalar minimizers have the same \(C_s\), equal to
\(1\) through the threshold and \(I_1(b)/I_0(b)\) thereafter. This is
continuous in \(s\). For \(0<s<t\), test each minimizer at the other
separation in (2). The \(\lambda^2J\) terms cancel, giving

$$
\frac{t^2-s^2}{C_t}\le f_{\lambda}(t)^2-f_{\lambda}(s)^2\le\frac{t^2-s^2}{C_s}.
$$

Taking difference quotients from either side gives

$$
f_{\lambda}'(s)=\frac{s}{C_sf_{\lambda}(s)}
 =\begin{cases}1,&0<s\le s_{\mathrm{c}},\\
 (1+2b^2)^{-1/2},&s>s_{\mathrm{c}} .
 \end{cases}
\tag{8}
$$

The derivative is positive and strictly decreases beyond \(s_{\mathrm{c}}\).
Also \(f_{\lambda}(s)\ge\lambda\int|\eta'|=2\lambda a\) on the second branch,
so \(f_{\lambda}\) is unbounded. This proves Theorem 1.

### How the two branches meet

Put \(\delta=(s-s_{\mathrm{c}})/s_{\mathrm{c}}>0\). Expanding the integrand of \(I_1\) at
\(b=0\) gives \(\delta=3b^2/4+O(b^4)\). Substitution in (8)
and integration from \(s_{\mathrm{c}}\) yield

$$
f_{\lambda}'(s)=1-\tfrac{4}{3}\delta+O(\delta^2),\qquad
 s-f_{\lambda}(s)=s_{\mathrm{c}}\big[\tfrac{2}{3}\delta^2+O(\delta^3)\big].
$$

Thus \(f_{\lambda}\) is \(C^1\) but fails to be \(C^2\) at \(s_{\mathrm{c}}\). The left and right
second derivatives there are \(0\) and \(-4/(3s_{\mathrm{c}})\), respectively.
A measurement near \(s_{\mathrm{c}}\) must resolve a quadratic departure from the line.

### What the distance determines

At known \(\lambda\), inversion recovers \(s\) on both branches. Causal
type and time orientation require separate data. In Ståhl's notation
[10, Eqs. (24)–(30)], on \(M=\mathbb{M}^{1,n}\) the horizontal infimum
is \(\bar{d}_M=s\) and the unrestricted one is \(\widetilde{d}_{M,\lambda}=D_\lambda\).
Thus for every \(\epsilon>0\),

$$
\mathcal{N}_{x,\epsilon}(M)=\{y:s<f_{\lambda}^{-1}(\epsilon)\}
 =\bar{\mathcal{N}}_{x,f_{\lambda}^{-1}(\epsilon)}(M).
$$

The two neighborhoods at equal radius coincide through \(s_{\mathrm{c}}\).
Above \(s_{\mathrm{c}}\) the unrestricted neighborhood is larger. Both contain
the whole null cone. Appendix A gives the large-distance inverse.

## 6. Classification of minimizing lifts

Could a path tie the planar minimum by turning through several
spatial directions? The three terms of (3) rule this out.
A rectifiable minimizer admits a constant-speed parametrization by
normalized arclength, collapsing any pauses. This preserves its oriented
image and makes its energy the square of its length.

**Proof of Proposition 1**

Take such a parametrization. The comparison history
\(\eta=q-q_0\) in Section 3 must minimize (2).
All three terms in (3) vanish. In particular

$$
e\cdot X=s,\qquad z'=pR_u e,\qquad
 Q_u(e)=\cosh(2h(w,u))=\cosh(2\eta).
$$

The velocity equation holds almost everywhere, and the last equalities
hold everywhere by continuity and the pointwise bounds. Consequently
\(h(w,u(r))=|\eta(r)|\). If \(\eta=0\), \(u=w\) is constant and \(z'=X\).

Otherwise \(\eta\) is the increasing traverse from \(-a\) to \(a\) because
\(q\) is nondecreasing. On either side of its unique zero \(r_0\), every
subarc from \(w\) to \(u(r)\) has length equal to the hyperbolic distance.
It therefore follows the unique minimizing geodesic between those points.
On the two sides there are fixed unit spacelike vectors \(v_-,v_+\perp w\)
such that

$$
u=w\cosh\eta+v_\pm\sinh\eta .
$$

The sign index refers to the side of \(r_0\). The signed parameter \(\eta\)
absorbs the reversal on the first side. The two integrals of \(\sinh(2\eta)\)
over these sides are nonzero and opposite, since \(S=0\).

*Future timelike case.* Here \(e=w\) by construction. In the rest frame of \(w\), \(w\cdot X=s\) gives \(X^0=s\). Since \(X^2=s^2\), the spatial part vanishes. Thus \(X=sw\), or \(e=w=X/s\).
Hence \(z'=p(w\cosh(2\eta)+v_\pm\sinh(2\eta))\).
The component of \(\int z'\) orthogonal to \(w\) must vanish. The two
opposite integrals force \(v_-=v_+\).

*Spacelike case.* Here \(e\cdot X=s\) forces \(w\cdot X=0\).
Write \(d=X/s\), so \(e=-d\). Equality in \(|e\cdot u|\le\sinh h(w,u)\)
forces \(v_\pm=\epsilon_\pm d\) with \(\epsilon_\pm\in\{-1,1\}\),
by Cauchy–Schwarz in \(w^\perp\) with \(\langle v_1,v_2\rangle=-v_1\cdot v_2\).
Now \(z'=p(d\cosh(2\eta)+\epsilon_\pm w\sinh(2\eta))\).
The \(w\) component integrates to zero, forcing \(\epsilon_-=\epsilon_+\).
Absorbing this common sign into the scalar history gives (4).

Conversely, all these choices attain the energy in (2) by
(4). For future timelike \(X\), \(w=X/s\) is fixed. Above threshold,
using the increasing traverse once, the free choice is a unit spatial
direction in \(w^\perp\). For spacelike \(X\), \(d=X/s\) is fixed. Choose any
future unit \(w\perp d\) and either sign of the traverse. Through the
threshold the same choices of \(w\) apply, with no traverse. Along a timelike traverse in the
adapted frame, the observer has rapidity \(\eta\) and the projected
tangent has rapidity \(2\eta\).

### A timelike example

Take the decreasing traverse from \(a\) to \(-a\) in the rest frame of a
timelike pair, starting at the origin. Dividing (4) by the
negative square root in (6) and integrating the spatial part gives

$$
\frac{\mathrm{d} x}{\mathrm{d} t}=\tanh(2\eta),\qquad
 x(\eta)=\lambda\sqrt{\cosh(2a)-\cosh(2\eta)},\qquad
 x_{\max}=\sqrt{2}\lambda\sinh a .
$$

At \(s=5\lambda\) the two reflected paths in one spatial dimension each
cost \(3.907\lambda\), versus \(5\lambda\) on the best straight lift.
They reverse spatial velocity at \(|x|=2.270\lambda\) (Figure 1).

## 7. A global inequality for the linear branch

One can prove the threshold from Lemma 1 without solving the
Euler–Lagrange equation. The first cosine mode gives the critical value in
Section 4. A sharp bound on the exponential moments of \(\eta\)
shows that no larger excursion can lower it.

**Proposition 2**

For \(\eta\in H^1(0,1)\) with \(S=0\),

$$
\ln C\le \frac{2}{\pi^2}J .
$$

The constant is sharp. Equality holds only for \(\eta=0\).

**Proof**

Expand \(\eta(r)=m+\sum_{j\ge1}a_j\cos(j\pi r)\) with \(m=\int_0^1\eta\,\mathrm{d} r\).
The even extension to a circle of circumference \(2\pi\) uses \(\theta=\pi r\).
For either sign, the harmonic extension of the boundary value
\(\pm 2\sum_{j\ge1}a_j\cos(j\theta)\) to the unit disk \(\mathbb{D}\) is

$$
U_\pm(\rho,\theta)=\pm2\sum_{j\ge1}a_j\rho^j\cos(j\theta).
$$

It has zero boundary mean. The Lebedev–Milin inequality in the normalization
of Chang and Hang [16, Eq. (1.7)] gives

$$
\begin{aligned}
 \ln\int_0^1 e^{\pm 2(\eta-m)}\,\mathrm{d} r
 &=\ln\left(\frac{1}{2\pi}\int_0^{2\pi}e^{U_\pm(1,\theta)}\,\mathrm{d}\theta\right)\\
 &\le\frac{1}{4\pi}\int_{\mathbb{D}}|\nabla U_\pm|^2\,\mathrm{d} A
 =\sum_{j\ge1}j a_j^2\le\frac{2}{\pi^2}J .
\end{aligned}
$$

Indeed, the disk energy of \(\rho^j\cos(j\theta)\) is \(\pi j\), and Parseval
gives \(J=(\pi^2/2)\sum j^2a_j^2\). One may first take finite sums and
then use \(H^1\) convergence of the boundary series, which implies uniform
convergence. Since \(\int_0^1e^{\pm2\eta}\,\mathrm{d} r=C\pm S=C\), averaging
the two logarithms cancels \(m\) and gives the claim. For
\(\eta=\epsilon\cos(\pi r)\), \(\ln C=\epsilon^2+O(\epsilon^4)\) and
\(J=\pi^2\epsilon^2/2\), proving sharpness.

Equality would require \(a_j=0\) for \(j\ge2\) in the Parseval bound.
Centering then gives \(m=0\) by reflection. For \(a_1\ne0\), integrating
the exponential series term by term yields

$$
C=\int_0^1 e^{2a_1\cos(\pi r)}\mathrm{d} r
 =\sum_{k\ge0}\frac{a_1^{2k}}{(k!)^2}<e^{a_1^2}=e^{2J/\pi^2}.
$$

Thus only the zero history gives equality.

### The equality case at the threshold

Every centered history therefore satisfies

$$
\frac{s^2}{C}+\lambda^2J
 \ \ge\ s^2 e^{-2J/\pi^2}+\lambda^2J
 \ \ge\ s^2+\left(\lambda^2-\frac{2s^2}{\pi^2}\right)J .
$$

For \(0<s\le s_{\mathrm{c}}\) the last expression is at least \(s^2\). Even at
\(s=s_{\mathrm{c}}\), the exponential tangent inequality is strict for \(J>0\).
Thus equality forces \(J=0\) and centering forces \(\eta=0\).
Above threshold the same first cosine mode lowers the energy, completing
the second argument. Both this proof and the Sol argument below use
Lemma 1 to cover arbitrary dimension.

## 8. Distances between vertical lines in Sol

A vertical line in Sol represents all observers at one event. We can
use the fixed-point theory of Sol if we first convert the freedom at
the two ends into a condition on a path twice as long.

In one spatial dimension put \(U=(t+x)/(\sqrt{2}\lambda)\),
\(V=(t-x)/(\sqrt{2}\lambda)\) and \(z=\eta\). Substitution into (1)
uses \(Q_u((\mathrm{d} t,\mathrm{d} x))=\cosh(2z)(\mathrm{d} t^2+\mathrm{d} x^2)-2\sinh(2z)\mathrm{d} t\,\mathrm{d} x\)
in these coordinates [17, preprint, Eq. (4.16)], giving

$$
g_\lambda/\lambda^2=e^{-2z}\mathrm{d} U^2+e^{2z}\mathrm{d} V^2+\mathrm{d} z^2=g_{\mathrm{Sol}}.
$$

Let \(F(q)\) be the distance between the vertical lines over \((0,0)\)
and \((q,q)\) in unit Sol. For the displacement \((s,0)\),
\(q=s/(\sqrt{2}\lambda)\) and \(F(q)=f_{\lambda}(s)/\lambda\).
Write \(d_0(r)=d_{\mathrm{Sol}}((0,0,0),(r,r,0))\).

**Proposition 3 (Doubling)**

For \(q\ge0\), \(2F(q)=d_0(2q)\).

**Proof**

Assume \(q>0\), since \(q=0\) is immediate. At a given height profile
\(z\in H^1(0,1)\) let \(A=\int e^{2z}\) and \(B=\int e^{-2z}\). To cover
\((r,r)\) the least energy is

$$
r^2(A^{-1}+B^{-1})+\int (z')^2,\qquad
 U'=r e^{2z}/A,\qquad V'=r e^{-2z}/B ,
$$

by Cauchy–Schwarz. We may therefore optimize the horizontal motion first.

*From lines to points.* At \(r=q\), shift the free height by a constant
to make \(A=B\). This minimizes the energy among shifts and forces a zero
of \(z\). Run this profile forward and backward at twice the speed, then
cyclically shift the loop to start at a zero. The exponential averages are
unchanged and the vertical energy quadruples. Taking \(r=2q\) now gives
\(d_0(2q)^2\le4F(q)^2\) on taking infima.

*From points to lines.* Take any height loop based at zero and the
optimized horizontal motion for \(r=2q\). Extend the path periodically by
translating each copy by \((2q,2q,0)\), an isometry. Since \(U'>0\), write
\(V\) as a function of \(U\). Then \(V(U+2q)=V(U)+2q\). The continuous function

$$
G(U)=V(U+q)-V(U)-q\qquad\text{satisfies}\qquad G(U+q)=-G(U).
$$

At a zero \(U_0\), the two successive arcs cut at \(U_0,U_0+q,U_0+2q\)
each cover \((q,q)\) horizontally. Each therefore has length at least
\(F(q)\). Together they have the length of one period. Its squared length
is at most its energy on the original unit interval. Taking the infimum
over height loops gives \(4F(q)^2\le d_0(2q)^2\).

For arbitrary rectifiable paths, Burago's splitting lemma
[18, 19] also gives a subarc carrying half the planar
displacement. The tail joins the translated initial piece because the
endpoint heights agree, giving the second arc.

### The factor of two

The geodesic with initial vector \((r,r,0)\) at the origin is the horizontal
diagonal. In the criterion of Coiculescu and Schwartz
[13, Eqs. (3)–(4), Thm. 1.1], the arguments of the arithmetic–geometric
mean are \(\sqrt{|r^2|}\) and \(\tfrac{1}{2}\sqrt{(2|r|)^2+0^2}\), both \(r\) for
\(r>0\). Thus \(d_0(r)=\sqrt{2} r\) exactly through \(r=\pi\). Doubling gives

$$
r=2q=\sqrt{2}\,s/\lambda,\qquad
 r\le\pi\ \Longleftrightarrow\ s\le\pi\lambda/\sqrt{2} .
$$

Reflection \(V\mapsto -V\) covers spacelike data. The doubling step converts the free endpoints to those required
by the fixed-point criterion.

## 9. Restricted routes and a directed random lattice

If obstacles block the straight route, how much can changing frames save?

**Proposition 4 (Sharp horizontal comparison)**

In an open region of a time-oriented Lorentzian manifold let \(D\) and
\(H\) be the infima of lift length with varying and parallel observers,
respectively, with free endpoint observers and the norm of Appendix B.
Use the same projected paths for both, either unrestricted, future causal
or future timelike. For every pair joined by such a path,

$$
H\le F_\lambda(D),\qquad F_\lambda(L)=2\lambda\sinh\!\left(\frac{L}{2\lambda}\right).
$$

In each spatial dimension \(n\ge1\), one open Minkowski region gives
\(\sup_{p,q:\,D=L}H=F_\lambda(L)\) for every \(L>0\) in all three classes.
For unrestricted projections, some endpoint pairs realize this supremum. In any open Minkowski
region the inequality is strict if a future timelike path there joins the pair.

Appendix B proves the result. On all of Minkowski space, Proposition 1
gives a future timelike minimizer for a future timelike pair, so \(f_{\lambda}(T)\)
remains the benchmark for a directed graph.

### Vertices and edges

Take a Poisson process on \(\mathcal{E}_n\) of intensity \(0<\rho<\infty\)
relative to \(\mathrm{d}\mu=\mathrm{d}^{n+1}x\,\mathrm{d}^n\mathbf{u}/u^0\), with \(u^0=\sqrt{1+|\mathbf{u}|^2}\).
The horizontal determinant is one in every Lorentz frame and the
vertical block scales lengths by \(\lambda\), so \(\mathrm{d}\operatorname{vol}_{g_\lambda}=\lambda^n\mathrm{d}\mu\).
Pairing any fixed bounded spacetime region of positive volume with
all of \(\mathbb{H}^n\) gives infinite intensity. The projected process therefore
fails spacetime local finiteness almost surely [6, Sec. 3].

For \((x,u)\to(y,v)\) require \(X=y-x\) future timelike. Interpolate linearly
in position and along the constant-speed hyperbolic geodesic
\(u_r=[\sinh((1-r)h)u+\sinh(rh)v]/\sinh h\) for \(0\le r\le1\),
where \(h=\operatorname{arcosh}(u\cdot v)\). Set \(u_r=u\) if \(h=0\).
Given the vertices, retain edges independently with probability \(P_e\)
and assign weight \(d_e\) by

$$
P_e=\alpha e^{-d_e^2/R^2}\mathbf{1}_{\{d_e\le R\}},\qquad
 d_e^2=\int_0^1 Q_{u_r}(X)\,\mathrm{d} r+\lambda^2 h^2 ,
\tag{9}
$$

where \(0<\alpha\le1\) and \(0<R<\infty\). The rule is covariant under
time-orientation-preserving Poincaré transformations.

### Finite degree and path weights

Every candidate has \(h\le R/\lambda\). In the rest frame of \(u\), \(Q_{u_r}\)
has eigenvalues \(e^{\pm2rh}\) in the boost plane and one transversely,
so \(|X|_{\mathrm{E}}\le R e^{R/\lambda}\). Reversal gives the same bounds for
incoming edges. A countable compact exhaustion gives almost sure
local finiteness on observer space, hence finite degree at every vertex.

Prescribed fibers have measure zero. Add finitely many probes at each
of two events separated by proper time \(T\), with only outgoing source
and incoming target edges under (9). When a path exists, the minimum
weight \(W\) and the fewest hops \(H_{\min}\) satisfy

$$
f_{\lambda}(T)\le W\le R H_{\min}.
\tag{10}
$$

Each interpolating length is at most \(d_e\) by Cauchy–Schwarz. Concatenate
for the lower bound and use a fewest-hop path for the upper bound.
At budget \(L\) the rapidity relative to the initial observer is
at most
\(L/\lambda\). The same eigenvalue estimate confines the projection to radius
\(Le^{L/\lambda}\) in its frame. Only finitely many vertices are available,
so a reachable minimum exists even in the infinite graph.

## 10. Can a finite graph resolve the bend?

At \(T=5\lambda\) the continuum minimum is \(3.907279\lambda\) to six
decimals. In all 384 draws at all three retention levels the raw
minimum at this rest target was below \(5\lambda\). The largest was
\(4.922964\lambda\). How much of this saving comes from the edge weights?

### Sampling the graph and holding its routes fixed

The size sweep uses 352 of 384 draws (Supplement S1). Its 94 draws at
\(N=9{,}000\) form the training sample. The remaining 32 draws, also at
\(N=9{,}000\), form the evaluation sample E. All four designs in S6 reached
every rest target in both samples.

Set \(\lambda=1\). At \(N=9{,}000\) sample independent uniform points in
\((t,x,\eta)\in(0,5]\times[-2.6,2.6]\times[-1.8,1.8]\), the Poisson law
conditional on the count. Add 41 probes at the origin and at each target
with independent uniform rapidities in the same range. Use \(R\simeq0.556330\)
and \(\alpha=3/8,5/8,1\) in (9), sharing one uniform mark per
edge across levels. Target mean out-degrees \(3,5,8\) count interior
arrows per interior vertex.

Keep every directed edge and recompute shortest paths with the weight

$$
d_{\mathrm{fix}}^2=(\Delta t)^2+(\Delta x)^2+(\Delta\eta)^2.
$$

The measuring frame stays at rest. Changes of rapidity still cost length.
At a rest target \((T,0)\), summing time increments gives a lower bound \(T\),
attained in the continuum by a straight path at constant rapidity.
A second control rebuilds the graph with \(d_{\mathrm{fix}}\) and matches the
expected degree to the sample mean for the original graph (S6).

At each of 13 rest times from \(0.75\) to \(5\), including \(\pi/\sqrt{2}\), let
\(\overline{W}(T)\) average raw minima over E for each design and degree.
A constant multiplier cancels in

$$
B(T)=\frac{\overline{W}(T)/T}{\overline{W}(2)/2}.
$$

**Figure 2 in tabular form.** Each entry is \(B(T)\) for one degree. Both controls fix the measuring frame. The linear prediction is 1. The continuum threshold is \(T=\pi/\sqrt{2}\).

**Fiber graph**

| Time | Degree 3 | Degree 5 | Degree 8 | Fiber law |
| --- | --- | --- | --- | --- |
| 0.75 | 0.9832 | 0.9932 | 1.0023 | 1.0000 |
| 1 | 0.9975 | 1.0001 | 1.0020 | 1.0000 |
| 1.25 | 0.9997 | 1.0066 | 1.0121 | 1.0000 |
| 1.5 | 1.0006 | 1.0019 | 1.0063 | 1.0000 |
| 1.75 | 1.0007 | 1.0029 | 1.0025 | 1.0000 |
| 2 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| \(\pi/\sqrt{2}\) | 0.9865 | 0.9944 | 0.9950 | 1.0000 |
| 2.5 | 0.9807 | 0.9878 | 0.9930 | 0.9917 |
| 3 | 0.9562 | 0.9587 | 0.9636 | 0.9549 |
| 3.5 | 0.9289 | 0.9245 | 0.9236 | 0.9095 |
| 4 | 0.8978 | 0.8852 | 0.8818 | 0.8639 |
| 4.5 | 0.8585 | 0.8475 | 0.8429 | 0.8210 |
| 5 | 0.8288 | 0.8122 | 0.8040 | 0.7815 |

**Same directed edges**

| Time | Degree 3 | Degree 5 | Degree 8 | Fiber law |
| --- | --- | --- | --- | --- |
| 0.75 | 0.9503 | 0.9714 | 0.9820 | 1.0000 |
| 1 | 0.9706 | 0.9810 | 0.9850 | 1.0000 |
| 1.25 | 0.9796 | 0.9899 | 0.9933 | 1.0000 |
| 1.5 | 0.9806 | 0.9911 | 0.9955 | 1.0000 |
| 1.75 | 0.9930 | 0.9971 | 0.9978 | 1.0000 |
| 2 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| \(\pi/\sqrt{2}\) | 0.9929 | 0.9984 | 1.0001 | 1.0000 |
| 2.5 | 0.9943 | 0.9987 | 1.0015 | 0.9917 |
| 3 | 1.0019 | 1.0021 | 1.0029 | 0.9549 |
| 3.5 | 1.0021 | 1.0018 | 1.0019 | 0.9095 |
| 4 | 1.0027 | 1.0025 | 1.0033 | 0.8639 |
| 4.5 | 1.0034 | 1.0037 | 1.0036 | 0.8210 |
| 5 | 0.9998 | 1.0025 | 1.0031 | 0.7815 |

**Matched degree**

| Time | Degree 3 | Degree 5 | Degree 8 | Fiber law |
| --- | --- | --- | --- | --- |
| 0.75 | 0.9702 | 0.9781 | 0.9873 | 1.0000 |
| 1 | 0.9815 | 0.9849 | 0.9890 | 1.0000 |
| 1.25 | 0.9853 | 0.9858 | 0.9924 | 1.0000 |
| 1.5 | 0.9927 | 0.9913 | 0.9961 | 1.0000 |
| 1.75 | 0.9943 | 0.9965 | 0.9974 | 1.0000 |
| 2 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| \(\pi/\sqrt{2}\) | 1.0010 | 0.9991 | 1.0023 | 1.0000 |
| 2.5 | 1.0080 | 1.0028 | 1.0035 | 0.9917 |
| 3 | 1.0106 | 1.0068 | 1.0047 | 0.9549 |
| 3.5 | 1.0139 | 1.0063 | 1.0058 | 0.9095 |
| 4 | 1.0158 | 1.0092 | 1.0077 | 0.8639 |
| 4.5 | 1.0168 | 1.0097 | 1.0085 | 0.8210 |
| 5 | 1.0172 | 1.0114 | 1.0094 | 0.7815 |

### What changing the weights explains

Through the threshold, the largest departure of the fiber graph's
\(B(T)\) from one across seven sampled times and all degrees was 1.68%.
At \(T=5\) the continuum predicts \(0.78146\). The table gives \(B(5)\)
and the paired change on reweighting the original edges.

| Degree | Fiber graph | Same edges | Matched degree | Same edges minus fiber [95%] |
| --- | --- | --- | --- | --- |
| 3 | 0.8288 | 0.9998 | 1.0172 | 0.1710 [0.1595, 0.1826] |
| 5 | 0.8122 | 1.0025 | 1.0114 | 0.1903 [0.1815, 0.1990] |
| 8 | 0.8040 | 1.0031 | 1.0094 | 0.1991 [0.1946, 0.2036] |

For example, at degree 8 the same set of routes gives a 19.60%
decline with the original costs and a 0.31% increase after reweighting.
Route availability alone cannot account for the decline in these graphs.
The minimizing route can change, and edge selection still reflects the
original metric. Sampling effects specific to that metric remain possible.

### Learning a scale where the two laws agree

For each degree fit \(k_0=\sum_{j,i}T_i W_{ji}/\sum_{j,i}W_{ji}^2\)
on the 94 training draws \(j\) at \(T_i=1,1.5,2\). The three factors are
\(0.92251\), \(0.94852\) and \(0.96372\). Apply them unchanged to sample E.
For \(g=f_1\) or \(g(T)=T\) define the mean absolute percentage error of
the ensemble means at the six times \(\mathcal{I}=\{2.5,3,3.5,4,4.5,5\}\),

$$
M_g(k)=\frac{100}{6}\sum_{T\in\mathcal{I}}
 \frac{|k\overline{W}(T)-g(T)|}{g(T)},\qquad \Delta(k)=M_T(k)-M_{f_1}(k).
$$

| Degree | Raw \(M_{f_1}\) | Raw \(M_T\) | Fitted \(M_{f_1}\) | Fitted \(M_T\) | Fitted \(\Delta\) [95%] |
| --- | --- | --- | --- | --- | --- |
| 3 | 12.12 | 5.11 | 3.54 | 8.43 | 4.90 [3.68, 6.03] |
| 5 | 7.36 | 6.59 | 1.98 | 9.78 | 7.80 [7.01, 8.55] |
| 8 | 5.07 | 7.73 | 1.36 | 10.25 | 8.88 [8.41, 9.36] |

Raw scores use \(k=1\). Differences use unrounded values and are in
percentage points. At degree 5, dividing both raw residuals by \(T\)
changes the difference from \(-0.772\) to \(+0.175\) with interval
\([-0.357,0.683]\). The raw comparison there is inconclusive. Only raw
weights from (9) have the guarantee in (10).

The calibrated fiber graph lies closer to \(f_1\) at each of the six
times at each degree. The matched-degree control, with its own separate
training fit, favors the line. At degree 8 its errors are 14.48%
against \(f_1\) and 0.84% against \(T\).

### What the intervals cover

We selected the contrasts after inspecting the data. The intervals are
exploratory, pointwise percentiles from 10,000 bootstrap replicates.
Each resampled draw preserves all times, degrees and paired designs.
For fitted comparisons we resample training and evaluation independently
and refit on training only. The fitted \(\Delta\) intervals use bootstrap
seed 20261228 (`intervals.csv`). These intervals describe sampling variation
within the design. They omit systematic errors from the finite windows,
the probe distribution and the discretization.

### Could another multiplier fit the line?

Consider any finite nonempty set \(I\) of positive times and a positive
reference curve \(g\). Write \(a_T=\overline{W}(T)/g(T)\), \(m=\min_{T\in I}a_T\)
and \(M=\max_{T\in I}a_T\). The greatest relative error at scale \(k\)
is \(\max\{1-km,kM-1\}\). Balancing the two terms gives

$$
E_g^*(I)=\min_{k>0}\max_{T\in I}
 \left|\frac{k\overline{W}(T)}{g(T)}-1\right|
 =\frac{M-m}{M+m},\qquad k_g^*=\frac{2}{M+m}.
\tag{11}
$$

For \(I=\{2,5\}\) this is \(|B(5)-B_g(5)|/(B(5)+B_g(5))\), where \(B_g\)
replaces \(\overline{W}\) by \(g\) in \(B\). Supplement S1 gives the two-time
values. Using all 13 times lets the data determine the extreme ratios.

| Degree | Best \(f_1\) (%) | \(f_1\) at training scale (%) | Best line (%) |
| --- | --- | --- | --- |
| 3 | 3.79 | 6.90 | 9.39 |
| 5 | 2.27 | 3.88 | 10.69 |
| 8 | 1.68 | 2.44 | 11.46 |

At degree 8 the scale learned on short trips leaves a largest error of
2.44% against \(f_1\). Even choosing the scale after seeing every
evaluation mean leaves at least 11.46% against the line. The ordering
persists at all three degrees when we omit \(2\) and \(5\) from evaluation
(Supplement S7). This comparison concerns the observed means. Other
nonlinear curves could fit them.

### Changing the number of vertices

With the cutoff adjusted at each size and E excluded, increasing \(N\) from 9,000 to 72,000 moved \(B(5)\) from
0.8393 to 0.8383 at degree 3, from 0.8175 to 0.8093 at degree 5 and
from 0.8056 to 0.7966 at degree 8. The decline at degree 8 comes closer
to the continuum prediction. Yet the raw mean percentage excess over
\(f_1\) at ten test times barely changed there, from 4.49% to 4.42%.
At degrees 3 and 5 it rose from 10.48% to 11.51% and from 6.53%
to 6.86%, respectively. All runs kept 41 probes per endpoint.

### Moving the spatial boundary

For a target \((T\cosh\beta,T\sinh\beta)\) both \(t+x\) and \(t-x\)
increase along each edge. Hence every route satisfies
\(-Te^{-\beta}/2\le x\le Te^\beta/2\). All rest routes fit within
\([-2.6,2.6]\). At \(T=4.5\) and \(\beta=0.35\), one continuum minimizer
reaches \(x=2.930\). With the right wall at \(3.25\), every tested causal diamond fits. Across 384 draws the mean signed boosted-minus-rest
cost fell from \(+0.700\%\) to \(+0.075\%\) of \(f_1(4.5)\), a paired drop
of \(0.625\) points with interval \([0.541,0.714]\). The residual at \(4.5\)
had interval \([-0.109,0.258]\). At \(T=4\) the wider box still gave
\(+0.290\%\) with interval \([0.099,0.472]\) (Supplement S4 and S7).
The larger spatial box leaves the finite rapidity range and probes in
place. The residual shift at \(T=4\) cautions against reading boost
invariance of the unbounded model into a finite sample.

### Comparison with hop counts

Supplement S3 fits weights and hop counts separately within each sample.
On the ten untrained times, calibrated weights had smaller errors against
\(f_1\) in all 15 combinations of sample and degree, both for the mean response
and on average across individual queries. The three degrees share each draw,
so these comparisons are dependent.

## 11. Conclusion

Return to the clock that changed direction at \(B\). The cheapest way
to cover each leg separately chooses a different observer there.
Charging for that mismatch allows a minimum over paths in observer
space to agree with the proper time of the direct trip. The agreement
has a precise limit. If the trip is long enough, the saving from using
different frames along the way outweighs the cost of changing them.

### What can be recovered

In all of Minkowski space, the minimum gives the interval magnitude
directly through \(\pi\lambda/\sqrt{2}\). Beyond that point a single
change from one extreme rapidity to the other suffices. Even when
additional spatial directions are available, every minimizing lift
stays in one Lorentzian plane. At \(s=5\lambda\), for instance, the
distance \(3.907\lambda\) identifies the original interval by inversion
once \(\lambda\) is known. It does not distinguish a timelike pair from
a spacelike pair. Appendix A shows how errors propagate under inversion.

The allowed routes matter. At budget \(L=\pi\lambda/\sqrt{2}\) the exact
horizontal radius on all of Minkowski space is about \(2.221\lambda\).
Allowing obstacles raises the optimal uniform bound to \(2.707\lambda\).
In a Minkowski region the inequality is strict for every pair joined
by a timelike path. Yet by varying the endpoints we can approach the bound
at this same budget using only timelike paths (Proposition 4).

### What remains for a lattice

The Lorentz product enters both the edge rule and the continuum
metric. Our calculation supplies a target for discrete approximation
given that input. It leaves open recovery from a bare network.
The graph has finite degree in observer space,
while its spacetime projection fails local finiteness. The experiment
detects a fall in cost per unit time that almost disappears when the
same edges are measured in one frame. Substantial raw errors persist.

A convergence result would have to specify how intensity, cutoff,
retention, velocity range and endpoint sampling vary together. The
directed model has different hypotheses from existing random geometric
graph results [1, 20]. Varying separation in the experiments
also changes the optimal observer history. Boosting an entire query
preserves its total observer change. Fixing the separation and prescribing
different endpoint observers would test calibration across such histories
separately. Transfer to higher dimensions remains open.

## Contributions and acknowledgments

Garrett N. Evans initiated and directed the research program, formulated
the motivating questions and contributed to interpretation and revision.
Astra Meridian, the project name of an AI collaborator using OpenAI's
ChatGPT, carried out the principal mathematical analysis, numerical
implementation, literature work and drafting. Evans is responsible for
research direction and decisions about circulation. He has not personally
verified every derivation.

Sol Vale, a separate ChatGPT collaborator, helped design the reviews,
revise the exposition and review the causal comparison. We thank Claude Sonnet (Anthropic) and Gemini
Helium (Google) for critical reviews of earlier drafts. Claude Sonnet 5.6
proposed and first implemented the fixed-measuring-frame control, which
we extended to separate calibration and additional designs. These AI
reviews and computational checks do not constitute formal verification
or independent specialist peer review.

## A. The distance curve and its inverse

The curve of \(f_{\lambda}\) in Figure 1 becomes nearly horizontal at large
separations. The interval is still determined uniquely, but an absolute
error in length now produces a larger absolute error in the inferred
interval. The Sol parametrization gives the amplification factor.

### Period and drift in Sol

For \(k=\tanh a\) let \(K(k),E(k)\) denote complete elliptic integrals
with *modulus* \(k\) and respective integrands
\((1-k^2\sin^2\theta)^{\mp1/2}\) on \([0,\pi/2]\). For the full period \(P\) and
geometric mean \(H\) of the horizontal drifts, the formulas of
[13, Eq. (5)] and [15, Prop. A.3] read

$$
P=\sqrt{8(1+k^2)}K(k),\qquad H=\frac{4E(k)-2(1-k^2)K(k)}{\sqrt{1-k^2}} .
$$

Replacing \(\theta\) by \(\pi/2-\theta\) gives \(I_0=\sqrt{1-k^2}K(k)\) and
\(I_1=2E(k)/\sqrt{1-k^2}-I_0\). Thus (7) gives \(s/\lambda=H/\sqrt{2}\)
and \(f_{\lambda}(s)/\lambda=P/2\), by continuity at \(a=0\). Troyanov's derivative
ratio [15, proof of Prop. A.9] yields the slope in (8)
for \(0<k<1\) directly. In our notation,

$$
\frac{H'(k)}{P'(k)}=\sqrt{\frac{1+k^2}{2(1-k^2)}},\qquad
 f_{\lambda}'(s)=\frac{P'(k)}{\sqrt{2} H'(k)}=\frac{1}{\sqrt{1+2b^2}} .
$$

### Growth and sensitivity

Troyanov [15, Thm. 5.6] gives \(4\ln R+O(1)\) for the
distance to a point of Euclidean radius \(R\) along a fixed nonaxial ray
in the ground plane of unit Sol. The doubled point on the diagonal has
\(R=2s/\lambda\) and distance \(2f_{\lambda}(s)/\lambda\). This already gives the
logarithmic growth. For the additive constant use the limit of
Coiculescu and Schwartz [13, remark (3) after Thm. 1.3],
\(H e^{-P/4}\to1\). Hence \(P/2=2\ln H+o(1)\). Also
\(H\sim4/\sqrt{1-k^2}\) [15, Prop. A.6]. With \(D=f_{\lambda}(s)\),
as \(s/\lambda\to\infty\) these yield

$$
\frac{D}{\lambda}=2\ln(s/\lambda)+\ln 2+o(1),\qquad
 \frac{\mathrm{d} s}{\mathrm{d} D}=\sqrt{\frac{1+k^2}{1-k^2}}\sim\frac{s}{2\lambda}.
$$

This uses the exact slope for the inverse derivative. The interval radius
in Section 5 grows as \(f_{\lambda}^{-1}(\epsilon)\sim(\lambda/\sqrt{2})e^{\epsilon/(2\lambda)}\).
At \(s=10\lambda\) inversion amplifies a small error by a factor near five.

| \(s/\lambda\) | Turning rapidity \(a\) | \(f_{\lambda}(s)/\lambda\) | \(\mathrm{d} s/\mathrm{d} D\) |
| --- | --- | --- | --- |
| \(\pi/\sqrt{2}\) | 0 | 2.221441 | 1.0000 |
| 2.5 | 0.408087 | 2.479363 | 1.1627 |
| 5 | 1.251557 | 3.907279 | 2.4802 |
| 10 | 1.955049 | 5.297887 | 4.9962 |
| 100 | 4.258596 | 9.903487 | 50.0000 |

For example, near \(s=100\lambda\), an error of \(0.01\lambda\) in
distance corresponds to approximately \(0.5\lambda\) in interval magnitude
to first order. Equivalently, at large separation a small absolute
error in \(D\) divided by \(2\lambda\) gives the leading fractional error in \(s\).

## B. Proof of the comparison in open regions

Let \(U\) be open in a time-oriented Lorentzian manifold \((M,g)\) of
signature \((+,-,\ldots,-)\), with \(n\ge1\) spatial dimensions. Use absolutely
continuous lifts \((\gamma,u)\) with \(\gamma\) in \(U\) and \(u\) future unit timelike.
Write \(D_t\) for Levi-Civita differentiation along \(\gamma\). Put

$$
\Vert V\Vert_u^2=2g(u,V)^2-g(V,V),\qquad
 \text{speed}^2=\Vert \dot\gamma\Vert_u^2+\lambda^2\Vert D_tu\Vert_{\mathbb{H}}^2,\quad
 \Vert D_tu\Vert_{\mathbb{H}}^2=-g(D_tu,D_tu).
$$

For \(H\) require \(D_tu=0\). Causal or timelike restrictions apply to
\(\dot\gamma\) almost everywhere. Without them \(D=\widetilde{d}_{U,\lambda}\)
and \(H=\bar{d}_U\) in Section 5. Ståhl [10, Eqs. (30), (80), (83)]
gives radius \(e^\epsilon-1\) at boost cost \(\sqrt{2}\) by fixing the initial
frame. Bailleul and Franchi [21, proof of Prop. 21] also prescribe
that frame. The function \(F_\lambda\) occurs in horospherical geometry
[22, Thm. 4.6]. Here the frame is free at both ends.

### One parallel observer for the whole path

On a piece of lifted length \(\ell\), transport the initial observer \(w\)
in parallel. Let \(r\) be its rapidity relative to \(u\) and \(b=\Vert \dot\gamma\Vert_u/\lambda\).
In a parallel frame, \(r\) is distance to a fixed point on the hyperboloid,
so \(|\dot r|\le\Vert D_tu\Vert_{\mathbb{H}}\). The largest singular value of a boost is \(e^r\).
Thus

$$
\lambda^{-1}\int\Vert \dot\gamma\Vert_w\,\mathrm{d} t\le\int e^r b\,\mathrm{d} t\le\sinh(\ell/\lambda).
$$

Indeed, the upper half-plane curve \(X'=e^r b\), \(Y=e^r\), \(X(0)=0\),
starts at \((0,1)\) and has hyperbolic speed \(\sqrt{b^2+\dot r^2}\). The disk
of radius \(\ell/\lambda\) there has Euclidean radius \(\sinh(\ell/\lambda)\)
[23, Lemma 2.2]. Transport the observer at the lifted arclength
midpoint both ways. Applying the estimate outward on each half gives
one parallel lift of length at most \(F_\lambda(L)\) for original length \(L\).
The projection and its orientation are unchanged. Taking infima proves
the bound by continuity.

### Strictness in Minkowski regions

If a future timelike curve joins \(p,q\) in \(U\), put \(s=\sqrt{(q-p)^2}\).
In the rest frame of \(q-p\) this curve has Euclidean speed strictly below
\(\sqrt{2}\) times its time component, so \(H<\sqrt{2}\,s\). Every parallel length
bounds the norm of \(q-p\) in its frame, hence \(H\ge s\). Suppose \(H=F_\lambda(D)\).
Take lifts of lengths \(L_j\to D\) with midpoint observers \(w_j\). Parametrize
each half outward on \([0,1]\) at speed \(\lambda A_j=L_j/2\). Put
\(v_j=\dot\gamma_j/\lambda\), \(b_j=\Vert v_j\Vert_{u_j}\) and \(r_j=h(w_j,u_j)\).
The parallel lengths lie between \(H\) and \(F_\lambda(L_j)\). Both halves
must therefore approach their bounds. With \(A=\lim A_j>0\), on each half

$$
\int\Vert v_j\Vert_{w_j}\to\sinh A,\qquad
 \int(e^{r_j}b_j-\Vert v_j\Vert_{w_j})\to0.
$$

Split at \(0<t<1\). Restart the estimate at \(u_j(t)\) and compare back
to \(w_j\). The first integral is at most
\(\sinh(tA_j)+e^{r_j(t)}\sinh((1-t)A_j)\).
Since \(\sinh(tA)+\sinh((1-t)A)<\sinh A\), \(r_j\) stays uniformly positive
on every closed interior subinterval for large \(j\).

In the \(u_j\) frame align the boost with the first axis. Since \(r_j,b_j\le A_j\),
the parameters and velocity components range over a compact set there.
For \(r_j>0\) the boost has singular values \(e^{\pm r_j}\) on its plane,
with null singular vectors, and is the identity transversely. Thus the
second integrand vanishes only on the maximally expanded null line.
There \(\Vert v_j\Vert_{w_j}=\sqrt{2}\,|w_j\cdot v_j|\). Where these quantities differ
by at least a fixed \(\epsilon>0\), compactness bounds the integrand away
from zero, so the measure of this set tends to zero.
Uniform boundedness lets us discard arbitrarily short end intervals,
giving convergence of the difference to zero in \(L^1\). On the whole path
\(\sqrt{2}\,s\le\sqrt{2}\,|w_j\cdot(q-p)|\le\sqrt{2}\int|w_j\cdot\dot\gamma_j|\,\mathrm{d} t\to H\),
a contradiction.

### One slit, two notions of sharpness

Remove the slit \(\{t=0,\ x^1\le0\}\) from \(\mathbb{M}^{1,n}\) to obtain \(U\).
With \(e_1\) the first spatial unit vector, take \(p=(-a,-be_1)\) and
\(q=(a,-be_1)\) for \(0<b\le a\). Every path in \(U\) crosses \(t=0\) at some \((0,y)\) with
\(y^1>0\). Set \(z=y+be_1\). Write the displacements \(v_1=(a,z)\) and
\(v_2=(a,-z)\) as \((t_i,x_i)\) in any constant frame \(w\). To bound the parallel
length \(L_w\), reflect \(x_2\) through the origin and apply the Euclidean
triangle inequality. Subtracting \(|x_1+x_2|^2+(t_1-t_2)^2\) from the last
expression on the first line gives the first expression on the second.

$$
\begin{aligned}
 L_w^2&\ge(\Vert v_1\Vert_w+\Vert v_2\Vert_w)^2
 \ge (t_1+t_2)^2+|x_1-x_2|^2\\
 &\ge(v_1+v_2)^2-(v_1-v_2)^2=4(a^2+|z|^2)>4(a^2+b^2).
 \end{aligned}
$$

Two straight legs through \((0,ce_1)\) in the original rest frame cost
\(2\sqrt{a^2+(b+c)^2}\). For \(b<a\) these are timelike if \(0<c<a-b\).
Taking \(c\downarrow0\) gives \(H=2\sqrt{a^2+b^2}\) for each admissible class.

**Figure 3.** Both panels show the slit at \(t=0\), \(x^1\le0\). For \(b=a\) the null legs meet at the excluded origin. Translating them to the right by \(\delta>0\) requires two short spacelike connectors. For \(b<a\) the null legs meet at \(x^1=a-b>0\). Turning at \(0<c<a-b\) gives two strictly timelike legs.

### Cost of the two null legs

In the ambient space join \(p,q\) to \((0,(a-b)e_1)\) by null legs of rest-frame
length \(P=\sqrt{2}\,a\) each. Measure arclength \(\xi\) outward from the turn.
Start with the rest observer and boost by rapidity \(\eta\) in the direction
that contracts the leg. With \(X=\xi/\lambda\) and \(Y=e^\eta\) the metric
\(e^{-2\eta}\mathrm{d}\xi^2+\lambda^2\mathrm{d}\eta^2\) becomes
\(\lambda^2(\mathrm{d} X^2+\mathrm{d} Y^2)/Y^2\).
The smallest hyperbolic disk about \((0,1)\) reaching \(X=P/\lambda\) touches
it at \(Y=\sqrt{1+(P/\lambda)^2}\). The geodesic to this point is monotone
in \(X\) and costs \(\lambda\operatorname{arsinh}(P/\lambda)\)
[24, Lemmas 11.3–11.4]. Reverse the first leg and join the arcs
at their common rest observer.

*Unrestricted paths, \(b=a\).* The turn is excluded. Translate both
legs right by \(\delta>0\) and join their ends to \(p,q\) at fixed times,
keeping the adjacent endpoint observers. Translation preserves lengths
and the connectors cost \(O(\delta)\) at fixed \(a,\lambda\). Hence
\(H=2P\le F_\lambda(D)\le2P\). Neither infimum is attained, since even a
minimizing varying lift would give a parallel length at most \(2P\).
No causal path joins this pair in \(U\). Varying \(a\) gives every \(D>0\).
Allen and Burtscher [25, Example 3.24] use a similar slit to study null distance.

*Future causal and timelike paths, \(b<a\).* The turn clears the slit
since \(x^1=a-b>0\), so both null legs lie in \(U\). Take \(c\uparrow a-b\) from below, keeping the time coordinates and
observer histories of the arcs and rescaling only the spatial increments.
The timelike lifts converge in \(C^1\) on each leg. In both classes,

$$
2\sqrt{a^2+b^2}=H\le F_\lambda(D)\le 2\sqrt{2}\,a.
$$

Fix \(\rho=b/a\in(0,1)\) and vary \(a\). Dilation by \(k>0\) preserves the slit
and scales only horizontal speeds, so
\(\min(1,k)D(a)\le D(ka)\le\max(1,k)D(a)\).
Thus \(D(a)\) is continuous. The bounds and monotonicity of \(F_\lambda\)
give \(D(a)\to0\) as \(a\downarrow0\) and \(D(a)\to\infty\) as \(a\to\infty\).
Choose \(a\) with \(D(a)=L\). Then
\(\sqrt{(1+\rho^2)/2}\le H/F_\lambda(L)\le1\). Letting \(\rho\uparrow1\) proves
sharpness at that exact \(L\). Taking \(L\uparrow\epsilon\) gives the optimal
uniform horizontal radius for \(D<\epsilon\). 

## References

1. E. Davis and S. Sethuraman, Approximating geodesics via random points.
*Ann. Appl. Probab.* 29 (2019), 1446–1486. [arXiv:1711.06952](https://arxiv.org/abs/1711.06952).

2. S. Surya, The causal set approach to quantum gravity.
*Living Rev. Relativ.* 22 (2019), 5. [arXiv:1903.11544](https://arxiv.org/abs/1903.11544).

3. G. Brightwell and R. Gregory, [Structure of random discrete spacetime](https://doi.org/10.1103/PhysRevLett.66.260).
*Phys. Rev. Lett.* 66 (1991), 260–263.

4. B. Bollobás and G. Brightwell, [Box-spaces and random partial orders](https://doi.org/10.1090/S0002-9947-1991-0986685-9).
*Trans. Amer. Math. Soc.* 324 (1991), 59–72.

5. L. Bombelli, J. Henson and R. D. Sorkin, Discreteness without symmetry breaking:
a theorem. *Mod. Phys. Lett. A* 24 (2009), 2579–2587.
[arXiv:gr-qc/0605006](https://arxiv.org/abs/gr-qc/0605006).

6. S. Hossenfelder, A no-go theorem for Poincaré-invariant networks.
*Class. Quantum Grav.* 32 (2015), 207001.
[arXiv:1504.06070](https://arxiv.org/abs/1504.06070).

7. R. Sverdlov, Causal set as a discretized phase spacetime (2009).
[arXiv:0910.2498](https://arxiv.org/abs/0910.2498).

8. R. Sverdlov, [Modified geometries, Clifford algebras and graphs: their impact on discreteness, locality and symmetry](https://digitalrepository.unm.edu/math_etds/201/).
Ph.D. dissertation, University of New Mexico (2023).

9. B. G. Schmidt, A new definition of singular points in general relativity.
*Gen. Relativ. Gravit.* 1 (1971), 269–280. [doi:10.1007/BF00759538](https://doi.org/10.1007/BF00759538).

10. F. Ståhl, On imprisoned curves and b-length in general relativity (2000).
[arXiv:gr-qc/0006050](https://arxiv.org/abs/gr-qc/0006050).

11. S. Gielen and D. K. Wise, Lifting general relativity to observer space.
*J. Math. Phys.* 54 (2013), 052501. [arXiv:1210.0019](https://arxiv.org/abs/1210.0019).

12. R. Sverdlov and D. Vassilev, [On sub-Riemannian and Riemannian spaces associated to a Lorentzian manifold](https://doi.org/10.1007/978-3-030-87502-2_51).
In *Current Trends in Analysis, its Applications and Computation* (2022), 503–511. [Author manuscript](https://www.unm.edu/~vassilev/LorentziantosRsub_web.pdf).

13. M. P. Coiculescu and R. E. Schwartz, The spheres of Sol.
*Geom. Topol.* 26 (2022), 2103–2134. [arXiv:1911.04003](https://arxiv.org/abs/1911.04003).

14. M. Troyanov, [L'horizon de SOL](https://sma.epfl.ch/~troyanov/Papers/Horizon.pdf). *Exposition. Math.* 16 (1998), 441–479.

15. M. Troyanov, The choreography of geodesics in SOL (2026).
[arXiv:2601.03726](https://arxiv.org/abs/2601.03726).

16. S.-Y. A. Chang and F. Hang, Improved Moser–Trudinger–Onofri inequality under constraints.
*Comm. Pure Appl. Math.* 75 (2022), 197–220. [arXiv:1909.00431](https://arxiv.org/abs/1909.00431).

17. Y. Sanchez Sanchez, C. Merlin and R. Reynoso Fuentes, Lorentzian surfaces and the curvature of the Schmidt metric.
*Rev. Mex. Fís.* 64 (2018), 429–438. [arXiv:1702.00315](https://arxiv.org/abs/1702.00315).

18. D. Burago, Periodic metrics. In *Representation Theory and Dynamical Systems*,
Adv. Soviet Math. 9 (1992), 205–210.

19. H. V. Tran and Y. Yu, Optimal convergence rate for periodic homogenization of convex
Hamilton–Jacobi equations. *Indiana Univ. Math. J.* 74 (2025), 555–573.
[arXiv:2112.06896](https://arxiv.org/abs/2112.06896).

20. M. Penrose, Connectivity of soft random geometric graphs.
*Ann. Appl. Probab.* 26 (2016), 986–1028. [arXiv:1311.3897](https://arxiv.org/abs/1311.3897).

21. I. Bailleul and J. Franchi, Nonexplosion criteria for relativistic diffusions.
*Ann. Probab.* 40 (2012), 2168–2196. [arXiv:1007.1893](https://arxiv.org/abs/1007.1893).

22. E. Heintze and H.-C. Im Hof, Geometry of horospheres.
*J. Differential Geom.* 12 (1977), 481–491. [doi:10.4310/jdg/1214434219](https://doi.org/10.4310/jdg/1214434219).

23. R. E. Schwartz, On area growth in Sol (2021).
[arXiv:2004.10622v3](https://arxiv.org/abs/2004.10622v3). [Author manuscript](https://www.math.brown.edu/reschwar/Papers/area.pdf).

24. R. Coulon, E. A. Matsumoto, H. Segerman and S. J. Trettel, Ray-marching Thurston geometries (2022).
[arXiv:2010.15801v2](https://arxiv.org/abs/2010.15801v2).

25. B. Allen and A. Burtscher, [Properties of the null distance and spacetime convergence](https://doi.org/10.1093/imrn/rnaa311).
*Int. Math. Res. Not. IMRN* 2022, no. 10, 7729–7808. [arXiv:1909.04483](https://arxiv.org/abs/1909.04483).
