# The metric cost of flattening Berry curvature

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)

## A two-band problem

Take the square Brillouin torus $T=\mathbb R^2/\mathbb Z^2$ of area one, with coordinates $x,y$. Use two orbitals at the same position. The Hamiltonian
$$
 H(k)=n(k)\cdot\boldsymbol{\sigma}
$$
uses the Pauli matrices and a smooth periodic map $n:T\to S^2$ of degree one into the unit sphere. Its spectrum is fixed at $\pm1$. There is no bound on hopping range. Use the sign of the Berry curvature for which its integral is $2\pi$. The curvature divided by its mean and the quantum metric are
$$
 J=\frac{n\cdot(n_x\times n_y)}{4\pi},
 \qquad g_{ij}=\tfrac14\partial_i n\cdot\partial_j n .
$$
These formulas follow by inserting the spectral projector $(1\pm n\cdot\boldsymbol{\sigma})/2$ in the curvature and metric formulas. In particular $\int_T J=1$. Define the relative variance and the integrated metric trace by
$$
 V(n)=\int_T (J-1)^2,\qquad M(n)=\int_T\operatorname{tr}g
 =\tfrac14\int_T|Dn|^2 .
$$
We allow local reversal of the sign of $J$. Matrix norms under integrals are Hilbert–Schmidt norms.

**Question.** For $\varepsilon>0$ put
$$
 m(\varepsilon)=\inf\{M(n): n\text{ as above},\ V(n)\le\varepsilon\}.
$$
Determine the limit of $m(\varepsilon)/\log(1/\varepsilon)$ as $\varepsilon\downarrow0$, or prove nonconvergence. Logs are natural. The tolerance is on the variance, before taking any square root.

\newpage

# 1. Bounds and context

**Theorem.** The following bounds hold.
$$
 \boxed{\frac{\pi}{729}\ \le\
 \liminf_{\varepsilon\downarrow0}\frac{m(\varepsilon)}{\log(1/\varepsilon)}
 \ \le\ \limsup_{\varepsilon\downarrow0}\frac{m(\varepsilon)}{\log(1/\varepsilon)}
 \ \le\ 2+\sqrt3.}
 \tag{1}
$$
The constants leave considerable room. In particular we do not know whether concentrating the distortion around the boundary of a single fundamental cell is optimal.

There is a useful distinction between two kinds of nonuniformity. A smooth map of degree one must have a point with $J=0$. Otherwise it would give a covering of the sphere by a torus, which is impossible. The resulting obstruction to small **uniform** error is discussed in [1, Section IV]. A statement about a lower bound on the mean square deviation appears in [2, Constraint 1] in the context of designing ideal bands. In the unrestricted smooth class defined here the infimum of the variance is zero, as the construction below shows. The cost is divergence of the metric trace. We impose no holomorphicity condition.

The pointwise inequality $\operatorname{tr} g\ge2\pi |J|$ only gives $M\ge2\pi$. In the regime where $M$ approaches this lower bound, a curvature concentration estimate is given in [3, Theorem 5.8]. We study the opposite limit of very small $V$. A combination of metric and squared curvature terms is also used in the numerical flows in [4].

## Strategy

The lower bound uses the inverse of the band map where it is single-valued. Pushing forward two closed forms supplies global scalar potentials on the sphere. Their Jacobian is positive on most of the sphere, yet a globally Lipschitz pair of real potentials must have zero total Jacobian. Measuring the necessary exceptional area at many derivative thresholds gives the logarithm.

The upper bound uses the area swept out by inward-moving polygonal boundaries as a latitude variable. Mapping the whole boundary to a pole creates a singularity. We smooth it at a chosen area scale.

\newpage

# 2. Two global potentials

For Sections 2–4 write $f=n/(2\sqrt\pi)$ as a map to the round sphere $\Sigma$ of **area one**. Write $d\mu$ for its area element. The signed area Jacobian of $f$ is $J$, and
$$
 E=\int_T |Df|^2=M/\pi .
$$
We first treat real analytic maps. The critical set has area zero because the analytic function $J$ has nonzero integral. This zero-set fact also follows by taking analytic slices in coordinate boxes and applying the isolated-zero property twice. General smooth maps are treated at the end of Section 4.

For each regular value $p$, sum the inverse derivatives over its finitely many preimages with their orientation signs,
$$
 A(p)=\sum_{f(z)=p}\operatorname{sign}(J(z))\,(Df(z))^{-1}.
$$
Here we identify the tangent spaces of the torus with $\mathbb R^2$. Critical values are negligible by Sard's theorem. For any measurable subset $D$ of the sphere, change of variables with multiplicity gives
$$
 \int_D|A|\,d\mu\le\int_{f^{-1}(D)}|Df| .
 \tag{2}
$$
Indeed $|B^{-1}|\,|\det B|=|B|$ in dimension two.

Both rows of $A$ are closed one-forms in the sense of distributions. For the first row $\alpha$ and a smooth test function $\varphi$,
$$
 \int_\Sigma \alpha\wedge d\varphi
 =\int_T dx\wedge d(\varphi\circ f)=0 .
$$
The orientation signs in $A$ are essential. The critical set contributes zero by the analytic assumption. The calculation for the other row uses $dy$.

Consequently $A=DU$ for an $\mathbb R^2$-valued $U$ in $W^{1,1}(\Sigma)$. One justification is to average both forms over rotations with smooth densities approaching a point mass at the identity. The averages are smooth, closed and converge in $L^1$ by continuity of rotations. Each has a primitive by simple connectivity. Choosing mean zero, those primitives converge in $W^{1,1}$ by the $L^1$ Poincaré inequality.

\newpage

## The region with a single sheet

Fix $0<\delta<1/2$ and suppose $V\le\varepsilon$. Set
$$
 D=\{z\in T:|J(z)-1|\ge\delta\},\qquad
 B=f(D),\qquad G=\Sigma\setminus B .
$$
Then $|D|\le\varepsilon/\delta^2$ and
$$
 \mu(B)\le\int_D |J|
 \le |D|+\sqrt{\varepsilon |D|}=O_\delta(\varepsilon).
$$
At each point of $G$ all preimages have positive Jacobian and there is exactly one by degree one. On $G$,
$$
 \det A\ge(1+\delta)^{-1},\qquad
 \int_G|A|^2\,d\mu\le E/(1-\delta).
 \tag{3}
$$
The determinant uses the oriented area coordinate on $\Sigma$. The norm bound follows from change of variables since $|A|^2 J=|Df|^2/J$ on the single sheet.

One also needs the area **upstairs** over $B$. The signed integral of $J$ over $f^{-1}(B)$ is $\mu(B)$ by the degree formula. Off $D$ the Jacobian exceeds $1-\delta$, so
$$
 |f^{-1}(B)\setminus D|
 \le\frac{\mu(B)+\int_D|J|}{1-\delta}.
$$
Thus $|f^{-1}(B)|=O_\delta(\varepsilon)$, and (2) gives
$$
 \int_B |A|\,d\mu=O_\delta(\sqrt{\varepsilon E}).
 \tag{4}
$$
No bound on the multiplicity or the inverse derivative near critical values is required. We shall use only this first moment on $B$.

\newpage

# 3. Truncating the potentials

For a nonnegative integrable function $v$ write $\mathcal M v$ for the supremum of the averages on geodesic balls centered at the given point, including the whole sphere. We give details of the constants.

For $\tau>0$,
$$
 \mu\{\mathcal M v>\tau\}\le 9\|v\|_1/\tau .
 \tag{5}
$$
Cover a compact subset of this set by finitely many witnessing open balls. In order of decreasing radius keep balls disjoint from those already kept. Their triples cover all the original balls. Area increases by at most nine when the radius triples, since the area is proportional to $\sin^2(r/(2R))$ up to the diameter $\pi R$ on a sphere of radius $R$ and constant thereafter. Inner regularity completes the proof.

## A bound on differences

At Lebesgue points $p,q$ of $U$ with $\mathcal M |DU|\le\lambda$ we have
$$
 |U(p)-U(q)|\le L\lambda\,\operatorname{dist}(p,q),
 \qquad L=9/2 .
 \tag{6}
$$
First, at either center $p$, the average of $|U(p)-U(z)|$ on a ball of radius $r$ is at most $(2r/3)\mathcal M |DU|(p)$. For a smooth map integrate the gradient along shortest radial geodesics, then average. With $a=\min(r,\pi R)$, the resulting kernel against area is proportional to
$$
 \frac{\cos(t/R)-\cos(a/R)}{\sin(t/R)},\qquad
 0<t=\operatorname{dist}(z,p)<a.
$$
This follows by reversing the radial integrals. Its derivative has the sign of $\cos(t/R)\cos(a/R)-1$, so the kernel is nonnegative and decreasing. Its integral is the mean distance from the center, by testing radial integration against the constant one. This is at most $2a/3$ because the fraction within distance $s\le a$ is
$$
 \frac{\sin^2(s/(2R))}{\sin^2(a/(2R))}\ge(s/a)^2,
$$
and integration of $1-(s/a)^2$ from zero to $a$ gives $2a/3$. Integrating the concentric superlevel balls gives the claimed maximal bound. For $W^{1,1}$ maps use smooth approximation with summable errors in $W^{1,1}$, then (5) to get convergence of the maximal functions of the errors to zero almost everywhere. This proves the assertion after removal of one null set, which we always allow in (6).

\newpage

For $d=\operatorname{dist}(p,q)>0$, the ball of radius $d$ about a midpoint is in both balls of radius $3d/2$ about $p,q$. The ratio of either larger area to the midpoint ball's area is at most $9/4$ by the same sine formula. Average the triangle inequality over the midpoint ball. The preceding estimate gives (6) since $2(2/3)(3/2)(9/4)=9/2$.

## Area forced by the sign

Write $v=|A|$. On the set
$$
 K_\lambda=G\cap\{\mathcal M v\le\lambda\}
$$
after removing the null set, extend each component of $U$ to the whole sphere with Lipschitz constant $L\lambda$. For example, use the infimum of the prescribed value plus $L\lambda$ times distance to the prescribed point. If the set is empty take zero. Denote the extended pair by $U_\lambda$.

Almost everywhere on $K_\lambda$ the differential agrees with $A$ by locality of weak derivatives. Here $U$ even has a locally smooth representative on $G$ since $A$ is the derivative of a local inverse there. Agreement follows at density points where the extension is differentiable. Elsewhere the absolute Jacobian of the extension is at most $L^2\lambda^2$, using the bound on each row separately.

Its total signed Jacobian is zero. For smooth real functions $u_1,u_2$ on $\Sigma$ this is Stokes' theorem applied to $u_1\,du_2$. Smooth approximation in $W^{1,2}$ gives the same for the Lipschitz pair. Hence by (3),
$$
 \frac{\mu(K_\lambda)}{1+\delta}
 \le L^2\lambda^2(1-\mu(K_\lambda)).
$$
In particular
$$
 \mu(B)+\mu\{\mathcal M v>\lambda\}
 \ge\frac1{1+(1+\delta)L^2\lambda^2}.
 \tag{7}
$$

\newpage

# 4. Integrating over the thresholds

Take $0<\varepsilon<1$. Multiply (7) by $\lambda$ and integrate from $1$ to $\varepsilon^{-1/2}$. The integral of the right side is
$$
 \frac{\log(1/\varepsilon)}{2(1+\delta)L^2}+O_\delta(1) .
$$
The contribution of $\mu(B)$ is $O_\delta(1)$. To handle the rest use
$$
 v\le\lambda/2+(v-\lambda/2)_+\,\mathbf 1_G+v\,\mathbf 1_B .
$$
Applying (5) with threshold $\lambda/2$ to the sum of the last two terms gives
$$
 \lambda\mu\{\mathcal M v>\lambda\}
 \le 18\left[\int_G(v-\lambda/2)_+\,d\mu+\int_B v\,d\mu\right].
$$
Since $\int_0^\infty(v-\lambda/2)_+\,d\lambda=v^2$, (3) and (4) now give
$$
 \frac{\log(1/\varepsilon)}{2(1+\delta)L^2}
 \le\frac{18E}{1-\delta}+O_\delta(1+\sqrt E).
 \tag{8}
$$
All implicit constants are independent of the map. For smooth maps, take real Fourier truncations of $n$ converging in $C^1$ and divide by their length. This gives analytic sphere maps with the same degree for large truncation order by the straight-line homotopy followed by normalization. They have variance at most $2\varepsilon$ eventually. Passing to the limit in (8) with that tolerance changes only the bounded term.

Take a sequence approaching the lower limit in (1), using near-minimizers within one unit of the infimum. If the lower limit is finite, $E=O(\log(1/\varepsilon))$ along this sequence. Divide (8) by the logarithm, use $M=\pi E$ and send $\delta$ to zero. This proves the lower bound $\pi/(36L^2)=\pi/729$.

\newpage

# 5. A fundamental hexagon

Return to the unit target sphere. Set $d=(3-\sqrt3)/6$. Use the centrally symmetric hexagon $K$, centered at zero, with consecutive oriented edges
$$
 a=(1-d,-d),\qquad b=(d,d),\qquad c=(-d,1-d),
 \qquad -a,-b,-c .
$$
Its area is $\det(a,b)+\det(a,c)+\det(b,c)=1$. Opposite sides differ by translations from $\pm(b+c),\pm(c-a),\pm(a+b)$. These are lattice vectors. To check that translates have disjoint interiors, observe that these six vectors lie on the boundary of $2K=K-K$. The largest absolute coordinate on $2K$ is $1+d<2$ and $|x+y|\le2-2d$. This rules out every other nonzero lattice vector. Area one then implies the translates cover, since any gap would be open.

![](levels.svg)

The left panel compares $K$ with a unit square. The right shows the boundaries at several inward distances. The brown level marks the disappearance of the two short sides.

The directions of $a,b,c$ in degrees are $-15,45,105$. The four long sides have length $A=\sqrt{2/3}$ and the other two have length $B=\sqrt2 d$. The respective distances of their lines from the origin are
$$
 H=\tfrac12\cos(\pi/12),\qquad H_b=1/\sqrt2 .
$$
In particular the perimeter $P_0=4A+2B$ satisfies $P_0^2=4(2+\sqrt3)$.

\newpage

## Inward levels and angular coordinate

For a point of $K$ write $q$ for its distance from the boundary. The set $K_q$ of points at distance at least $q$ is obtained by moving all side lines inward by $q$. Denote its perimeter by $P(q)$ and set
$$
 t=1-|K_q|,\qquad \frac{dt}{dq}=P(q).
$$
The derivative follows by adding the strips swept by the sides. Thus $0\le t\le1$ is uniform in area. Almost everywhere the gradient of $q$ is the inward unit normal to the nearest side. Let $s$ be arclength around $\partial K_q$ measured counterclockwise from the vertex where the translates of the lines of $-c$ and $a$ meet, and set
$$
 \theta=\frac{2\pi s}{P(q)} \pmod{2\pi}.
$$
The area element in oriented coordinates $(s,q)$ is $ds\,dq$ since the normal speed is one. In particular $(\theta,t)$ has Jacobian $2\pi$.

All six sides shorten at rate $2/\sqrt3$ up to $q_*=\sqrt3 B/2=\sin(\pi/12)$. Indeed each endpoint moves along its side by $q/\sqrt3$ as the lines meet at interior angle $120$ degrees. At $q_*$ the short sides vanish. The remaining four sides bound a rhombus whose supporting distances all equal $H-q$. Its side length is $4(H-q)/\sqrt3$, tending to zero at $q=H$. The discarded supports are redundant since $H_b-q_*=2(H-q_*)$ and thereafter $H_b-q\ge2(H-q)$.

Consequently, with $P$ viewed as a function of $t$,
$$
 P^2=\begin{cases}
 k-\ell t,& 0\le t\le \tau,\\
 Q(1-t),&\tau\le t\le1 ,
 \end{cases}
 \quad k=8+4\sqrt3,\quad\ell=8\sqrt3,\quad Q=32/\sqrt3,
 \tag{9}
$$
where $\tau=(Q-k)/(Q-\ell)=5/2-\sqrt3$. This uses $d(P^2)/dt=2\,dP/dq$ on each piece. The angular coordinate agrees through the transition since the lost sides have zero limiting length and the starting vertex remains.

\newpage

# 6. The trial maps

Take $0<\varepsilon<1/2$. Write $p(u)=2u^2-u^3$ and
$$
 h(t)=
 \begin{cases}
 \varepsilon p(t/\varepsilon),&0\le t\le\varepsilon,\\
 t,&\varepsilon<t\le1 .
 \end{cases}
$$
Use the sphere map
$$
 n=\left(2\sqrt{h(1-h)}\cos\theta,
          2\sqrt{h(1-h)}\sin\theta,\ 2h-1\right).
$$
The entire polygon boundary maps to the south pole, so this defines a periodic function. At the center take the north pole.

For fixed $\varepsilon$ the map is Lipschitz. On each side piece the arclength $s$ is affine in planar coordinates. Hence $|\nabla\theta|\le C/P$ there. Near the center $\sqrt{1-h}$ is proportional to $P$ and to $H-q$, which absorbs this angular singularity. Near the outer boundary $\sqrt h$ is Lipschitz because $p(u)=u^2(2-u)$. The pieces join continuously, including on the cut for $\theta$ after taking the sine and cosine. These bounds on finitely many polygonal pieces give global Lipschitz continuity.

The oriented area form of the unit sphere in longitude and vertical coordinate is $d\theta\wedge d(2h-1)$. Thus $J=h'(t)$ almost everywhere, and
$$
 \int_T J=1,\qquad
 V=\varepsilon\int_0^1(4u-3u^2-1)^2\,du
 =\frac{2\varepsilon}{15} .
 \tag{10}
$$
The bound leaves room for smoothing. In fact the Lipschitz maps have degree one, as can also be seen from any regular value away from the seams, which has one positively oriented preimage.

\newpage

## Metric cost and smooth approximation

The spherical metric gives
$$
 M=\int_K\left\{\frac{P^2 h'(t)^2}{4h(1-h)}
       +h(1-h)|\nabla\theta|^2\right\} .
 \tag{11}
$$
The angular part is bounded uniformly since $|\nabla\theta|\le C/P$ and $1-h=1-t$ near the center. Integrate the first part with respect to $dt$. On $[0,\varepsilon]$ set $u=t/\varepsilon$ to get
$$
 \int_0^1\frac{(k-\ell\varepsilon u)(4-3u)^2}
                 {4(2-u)(1-\varepsilon p(u))}\,du=O(1).
$$
On $[\varepsilon,\tau]$ the integrand in $t$ is $k/(4t)+O(1)$ by (9). Finally on $[\tau,1]$ it is $Q/(4t)$. Hence
$$
 M=(2+\sqrt3)\log(1/\varepsilon)+O(1).
$$

For each fixed $\varepsilon$, convolve the periodic Lipschitz map with smooth approximate identities and project radially back to the unit sphere. Uniform convergence ensures that this normalization is defined and the homotopy class is unchanged. The convergence is also strong in $W^{1,4}$ by convolution and the smooth normalization near the sphere. In particular the Jacobians converge in $L^2$, and $M$ converges as well. By (10) one can choose a smooth map with variance at most $\varepsilon$ and energy within one of (11). This proves the upper bound in (1).

## A square as a comparison

Starting from the unit square instead gives $P^2=16(1-t)$ and the same radial cutoff works. The resulting coefficient is $4$. The advantage of using the hexagon comes from the perimeter of the outer boundary. The argument places no restriction on how many regions could be used by a competing map.

\newpage

# 7. An exact reduction for the checks

The following formulas evaluate (11) for the Lipschitz examples. They are independent of the lower bound. Put $P_*^2=Q(1-\tau)$ and let $\langle\cdot\rangle$ denote the average over arclength on one level. We claim
$$
 \left\langle|\nabla\theta|^2\right\rangle
 =\frac{4\pi^2}{P^2}
 \begin{cases}
 (10+2P_*^2/P^2)/9,& t<\tau,\\
 16/9,& t>\tau .
 \end{cases}
 \tag{12}
$$
The tangential derivative contributes one inside the factor $4\pi^2/P^2$. For the normal derivative write $S_i$ for arclength to the start of side $i$, numbered from zero. Let $\beta_i$ be the tangential velocity of that starting vertex along the current oriented side when $q$ increases. The normal derivative, divided by $2\pi/P$, is
$$
 D=S_i'-\beta_i-P'\,s/P
$$
with primes denoting $q$ derivatives. At fixed tangential coordinate the distance along the current edge from its start decreases at rate $\beta_i$.

On hexagons this gives $D=(12s/P-2i-1)/\sqrt3$. Write $z=4(A-B)/P=P_*/P$. At the starts of the first three edges the values of $\sqrt3 D$ are $-1,z-1,-z-1$ and the pattern repeats. Each jump is $-2$. The average square is
$$
 \langle D^2\rangle=\frac{2}{108}
 \sum_{j\in\{0,z,-z\}}\big[(j+1)^3-(j-1)^3\big]
 =\frac{1+2z^2}{9},
$$
by integrating the linear segments in $s/P$. In the rhombus the $\beta_i$ alternate between $1/\sqrt3$ and $\sqrt3$ from the two different angles. All four sides have equal length, so $D$ runs linearly from $-\beta_i$ to $\beta_{i+1}$. Its mean square is $(1/3-1+3)/3=7/9$. This proves (12).

\newpage

# 8. Finite examples and sources

Using (9), (11) and (12), the checker encloses $M$ at $\varepsilon=2^{-m}$ for five $m$. The last column subtracts $(2+\sqrt3)m\log2$. Values here are rounded.
$$
 \begin{array}{r|rr}
 m&M&\text{remainder}\\\hline
 2 &23.02821045 &17.85448946\\
 6 &33.73615431 &18.21499134\\
 12&49.27884490 &18.23651896\\
 20&69.97406715 &18.23685725\\
 36&111.36383640&18.23685858
 \end{array}
$$
The verifier integrates the rational functions on the outer layer and middle interval by complex ball integration, removing the radial logarithm analytically on the middle interval. The rhombus contribution is
$$
 -\frac Q4\log\tau+\frac{32\pi^2}{9Q}(1-\tau^2).
$$
An independent numerical check uses intersections of moving supporting lines and integrates in $q$ and side length. The check concerns one explicit Lipschitz family. No optimality of its finite costs, smooth representatives or asymptotic coefficient follows from the table.

## Related work

1. D. Varjas, A. Abouelkomsan, K. Yang and E. J. Bergholtz, [Topological Lattice Models with Constant Berry Curvature](https://arxiv.org/abs/2107.06902v2), Section IV.
2. C. H. Lee, M. Claassen and R. Thomale, [Band structure engineering of ideal fractional Chern insulators](https://arxiv.org/abs/1703.08006v1), Section III, Constraint 1.
3. M. C. Erganis, [Ideal quantum geometry versus band gap in finite range Chern bands with orbitals at the same position](https://zenodo.org/records/24720415/files/main.pdf), version 4, Section 5.2, Theorem 5.8.
4. T. Shiga and T. Fukui, [Gradient flow towards quantum states with ideal quantum geometry](https://arxiv.org/abs/2608.19770v2), Sections IV–V and Fig. 2.
