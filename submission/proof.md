# Two planes give a uniform lower bound for clamped XY stiffness

**PC-90223: Xinglang Zhang and Zhiqing Cui**

## 1. Results

Use the ordinary nearest-neighbor XY model on the cubic lattice, the states $\mu$ and the clamped response of [1]. In particular, $S_x=(\cos\theta_x,\sin\theta_x)$, one bond contributes $\beta S_x\cdot S_y$ to the log weight and
$$
 \rho_L=L^{-1}(-\log Z_L)''(0)
$$
for axial length $L$ and transverse torus of sides $L,L$. Both end planes are fixed, to $0$ and the twist angle respectively. The derivative is taken at finite size. Write
$$
 G(0)=\int_{[-\pi,\pi]^3}\frac{d^3k}{(2\pi)^3\,2\sum_i(1-\cos k_i)},\qquad
 m=\mu(S_0^{(1)}),\quad c=\mu(S_0\cdot S_{e_1}).
$$
For a side-$l$ cube let $v_l$ be the mean conditional variance, given all exterior spins, of the sum of $\sin(\theta_{x+e_1}-\theta_x)$ over **all** longitudinal bonds touching the cube. Put
$$
 V_*=\sup_{l\ge1}\frac{v_l}{(l+1)^3},\qquad K_*=\beta c-\beta^2 V_* .
$$

**Theorem.** For every fixed $\beta>2G(0)$ and every selected state in [1],
$$
 \boxed{\ \beta-2G(0)\ \le\ \liminf_L\rho_L
 \ \le\ \limsup_L\rho_L\ \le\ K_*<\beta c\ }. \tag{1}
$$
If the zero-field pressure is differentiable in $\beta$, the lower bound improves to $\beta m^2$. At such points, which exclude at most countably many inverse temperatures, every fixed continuous rotation-invariant local observable converges in the bulk of the untwisted slabs to its $\mu$ expectation. This proves hypothesis 1 of [1, twist.md] at those points.

For comparison, the reader estimates in [1] give
$$
 \beta-2G(0)\le\beta m^2\le\liminf_R I_R\le\limsup_R I_R\le K_*,
 \qquad I_R=\frac{e}{\pi\kappa R}\exp(2M_R).
$$
Here we quote the **information** bounds from [1] only for comparison; our stiffness theorem does not assume them. In particular both sequences are confined asymptotically to the same interval of width at most $2G(0)$ and have leading term $\beta$ as $\beta\to\infty$ after the size limits (liminf or limsup). The original issue only established $0<\rho_L\le\beta$ unconditionally for the stiffness. These are **partial results** on the question motivated by [6]. We do not get existence of the stiffness limit or identify the information constant at fixed temperature.

## 2. A monotone twist cost

Here are two finite-integral facts using the duplication method of ferromagnetic correlation inequalities (background [4,5]). We include proofs. Integrals are against product normalized Haar. Allow finitely many cosine interactions
$$
 Z_J(t)=\int\exp\bigg(\sum_a J_a\cos(a\cdot\theta+t b_a)\bigg)\,d\theta
$$
with integer rows $a$, real $b_a$ and $J_a\ge0$, including single-site fields. Repeated rows are allowed.

**Claim.** $-\log[Z_J(t)/Z_J(0)]$ is nondecreasing in each coupling, hence so is its second derivative at zero. Indeed the difference in expectations of the corresponding cosine (twisted minus untwisted), multiplied by the two partition functions, is a double integral. Substitute $\theta=u+v$, $\theta'=u-v$; this surjective torus homomorphism preserves normalized Haar. Write $U_a=a\cdot u+t b_a/2$ and $W_a=a\cdot v+t b_a/2$. The insertion for row $d$ becomes $-2\sin U_d\sin W_d$ and the exponent becomes $\sum_a 2J_a\cos U_a\cos W_a$.

Expanding the exponential gives minus a sum of squares with nonnegative weights. All these finite-graph expansions converge absolutely. The curvature comparison follows since the costs are even and vanish at zero. In particular we may clamp additional spins to angle zero by sending new **untwisted** fields to infinity: the normalized integrals converge by concentration on these angles. One may compare finite twists first and then differentiate the comparison at zero.

We will also use ordinary monotonicity of any $\langle\cos(d\cdot\theta)\rangle$ when couplings increase at zero twist. Compare two systems $J+A$ and $J$ with $A\ge0$ and keep the numerator of their expectation difference before dividing by the product of partition functions. The insertion now is $-2\sin(d\cdot u)\sin(d\cdot v)$ and the exponent after substitution is
$$
 \sum_a(2J_a+A_a)\cos(a\cdot u)\cos(a\cdot v)
 -\sum_a A_a\sin(a\cdot u)\sin(a\cdot v).
$$
Only odd total degrees from the second sum survive by $u\mapsto-u$. The two minus signs cancel, and every term is a nonnegative weight times a square. This proves monotonicity. Moreover, **reducing any common couplings** $J\mapsto J-D\ge0$ with $A$ unchanged cannot increase the unnormalized numerator. With normalization the nonnegative difference is therefore at most its old value times $\exp(2\sum_a D_a)$. This last version will be used for local perturbations in Section 5.

## 3. A two-plane information inequality

On the periodic torus of sides $2L,L,L$ at zero field take the planes at axial coordinates $0,L$, with spin configurations $\sigma,\tau$ (written as angles) and mean spin vectors $A,B$. Tilt the Gibbs law by $\exp(\lambda A_1)$, $\lambda\ge0$; write $P$ for this tilted law. Subscripts on vectors here are spin components. We claim
$$
 2L\rho_L\ \operatorname{Var}_P(B_2-A_2)\ \ge\ (\mathbb E_P B_1)^2. \tag{2}
$$

Let $H(\sigma,\tau)$ be the weight of one half after integrating its interior, assigning half of each in-plane end interaction to this half. The joint density of the planes is proportional to $\exp(\lambda A_1)H^2$ by reflection. Use $D$ for the derivative under a common rotation of $\tau$. The score up to sign is $2D\log H$, of mean zero. Integrating $D(B_2-A_2)=B_1$ by parts on the torus and applying Cauchy–Schwarz gives (2) with $2L\rho_L$ replaced by
$$
 J=4\mathbb E_P (D\log H)^2 .
$$
Now put
$$
 F(t)=\int e^{\lambda A_1} H(\sigma,\tau+t)H(\sigma,\tau-t)\,d\sigma\,d\tau .
$$
Then $(-\log F)''(0)=J$: $F$ is even and the integral of $H D^2 H$ is minus the integral of $(D H)^2$ with this weight.

Before integrating the interiors this is exactly an edge twist, with opposite signs on the two sets of edges entering the second plane. Pin all spins on both planes to zero by the first comparison of Section 2. The resulting normalized ratio is $Z_L(t)Z_L(-t)/Z_L(0)^2$, since the end-face constants cancel and the tilt is now constant. Its curvature cost is $2L\rho_L$. Thus $J\le2L\rho_L$ and (2) follows. Tilting a plane, rather than the full volume, leaves the two pinned halves at zero field.

## 4. The lower bound

### Infrared estimate and conventions

For use also when $L$ is odd we spell out the rectangular version of Gaussian domination (cf. [2, Proposition 1.1] and [3, Section 5.2]). With constant field along spin coordinate one, let $\mathcal L$ be the graph Laplacian, $G_L=\mathcal L^+$ its inverse on the orthogonal complement of constants and zero on constants. For a scalar zero-sum test $f$ and either spin coordinate $i$,
$$
 \mathbb E\exp\bigg(\sum_x f_x S_x^{(i)}\bigg)
 \le \exp\bigg(\frac{(f,G_Lf)}{2\beta}\bigg). \tag{3}
$$
Indeed absorb the field in the common one-site measure. For a real array $b$ add $b_x e_i$ to the spins **only** in the bond energy $\frac\beta2\sum_{xy}|S_x-S_y|^2$, each edge once. The shifted integral is maximized at constant $b$. To see this, fix one value of $b$ to zero modulo adding constants. A maximum exists by decay as the largest gradient tends to infinity. Among maxima take one minimizing the number of edges with unequal $b$ values. If that number is positive, reflect perpendicular to one such edge at its midpoint. For even circumference the reflection cuts two seams of edges; for odd circumference it cuts one and fixes an opposite layer of sites.

The square of the shifted integral is bounded by the product of the two integrals obtained by reflecting either half onto the other. This is Cauchy–Schwarz: each cut weight $e^{-\beta|X-Y|^2/2}$ for shifted spins is a positive definite kernel (expand $e^{\beta X\cdot Y}$ after taking out the diagonal factors). Tensor the kernels, integrating the spins of each half against its internal weights to form the two vectors. For a fixed layer use the same layer variables on both sides, include their one-site and internal weights in the outer integration and apply Cauchy–Schwarz also in these variables. Both reflections must also maximize. They set each cut gradient to zero; together they count every other unequal edge twice. One has fewer unequal edges, a contradiction. Expanding the shifted square at $b=-G_L f/\beta$ gives (3).

Write $U$ for the full torus spin mean, and $P_0$ for the zero-field law. For $X=B_2-A_2$ we have
$$
 (f,G_L f)=1/(2L)
$$
with $f$ the difference of normalized plane indicators. Indeed the voltage is constant on planes; two paths of $L$ steps with $L^2$ parallel edges per step connect source to sink in parallel. Tests for $A_i-U_i$ and $B_i-U_i$ also have Green energy at most $1/(2L)$: average differences to all planes and use convexity, since other plane separations have no larger resistance. All of these statements apply under any **uniform** field in (3). In particular the second moments are bounded by $1/(2\beta L)$ and fourth moments are $O_\beta(L^{-2})$ by the sub-Gaussian tails.

### Replacing the tilt only in the moment estimates

Let $\widehat P$ have density relative to $P_0$ proportional to $\exp(\lambda U_1)$, so its field is uniform. For fixed $\lambda$,
$$
 \mathbb E_P X^2=\mathbb E_{\widehat P} X^2+O_{\beta,\lambda}(L^{-3/2}),
 \qquad
 \mathbb E_P B_1=\mathbb E_{\widehat P} U_1+O_{\beta,\lambda}(L^{-1/2}). \tag{4}
$$

Indeed the unnormalized weights differ by at most $\lambda e^\lambda |A_1-U_1|$, the denominators are at least $e^{-\lambda}$ and the normalized densities differ by $O_{\beta,\lambda}(L^{-1/2})$ in $L^2(P_0)$. Apply Cauchy–Schwarz with the preceding fourth moment and use translation symmetry under $\widehat P$.

Let $b_0^2=\liminf_L\mathbb E_0|U|^2$. We show
$$
 \liminf_L\rho_L\ge\beta b_0^2 .\tag{5}
$$
Take a subsequence realizing the stiffness liminf, and pass further so $U$ under $P_0$ converges in law on the closed unit disk to $U_\infty$. For each fixed $\lambda$, (2)–(4) imply on this subsequence
$$
 \liminf_L\rho_L\ \ge\
 \beta\left(\frac{\mathbb E[U_{\infty,1}e^{\lambda U_{\infty,1}}]}
                   {\mathbb E e^{\lambda U_{\infty,1}}}\right)^2 .
$$
As $\lambda\to\infty$ the quotient increases to the essential supremum of $U_{\infty,1}$ (mass a fixed distance below the top is exponentially suppressed). Rotation invariance makes that supremum the essential supremum of $|U_\infty|$, at least $b_0$. This proves (5); no uniformity of (4) in $\lambda$ is needed.

By (3) at zero field,
$$
 1-\mathbb E_0|U|^2=\mathbb E_0|S_0-U|^2
 \le 2G_L(0,0)/\beta .
$$
The torus entries converge at fixed separation to the infinite Green function $G$ with the symbol in Section 1. Indeed Fourier diagonalization gives the rectangular Riemann sums omitting the origin; the singular part at wave numbers below $\delta$ is $O(\delta+1/L)$ by summing the inverse-square bound in shells of mesh $1/L$ (shell $j$ has $O(j^2)$ points). This proves the lower bound of (1) on the full sequence.

## 5. Bulk comparisons

We give details to handle both the selection convention and possible exceptional bond parameters. Write $p(\beta,h)$ for the infinite-volume log partition function per site with uniform field $h$ along spin coordinate one. Only $\beta>0$, $h\ge0$ are needed. For cubes with free boundary or exterior fixed at zero angle (wired), the pressure limit is the same as for periodic cubes. Cutting or adding an edge costs at most $\beta$ in log partition function. Tiling a large cube by fixed side-$r$ cubes, cutting between them and ignoring the leftover layer therefore costs $O(1/r)+o(1)$ per site at fixed parameters. This proves existence by comparing limsup and liminf, and the boundary assertion follows by the same estimate. Derivatives in either variable converge at differentiability points by the two secant bounds for convex functions.

### Squeezing and local perturbations

For every finite integer row $d$, centered expanding free cubes give nondecreasing expectations of $\cos(d\cdot\theta)$; centered expanding wired cubes give nonincreasing ones. Indeed cutting bonds gives the free lower comparison and adding arbitrarily large positive fields at all nearest exterior neighbors gives the wired upper comparison by Section 2. This works also inside any larger ferromagnetic system with the same local bonds and field, including periodic tori and the bulk of the zero-twist slabs. In the wired comparison, conditioning by infinite fields decouples the inside from the remaining outside. The limits are translation and cubic invariant by nested exhaustion. Reflection of every angle kills all sine expectations. Thus the limits define laws $\nu_f,\nu_w$ by compactness and Fourier uniqueness. Local expectations in free or wired cubes tending away from the boundary converge to the respective laws: e.g. the free expectation is squeezed between that in a centered interior cube about the observation and its free infinite-volume limit, and similarly for wired.

If $\partial_\beta p(\beta,0)$ exists, then at $h=0$ both limits have the same single-bond cosine mean, namely $\partial_\beta p(\beta,0)/3$. Indeed average the corresponding finite derivative over the bulk and use that boundary terms cost $O(\text{area})$. Similarly at $h>0$ with $\partial_h p(\beta,h)$ existing, the two laws have identical one-site cosine means.

In either case the equality for the indicated observable survives arbitrary fixed finite decreases of **shared** fields and bonds, keeping them nonnegative. In a free/wired pair on the same cube the wired system just adds boundary fields; use the normalized difference bound at the end of Section 2 and pass to the limit. Decreasing finitely many interactions is a bounded local change of density with nonvanishing denominator.

Write $B_D=\sum_e D_e\cos(\theta_y-\theta_x)$ over a fixed finite edge set ($e=xy$, $0\le D_e\le\beta$).

* At a regular bond parameter at zero field, integrate the equality of perturbed bond means along $tD$, $0\le t\le1$. The logarithmic derivatives of $\nu_f(e^{-tB_D})$ and $\nu_w(e^{-tB_D})$ coincide, so
$$
 \nu_f(e^{-B_D})=\nu_w(e^{-B_D}).\tag{6}
$$
* At a regular positive field, let $C$ be the sum of the one-site cosines over the endpoints of these edges, each vertex counted once. For $\nu=\nu_f,\nu_w$ consider
$$
 R_\nu(t)=\frac{\nu(e^{-B_D+tC})}{\nu(e^{tC})}.
$$
For $-h<t<0$ the logarithmic derivatives agree between the two laws by equality of the perturbed one-site means with and without $D$. Thus $R_{\nu_w}/R_{\nu_f}$ is constant there. The ratios are positive real analytic on the real axis, so the identity extends to all real $t$. As $t\to+\infty$ both $R_\nu(t)$ tend to $\exp(-\sum_e D_e)$ since these vertices concentrate at zero angle. Both laws give every finite angle window a density bounded above and below by positive constants relative to product Haar: bound the finitely many touching interactions in the conditional Gibbs density uniformly, then pass to the limit. Thus the constant is one and (6) follows also in this case.

### From bonds to the local law

Equation (6) gives equality of every joint moment of bond cosines by differentiation at zero. Each moment is a **positive** combination of cosines of integer flows' divergences paired with $\theta$: simply write each cosine as the average of two exponentials, choose a sign on every occurrence of an edge and take real parts. Every cosine in that expansion has wired mean at least its free mean, so equality holds term by term. Every finitely supported integer row of total charge zero is obtained this way, by routing integer charges along finite paths and using repeated edges as needed. Thus the limits agree on all such cosines and hence on all continuous rotation-invariant local functions. Indeed average trigonometric polynomials over rotations, and use reflection symmetry for the sine terms.

Write $w_d(\beta,h)$ for a wired limiting cosine mean with $\sum_x d_x=0$. It is nondecreasing in either parameter and upper semicontinuous, being an infimum of continuous finite-volume functions. It is therefore right continuous in either parameter. At the positive fields used to select $\mu$, the periodic limit has these same invariant means by squeezing. Letting $h\downarrow0$ shows that **at every $\beta>0$** the selected state's invariant local expectations are those of $\nu_w(\beta,0)$ and vary continuously from the right in $\beta$. This uses uniform approximation for continuous observables. At regular zero-field bond parameters the zero-field torus and the bulk of the clamped slab also have these same limits by the zero-field result and squeezing. This holds along arbitrary sequences receding from the pinned faces as the transverse sizes grow, so gives the asserted slab averages as well.

### Improved lower bound at regular parameters

In the zero-field rectangular torus let $Y_r$ be the average spin in a fixed side-$r$ cube and $f_r$ its uniform probability weights. By translation symmetry $\mathbb E_0 Y_r\cdot U=\mathbb E_0|U|^2$, so
$$
 \mathbb E_0|U|^2=\mathbb E_0|Y_r|^2-\mathbb E_0|Y_r-U|^2
 \ge \mathbb E_0|Y_r|^2-2(f_r,G_L f_r)/\beta
$$
by (3), since $G_L$ kills constants. At a regular bond parameter the first term tends to $\mu(|Y_r|^2)\ge m^2$. The Green term tends to $2(f_r,G f_r)/\beta$, which goes to zero as $r\to\infty$ by Fourier dominated convergence (the squared characteristic functions tend to zero almost everywhere). Hence $b_0^2\ge m^2$ and (5) gives the improvement. Moreover $\beta m^2\ge\beta-2G(0)$ by [2, Proposition 1.2] with the specified selection convention.

## 6. Upper bound, including exceptional parameters

Distribute the twist evenly over the longitudinal edges by a change of angles linear in axial position. At zero twist let $C,T$ denote the sums of longitudinal cosines and directed sines respectively over the $L^3$ edges, including those touching the end planes. Differentiating twice gives
$$
 \rho_L=\beta L^{-3}\mathbb E C-\beta^2 L^{-3}\operatorname{Var}T .\tag{7}
$$
The power of $L$ includes the extra $1/L$ in the question. At a regular bond parameter $L^{-3}\mathbb E C\to c$. For the variance apply the packing argument of [1, twist.md], now with the bulk convergence established above.

Fix $l$. Pack side-$l$ cubes at spacing $l+1$ in all three directions avoiding a fixed boundary layer at the faces and transverse seams. Conditional on all remaining spins, the cube interiors are independent; no bond touches two of them. Thus $\operatorname{Var}T$ is bounded below by the sum of the expectations of the conditional variances of their touching currents. Each conditional variance is a bounded continuous function of the neighboring spins, invariant under common rotation, by a finite Gibbs integral. Average the inequality over the $(l+1)^3$ grid offsets, then take the liminf in $L$ after dividing by $L^3$. Only $O_l(L^2)$ possible cube positions were lost, so the lower bound is $v_l/(l+1)^3$. Supremizing gives $\limsup_L\rho_L\le K_*$ at regular parameters.

Finally $v_l$ is continuous from the right by Section 5 (the conditional kernel is jointly continuous in the finitely many angles and parameter). Hence $K_*$, an infimum over $l$ of right-continuous functions, is upper semicontinuous from the right. Section 2 gives monotonicity of $\rho_L$ in $\beta$: write the pinned system as interactions with fixed twist coefficients on the final longitudinal edges, dropping constants. For any $\beta_j\downarrow\beta$ of regular bond parameters, available by convexity,
$$
 \limsup_L\rho_L(\beta)\le\limsup_L\rho_L(\beta_j)\le K_*(\beta_j).
$$
Taking the upper limit in $j$ proves (1) even at the exceptional points. Also $v_1>0$: given its neighbors, the central angle has strictly positive density, and the sum of the two directed sines is nonconstant unless the two longitudinal neighbor angles coincide, a null event. Thus $K_*<\beta c$.

This proves the theorem. There is no interchange of the stiffness and information limits. In particular the conditional variance bound need not account for the whole macroscopic current variance, and no matching bound on the sharp transverse fluctuations in [1] has been proved here.

## 7. A smaller low-temperature interval

There is a useful quantitative improvement even if the pressure has exceptional temperatures. Put $g=G(0)$. For **both** sequences in Section 1, every size accumulation value $D$ satisfies
$$
 \beta-g-o(1)\ \le D\le\ \beta-\tfrac16+o(1)
 \qquad(\beta\to\infty).\tag{8}
$$
The size limits come first. Indeed [2, Corollary 1.4] gives $m=1-g/(2\beta)+O(\beta^{-2})$ for two spin components. Therefore the stronger lower bound at regular parameters is $\beta-g+o(1)$. For any large $\beta$ choose a regular $\beta'$ strictly between $\beta-1/\beta$ and $\beta$ and use monotonicity of $\rho_L$; the information lower bound already applies directly. The selection causes no ambiguity in $m$ because the positive-field mean is the field derivative and its right limit at zero is unique.

For the upper bound use [2, Corollary 1.5]: the rescaled transverse component converges on fixed finite sets to the Gaussian free field with covariance $G$. Second moments of its increments converge by uniform integrability from [2, (5)]. Thus
$$
 \liminf_{\beta\to\infty}\beta(1-c)
 \ge \lim_{\beta\to\infty}\frac{\beta}{2}\mu[(S_{e_1}^{(2)}-S_0^{(2)})^2]
 =G(0)-G(e_1)=1/6 .
$$
Here $1-c$ is half the expected squared Euclidean spin difference, and the last identity is the lattice Green equation. Together with $K_*\le\beta c$ this gives (8). The argument holds for every sequence of selected states; their invariant local moments already agree.

For scale, $g<0.2529$, so the limsup of the absolute difference of the two endpoints of the proposed identity (allowing any stiffness accumulation point) is less than $0.0863$ as $\beta\to\infty$. This does not show a vanishing difference. Here is an elementary numerical certificate, sharpening the tail estimate of [1, capacity.md]. With $\chi(k)=\frac13\sum_i\cos k_i$ and normalized Brillouin-zone integration, symmetry under shifting all three coordinates by $\pi$ gives
$$
 g=\tfrac16\sum_{n\ge0} p_{2n},\quad
 p_{2n}=\int\chi^{2n}=
 \frac{\binom{2n}n}{36^n}\sum_{j=0}^n\binom nj^2\binom{2j}j.
$$
Pair the signs before the geometric expansion and count the walks that balance every coordinate, grouping $2j$ steps in two axes. The sum through $n=100$, including $1/6$, is below $0.24499$ by the integer calculation in [green.py](green.py).

On $\chi\ge0$, bound $\chi^{2n}\le e^{-2n(1-\chi)}$, then drop the restriction and double. Thus $p_{2n}\le2 H_n^3$, where changing variables to $y=\sin(k_1/2)$ on $[0,\pi]$ gives
$$
 H_n=\frac2\pi\int_0^1 e^{-4ny^2/3}\frac{dy}{\sqrt{1-y^2}}
 \le\sqrt{\frac{3}{4\pi n}}\left(1+\frac3{8n}\right)+e^{-2n/3}.
$$
Up to $1/\sqrt2$ use $(1-y^2)^{-1/2}\le1+y^2$ and extend the Gaussian integrals to infinity. For the remainder bound the exponential at the split and use that the original measure has mass one.

For $n\ge100$ use $\pi>3.14$ and $\sqrt n e^{-2n/3}<10^{-4}$ (decreasing, and $e^{200/3}>2^{66}$) to obtain $H_n<0.491/\sqrt n$. The tail after 100 including $1/6$ is at most $4(0.491)^3/60$ by integral comparison, giving the stated bound.

## References

1. X. Zhang and Z. Cui, [PC-90223, proposal #2331](https://github.com/OpenRSI-Foundation/physics-commons/issues/2331), [earlier bounds, current correction and three hypotheses](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/710ed879a7c1dce42041d4cac57a6fcee3f3a242/compass).
2. A. Giuliani and S. Ott, [Low temperature asymptotic expansion for classical O(N) vector models](https://arxiv.org/pdf/2302.07299v1), Propositions 1.1–1.2 and Corollaries 1.4–1.5.
3. M. Biskup, [Reflection Positivity and Phase Transitions in Lattice Spin Models](https://arxiv.org/pdf/math-ph/0610025v2), §5.2, Theorem 5.6.
4. J. Ginibre, [General formulation of Griffiths’ inequalities](https://doi.org/10.1007/BF01646537), publisher abstract, background.
5. A. Messager, S. Miracle-Sole and C. Pfister, [Correlation inequalities and uniqueness of the equilibrium state for the plane rotator ferromagnetic model](https://doi.org/10.1007/BF01624786), publisher abstract, background.
6. G. Xun, R. Masaoka, W. Cao and H. Watanabe, [Local-channel inequivalence within analytic symmetry-broken phases](https://arxiv.org/pdf/2611.26139v1), (94)–(96) and Supplemental Material §VIII.
