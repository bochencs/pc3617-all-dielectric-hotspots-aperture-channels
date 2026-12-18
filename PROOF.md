# Electric hot spots and power through an aperture in bounded-index dielectrics

## Results

Fix a vacuum wavenumber $k_0=2\pi/\lambda_0>0$ and an index ceiling $n_{\max}>1$. Allow the structure to extend beyond a nonempty open planar aperture. The three conclusions below use different structures.

1. **Bound mode.** For every finite count and every positive target volume there is one square-integrable mode with that many separate local electric maxima in the aperture, all below the target in the positive all-space mode-volume definition. A radial dielectric mirror provides confinement. Each peak is formed by finitely many smooth dielectric shells and a central smooth perturbation.
2. **Leaky mode.** The reciprocal-residue packing construction transfers to the positive electric energy in a bounded region enclosing the resonator. We give an independent smooth construction and show explicitly why high quality factor alone gives no universal conversion constant. The ordinary all-space integral diverges for these resonances.
3. **Power channels.** There is no finite uniform dimension bound of the stated kind, even for a fixed disk. For each prescribed finite dimension and each positive tolerance we construct a finite dielectric with vacuum exterior. A subspace of incoming waves from below delivers arbitrarily close to unit power above, with arbitrarily close to unit signed aperture flux and arbitrarily small absolute normal flux outside. All three tests hold on the entire complex unit sphere of the subspace. This rules out an area law at the diffraction scale for the proposed tests.

The third result requires a separate construction. A dielectric stack enhances one parity of a standing field and suppresses the other. Two thin layers of opposite contrast relative to the interior then redistribute the transmitted flux across the plane. The resulting divergence term can cancel the incident flux outside the disk for a whole subspace. The far-field normalization, the transmitted power and the absolute value in the bypass test are essential to this argument.

These questions originate in [Miller and Monticone, §5.6, OQ 14](https://arxiv.org/abs/2605.24738). We specify the measurement and port conventions in the corresponding sections. Symbols used for the modal problem are local to §§1–2. Section C uses its own length scale and coordinates.

We use scalar real permittivity $1\leq\epsilon\leq n_{\max}^2$, unit relative permeability, time convention $e^{-i\omega t}$, vacuum light speed and impedance one, and nondispersive electric energy.

## 1. A closed dielectric resonator

**Claim.** Given $n_{\max}>1$, $k_0>0$, a nonempty relatively open planar patch $P$, $J\geq1$ and $v_*>0$, a single source-free Maxwell mode at $k_0$ with finite total energy can have $J$ distinct strict local maxima of $\epsilon|E|^2$ in $P$ with
$$
V_e(x)=\frac{\int_{\mathbb R^3}\epsilon(y) |E(y)|^2\,dy}{\epsilon(x)|E(x)|^2}<v_*.
$$
The same observation balls also contain strict maxima of $|E|^2$ satisfying this inequality. Their exact positions can differ. The construction uses an **infinite** concentric dielectric mirror and a modified core. No full three-dimensional spectral gap is assumed.

### 1.1. Radial spectrum

Set $a=1/\epsilon$, $\lambda=k^2$. Solve $\operatorname{curl}(a\operatorname{curl}H)=\lambda H$, $E=(i/k)a\operatorname{curl}H$. In the sector of azimuthal, axisymmetric magnetic fields $\operatorname{div}H=0$ and the curl form domain $V$ is $H^1$ in this sector by the Fourier curl-div identity. In this proof the norm squared on $V$ is $\|H\|_2^2+\|\operatorname{curl}H\|_2^2$. For axisymmetric $a$, testing on this sector suffices. Average test fields over rotations and retain the azimuthal component, since the curl of a meridional field is azimuthal and conversely. These projections are bounded by rotation and reflection symmetry.

For radial $a$ expand $H$ in $u(r)X_l/r$ with $X_l=\hat r\times\nabla_S Y_{l0}/\sqrt{l(l+1)}$, $l\geq1$, using real normalized spherical harmonics. These are the azimuthal part of the vector spherical harmonic basis. The squared norm is $\int |u|^2dr$. Curl has radial and tangential coefficients of magnitudes $\sqrt{l(l+1)}|u|/r^2$ and $|u'|/r$ in the corresponding unit angular bases. Thus the self-adjoint radial operator $A_l$ has form
$$
B_l(u,u)=\int_0^∞ a(r)(|u'|^2+l(l+1)r^{-2}|u|^2)\,dr,\qquad u\in H^1_0(0,∞).
$$
Hardy's inequality gives the stated domain by closure.

The radial coordinate in the following design uses an auxiliary length unit. We return to the specified wavenumber by dilation at the end of §1.5. Choose $1<n_2<n_1<n_{\max}$ and $1<n_b<n_{\max}$. Use $a_b=n_b^{-2}$ up to a large radius $R$. From $R$ onward repeat layers of index $n_j$ and thickness $\pi/(2n_j)$ in order $1,2$. For the auxiliary tail equation $-(au')'=\lambda u$ at $\lambda=1$ the layer matrix on $(u,au')$ is
$$
\begin{pmatrix}0&n_j\\-1/n_j&0\end{pmatrix}.
$$
The period matrix has diagonal entries $-n_2/n_1,-n_1/n_2$ and zero off-diagonal. The Dirichlet ray is unstable. The Dirichlet half-line starting at any period boundary has a gap about one. For real $\lambda$ close to one the period matrix has simple multipliers inside and outside the unit circle, and its decaying ray remains transverse to the Dirichlet ray. The Green kernel is the left Dirichlet solution at the smaller radius times the decaying solution at the larger, divided by their nonzero flux Wronskian up to sign. Geometric powers of the multipliers and bounded within-period transfer give $C e^{-c|r-r'|}$, hence a bounded inverse.

Take $h>0$ small so $[1-4h,1+4h]$ lies in this gap and is positive. Put a Dirichlet cut at a period boundary $L_l=O(R+l+1)$ so far out that $a l(l+1)/r^2\le h$ beyond it. By bounded perturbation the split outer spectrum has distance at least $3h$ from one. The inner operator has at most $C L_l+1$ eigenvalues below $1+3h$, by comparison with the constant-coefficient Dirichlet Laplacian. The spectral subspace of the unsplit $A_l$ in $[1-2h,1+2h]$ has dimension at most that count plus one. Otherwise impose $u(L_l)=0$ and orthogonality to the listed inner eigenfunctions. A nonzero surviving vector belongs to the domain of the split operator with identical action, by restricting the weak equation to tests vanishing at the cut. It would satisfy both $\|(A_l-1)u\|\leq 2h\|u\|$ and $\|(A_l-1)u\|\geq3h\|u\|$. The count holds also with a small radial perturbation in the core. In the open interval there are only isolated eigenvalues, simple by radial uniqueness and the regular condition at zero.

Take $R$ large enough that $A_1$ has an eigenvalue $\lambda_0$ within $h/2$ of one. Multiply $\exp(i n_b r)$ by a fixed nonzero smooth bump of $r/R$ supported in $(1/3,2/3)$. The residual at one divided by the norm is $O(R^{-1})$. Apply the spectral theorem and the count above.

### 1.2. Choice of frequency

Let $b\geq0$ be smooth and radial in a fixed annulus strictly inside the core, separated from zero and vanishing outside the annulus. Vary $a_t=a+t b$ for small real $t$. In each degree the inverse at $-1$ is analytic by a form-norm Neumann series. Contour projection around an isolated simple eigenvalue gives an analytic eigenvalue and eigenvector locally, by projecting a nonorthogonal vector and normalizing. The derivative for a normalized real eigenfunction is
$$
\int b(r)\big(|u'|^2+l(l+1)r^{-2}|u|^2\big)\,dr.
$$
It is positive for the dipole for nonzero $b$. Whenever another degree is coincident at $t=0$, the two weights are distinct analytic functions in the core, since the regular radial Bessel solution has leading behavior $c_l r^{l+1}$, $c_l\ne0$. Take $b$ to be a fixed bump positive inside the annulus times $1+w$ for $w$ smooth on its closure with sup norm below $1/2$. Each derivative equality excludes one closed hyperplane with empty interior. Baire's theorem on this open subset of the smooth Fréchet space permits a single $b$ avoiding all of them.

Take an interval about zero on which the dipole branch $\lambda(t)$ from $\lambda_0$ has positive derivative, $|\lambda(t)-1|<h$ and material bounds have strict margins. For each $l>1$ the set of coincidences with this branch has no interior accumulation. The local contour argument applies at every coincidence by simplicity and the gap count. An accumulation forces analytic identity on a neighborhood, persisting to any interior endpoint by norm resolvent continuity and simplicity. Identity throughout is excluded at zero by choice of $b$ or absence of coincidence there.

For the original $A_l$ at $t=0$, the measures within $(1-h,1+h)$ of the sets at distance less than $l^{-4}$ from the spectrum are summable over sufficiently large $l$, by the $O(R+l+1)$ count. Thus almost every $\lambda$ in the interval has
$$
\operatorname{dist}(\lambda,\sigma(A_l))\geq l^{-4}\quad\text{for all sufficiently large }l.
$$
Choose $t$ as small as needed below with this property for $\lambda=\lambda(t)$, outside the countably many coincidences. The positive derivative permits such choices since the parameter map is locally bi-Lipschitz. The cutoff in $l$ may depend on the choice.

### 1.3. Local sources at a possibly accumulating eigenvalue

Let $D$ be a fixed concentric ball strictly inside $R$ containing the support of $b$ and the future modifications. At high degrees the inverse of $A_l-\lambda$ at $t=0$ takes functionals $v\mapsto\int_D F\cdot\overline{\operatorname{curl}v}$ to $V$ with bound $C\|F_l\|_2$ **independent of degree**, where $F_l$ denotes the corresponding two angular components.

Indeed the spectral theorem first gives a bound $C l^4$ from form dual to form domain since $\sup_{s\in\sigma(A_l)}(1+s)/|s-\lambda|\le C l^4$. Take arbitrary unit form-dual data $f$ with solution $w$. For a fixed smooth radial cutoff $\chi$ supported inside $R$, test with $\chi^2 w$. This gives
$$
B_l(\chi w,\chi w)-\lambda\|\chi w\|^2
=\Re f(\chi^2 w)+\int a|\chi'|^2 |w|^2.
$$
At large $l$ the left side controls $\|\chi w\|_V^2$ by the centrifugal term. The first right term is bounded by $C\|\chi w\|_V$. For a slightly larger cutoff $\widetilde\chi$ equal to one on the support of $\chi$, $\|w\|_{L^2(\operatorname{supp}\chi')}\le C l^{-1}\|\widetilde\chi w\|_V$. Thus
$$
\|\chi w\|_V\le C+C l^{-1}\|\widetilde\chi w\|_V .
$$
Five nested applications, starting with a cutoff equal to one on $D$, absorb the polynomial growth. All constants are uniform for $|\lambda-1|<h$ once $l$ is sufficiently large and the distance estimate holds. Pairing the original functional against $w$ proves the global claim by duality and symmetry. Orthogonality permits summation over these degrees.

Consequently $t b$ is a small perturbation on the high-degree sum by Neumann series on $V$ if $|t|$ was chosen below a fixed positive constant. The bound is independent of where the high-degree sum starts. Radial $b$ preserves each degree. In the finitely many lower degrees take the ordinary resolvent at this $t$, reduced on the dipole by removing the normalized real eigenvector $H_*$ of $a_t$. There are no other coincidences. This gives a bounded real operator $S:L^2(D)^3\to V\cap H_*^\perp$ solving
$$
(B_{a_t}-\lambda)(S F,v)=\int_D F\cdot\operatorname{curl}v\qquad(v\perp H_*),
$$
where $B_c(H,v)=\int c\operatorname{curl}H\cdot\operatorname{curl}v$, and the scalar product multiplying $\lambda$ and defining orthogonality is in $L^2$. Only real magnetic fields are needed here.

### 1.4. Maintaining an exact mode

For small real axisymmetric $p$ in $L^∞$ supported in a central ball disjoint from the tuning annulus, seek coefficient $a_t+p+\tau b$ and $H=H_*+u$, $u\perp H_*$. Solve
$$
u+S((p+\tau b)\operatorname{curl}H)=0,\qquad
\int_D(p+\tau b)\operatorname{curl}H\cdot\operatorname{curl}H_*=0 .
$$
At zero the derivative in $(u,\tau)$ is triangular with diagonal identity and $\int b|\operatorname{curl}H_*|^2>0$. The implicit function theorem gives a real branch on a sup-norm ball. The two equations give the full weak equation by testing the orthogonal complement and $H_*$ separately. The electric integral equals $\|H\|_2^2$ by the form equation and is uniformly bounded.

If $p$ changes to $p'$ within a sufficiently small ball, then
$$
\|H'-H\|_V+|\tau'-\tau|+\|E'-E\|_2
 \le C\|(p'-p)\operatorname{curl}H\|_2 .                         \tag{1}
$$
Subtract the equations, using the old solution in the coefficient difference. The averaged derivative in $(u,\tau)$ is uniformly close to the invertible derivative at zero. The formula for $E$ gives the last term.

### 1.5. A smooth insertion with scale-independent gain

Place the symmetry axis in $P$ locally, and call the axial unit vector $e$. At any chosen axial point $x$ still surrounded by the homogeneous material $\epsilon_b=n_b^2$, assume $E(x)=A e\ne0$. This holds on a short initial interval since the regular dipole $u=c r^2+O(r^4)$ has nonzero axial curl at the center. Replace $\epsilon_b$ in the ball of radius $\rho$ by
$$
\epsilon_b(1+\delta h((\,\cdot-x)/\rho)),
$$
where $h$ is a fixed smooth axisymmetric function supported strictly inside the unit ball and $\delta>0$ is small. Apply the exact retuning in §1.4. For the new field $E_\rho$,
$$
E_\rho(x+\rho y)/A\ \longrightarrow\ W_\delta(y)
\quad\text{in } C^2_{\mathrm{loc}},
\qquad \operatorname{curl}W_\delta=0,\quad
\operatorname{div}((1+\delta h)W_\delta)=0,\quad W_\delta-e\in L^2(\mathbb R^3).
\tag{2}
$$
Indeed the change in (1) is $O(\rho^{3/2})$ for the fixed old field, so the rescaled difference is bounded globally in $L^2$. The old field tends locally to the constant $A e$. On each fixed rescaled compact set the new field $U=E_\rho(x+\rho y)/A$ satisfies
$$
-\Delta U=\rho^2\lambda\epsilon_b(1+\delta h)U+
\nabla(\nabla\log(1+\delta h)\cdot U).
$$
Interior elliptic estimates applied first in $H^{-1}$ and then successively in integer Sobolev norms give compactness in $C^2$ on smaller balls. The rescaled curl tends to zero locally since $\operatorname{curl}E_\rho=i k H_\rho$, the old $H$ is smooth here, and (1) also bounds the rescaled magnetic difference. The rescaled divergence equation is exact. A curl-free $L^2$ difference belongs to the closed gradient subspace by Fourier transform. If $P_\nabla$ is the orthogonal projection onto this subspace, the limit has
$$
W_\delta-e=-\delta P_\nabla(hW_\delta).
$$
This is uniquely solvable by a geometric series, proving (2) for the entire family. On $H^5$, multiplication by $h$ is bounded and the projection has norm one. Hence the Neumann series for $W_\delta-e$ with forcing $-\delta P_\nabla(he)$ gives a $C^2$ expansion. In particular, with $h=\Delta g$ for smooth compactly supported $g$,
$$
 W_\delta=e-\delta\nabla\partial_z g+O_{C^2}(\delta^2),             \tag{3}
$$
where $z=y\cdot e$. This uses $P_\nabla((\Delta g)e)=\nabla\partial_zg$.

For amplification use $g=(s^2/4-z^2/2)\chi(y)$ with $s^2=|y|^2-z^2$ and $\chi$ a smooth radial cutoff equal to one on the half ball and supported strictly inside the unit ball. The polynomial is harmonic. Thus the insertion occupies only a shell, and (3) gives $W_\delta(0)=(1+\delta)e+O(\delta^2)$. Choose $\delta$ once so small that both this profile and the terminal profile below respect the sup-norm restriction and material bounds. By (2) each sufficiently small shell increases the field magnitude at its center by at least $1+\delta/2$, leaving homogeneous material there. The next shell can be wholly inside the empty center. Every finite number of these shells uses disjoint supports, so the same sup-norm restriction holds independently of their count.

For the terminal insertion use $g=(s^2 z^2+z^4)\chi$. Inside the half ball the first variations of $|W_\delta|^2$ and $(1+\delta h)|W_\delta|^2$ are respectively
$$
 -2\partial_z^2g=-4s^2-24z^2,\qquad
 \Delta g-2\partial_z^2g=-2s^2-8z^2 .
$$
The errors are $O(\delta^2)$ in $C^2$. Thus both functions on the closed ball of radius $1/3$ are strictly concave, with boundary values strictly below the value at zero. These strict inequalities persist for sufficiently small physical radius by (2). Each has a unique interior maximum, axial by rotational symmetry, with electric density at least $\epsilon_b|A|^2/2$ for small enough $\delta,\rho$.

Choose $J$ distinct initial centers with disjoint neighborhoods inside the homogeneous core, on the indicated interval and with projections in the patch. At each center in turn, use finitely many shells and a terminal insertion. At the other centers the field change tends to zero in $C^2$ on smaller fixed neighborhoods by (1) and interior estimates for the unchanged smooth local equation. Preserve nonvanishing at future centers and strict concavity, boundary gaps and strict target margins at completed ones at every step. This is compatible with any finite gain required at the current center since its factor is bounded away from one independently of the chosen radius. The denominator can therefore exceed any finite target at every peak, while the numerator is bounded by §1.4. Finally dilate lengths by $\sqrt{\lambda}/k_0$, multiplying mode volumes by its cube. Choose the initial centers near the origin of the dilation in $P$ and use this known factor in the target. This proves the claim.

## 2. Positive stored electric energy for leaky modes

For a leaky pole at $k$ with $\Re k>0>\Im k$ use $Q=\Re k/(-2\Im k)$. For a spatially bounded observation region $B$ use the positive measure $\epsilon |E|^2\,dx$ restricted to $B$, with mass $W_B$. A natural choice is the ball containing a spherical resonator and its internal modifications. This specifies the integration region, which is essential for a radiating mode. Write $\mathcal N$ for the reciprocal normalization in D. Wang, [Electric-field hotspot packing and power channels in dielectric media](https://hexagonmath.org/pdf/2611.00438v1), equations (76)–(77). At a simple pole in the chosen symmetry sector the electric Green residue is $-E\otimes E/(2k\mathcal N)$. Its normalization is bilinear, with no complex conjugation.

**Transfer for the packing family.** In the notation of that paper one has identically
$$
\frac{W_B}{\epsilon(x)|E(x)|^2}
=\frac{W_B}{|\mathcal N|}\frac{|\mathcal N|}{\epsilon(x)|E(x)|^2}.
$$
In Wang's proof of Theorem 5.6, fix the high-$Q$ sphere and the finite number and positions of the tips, then fix the sufficiently small cone contrast. Along the *rounding* limit Lemma 5.5 supplies local $L^2$ convergence with $\mathcal N=1$ to a nonzero sharp-tip mode. The material multipliers converge almost everywhere and are uniformly bounded. Thus $\sqrt{\epsilon_\rho}E_\rho\to\sqrt{\epsilon}E$ in $L^2(B)$ by the triangle inequality and dominated convergence. The mass converges to a finite positive number if $B$ contains the device. This also holds for the material ball scaled along with the final dilation, by change of variables and the $s^{-3/2}$ normalization in that proof. Therefore Corollary 5.7 yields arbitrarily small **positive** electric volumes for all its peaks, at any prescribed lower bound on $Q$. The region can be any fixed bounded neighborhood of the device before dilation. There is no required uniformity in the number of tips or in the chosen lower bound on $Q$. Sending $Q$ to infinity is possible by choosing a new rounding scale after each choice of sphere. The same conclusion applies to a peak selected by maximizing $\epsilon|E|^2$ on each closed observation ball with one-sided traces, since the collars stay bounded there. Axisymmetry permits rotation to the plane through the axis.

For the all-space integral the outgoing field has an $e^{ikr}/r$ far field with $\Im k<0$. A nonzero outgoing coefficient already gives divergent electric energy, by projection on that spherical harmonic. In the family above all exterior coefficients cannot vanish. Otherwise the field is zero in the exterior, and vanishing tangential Cauchy data propagate zero through the smooth interfaces of each rounded connected piecewise homogeneous device by extension by zero and interior Helmholtz uniqueness. No limit in $Q$ assigns a finite all-space integral to any such mode.

### 2.1. Why high quality factor alone is insufficient

Even the ratio $W_B/|\mathcal N|$ for the material ball has no universal upper bound at high $Q$ under the index constraint. We compute it on the dipole sphere poles of Wang's Lemma 5.3. First use radius one and a fixed algebraic index $1<n<n_{\max}$. Put
$$
b=\tfrac12\log((n+1)/(n-1)),\qquad n k_m=\pi(m+1/2)-i b+O(m^{-1}).
$$
These simple poles in the axisymmetric electric sector have $Q\to∞$. In the notation of §1.1 choose the radial magnetic amplitude
$$
 u(r)=\psi_1(n k_m r)\quad (r\le 1),\qquad
 u(r)=C_m \xi_1(k_m r)\quad (r\ge 1),
$$
where $\psi_1(z)=\sin(z)/z-\cos z$ and $\xi_1(z)=-e^{iz}(1+i/z)$. Continuity of $u$ gives $C_m=O_n(1)$ and the pole condition is continuity of $a u'$.

We justify the reciprocal normalization used in this computation. Continue the exterior radius along $\Gamma=1+e^{i\pi/4}[0,∞)$, where outgoing solutions at and near $k_m$ decay for large $m$. Use the interior interval and this ray for bilinear integrals. For a smooth electric source supported strictly inside the sphere with the same angular type, solve at nearby $k$ by the outgoing resolvent, obtaining $E_k$. Pair its equation with the pole field $E$ and subtract the pole equation paired with $E_k$. Angular separation reduces exterior integration by parts to ordinary radial differentiation on the ray. Tangential $E$ and tangential curl agree at radius one for each field, so the two boundary terms there cancel. The remote term vanishes exponentially. Consequently
$$
 \int E\cdot f=(k_m^2-k^2)\int_{[0,1]\cup\Gamma}\epsilon E\cdot E_k\,d^3x .
$$
Here $d^3x$ denotes $r^2 dr\,d\Omega$ including on the ray. Choose $f$ with nonzero pairing. Taking the Laurent coefficient using the quoted Green residue gives $\mathcal N=\int\epsilon E\cdot E\,d^3x$. The pole limit commutes with the ray integral since the exterior radial function is an outgoing Hankel function times a meromorphic amplitude and has uniform exponential decay after removing the pole. Using $E=(i/k_m)a\operatorname{curl}H$ and integrating the radial equation by parts gives
$$
 \mathcal N=-\int_{[0,1]\cup\Gamma}u^2\,dr.
$$
The exterior integral is $O_n(1/|k_m|)$ by exponential decay on the ray. On the interior, $\psi_1(n k_m r)$ differs from $-\cos(n k_m r)$ in $L^2(dr)$ by $O_n(|k_m|^{-1/2})$ by splitting at $r=|k_m|^{-1}$. Integrating the complex square gives $|\mathcal N|\to1/2$.

In contrast,
$$
 W_B=\int_0^1\left(|\psi_1'(n k_m r)|^2+
 \frac{2|\psi_1(n k_m r)|^2}{|n k_m r|^2}\right)\,dr
 \longrightarrow \frac12\int_0^1\cosh(2br)\,dr .
$$
The same split bounds the second term by $O_n(|k_m|^{-1})$ using $\psi_1(z)=O(z^2)$ near zero. The derivative differs from $\sin(n k_m r)$ by $O_n(|k_m|^{-1/2})$ in $L^2$. Use $|\sin(x+iy)|^2=(\cosh(2y)-\cos(2x))/2$. Hence
$$
 \lim_{m\to∞} W_B/|\mathcal N|=\sinh(2b)/(2b).
$$
This exceeds one, and becomes arbitrarily large for algebraic $n\downarrow1$. First choose $n$, then $m$. Dilation to the prescribed real frequency preserves both $Q$ and the ratio. Thus the transfer established above uses local convergence of a particular family. High $Q$ by itself does not imply asymptotic equality of the two normalizations.

### 2.2. Independent construction for leaky modes

For completeness we give the pole and perturbation details needed to reproduce positive-energy packing without assuming the tip analysis of the cited result. We follow the sphere and reciprocal-residue method of Wang, §§5.1–5.3, and use the smooth insertions of §1.5.

**Sphere poles.** Work in the axisymmetric electric sector (meridional $E$, azimuthal $H$). For degree $l$, continuity of $u$ and $a u'$ at the unit sphere gives
$$
 D_l(k)=n\psi_l(nk)\xi_l'(k)-\xi_l(k)\psi_l'(nk)=0.
$$
Here the functions and sphere conventions are developed in §C4 below, continued to complex arguments. We recall the simplicity argument to avoid a generic-pole assumption. Split $\psi_l$ into the half sum of the two Riccati–Hankel solutions, whose polynomials multiplying the outgoing and incoming exponentials are conjugate on the real axis. Factoring out $e^{ik}$ expresses $D_l$ as $C_+(k)e^{ink}+C_-(k)e^{-ink}$ times $e^{ik}$, with rational $C_\pm$ over algebraic numbers. Both cannot vanish at a nonzero point by the Wronskian of the two interior solutions and nonvanishing of the exterior Cauchy vector. Thus at a root $e^{2ink}=R_l(k)=-C_-(k)/C_+(k)$. Substituting $1+i l(l+1)/(2k)+O(k^{-2})$ for the outgoing polynomial in §C4 gives
$$
 R_l(k)=(-1)^l\frac{n+1}{n-1}
       \left(1-\frac{i l(l+1)}{nk}+O(k^{-2})\right).
$$
Distinct degrees give distinct rational functions. A common root, or a multiple root satisfying $R_l'=2inR_l$, would be algebraic, since the latter rational identity also cannot hold identically. This contradicts the Hermite–Lindemann theorem that the exponential of a nonzero algebraic number is transcendental. For $l=1$ the leading constant gives the centers $(\pi(m+1/2)-ib)/n$ of §2.1. On a circle of radius $C/m$ about each center the change of the exponential from its central value has modulus at least $c C/m$ for fixed $C$ and sufficiently large $m$. The rational correction is bounded by $C'/m$ with $C'$ independent of fixed $C$ for sufficiently large $m$. Rouché's theorem gives precisely the poles used there.

**Simple root in the volume equation.** For $k\ne0$ restrict electric fields to a fixed ball containing the sphere. Put $\chi=\epsilon-1$ supported in the sphere and let
$$
 K(k)=(k^2 I+\nabla\nabla^T)\frac{e^{ik|x|}}{4\pi |x|}*,
 \qquad L(k)=I-K(k)\chi
$$
with zero extension before convolution. The scalar fundamental solution identity shows that the nullspace gives exactly the outgoing electric fields by extension with the same convolution. Conversely the difference from that extension would solve the homogeneous vacuum equation globally, regular at zero and outgoing, hence zero by the radial Wronskian. Here outgoing at complex $k$ means the continued Hankel branch. Write $K=-P_\nabla+K_c$ with compression understood. The remainder has kernel $O(|x-y|^{-1})$ locally uniformly and is analytic and Hilbert–Schmidt, by expanding the exponential after subtracting the static Hessian. The operator $I+P_\nabla\chi$ is invertible for $\chi\ge0$, since $I+\sqrt\chi P_\nabla\sqrt\chi\ge I$ and $(I+AB)^{-1}=I-A(I+BA)^{-1}B$. All operators preserve the symmetry sector by rotations and reflections. Thus $L$ is Fredholm of index zero.

At the indicated homogeneous pole $k_*$ the kernel is one-dimensional by angular separation. If $L'(k_*)E$ were in the range of $L(k_*)$, an affine vector $E(k)=E+(k-k_*)E_1$ would satisfy $L(k)E(k)=O((k-k_*)^2)$. Its outgoing extension $K(k)\chi E(k)$ then solves the Maxwell equation through first order, since the equation error is $k^2\chi L(k)E(k)$ up to sign. More explicitly, the constant and linear coefficients of the electric extension and of its curl divided by $ik$ obey the two Maxwell equations coefficient by coefficient with no surface sources. Their tangential traces match at both orders by the distributional equations. In degree one the radial magnetic coefficients therefore agree through first order with regular interior and outgoing exterior solutions with affine amplitudes. Indeed subtract the frequency derivative of the order-zero Bessel solution from the order-one solution on each side. The remainder solves the homogeneous radial equation and has the respective regular or outgoing character, the latter also following by differentiating the exterior Hankel expansion of the convolution. This gives a nonzero kernel vector of the two-by-two matching matrix continuing to first order, forcing $D_1'(k_*)=0$ by multiplication by the adjugate. The contradiction proves transversality.

**Retuning and normalization.** Choose a bounded linear functional $\ell$ with $\ell(E)=1$, after scaling. The derivative in $(E,k)$ of $(L(k)E,\ell(E)-1)$ is invertible by the one-dimensional kernel, index zero and transversality. The implicit function theorem applies to all sufficiently small axisymmetric $L^∞$ perturbations of the sphere's interior permittivity. Shrink this ball so $Q$ stays above the chosen target, $\Im k<0$, and the derivative remains invertible. Subtracting two equations as in §1.4 gives
$$
 |k'-k|+\|E'-E\|_{L^2(B)} \le C\|(\chi'-\chi)E\|_{L^2(B)} .
$$
Here primes on parameters and fields distinguish the new solution. On fixed balls the magnetic difference has the same bound since curl kills the Hessian and the differentiated scalar kernels are locally integrable. This proves (2) for the leaky family as well, with the global $L^2$ difference replaced by the bound on a fixed ball about the point. After rescaling those balls exhaust space with uniform squared difference bound, so the limit difference is still in $L^2(\mathbb R^3)$. Complex axial amplitudes cause no change after division by $A$.

For the normalization let $d=-\int\chi E\cdot K'(k)(\chi E)$. Symmetry of the kernel under transpose shows that $\int\chi E\cdot(\,\cdot\,)$ annihilates the range of $L(k)$ and is nonzero since $\chi E$ cannot vanish. Transversality gives $d\ne0$. Inverting the operator on a complement of the kernel and then the remaining scalar equation gives a simple inverse pole with residue $E\otimes(\chi E)/d$. Indeed the derivative of the remaining scalar equation is $d$, as the complementary correction is annihilated by the left null functional at the pole. The electric resolvent for an additive source is $L(k)^{-1}K(k)/k^2$. By transpose symmetry its residue is $E\otimes E/(k^2d)$, proving the convention $\mathcal N=-kd/2$ used above. Both $|\mathcal N|$ and $W_B$ are bounded on a sufficiently small perturbation ball by continuity at its center.

Starting from a dipole of arbitrarily high $Q$, the same finite sequence of disjoint smooth insertions in §1.5 therefore gives strict peaks with arbitrarily small volumes under both normalizations. Here the sup-norm ball refers to $\epsilon$ itself. In each still homogeneous central ball the insertion is directly $\epsilon_b\delta h$. Its difference estimate is $O(\rho^{3/2})$ because the old electric field is smooth there. The previous centers are protected by the same interior estimates, now with the smoothly varying frequency parameter. Indeed, on a fixed neighborhood of an old center the difference equation acquires only a source proportional to the difference of the two squared frequencies times the old smooth solution. Dilation by $\Re k/k_0$ scales both volumes by its cube and leaves $Q$ unchanged. For the reciprocal norm this follows directly by scaling the convolution kernel and its frequency derivative. This factor is bounded for the chosen branch and can be allowed for in the initial target and the choice of centers.

## C. Channels through a fixed open aperture

**Claim.** Let $D$ contain a nonempty open disk in a plane. Fix a vacuum wavenumber $k_0>0$, a real index ceiling $n_{\max}>1$, and a positive integer $N$. For every $e>0$ there is a finite lossless scalar dielectric, with index in $[1,n_{\max}]$ and vacuum exterior, and an $N$-dimensional space of incoming waves supported on the lower hemisphere for which, per unit incident power,
$$
 P_{\rm upper}>1-e,\qquad \int_D S_z>1-e,\qquad
 \int_{\Pi\setminus D}|S_z|<e.                                      \tag{C1}
$$
Here $\Pi=\{z=0\}$, the upper output consists solely of outgoing waves into the upper hemisphere, and $S=\tfrac12\operatorname{Re}(E\times\overline H)$. The inequalities hold for every complex unit vector in that space. Both port systems can be fixed in advance as the complete angular power spaces of the corresponding hemispheres.

In particular, no function of aperture, wavelength, index ceiling and fixed strictly positive tolerances can bound the dimension in general, even for any one fixed disk. This covers arbitrarily high received and passage thresholds below unity with an arbitrarily small positive bypass fraction. It also covers passage measured relative to received power. No claim about exactly zero allowed bypass or compulsory perfect transmission is needed for the failure of a uniform bound.

The starting point is the remote quarter-wave stack of D. Wang, [Electric-field hotspot packing and power channels in dielectric media](https://hexagonmath.org/pdf/2611.00438v1), §18. That author's edge circulation construction in §19 has a return flux as large as its passage and counts reflection. Here a signed change relative to an interior dielectric background redistributes an existing forward flux. The key identity is a transverse divergence. Its integral vanishes, but its integral outside the aperture cancels almost the entire incident power there. We give the radial estimates including those needed for strictly one-sided illumination.

### C1. Units and a limiting device

Choose $1<b<n_{\max}$ and $1<q<n_{\max}/b$. Measure length in units $(bk_0)^{-1}$, magnetic field in the corresponding core admittance units and power consistently. The index $m=n/b$ is relative to the core, and $s=1/b$ is its exterior value. The equations at dimensionless frequency $t$ are
$$
 \nabla\times E=itH,\qquad \nabla\times H=-it m^2 E.
$$
The auxiliary frequencies used below tend to 1. Dilation by $t$ restores frequency 1, preserving power fractions. Use an origin in $D$ and fix $d>0$ so the closed disk of radius $2d$ lies in $D$.

Let $v$ be an even complex Schwartz function on the plane with smooth Fourier transform supported in $|\xi|<1/2$. Write $K=(1+\Delta)^{1/2}$ on this band, where $\Delta,\nabla$ on planar functions are transverse. In a homogeneous unit core put
$$
 V=e^{izK}v,\quad H_t=\hat z\times\nabla V,\quad H_z=0,\quad
 E=(-i\nabla\partial_z V,i\Delta V).                              \tag{C2}
$$
Here the first entry of the electric pair and the subscript $t$ on the magnetic field denote transverse components. Indeed $\partial_z^2 V=-(1+\Delta)V$, so direct substitution gives the Maxwell equations at $t=1$. These are smooth superpositions of upward travelling plane waves. Their incident power is
$$
 P(v)=\tfrac12\int_{\Pi}\operatorname{Re}(\nabla Kv\cdot\nabla\bar v)
     =\tfrac12\int_{\Pi}|\xi|^2\sqrt{1-|\xi|^2}\,|\widehat v(\xi)|^2\,d\xi,             \tag{C3}
$$
using the unitary planar Fourier transform. Equivalently this is the squared angular incoming power norm at infinity. Indeed the plane-wave density on the sphere is smooth with support away from the equator. For a smooth density $F$,
$$
 \int_{\mathbb S^2}e^{ir\omega\cdot u}F(u)\,du=
 \frac{2\pi}{ir}\big(e^{ir}F(\omega)-e^{-ir}F(-\omega)\big)+O(r^{-2}).
$$
This follows by averaging on the circles $\omega\cdot u=h$ and integrating by parts twice in $h$. The circular average is smooth at the endpoints by the Taylor expansion in the tangent variables. Thus the incoming part is supported below and the outgoing part above. Integrating the divergence-free real flux over the lower half-ball gives (C3).

Split (C2) using $V_+=\cos(zK)v,\ V_-=i\sin(zK)v$. Subscripts on electric fields indicate **componentwise inversion parity** under $x\mapsto-x$ in three dimensions. The two magnetic parities are reversed. On the plane $E_{+,t}=0,\ H_{-,t}=0$, with subscripts $t$ on vector fields denoting tangential components.

For any real smooth compactly supported radial function $a$ on the plane, we show that the profile
$$
 2S_z^{\,*}(v)=\operatorname{Re}(\nabla Kv\cdot\nabla\bar v)
             -\operatorname{div}\big(a\,\operatorname{Im}(\Delta v\,\nabla\bar v)\big)     \tag{C4}
$$
is an $L^1(\Pi)$ limit of physical normal fluxes at the same incoming power. Convergence holds uniformly for bounded coefficients of any fixed finite family. For this statement use the auxiliary coordinates before the final dilation, whose factor tends to one. In particular the whole-plane integral equals $P(v)$.

Here are the required facts about radial layers, proved in C4–C6 below. For a fixed integer $J>0$ write $G=q^J$. Use a unit-index core out to radius $R=2\pi n$, then $J$ pairs of indices $q,1$ and respective thicknesses $\pi/(2q),\pi/2$, then one layer of index $\sqrt{s}$ and thickness $\pi/(2\sqrt{s})$, then exterior index $s$. All these are relative indices. As $n$ increases, suitable $1\le t\le1+R^{-2}$ give the following limits.

1. For the angular input of (C2) transported isometrically to the exterior, up to one common phase, the background core fields converge locally to $G(E_+,H_+)+G^{-1}(E_-,H_-)$.
2. The outgoing electric response to a core polarization $P$ of bounded $L^2$ norm supported in a fixed compact set converges in operator norm on any fixed ball in $L^2$ to
$$
 \mathcal K_G P=\operatorname{Re}\mathcal K_0 P+
        i G^2\mathcal J P_+ + i G^{-2}\mathcal J P_-,
 \qquad
 \mathcal K_0=(I+\nabla_3\nabla_3^{T})\frac{e^{i|x|}}{4\pi |x|}*,
 \qquad \mathcal J=\operatorname{Im}\mathcal K_0.                       \tag{C5}
$$
Real and imaginary parts are taken on the **kernel**, extended complex linearly. $\nabla_3$ denotes the three-dimensional gradient. The magnetic field follows by curl divided by $it$ before passage to the limit.

3. For polarizations converging in $L^2$ with support in a common fixed compact set at positive distance from the plane, the sum of background and response has normal flux converging in $L^1(\Pi)$ to the flux of the limiting fields. This estimate includes the portion of the plane meeting the distant shells and the exterior.

### C2. A pair of thin dielectric layers

Take an odd real smooth $h_\sigma(z)$ with nonnegative upper half supported in $(\sigma,2\sigma)$ of integral one, for $\sigma>0$. Put $w=a h_\sigma$ and add $G^{-2}w$ to the **relative squared** index in the core. For fixed $a,\sigma$ and sufficiently large $J$ this gives $1\le b^2(1+G^{-2}w)\le n_{\max}^2$ everywhere. The signed perturbation is possible since $b$ is interior to the prescribed range. There are no imposed sources.

On a fixed centered ball containing the perturbation write the electric equation as the background field plus the polarization response with $P=G^{-2}wE$. In the radial limit decompose the total electric field into $G U+G^{-1}W$ of even and odd parity respectively. Multiplication by $w$ exchanges parities. Equation (C5) gives
$$
 \begin{aligned}
 U&=E_++(G^{-4}\operatorname{Re}\mathcal K_0+iG^{-2}\mathcal J)(wW),\\
 W&=E_-+(\operatorname{Re}\mathcal K_0+iG^{-2}\mathcal J)(wU).
 \end{aligned}                                                       \tag{C6}
$$
These are bounded operators on the ball. The static Hessian has Fourier multiplier $-\xi\xi^T/|\xi|^2$, and the remaining kernel is locally integrable of order at worst $1/|x|$. Substitution of the second equation into the first gives a perturbation of the identity of norm $O_{a,\sigma}(G^{-2})$. Hence the limiting system is invertible for large fixed $G$. By (C5) and the Neumann series the actual systems are invertible for large $R$ at that $G$ and their polarizations converge. Radiation uniqueness for the background follows partial wave by partial wave from the conserved radial current below. The volume equation therefore gives the physical solution uniquely. Its polarization depends linearly on the input.

The fields are equivariant under rotation by $\pi$ about the $z$ axis since the input and medium are. In particular, the tangential electric trace of $U$ and the tangential magnetic trace from $W$ vanish on the plane. Consequently $2S_z=\operatorname{Re}(W_t\times\overline{(\operatorname{curl} U/i)_t})\cdot\hat z$ there, with the opposite powers of $G$ cancelling. As $G$ grows, (C6) yields on the plane
$$
 U\longrightarrow E_+,\qquad
 W\longrightarrow E_-+\operatorname{Re}\mathcal K_0(w E_+).
$$
The curls converge as well. For fixed $\sigma$, the sources are separated from the plane and converge in $L^2$ on a fixed compact set after the indicated scaling. The free kernels and their curls are smooth there. At large radius their leading $1/r$ terms are tangential to spheres, with radial components $O(r^{-2})$, as follows by differentiating the spherical Green function. This also holds for the regular incident fields by the angular integral above. On the plane a cross product of two sphere-tangential fields has zero normal component. These estimates dominate the normal flux by $C(1+r)^{-3}$ for fixed $a,\sigma$, uniformly for bounded inputs, proving $L^1$ convergence.

It remains to send $\sigma$ to zero. The limiting magnetic trace is $\hat z\times\nabla v$. The tangential electric response $\big[\operatorname{Re}\mathcal K_0(wE_+)\big]_t$ tends uniformly to $\nabla(a i\Delta v)$. Indeed, the partial Fourier convolution multiplier of the real scalar Green kernel between two planes at distance $l>0$ is
$$
  -\frac{\sin(l\sqrt{1-|\xi|^2})}{2\sqrt{1-|\xi|^2}}
   \quad (|\xi|<1),\qquad
  \frac{e^{-l\sqrt{|\xi|^2-1}}}{2\sqrt{|\xi|^2-1}}
   \quad (|\xi|>1).
$$
These formulas follow by solving the one-dimensional outgoing equation with derivative jump $-1$, equivalently by first giving the wavenumber a positive imaginary part then using dominated convergence at the integrable square-root singularity. The tangential source $aE_{+,t}(\cdot,z)$ is $O(|z|)$ in every Schwartz seminorm. After applying $I+\nabla\nabla^T$ the Fourier $L^1$ norm is $O(\sigma)$ after integration against $h_\sigma$, so these terms vanish uniformly. For the normal source, differentiation in the observation height gives the multiplier $\tfrac12\operatorname{sign}(z)$ times a cosine or decaying exponential with the corresponding argument at the plane. Its two contributions add, and dominated convergence including the remaining tangential derivative gives the stated limit. Uniform convergence suffices because $\nabla v\in L^1$. Taking the real flux gives (C4), using $\operatorname{Im}(\Delta v\,\Delta\bar v)=0$. All limits above are for fixed finitely many basis fields and their cross products, hence uniform on coefficient balls. Equivalently, polarization recovers the mixed fluxes from the diagonal fluxes of a finite list of sums and differences with coefficients in the fourth roots of unity.

### C3. Designing the divergence for all coherent inputs

We construct $N$ functions and a *common* $a$ so that $\int_{|x|>d}|S_z^*|/P(v)$ is arbitrarily small on their span. All limits in this section hold at fixed $N,d$. Let $h$ be a large even integer, $M=h^2,\ L=M^2,\ r=|x|/L$. Choose $N$ angles $\theta_j$ distinct modulo $\pi$, and set
$$
 f(r)=r^M e^{-(1-i)r^2/2},\quad A_j(\theta)=\cos^h(\theta-\theta_j),
 \quad A=\sum c_j A_j,\quad u=f A,\quad \sum |c_j|^2=1 .
$$
These are smooth even polynomial-Gaussian profiles since $M-h$ is even. For now replace $v$ by $u$ and $K$ by the identity in (C4).

Put
$$
 p=M-r^2+i r^2,\quad B=p^2+2p-2M,\quad Q=|p|^2+2M,
 \quad W(r)=\frac{|f|^2|p|^2}{r},\quad
 F=\int_0^{∞}W(r)\,dr,\quad H=\int_0^{2\pi} A_1^2\,d\theta .
$$
Here $rf'=pf,\ rp'=2(p-M)$ and $L^2\Delta u=f(BA+A'')/r^2$. The following estimates have absolute constants except for cross terms between different sectors, where constants can depend on the angles.
$$
 |p|^2\asymp (M+r^2)^2,\qquad
 F\asymp M^2\Gamma(M),\qquad H\asymp h^{-1/2}.
$$
The first follows from $5|p|^2-(M+r^2)^2=(2M-3r^2)^2$ and $|p|^2=(M-r^2)^2+r^4$, the second by integrating powers of $r^2$ against $|f|^2 dr/r$, giving $F=M(M+2)\Gamma(M)/2$, and the last by comparison to a Gaussian near each maximum of $|\cos|$. Also
$\int |A_j'|^2+\int |A_j'' A_j|\le C h H$, by differentiation and $\int \sin^2\theta\,\cos^{2h-2}\theta\,d\theta=H/(2h-1)$ over a period. Any product of derivatives up to order three from two different sectors has supremum at most $C h^6\alpha^{h-3}$, where $\alpha<1$ bounds all $|\cos(\theta-\theta_j)\cos(\theta-\theta_k)|$ for $j\ne k$. With one sector there are no cross terms. Thus
$$
 L^2 r|\nabla u|^2=W |A|^2+|f|^2 |A'|^2/r,\qquad
 \int_\Pi|\nabla u|^2=(1+o(1))F H,                                  \tag{C7}
$$
and the angular term has integral $o(FH)$ in $dr\,d\theta$.

Choose a smooth cutoff $\zeta(r)$ between zero and one, equal to one on $[d/L,M]$, supported in $[d/(2L),2M]$, monotone on each transition with $|r\zeta'|\le C$. Set
$$
 T(r)=-\zeta(r)\int_r^{∞}W(y)\,dy,\qquad
 a(x)=\frac{L^2 T(r)}{|f(r)|^2 Q(r)}
$$
with zero extension. This is a finite smooth radial function for each $M$. We have $|T|\le F,\ \int |T'|\le3F$, and
$$
 \int_{d/L}^{∞}|T'-W|\,dr=o(F).
$$
Indeed the discrepancy is bounded by twice the tail mass from $M$ onward, which is $o(F)$ by inserting $r^2/M^2$ and using the gamma integrals.

Write $J=\operatorname{Im}(\Delta u\,\nabla\bar u)$, with polar components $J_r,J_\theta$. Direct multiplication gives
$$
 Lr a J_r=T\left(|A|^2+\frac{\operatorname{Im}(\bar p A''\bar A)}{r^2Q}\right),
 \qquad
 La J_\theta=\frac{T}{r}\frac{\operatorname{Im}((BA+A'')\bar A')}{r^2 Q}.             \tag{C8}
$$
In fact $\operatorname{Im}(B\bar p)=r^2 Q$. The divergence times $L^2r$ is $\partial_r(Lr aJ_r)+\partial_\theta(LaJ_\theta)$. In the two fractions of (C8), the diagonal term for sector $j$, before the coefficient $|c_j|^2$, is respectively
$$
 -\frac{A_j'' A_j}{Q},\qquad \frac{2(M+1-r^2)}{Q} A_j A_j'.
$$
Since $|rQ'|\le C Q$ and $Q\ge c M^2$, the integrated absolute radial error on the support of $T$ is at most
$C F H h(1+\log M)/M^2$. Here $\int |T|\,dr/r\le C_d F(1+\log M)$.
The angular derivative has integrated absolute diagonal contribution at most $C_d F H h(1+\log M)/M$, since $|2(M+1-r^2)|/Q\le C/M$. For the cross terms the coefficients of angular products in both fractions and their logarithmic radial derivatives are bounded by a polynomial in $M$ on this same annulus, using $r^{-1}\le 2L/d$. The exponential sector estimate, including the derivatives needed in the divergence, bounds their total integrated absolute contribution by $o(FH)$. Thus
$$
 \int_{|x|>d}\left|\,|\nabla u|^2-\operatorname{div}(aJ)\right|\,dx=o(FH).          \tag{C9}
$$
This calculation controls absolute flux after interference.

We now restore the propagating band. Multiply $\widehat u$ by a fixed smooth radial cutoff supported in $|\xi|<1/2$, equal to one on $|\xi|\le1/4$, and denote the resulting function in position space by $v$. For $0\le j\le3$, the $L^2$ norms of all order $j$ derivatives of $u-v$ are $O(e^{-c M^4})$. To see this, in $x/L$ coordinates the polynomial has degree $M$ with sum of absolute coefficients at most $C_N 4^M$. Its Fourier transform times the Gaussian is obtained by differentiating a Gaussian of modulus $C e^{-|\eta|^2/4}$. The polynomial after these differentiations has coefficient sum at most $\exp(C_N M\log M)$, by multiplying the bound by $C(j+1)$ at differentiation $j+1$. Absorb the polynomial powers into half the Gaussian on $|\eta|\ge L/4$. The same bound on the coefficient sum gives full derivative norms $O(\exp(C_N M\log M))$. Both $a$ and its first derivatives are bounded by $\exp(C_{d,N} M^2+C_{d,N}M\log M)$, from their formulas on $d/(2L)\le r\le2M$. Cauchy–Schwarz after expanding the products shows that replacing $u$ by $v$ in (C7) and (C9) costs $o(FH)$, even with this potentially large multiplier.

Finally $\|\nabla(K-I)v\|_2\le C\|\Delta u\|_2$, since $1-\sqrt{1-|\xi|^2}\le|\xi|^2$. From the formula for $\Delta u$, $\int|A''|^2\le C_N h^4 H$ by direct differentiation and the cosine integral, and the gamma integrals,
$$
 \|\Delta u\|_2^2\le C_N L^{-2} H\int_0^{∞}|f|^2(M+r^2)^4\,dr/r^3
 \le C_N L^{-2}H M^4\Gamma(M-1)=o(FH).
$$
Therefore $2P(v)=(1+o(1))FH$, and (C9) gives
$\int_{|x|>d}|S_z^{\,*}(v)|=o(P(v))$, uniformly for all the stated coefficients. In particular the incident family has dimension $N$.

Choose $M$ large, then $\sigma$ small, then $G$ large, then $R$ large. For example, bound the limiting outside integral and each of the three whole-plane $L^1$ flux approximation errors separately by the incident power times $e/10$, reducing $e$ below one if necessary. Dilation by $t$ maps the disk of radius $d$ inside $D$. Its change of area multiplies all powers by the same factor for unscaled field amplitudes. Thus the final absolute bypass is below $4e/10$ per unit power, and the whole-plane integral is greater than $1-3e/10$ since the profile (C4) integrates to the incident power. For each physical device, integration of the real Poynting identity in the upper half-ball gives $P_{\rm upper}=\int_\Pi S_z$ since there is no incoming power from above. Incoming and outgoing radial cross terms have zero real part, and total power is conserved. Hence (C1) follows by subtracting at most the absolute bypass from the whole-plane flux, giving passage greater than $1-7e/10$. Orthonormalize the input span in its power norm and diagonalize its upper-output Gram matrix by a unitary change of basis. This gives orthogonal input and received waves with every squared singular value greater than $1-e$. The upper outputs may also be collected by finitely many ports, either a basis of their span or any sufficiently large finite projection onto a fixed complete receiver basis, by uniform approximation on a finite-dimensional sphere.

### C4. Radial transfer and fixed-degree limits

We prove the three radial assertions of C1. Throughout these estimates $G$, the source support and the illumination family are fixed. The outer radius is $X=R+D_J$ with $D_J$ fixed. Write $\rho$ for the three-dimensional radius and $\nu=l(l+1)$. On each real orthonormal spherical harmonic $Y$ of degree $l\ge1$ use $P_Y=\nabla_S Y/\sqrt\nu,\ X_Y=\hat r\times P_Y$. These give an orthonormal tangential system by surface integration by parts. Completeness follows by expanding the surface divergence and curl in scalar harmonics, since a smooth curl-free tangent field on a sphere is a gradient and a harmonic scalar is constant. The scalar harmonics are complete by polynomial density and decomposition of homogeneous polynomials into harmonic polynomials times powers of $\rho^2$. Their pointwise sizes and those of $P_Y,X_Y$ are bounded by $C\sqrt{2l+1}$, since the sums of squares within each degree are rotation invariant and their integrals give the dimension. Smooth angular data have faster than polynomial coefficient decay by repeated integration against the surface Laplacian, applied to the scalar divergence and curl for tangent data.

There are two radial polarizations. In TE take $E=u X_Y/\rho$ and $H=(i/t)(\sqrt\nu\,uY\hat r/\rho^2+u'P_Y/\rho)$. In TM take $H=u X_Y/\rho$ and $E=-i(\sqrt\nu\,uY\hat r/\rho^2+u'P_Y/\rho)/(t m^2)$. These formulas follow by taking the curl of $u X_Y/\rho$. Inserting the other curl yields the scalar system for the continuous state $(u,p)$,
$$
 u'=t p/c,\qquad p'=(\nu c/(t\rho^2)-t w_0)u,\qquad
 (c,w_0)=(1,m^2)\ \text{in TE},\quad (m^{-2},1)\ \text{in TM}.         \tag{C10}
$$
The continuity expresses that of both tangential fields. The remaining radial components are fixed by the radial curl equations, with no degree-zero field at positive frequency. Thus expanding the two toroidal components recovers all source-free fields in spherical annuli. Electric inversion parity is $(-1)^l$ for TE and $(-1)^{l+1}$ for TM.

Use the unit-index Riccati functions $\psi_l(x)=xj_l(x)$, $\chi_l(x)=xy_l(x)$ and $\xi_l=\psi_l+i\chi_l$, with Wronskian $\psi_l\chi_l'-\psi_l'\chi_l=1$. For clarity their normalizations and estimates follow from
$$
 \xi_l=(-i)^{l+1}e^{ix}\sum_{a=0}^{l}
   \frac{i^a(l+a)!}{a!(l-a)!(2x)^a},\qquad
 \psi_l=\frac{x^{l+1}}{(2l+1)!!}
 \sum_{a\ge0}\frac{(-1)^a x^{2a}}{2^a a!\prod_{j=1}^a(2l+2j+1)}.
$$
Substitution gives $u''+(1-\nu/x^2)u=0$. The real part in the first formula is the regular solution in the second, for example by starting at $l=0$ and applying $u\mapsto(l+1)u/x-u'$ in both formulas. The large-$x$ asymptotic gives the Wronskian.

Let $F_l$ have first row $(\psi_l,\chi_l)$ and second row their derivatives. For exterior index $s$ normalize the state by the diagonal matrix $D_s=\operatorname{diag}(\sqrt s,1/\sqrt s)$ for TE and its inverse for TM. In these coordinates the exterior state is $F_l(st\rho)$ times its coefficient vector. A coefficient $B$ of $e^{\pm ist\rho}$ in the first normalized component carries power $|B|^2/2$ in that direction by the field formulas above. Thus the transverse electric far amplitudes weighted by $\sqrt{s}$ are exactly the same power coordinates as at core index one. In particular copying these power amplitudes preserves hemispherical support.

If $U$ is the transfer of (C10) through the stack, set
$$
 M_l=F_l(st X)^{-1} D_s U F_l(tR)=
 \begin{pmatrix} a&b'\\c'&d'\end{pmatrix}.
$$
The determinant is one because the system is traceless. The normalized exterior outgoing solution, with exterior coefficient vector $(1,i)^T$, continues to the core as a multiple of $\chi_l+\gamma_l\psi_l$, where
$$
 \gamma_l=\frac{d'-i b'}{-c'+ia},\qquad
 \operatorname{Im}\gamma_l=-\frac1{a^2+(c')^2},\qquad
 |\gamma_l|\le\|M_l\|^2.                                             \tag{C11}
$$
In particular it cannot be regular at the origin. A regular core solution with unit $\psi_l$ coefficient has normalized incoming amplitude of modulus $\sqrt{a^2+(c')^2}/2$, and the outgoing modulus is the same.

For fixed degree, $tR=2\pi n+o(1)$. Omitting the vanishing angular term, the stack pairs give $(-1)^J\operatorname{diag}(G,G^{-1})$ in TE and $(-1)^J\operatorname{diag}(G^{-1},G)$ in TM. This is the product of quarter-wave matrices $\left(\begin{matrix}0&1/(cm)\\-cm&0\end{matrix}\right)$. The final layer followed by $D_s$ gives $\left(\begin{matrix}0&1\\-1&0\end{matrix}\right)$ in both polarizations. Errors are $o(1)$ by the integral equation on a fixed interval. The regular column at the core boundary is asymptotic to $(\sin(-l\pi/2),\cos(-l\pi/2))^T$, the irregular column to $(-\cos(-l\pi/2),\sin(-l\pi/2))^T$. Hence the regular column is multiplied in length by $\lambda=G^{-1}$ on even electric parity, $\lambda=G$ on odd, with reciprocal multiplier on the irregular column. The exterior $F_l$ is asymptotically orthogonal, so (C11) gives $\gamma_l\to-i\lambda^{-2}$. Moreover the complex linear functional $u+i p$ on the two state coordinates picks up the same factor $-i$ from the last rotation. The amplitude of $e^{-ist\rho}$ in the exterior is $e^{istX}(u_D+i p_D)/2+o(1)$ at $X$ for each fixed degree, with subscript $D$ for normalized coordinates. The unit core regular solution in a homogeneous medium has incoming amplitude $i e^{il\pi/2}/2$. Consequently copying all incoming power amplitudes with common phase $(-1)^J(-i)e^{istX}$ produces precisely the limiting core multiplier $\lambda^{-1}$.

### C5. Uniform source bounds

For a polarization $P$ supported in a fixed ball of radius $S$, first use the free operator
$$
 \mathcal K_t^0=(t^2 I+\nabla_3\nabla_3^T)\frac{e^{it|x|}}{4\pi |x|}* .
$$
It solves $(\operatorname{curl}\operatorname{curl}-t^2)E=t^2P$ by the scalar fundamental solution identity. It converges to $\mathcal K_0$ on fixed balls in $L^2$ operator norm by the static split above. Outside the ball write each free radial component as $B_l \xi_l(t\rho)$, suppressing the azimuthal and polarization indices. Its outgoing amplitude satisfies
$$
 |B_l|\le C_S (C_S/l)^l \|P\|_2.                                  \tag{C12}
$$
Indeed the electric far field is $t^2(I-\omega\omega^T)\int e^{-it\omega\cdot y}P(y)dy/(4\pi)$. The magnetic far field is its cross product with $\omega$ on the left. Each component of $X_Y$ is a spherical harmonic of degree $l$, since angular rotation derivatives preserve that degree. Projecting either far field onto $X_Y$ annihilates the terms of Taylor order $j$ with $j+3<l$ by orthogonality to lower degree polynomials. The exponential-series tail yields (C12), with a change of constant absorbing polynomial factors. Outgoing radial character follows by projecting the outgoing asymptotic.

The correction in the core must be regular there. Matching to (C11) changes the free radial component to $iB_l(\chi_l+\gamma_l\psi_l)$ for $S<\rho<R$, adding $B_l(i\gamma_l-1)\psi_l$ throughout the core. For $i\operatorname{Im}\mathcal K_t^0$, the regular radial component is exactly $B_l\psi_l$. To see this, subtract the incoming-kernel response with the *same* polarization from the outgoing one, then divide by two. The difference is regular everywhere. Outside the source the incoming component is $B'_l\bar\xi_l$, and cancellation of the irregular term forces $B'_l=-B_l$. This proves the coefficient identity also for TM, where the magnetic field is always recovered by the same curl convention. Componentwise parity commutes with the electric kernel, and C4 now gives (C5) degree by degree.

We bound the added regular fields throughout the core and the full outgoing response beyond it. Constants may depend on $S,J,q,s$ but the estimates hold for all large $R$ and all $t\in[1,1+R^{-2}]$. It suffices to take $\|P\|_2\le1$. We use the following elementary facts.

* On $\nu/x^2\le\alpha<1$, $F_l,F_l^{-1}$ are bounded by a constant depending only on $\alpha$. Indeed $|\xi_l'|^2+(1-\nu/x^2)|\xi_l|^2$ has nonnegative derivative $2\nu|\xi_l|^2/x^3$ and limit 2. Everywhere on $x>0$, $|\psi_l|+|\psi_l'|\le C(1+l)$. Before the above oscillatory region this follows from the integral $j_l(x)=i^{-l}\int_{-1}^1e^{ixy}P_l(y)\,dy/2$ with Legendre polynomial $P_l$ bounded by one. For example the zonal harmonic reproducing kernel normalized to one on the diagonal gives this bound by Cauchy–Schwarz, and integration by parts with Rodrigues' formula gives the displayed integral by the power series.
* Reversing the finite series for $\xi_l$ gives
$$
 |\xi_l(x)|\le (2l-1)!!\,x^{-l}e^x,\qquad
 |\xi_l'(x)|\le(1+l/x)(2l-1)!!\,x^{-l}e^x.                         \tag{C13}
$$
Indeed the ratio of the coefficient of $x^{j-l}$ in the polynomial to its last coefficient in modulus equals $\prod_{a=0}^{j-1}2(l-a)/(2l-a)$ divided by $j!$. Also $|\xi_l|^2$ decreases to one. Its finite even series in $1/x$ has constant term 1 and coefficients satisfying $b_{j+1}=(2j+1)(\nu-j(j+1))b_j/[2(j+1)]$, by differentiating the squared modulus three times and using the radial equation. Thus $|\xi_l'|$ beyond any $x_0$ is bounded by $\max(1,|\xi_l'(x_0)|)$ since the derivative of its square is $(\nu/x^2-1)(|\xi_l|^2)'$.

For $l\le c_0 R$, with a sufficiently small fixed $c_0>0$, the oscillatory bound applies at both shell boundaries. The transfer and every partial transfer through the layers have bounded norms by the integral equation for (C10), since their length and coefficients are bounded. Consequently $\gamma_l$ is bounded by (C11), and (C12) times a polynomial in $l$ dominates the added radial state throughout the core and the full response through the layers and exterior. The same argument for $c_0 R< l\le C_0R$ with fixed large $C_0$ gives a bound $\exp(C R)(C_S/l)^l$ for these states, by (C13) at either boundary, the determinant-one inverse formula and the exterior monotonicity estimates. This sum with any fixed polynomial weight tends to zero.

Choose $C_0$ so large that $\nu\ge4t^2 q^2 X^2$ for $l>C_0 R$. Here the outgoing state $(u,p)$ through the layers has $\operatorname{Re}(\bar u p)\le0$. It is nonpositive at $X$ by exterior monotonicity and nondecreasing in the outward direction by (C10). Its imaginary part is a nonzero conserved current for a nonzero outgoing wave, so $u$ has no zero and $h_0=p(R)/u(R)$ has nonpositive real part. On $0<x\le x_0=tR$ the regular $\psi_l,\psi_l'$ are positive and increasing by the radial equation. Therefore
$$
 |\gamma_l|\le|\chi_l'(x_0)|/\psi_l'(x_0)+|\chi_l(x_0)|/\psi_l(x_0).
$$
This follows by solving for $\gamma_l$ with denominator $h_0\psi_l-\psi_l'$, whose squared modulus dominates $|h_0|^2\psi_l^2+(\psi_l')^2$. The ratio $\psi_l'/\psi_l$ at $x_0$ is between $1/x_0$ and $(l+1)/x_0$ by convexity and $(x^{2l+2}(\psi_l/x^{l+1})')'=-x^{l+1}\psi_l$. Thus the added regular state throughout the core is bounded by
$$
 C (1+l)^C |B_l|(2l-1)!!\,x_0^{-l} e^{x_0}
 \le C(1+l)^C e^{2R}(C_S'/R)^l .
$$
This also bounds the total outgoing state at $R$ by adding the free term. Both $|u|^2,|p|^2$ are nonincreasing throughout the layers by (C10) and the preceding sign. Beyond $X$ the two exterior monotonicity estimates apply, with the constant exterior amplitude bounded by the state at $X$ because $|\xi_l|\ge1$. This completes the high-degree estimates without any uniform nonresonance hypothesis.

For clarity, uniform summability of states with arbitrary polynomial weights gives the required convergence also at the center. For regular core waves their $L^2$ field norms on a fixed ball are bounded by polynomial weights times the suprema of $|u|+|p|$ there, since $u(0)=0,\ |u(\rho)|/\rho\le\sup |u'|$. On slightly smaller balls their values and first derivatives obey the same type of bound by the homogeneous Helmholtz equation. One direct interior estimate is to convolve with a smooth radial bump supported in a small ball. On a homogeneous Helmholtz solution this acts by a nonzero scalar, uniformly for $t$ near one, by the spherical mean equation $M''+2M'/r+t^2M=0$. Derivatives then fall on the bump. The free kernel is smooth away from the source. These estimates justify all local operator limits, construction by convergent series and matching, and ordinary trace convergence on compact parts of the plane off the sources. For large $\rho$, (C10) and the angular bounds give $O(1/\rho)$ sphere-tangential fields and $O(1/\rho^2)$ radial fields for the response, uniformly including the shells. Within the core use the same estimate for the added regular series and the free kernel's differentiated large-distance expansion. Thus its normal plane flux and its cross flux with any fields satisfying these estimates have uniformly integrable tails.

### C6. Strictly one-sided incidence and all angular degrees

A smooth incident density supported on one hemisphere has infinitely many degrees. We need polynomial control of their *incoming-normalized* radial states, which does not follow from (C12) for polarizations. We prove this control explicitly, allowing a small common detuning.

Normalize the regular solution $u_t$ of (C10) to have coefficient one for $e^{-ist\rho}$ in the first normalized exterior state component. This wave carries power $1/2$ under §C4. By (C11) the corresponding outgoing coefficient has modulus one. The final input basis uses unit power. For $l\le c_0R$ the transfer estimate in C5 and the lower bound on the first column supplied by the determinant give polynomial bounds on $|u_t|+|p_t|$ for all radii. For $l>C_0R$ the regular state is positive in both entries up to a common phase, with both moduli nondecreasing from zero to the exterior turning point $st\rho=\sqrt\nu$, by (C10). From the turning point outward it is a sum of two unit waves in the normalized coordinates. There $|\xi_l'|\le\sqrt2$ by the energy estimate in C5 and $|\xi_l|\le C(1+l)$ by integrating this bound back from $2\sqrt\nu$ and using the oscillatory bound beyond. This proves uniform polynomial bounds also at all these degrees.

For the intermediate degrees we give a short frequency average proof. For each fixed stack, $l$ and polarization, the normalized radial solutions depend smoothly on $t>0$ by (C11). If $\phi$ is smooth with compact support in $I=(1/2,2)$, put
$$
 U(\rho,\tau)=\int_I e^{-it\tau}\phi(t) u_t(\rho)\,dt .
$$
By (C10) it solves $w_0 U_{\tau\tau}=(c U_\rho)_\rho-\nu c U/\rho^2$, with continuous $U,cU_\rho$. Its conserved energy is
$$
 \mathcal E(U)=\int_0^{∞}(w_0|U_\tau|^2+c|U_\rho|^2+
                  \nu c |U|^2/\rho^2)\,d\rho
             =4\pi\int_I t^2|\phi(t)|^2\,dt.                        \tag{C14}
$$
Indeed integration by parts gives conservation. The origin boundary term vanishes by regularity and the exterior waves at each fixed time decay faster than any power after integration in $t$ by the finite expression for $\xi_l$. To evaluate the energy let $\tau\to-∞$ at fixed stack and degree. On fixed compact intervals the fields and derivatives tend to zero by integration by parts in $t$, with regularity $u_t=O(\rho^{l+1})$ at zero. In the exterior the leading incoming term is $d_s^{-1}\widehat\phi_0(\tau+s\rho)$ with $d_s=(D_s)_{11}$ and $\widehat\phi_0(y)=\int e^{-ity}\phi(t)\,dt$. The leading outgoing term is of the same form with $\tau-s\rho$ and a smooth phase factor in frequency, so its exterior energy tends to zero. Each remainder and its first derivatives there are $O(1/\rho)$ with constants allowed to depend on the fixed degree and stack. They tend to zero locally, so have vanishing $L^2$ norms by domination. The same argument controls the angular term for the leading waves. The incoming derivative terms give $2w_0/(s d_s^2)=2$ times the squared Fourier derivative norm, proving (C14) by Plancherel.

Apply (C14) at $\tau=0$, first to $\phi$, then to $\phi/(-it)$. We obtain
$$
 \left\|\int_I\phi(t)u_t\,dt\right\|_{H^1(0,∞)}\le C\|\phi\|_2,
 \qquad
 \int_I |u_t(\rho)|^2\,dt\le C^2 \quad(\rho\ge0).                    \tag{C15}
$$
The second conclusion uses $|U(\rho)|^2\le2\|U\|_2\|U_\rho\|_2$ and duality, enlarging $C$. Constants depend only on the index bounds. Fix $B>0$ so large that $\rho\ge BR$ lies in the oscillatory exterior range $\nu/(st\rho)^2\le1/2$ for every intermediate degree and every $t\in[1,1+R^{-2}]$. Sum (C15) over the $O(R)$ degree and polarization choices and integrate in $0\le\rho\le BR+2$. There exists one $t\in[1,1+R^{-2}]$ at which the sum of the squared radial $L^2$ norms on that interval is at most $C R^4$. The same scalar solutions serve all azimuthal indices.

For this $t$, multiply $-(c u')'+\nu c u/\rho^2=t^2 w_0 u$ by a cutoff squared times $\bar u$, equal to $\bar u$ up to $BR+1$ and zero past $BR+2$. Integration by parts and $2ab\le a^2/2+2b^2$ on the cutoff derivative term give $\|u'\|_{L^2(0,BR+1)}\le C R^2$ for each intermediate solution. Thus $u$ is polynomially bounded there in supremum norm by the one-dimensional Sobolev estimate. On $1\le\rho\le BR+1$ the second equation in (C10) bounds $\|p'\|_2\le C(1+l)^2 R^2$, and $\|p\|_2\le C R^2$, giving a polynomial supremum bound also for $p$. Its modulus on $[0,1]$ is bounded by that at 1 by regularity and the positive barrier there for large intermediate $l$. The exterior after $BR$ is controlled by the unit amplitudes. As $R< l/c_0$, every bound is polynomial in $1+l$ alone, uniformly along the chosen sequence.

Smooth angular data now give absolutely summable states with arbitrary polynomial weights, uniformly in radius and in this sequence. The regular-wave interior estimate in C5 and the fixed-degree limits of C4 prove the first radial assertion. The second was proved in C5. At large radius all background and source fields satisfy the bounds from the end of C5. Thus the normal plane flux is bounded in absolute value by $C\rho^{-3}$ there, also for coherent sums, and on compact parts of the plane it converges by the established trace convergence. This proves the third assertion. At each fixed device the incoming and outgoing far-field expansions used in the power identity are valid by taking the large-radius asymptotic termwise at fixed degree and then using the summable state bounds to control the tail in the radius-weighted tangential amplitudes. The normal real Poynting identity across the plane follows by integration on the two half-balls, with interface terms cancelling by continuity of the tangential fields. Equivalently one can first use the distributional identity for locally square-integrable fields with locally square-integrable curls, proved by smoothing in the interior, and take the flat-face limit using the layerwise continuous traces. The added polarization has positive separation from the plane, and the finitely many shell intersection circles have zero plane area. This completes the proof of (C1).

### A vacuum neighborhood for the channel measurement

The plane in the construction above measures power in the medium, as in the aperture tests. For a bounded aperture the channel counterexample also admits an actual vacuum neighborhood of its closure. This strengthening uses a final small perturbation of each **fixed** device after all strict margins in (C1) have been secured.

Before the last choice of $R$, fix a cylinder about the aperture with lateral clearance and a common source ball containing the cylinder and both perturbing layers. Allow for the dilation factor tending to one. Choose $R$ large enough for §C5 with this enlarged ball and with the whole ball inside the core. A thin enough slice of this cylinder about the plane is disjoint from the two perturbing layers. In physical permittivity units lower the constant core value $b^2$ there to
$$
 b^2-(b^2-1)\beta(x_1,x_2)\gamma(z/\eta),
$$
where the smooth cutoffs take values in $[0,1]$, $\beta$ is one on a neighborhood of the aperture closure and supported inside the cylinder footprint, and $\gamma$ is one near zero and compactly supported. We show that as $\eta\downarrow0$ the normal flux converges in $L^1$ on the entire plane. No change in incoming data or frequency is needed.

In vacuum units put $\chi_\eta=\epsilon_\eta-1$, and use the electric volume equation of §2.2 at the real frequency on a ball containing the finite device, now on the full vector space. The right side is the same vacuum incident field for every $\eta$. Such a field is obtained from the smooth angular incoming data by the sphere integral of §C1 with the vacuum wavenumber and the corresponding amplitude factor. The unmodified operator is invertible by the uniqueness in §C2 and its Fredholm index zero. The operators $A_\eta=I+P_\nabla\chi_\eta$ have uniformly bounded inverses by the positive factorization of §2.2. The multipliers $\chi_\eta$ and these inverses converge strongly to their unmodified counterparts by dominated convergence and the inverse identity. Since $K_c$ is compact, $A_\eta^{-1}K_c\chi_\eta$ converges in operator norm. To see this, approximate $K_c$ by finite-rank operators and use strong convergence on their range and strong convergence of the adjoint multipliers on the dual range. The factorization $L_\eta=A_\eta(I-A_\eta^{-1}K_c\chi_\eta)$ now gives invertibility for small $\eta$ and convergence of $E_\eta$ in local $L^2$. The magnetic fields also converge there by the curl formula for the volume potential.

We detail the trace argument because local $L^2$ convergence alone does not control the plane. In a slightly larger cylinder inside the core take a smooth compactly supported cutoff $\zeta$ equal to one around the changed region. Put $U_\eta=\zeta E_\eta$. Then $\operatorname{curl}U_\eta$ and $\operatorname{div}(\epsilon_\eta U_\eta)=\epsilon_\eta\nabla\zeta\cdot E_\eta$ are uniformly bounded in $L^2$. Use the full-space projection $P_\nabla$ and smoothly continue the displayed coefficient with background $b^2$ outside the local region, choosing $\zeta$ within the homogeneous slice apart from the new cutout. Fourier transformation bounds all first derivatives of
$$
 (I-P_\nabla) U_\eta+P_\nabla(\epsilon_\eta U_\eta)
$$
in $L^2$ by those curl and divergence norms. Horizontal difference quotients of $\epsilon_\eta$ are uniformly bounded. Applying a horizontal difference quotient to the display gives $(I+P_\nabla(\epsilon_\eta-1))$ on the difference quotient of $U_\eta$, plus $P_\nabla$ applied to a translated $U_\eta$ times the coefficient difference quotient. The full-space inverse is uniformly bounded by the same positive factorization. Hence both horizontal derivatives of $U_\eta$ are bounded in $L^2$. The curl equations then bound the vertical derivatives of its two tangential components. The localized magnetic fields are uniformly $H^1$ by the Fourier curl-div identity. Applying $\|f(\cdot,0)\|_2^2\le 2\|f\|_2\|\partial_z f\|_2$ to the differences yields strong tangential trace convergence, hence $L^1$ convergence of normal flux on the covered patch.

On the rest of the plane write the fields as the original radial background plus responses to the thin cutout and the two perturbing layers. Their combined polarization converges in $L^2$ with fixed compact support. The uncovered plane stays a positive distance from that support, using an overlap in the choice of the trace patch. The fixed-device source bounds of §C5 apply there. In particular the free kernel is smooth off the sources, the added regular series converges with arbitrary polynomial angular weights, and on the distant shells and exterior the sphere-tangential and radial bounds give an integrable $O(\rho^{-3})$ bound for normal flux. This proves the claimed convergence. The argument for the finite input basis and its pairwise sums again gives uniformity on the entire unit sphere. The power identity therefore retains all the strict tests for sufficiently small positive thickness.

### Consequence for an area bound

For example take received and passage power fractions both at least $9/10$ and absolute bypass at most $1/100$, all relative to input power. Set $e=1/200$ in (C1). Fix the same disk, wavelength, index ceiling and hemispherical input and receiver spaces throughout. There is such a device for every $N$. More generally, take $e$ strictly below the positive bypass allowance and both shortfalls from unit power. If bypass is measured relative to received power, choose $e/(1-e)$ below the allowance. A through-aperture fraction relative to received power is also satisfied since received power is at most the incident power. These are fixed tests on every unit input in the subspace.

Consequently even finiteness fails for the asserted general bound. This also excludes a uniform diffraction scaling in area for a fixed shape. No restrictions on exterior extent, stored energy, material feature size or bandwidth enter the proposed bound. The construction uses the freedom to increase the first two resources, decrease the third and work at a single frequency.
