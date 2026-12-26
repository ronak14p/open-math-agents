# Resolvent improvement for the thermal electron gas

At $r_s=2$, $T=T_F$, this certificate gives
$-0.980662\le f\le-0.695925$ Hartree per particle. It makes partial
progress on the upper endpoint. The 1% question remains open.

The new step retains part of the square-root increment in the kinetic
energy of the auxiliary orbitals. It gives a momentum multiplier on
the local correlation-hole test vectors. The evaluation also accounts
for angular normalization when turning full-space error estimates into
radial bounds. All terms are recomputed here.

## Attribution

This is a modified Apache-2.0 contribution by ronak14p. Code and proof
sections are adapted from the following pending contributions in
lefttosolve2/open-math-agents. The blob identifiers identify the
versions used. Their numerical claims are not assumptions.

* @laurilehtinen #376180, checker 53e2f4246d73da8a080545b5c956a85250057c9b,
  explanation 9b250be8f8e9a240e6a9d79fed9d7eab6758fe1b, for local
  projections, the fifth diagonal term and partial-wave quadrature.
* @jjoshua2 #348678, explanation a80f71cb85157d4297ee272b3bf916f3e0cd8f3a,
  for determinant tails, gradient terms, signed entropy corrections
  and the fourth and fifth trace estimates.
* @moussan #357520, explanation 6fbe57ab7141f51ee57fffb6804d872ce32976df,
  for the base derivation below, the Sylvester series, Palm covariance
  and entropy interpolation.
* @chelindos-eng #370239, commit 13af3d388f7301095dbf1b6bfef220b847912eaf,
  for fixed-point stepping and trace improvements.
* @detochenko #351723, commit a4d2a7df117d039f3d355bc0d44a13fe062a3a2e,
  Theorem B, for the purification, canonical reduction, determinantal
  estimates and trial family.

## Conventions, lower bound and passage to the canonical ensemble

Use $k_B=1$, $n=3/(32\pi)$, $T=(3\pi^2n)^{2/3}/2$, $V=L^3$ and $\int_k=\int_{\mathbb R^3}d^3k/(2\pi)^3$. An integral in position space uses ordinary Lebesgue measure. The periodic Coulomb kernel $\varphi_L$ has zero average, Fourier coefficients $4\pi/|q|^2$ for $q\ne0$ in the convention with $1/V$ outside the Fourier sum, and regular part $\xi_L$ at zero. The Ewald energy is $\sum_{i < j}\varphi_L(x_i-x_j)+N\xi_L/2$.

Smearing each charge over a uniform ball of radius $R\le L/2$ gives

$$ U\ge -3N/(5R)-(2\pi/5)R^2N^2/V. $$

Indeed the smeared pair potential has nonnegative Fourier transform and value $6/(5R)$ at zero in free space. The unsmeared minus smeared potential in free space is nonnegative by spherical averaging and supported in the ball of radius $2R$. Its integral is $4\pi R^2/5$, by the expansion of the ball transform $1-R^2|q|^2/10+O(|q|^4)$ squared. In the periodised difference subtract its zero mode. Dropping the positive smeared density quadratic form and the nonnegative short-range pair terms gives the displayed estimate, with the regular parts cancelling against the Ewald self term. Thus $R=2$ costs $0.45$ per electron at the stated density. Comparing the canonical ideal partition function with its grand canonical sum at fugacity $z=0.978$ gives

$$ f\ge T\log z-\frac{2T}n(T/(2\pi))^{3/2}
\sum_{j=1}^{201}\frac{(-1)^{j+1} z^j}{j^{5/2}}-0.45. $$

The alternating series truncated at odd order bounds the integral of $\log(1+z e^{-|k|^2/(2T)})$ from above.

For the upper bound we may use number-conserving Fock states with $\mathbb E N/V\to n$ and $\operatorname{Var}(N)/V^2\to0$, and compare their free energy per volume to $nf$. Here is the reduction. Write $F(N,L)$ for the unrestricted-spin canonical free energy. By the variational principle in each sector the trial free energy is at least the average of $F(N,L)$ minus $T$ times the number entropy, which is $O(\log V)$ by the mean constraint and comparison with a geometric distribution. For even $N$ at density $n$, spin symmetry makes the zero-magnetisation sector largest in partition function (decompose into total spin multiplets). Therefore $F(N,L)\ge Nf-o(N)$, losing at most $T\log(N+1)$ to other sectors. In a fixed small density neighbourhood, scaling to the box of density $n$ multiplies the kinetic and Ewald terms by $\alpha^{-2}$ and $\alpha^{-1}$ with $\alpha=L/(N/n)^{1/3}$. The free energy is concave in both multipliers and bounded in absolute value by $C N$ on $[1/4,4]^2$. For the lower estimate use the smearing bound with $R=(V/N)^{1/3}/2$ and the ideal grand partition function. For the upper estimate use a plane-wave Fermi sea, whose exchange term is nonpositive apart from the $O(N/L)$ self term. Interior secant bounds thus give a loss of at most $CN|\alpha-1|$.

For odd $N$ near the target density, trace out one particle from the canonical Gibbs state. The kinetic term drops by its one-body mean, the pair term is multiplied by $1-2/N$ and the self term changes by $O(1/L)$. The change of interaction is bounded above by a constant by the smearing inequality. Subadditivity bounds the entropy loss by the one-particle entropy, so combined with the kinetic drop the cost is at most $T\log\operatorname{Tr} e^{\Delta/(2T)}+O(1)=O(\log V)$ on the one-particle space. This reduces to even $N$. For all densities the same smearing argument and ideal grand partition bound give $F(N,L)\ge -CV(1+(N/V)^2)$. Outside a fixed density neighbourhood its contribution to the negative part is $o(V)$ by mean-square convergence. Shrinking that neighbourhood proves the reduction.

## Trial state and its energy

Write $X,Y$ for the two nonnegative spin occupation functions indexed in the code by exact Gaussian exponents. Let $K_X,K$ be their inverse Fourier transforms, $n_x=K_X(0)$, $n_y=K(0)$, with $X$ scaled so $n_x+n_y=n$. The down spins have the gauge-invariant quasi-free state with occupation $Y$. Their positions form the determinantal process with kernel $K$. Write

$$
P(x)=\prod_j(1-h(x-y_j)),\quad p=\mathbb E P(x),\quad
\rho=P/p,\quad F=X/p,\quad \chi=-\log(1-h).
$$

Here $h$ is the positive Gaussian sum in the program. We verify $h(0)<1$, $0 < Y<1$, $0 < F<1$ with strict slack. On the torus restrict occupations to the momentum lattice and periodise $h$. To work with a finite ancillary space restrict $F$ to $|k|\le L$. Gaussian tails and Poisson summation give vanishing errors in densities and their derivatives. Use the finite-volume $p$ before taking limits.

For each down configuration send a real orthonormal basis of the cutoff space through the isometry

$$ v=\binom{\sqrt P\sqrt F}{\sqrt{1-\tau}},\qquad
\tau=\sqrt F P\sqrt F . $$

Take the Slater determinant $\Omega$ of these vectors in the up and ancillary spaces. Multiplying down wavefunctions pointwise by $\Omega$ is isometric, since it is normalised and symmetric in the down coordinates. Apply this to the down density matrix and trace out the ancillary space. Both physical particle numbers are conserved by the resulting density matrix. Conditional on the down positions, the up state is quasi-free with density matrix $\gamma=\sqrt P F\sqrt P$. Its diagonal is $n_x\rho$ in the limit.

The variance of the down number is at most its mean. For up spins the conditional variance is also at most the conditional mean, and the spatial average of $P$ converges in mean square to $p$. Indeed truncating its product outside radius $R$ costs at most $n_y\int_{|x|>R}h$ in mean, up to vanishing periodisation errors. The two truncated products decorrelate uniformly at growing torus separation, since off-block entries of the periodised Gaussian kernel vanish and the Fredholm series on fixed balls is dominated by the exponential series using the diagonal bound. This verifies the fluctuations condition.

Let $g(r)=\mathbb E[\rho(0)\rho(r)]$, and write $n_y g_{xy}(r)$ for the down density weighted by $\rho(0)$. With $A(u)=\int_k(|k|^2u/2+T(u\log u-u))-\tfrac12\int K_u(r)^2/|r|\,d^3r$, the variational estimate is

$$
\begin{aligned}
nf \le {}& A(Y)+A(X)+T\sum_{m\ge2}\frac{\int_k Y^m}{m(m-1)}
+Tn_x\mathbb E[\rho\log\rho]\\
&+T\sum_{m\ge3}\frac{\mathbb E[P^m]\int_k F^m}{m(m-1)}
+\frac T2\int K_X^2 g + G\\
&+\frac12\int (n_x^2-K_X^2)(g-1)/|r|
+n_x n_y\int(g_{xy}-1)/|r| .
\end{aligned}
$$

Here $G$ bounds the excess kinetic energy per volume and all unmarked position integrals are in three dimensions.

For entropy, relative entropy of the purified state against its physical marginal tensored with the ancillary identity equals the physical entropy minus down entropy. Measuring the down positions decreases relative entropy, leaving the average entropy of the conditional up state because the conditional joint up and ancillary state is pure. This argument can use the normalised ancillary identity on both sides, cancelling its logarithmic dimension. For the up entropy expand $(1-x)\log(1-x)=-x+\sum_{m\ge2}x^m/[m(m-1)]$. Keep the square trace exactly. Araki–Lieb–Thirring gives $\operatorname{Tr}\gamma^m\le\operatorname{Tr}P^mF^m$ for $m\ge1$. The right derivative at equality at $m=1$ bounds the $\gamma\log\gamma$ term, giving the stated expression. This is the starting bound. Below I subtract the derivative deficit and improve the powers $m=3,4$ before evaluating it.

Wick's formula gives pair densities $n_y^2-K^2$, $(n_x^2-K_X^2)g$ and $n_x n_y g_{xy}$ for each mixed order. The periodic kernel has zero mean and differs from $1/|r|$ by $O(1/L)$ in the centred cube, by scaling the regular part. Subtract the constant total density squared, then shift the potential up by $C/L$ to make it positive. Undoing the shift costs at most $O(1/L)$ per volume because the integral of the subtracted density is $(\operatorname{Var}N-\mathbb E N)/V$. Hence upper bounds for the two correlations suffice. The bounds below after subtracting 1 have integrable Gaussian envelopes, also on centred cubes via periodised Gaussians. Every finite chain joining the centres has a Gaussian envelope by successively convolving Gaussians, uniformly for large $L$. For clarity, the unweighted integral of the subtracted pair density is bounded above by a constant by these same integrable upper envelopes and the bounded $L^2$ norms of the occupation kernels. It is bounded below by $-\mathbb E N/V$. This gives the $O(V)$ variance needed in the shift estimate without using a rate in the earlier number concentration argument. The singularity at zero is locally integrable. Thus dominated convergence applies to the upper estimates.


## Kinetic energy and the new saving

In formulas below evaluate $P,\rho$ at zero when no argument is supplied. Set

$$
\kappa=\tfrac14\int_k F^2/(1-F).
$$

Then

$$
G \ \le\ \frac{n_x}8\mathbb E\left[\rho\left|\sum_j\nabla\chi(y_j)\right|^2+
\rho\sum_j|\nabla\chi(y_j)|^2\right]
+\frac{\kappa}2\mathbb E\left[P^2\sum_j|\nabla\chi(y_j)|^2\right]-S
$$

with the nonnegative $S$ derived here. The first term in brackets follows by differentiating the upper block of the orbitals in the up position, using the constant diagonal of $F$. For the down kinetic energy $\Omega$ is real and normalised, so its derivative is orthogonal to it. The squared norm of its derivative is bounded by the sum of squared orbital derivatives, by projecting the latter off the occupied space in the Slater derivative formula. The upper block yields the second term in brackets.

For a derivative $\partial$ in a down coordinate put $a=1-\tau\ge 1-F$. The derivative $Z=\partial\sqrt a$ solves $\sqrt a Z+Z\sqrt a=\partial a$. The quadratic form of the **square** of this Sylvester operator increases with $a$, since it is the sum of left and right multiplication by $a$ and twice $W\mapsto\sqrt a W\sqrt a$. For the last term use operator monotonicity of the square root and positivity of left and right multiplication by positive matrices as commuting operators on Hilbert–Schmidt space. Inversion reverses the order. In the momentum basis this yields

$$
\|Z\|_{HS}^2\le
\frac1{V^2}\sum_{k,k'}\frac{F(k)F(k')|\widehat{\partial P}(k-k')|^2}
 {(\sqrt{1-F(k)}+\sqrt{1-F(k')})^2}.
$$

Extend $F$ by zero. For $X=X(k)$, $X'=X(k-q)$ define
$$
W_p(X,X')=\frac{4XX'}{(\sqrt{1-X/p}+\sqrt{1-X'/p})^2},\quad
D_p(q)=\int_k[W_p(X,X)-W_p(X,X')].
$$
At finite volume replace $\int_k$ by $V^{-1}\sum_k$. Since $W_p(X,X)=p^2F^2/(1-F)$, the zero-transfer part gives the $\kappa$ term above by Parseval. The factor $1/2$ in the kinetic energy leaves the following amount available for subtraction,
$$
\frac1{8V}\mathbb E\sum_j\frac1V\sum_q D_p(q)
\left|\widehat{\nabla_{y_j}P}(q)/p\right|^2 .
$$

We obtain a nonnegative lower bound for the weight using the **exact denominator series**. Write $c_i=\binom{2i}{i}/(i+1)$. Rationalising and using $1-\sqrt{1-z}=\sum_{i\ge0} c_i z^{i+1}/(2\cdot4^i)$ gives, for $0\le x,y<1$,
$$
\frac{4}{(\sqrt{1-x}+\sqrt{1-y})^2}
=\left(\sum_{a,b\ge0} c_{a+b}(x/4)^a(y/4)^b\right)^2
=\sum_{i,j\ge0}d_{ij}x^iy^j,
\quad d_{ij}=4^{-i-j}\sum_{a=0}^i\sum_{b=0}^j c_{a+b}c_{i+j-a-b}.
$$
The diagonal case follows by continuity. Absolute convergence, symmetry of the coefficients and translation in $k$ give
$$
D_p(q)=\tfrac12\sum_{i,j\ge0}d_{ij}p^{-i-j}
\int_k (X^{i+1}-{X'}^{i+1})(X^{j+1}-{X'}^{j+1}).
$$
Every product of differences is nonnegative. Given $0 < L_0\le1/p$, keep $0\le i,j<20$ and replace $p^{-1}$ by $L_0$. Thus $D_p(q)\ge D(q)$, where
$$
W(X,X')=XX'\sum_{0\le i,j<20}d_{ij}L_0^{i+j}X^i{X'}^j,\quad
M=\int_k W(X,X),\quad
D(q)=M-\int_k W(X,X').
$$
In particular $0\le D\le M$.

Here hats denote unnormalised Fourier integrals. Centre each field at $y_j$ before taking expectations. Use the distribution seen from a typical down particle (Palm distribution), obtained by averaging these centred fields over all particles and dividing by $V n_y$. Jensen bounds the available subtraction from below by $n_y/8$ times the squared norm, with Fourier weight $D$, of the **mean** field divided by $p$. Apart from an immaterial sign the mean field is

$$
p\,\nabla h(x) K_h(x,x)/n_y,\qquad K_h=K(1-hK)^{-1}.
$$

Indeed differentiating the distinguished factor removes it and produces $\nabla h$. The expected product of the other factors conditioned on a particle at zero equals $p K_h(x,x)/n_y$ by the tilted density formula proved below. This is also obtained by differentiating the Fredholm determinant with respect to $h(x)$.

The subtraction is therefore at least $n_y\|\alpha g\|_D^2/8$ for $g=\nabla h$, $\alpha(x)=K_h(x,x)/n_y$ and Fourier weight $D$. Define
$$
J=\int |g|^2,\qquad
C=\int_q |q|^2|\widehat h(q)|^2 \int_k W(X(k),X(k-q)),\qquad
\|g\|_D^2=MJ-C.
$$

With respect to the probability measure $|g|^2\,d^3x/J$, let $\mu,\sigma$ denote the mean and standard deviation of $\alpha$, and write $\overline b$ for the mean of any other field $b$. The determinant bounds below give $\mu_-\le\mu$ by averaging $1+(d_2+d_3+d_4+d_5)/n_y$. They place $\alpha-1$ within $s=\lambda d_4/[2(1-\lambda)n_y]$ of $b=(d_2+d_3+d_4)/n_y+s$. The triangle inequality therefore gives
$$
\operatorname{sd}(\alpha-1-b)\le\delta=\sqrt{\overline{s^2}},\quad
\sigma\le\sigma_+=\operatorname{sd}(b)+\delta.
$$

Split the polynomial $W=W_0+W_1$ into the terms with $i,j<4$ and all others. Define $M_i,C_i,D_i$ accordingly and $G_i=M_iJ-C_i$, $G=G_0+G_1=\|g\|_D^2$. Both parts satisfy $0\le D_i\le M_i$ as before. For any scalar field $u$ of zero mean in this probability measure, $ug$ is orthogonal to $g$ in the ordinary norm. Treating $D_i$ as a Fourier multiplier, $D_i^2\le M_iD_i$ gives $\|(D_i-G_i/J)g\|^2\le G_i C_i/J$. Hence
$$
|\langle ug,D_ig\rangle|\le \operatorname{sd}(u)\sqrt{G_i C_i}.
$$

On the first part we also evaluate, in the continuum limit,
$$
\langle (b-\overline b)g,D_0g\rangle=\overline b C_0-Q_0,\quad
Q_0=\int_q |q|^2\widehat h(q)\widehat h_b(q)\int_k W_0(X(k),X(k-q)),
$$
where $\nabla h_b=b\nabla h$. Explicitly a product of terms $c e^{-p|x|^2}$ of $h$ and $w e^{-t|x|^2}$ of $b$ contributes $cw\,p/(p+t)$ times $e^{-(p+t)|x|^2}$ to $h_b$. On the torus use the real inner product of the Fourier transforms of $g$ and $bg$ in place of $|q|^2\widehat h\widehat h_b$, which has the indicated limit by Gaussian convolution. Use the centred-field estimate for the remaining fluctuation $\alpha-1-b$ on $D_0$ and for $\alpha$ on $D_1$, subtracting each field's mean first. Since $\|\alpha g\|_D\sqrt G\ge\langle\alpha g,Dg\rangle$, the available subtraction is at least
$$
S=\frac{n_y}{8G}\left[\mu_-G+\overline b C_0-Q_0-\delta\sqrt{G_0 C_0}-\sigma_+\sqrt{G_1 C_1}\right]_+^2.
$$
The verifier checks $G_i,C_i>0$ and positivity of the bracket.

All these inequalities apply on the torus with finite data. The finite $M,J,C$ and gradient-weighted moments converge by Gaussian Riemann sums and convolution, with the cutoff error tending to zero. The norms and inverse normalisation estimates below use only finitely many Gaussian traces. Strict inequalities persist for large boxes. Thus no limit of a random pointwise Fourier transform is assumed.

## Determinantal estimates

Use $X_D=K^{1/2}DK^{1/2}$, $t_j(D)=\operatorname{Tr}X_D^j$ and $\langle A B\cdots\rangle=\operatorname{Tr}(K A K B\cdots)$. The generating functional of the quasi-free determinantal process gives
$$
\mathbb E\prod_i(1-D(y_i))=\det(1-X_D)
=\exp\left(-\sum_{j\ge1}t_j(D)/j\right).
$$

For instance expanding the product by correlation functions gives the Fredholm series. Inserting further factors $1-u$ replaces $D$ by $D+(1-D)u$. Factoring the original determinant gives the tilted kernel
$\sqrt{1-D}K_D\sqrt{1-D}$, where $K_D=K^{1/2}(1-X_D)^{-1}K^{1/2}$.


Take $t_j=t_j(h)$ through $j=6$, $\lambda=t_6^{1/6}$, so $\|X_h\|\le\lambda$.
For a positive operator the power traces are log-convex by Cauchy–Schwarz
on its eigenvalues. Thus consecutive ratios are increasing and bounded
by the norm. With $G_j(u)=\sum_{i\ge j} u^{i-j}/i$ evaluated by
subtracting a finite sum from $-\log(1-u)$ and dividing by $u^j$, this gives
$$
 b=\sum_{j=1}^5 t_j/j,\quad L_0=e^{b+t_6G_6(t_6/t_5)}
 \le1/p\le U=e^\ell,\qquad \ell=b+t_6G_6(\lambda).
$$
For $H_m=1-(1-h)^m$ put $q_j=t_j(H_m)$. Upper bounds $e_m$ on
$\mathbb E P^m$ come from lower bounds on the negative log determinant.
Use $q_1+q_2/2+q_3/3+q_4G_4(q_4/q_3)$ for $m=2$. For $3\le m\le10$
use $q_1+q_2/2+sG_3(s/q_2)$ where $s=q_3$ for $m=3$ and otherwise
$s=q_2^2/q_1\le q_3$. For $11\le m\le27$ retain the higher terms for
$m=10$ and replace $q_1$ by its current value, valid by monotonicity of
$X_{H_m}$ and its eigenvalues. Thereafter use $e_{27}$.

For the diagonals $d_j$ of $K(hK)^{j-1}$ we have $0\le d_{j+1}\le
\lambda d_j$ by positive operator order. Write
$d_-=n_y+d_2+d_3+d_4+d_5$ and $d_+=d_-+\lambda d_5/(1-\lambda)$.
They bound the diagonal of $K_h$ below and above. For $H_2$ use
$d_+^{(2)}=n_y+d_2(H_2)+d_3(H_2)+d_4(H_2)/(1-q_4^{1/4})$.
In particular the tilted density gives
$$
\mathbb E[\rho\log\rho]\le\ell-\int(1-h)\chi d_-,
\qquad n_y g_{xy}\le (1-h)d_+ .
$$

The two diagonal terms of the first kinetic expectation each cost at most $F_1=\int|\nabla h|^2 d_+/(1-h)$. The remaining cross term is $-\sum_i\operatorname{Tr}K_h D_i K_h D_i$ for $D_i=\partial_i h$, by the tilted two-point formula and oddness of the gradient. Expand $K_h=K+R$ with $R\ge KhK\ge0$. The quadratic term $\operatorname{Tr}R D_i R D_i$ is nonnegative, and the linear term increases with $R$ since $D_i K D_i\ge0$. Thus the cross term is at most
$$
-F_2=-\sum_i(\langle D_i D_i\rangle+2\langle D_i D_i h\rangle).
$$
The expectation with $P^2$ costs at most $\mathbb E[P^2]\int|\nabla h|^2 d_+^{(2)}$ by the same tilted formula.


Strengthen $F_2$ by also retaining the ordered pairs
$(0,2),(1,1),(0,3),(1,2),(1,3),(2,2)$ and their reversals without
duplication. For $K_a=K(hK)^a$ the summands
$\operatorname{Tr} K_aD_i K_bD_i=\|K_a^{1/2}D_i K_b^{1/2}\|_{HS}^2$
are nonnegative, justifying the truncation.

### Two-centre interaction

For $A=h(y), B=h(y-r), C=AB$, set $D=A+B-C$. Expand
$\log g=\sum_{m\ge1}(t_m(A)+t_m(B)-t_m(D))/m$. The first three terms give
$$
n_y\int C-\langle AB\rangle+2\langle AC\rangle-\langle CC\rangle/2
-2\langle AAB\rangle+2\langle AAC\rangle
+2\langle ABC\rangle-2\langle ACC\rangle+\langle CCC\rangle/3.
$$
For order four the code expands the exact trace difference in all
$3^4$ words, excluding the pure $A,B$ terms and grouping by cyclicity,
reversal and exchange of centres. For $m\ge5$ apply trace superadditivity
for positive powers to $X_A+X_{B-C}$ and trace convexity at $X_B$ to
bound the summand above by $\operatorname{Tr} X_B^{m-1}X_C\le
\lambda^{m-4}\langle AAAC\rangle$. This adds $\lambda\langle AAAC\rangle/(1-\lambda)$.

At order five only, write $D_1=X_A,D_2=X_{B-C}$. Recover the mixed
words with a single block of each letter in $\operatorname{Tr}(D_1+D_2)^5/5$.
The other mixed words have nonnegative trace by cyclicity and positivity of
$D_1^2$ and $D_2D_1D_2$, or with the letters reversed. In eigenbases of
the two operators the recovered sum $\sum_{j=1}^4\operatorname{Tr}D_1^jD_2^{5-j}$
integrates $(a+b)(a^2+b^2)$ with weight $ab$ times squared eigenvector
overlap for eigenvalues $a,b$. The integrand dominates $(a+b)^3/2$,
hence also its tangent $u(a+b)-w$ at $a+b=2t$, with $t=0.04$,
$u=6t^2,w=8t^3$. Thus subtract
$$
u(2\langle AAB\rangle-\langle AAC\rangle-2\langle ABC\rangle+\langle ACC\rangle)
-w(\langle AB\rangle-\langle AC\rangle).
$$
The resulting $\psi$ satisfies $g\le e^\psi$. The coefficient of $g$
in each integral is nonnegative by $|K_X|\le n_x$. All finite trace
steps use $0\le h_L<1$ for sufficiently large boxes.
## An entropy gain from the noncommuting factors

The entropy term involving $\gamma\log\gamma$ admits a stronger estimate than simply differentiating Araki–Lieb–Thirring. All the following operator calculations can be made on the torus with the finite momentum cutoff for $F$. On a fixed down configuration set

$$
C_t=F^{t/2}P^t F^{t/2},\quad Z=\operatorname{Tr} PF,\quad
Q=\operatorname{Tr} C_{1/2}^{2},\qquad
D=\operatorname{Tr}\big[(P\log P)F+P(F\log F)\big]-\operatorname{Tr}\gamma\log\gamma.
$$

The function $u(t)=t\log\operatorname{Tr} C_t^{1/t}=2\log\|P^{t/2}F^{t/2}\|_{2/t}$ is convex on $[1/2,1]$ by Schatten interpolation. To see this directly, take a singular value decomposition at an interior $t$, with positive singular values $s_i$, left and right vectors $v_i,w_i$ and $a_i=s_i^{2/t}/\sum_j s_j^{2/t}$. Apply Hadamard's three-lines theorem on any substrip containing $t$ to

$$
\sum_i a_i^{1-z/2}\langle v_i,P^{z/2}F^{z/2}w_i\rangle.
$$

The inner product is linear in its second argument. At $t$ this equals the $2/t$ norm. On the boundary at real part $b$ it is bounded by the $2/b$ norm at $b$ by Schatten Hölder, since the dual singular values have moduli $a_i^{1-b/2}$ and the imaginary powers are unitary on their supports. The function is bounded on the strip. Here $P$ is positive and bounded away from zero for each finite configuration, and we work on the support of $F$ for its powers.

The nonzero spectra of $C_1$ and $\gamma$ coincide. Differentiating the trace at one gives $u'(1)=\log Z+D/Z$. Comparing with the secant from $1/2$ to $1$ yields
$$
D\ge Z\log(Z/Q)\ge Z-Q.
$$

For $A=h(\cdot)$, $B=h(\cdot-r)$ and $H=(A+B)/2$, write
$$
J=1-\sqrt{(1-A)(1-B)}=H+\tfrac12(\sqrt{1-A}-\sqrt{1-B})^2 .
$$
In the determinant notation $X_A=K^{1/2}A K^{1/2}$, put $\Phi(A)=-\log\det(1-X_A)$. The Fredholm formula gives $\mathbb E\sqrt{P(0)P(r)}/p=\exp(\Phi(A)-\Phi(J))$. Write $b_j(u)=\sum_{i=1}^j\binom{2i}i u^i/[(2i-1)4^i]$. Since the remainder in $1-\sqrt{1-u}-b_j(u)$ increases, $J-H\ge(b_j(A)-b_j(B))^2/2$. The expansion in power traces gives
$$
\Phi(J)-\Phi(H)\ge n_y\int(J-H)+\operatorname{Tr} X_H X_{J-H}.
$$
Indeed $X_J\ge X_H$ gives monotonicity of each trace, and we keep the linear term and the cross term of the square. Use $j=8$ for the first integral and $j=4$ for the second. Let $b=b_8(h)$, $f=b_4(h)$ and $k=K^2*h$, with $*$ ordinary position convolution. Define
$$
C=n_y(b*b),\qquad P_2=k*f^2,\qquad P_3=(kf)*f .
$$
The first integral, including $n_y$, is at least $C(0)-C(r)$. By reflection exchanging the two centres, $\operatorname{Tr}X_H X_{J-H}=\operatorname{Tr}X_A X_{J-H}$, which is $\int k(J-H)$. The second lower bound thus adds
$$
\tfrac12[P_2(0)+P_2(r)-2P_3(r)]
=\tfrac12\int k(x)(f(x)-f(x-r))^2\,dx .
$$

Averaging the translates incurs a determinant loss. Along $X_s=X_H+s(X_A-X_B)/2$, $-1\le s\le1$, set $D_0=(X_A-X_B)/2$ and $Y_s=(1-X_s)^{-1}$. The second derivative of $-\operatorname{Tr}\log(1-X_s)$ is
$$
\operatorname{Tr}Y_sD_0Y_sD_0\le\operatorname{Tr}Y_s^2D_0^2
\le\operatorname{Tr}(1+2X_s+\eta X_s^2)D_0^2,\qquad
\eta=((1-\lambda)^{-2}-1-2\lambda)/\lambda^2 .
$$
The first inequality uses $2y_i y_j\le y_i^2+y_j^2$ in the eigenbasis
of $Y_s$, the second the power series on $[0,\lambda]$. Averaging the
two endpoint Taylor remainders cancels the odd part in $s$. With
$A_0=X_A,B_0=X_B,H_0=X_H$, this bounds $\Phi(A)-\Phi(H)$ by
$$
\operatorname{Tr}(\tfrac12 D_0^2+H_0D_0^2+
\tfrac{\eta}{2} H_0^2D_0^2+\tfrac{\eta}{12}D_0^4)=W(0)-W(r)
$$
where expansion using cyclicity and reflection gives
$$
W(r)=\operatorname{Tr}\left(
 A_0 B_0/4+A_0^2 B_0/4+\eta A_0^3 B_0/24
 -\eta A_0^2 B_0^2/48+5\eta A_0 B_0 A_0 B_0/96\right).
$$
Thus $\Phi(J)-\Phi(A)\ge t(r)=C(0)-C(r)+(P_2(0)+P_2(r)-2P_3(r))/2-W(0)+W(r)$.
Taking the trace of $C_{1/2}^2$ in position space and averaging now gives

$$
\frac{\mathbb E[Z-Q]}V
=\int |K_{\sqrt X}(r)|^2\left(1-\frac{\mathbb E\sqrt{P(0)P(r)}}p\right)\,d^3r.
$$

In this integral replace the parenthesis by $g_*=1-e^{-t}$, a lower
bound even if $t$ is negative. Write $X=c e^{-a|k|^2}(1-y e^{-d|k|^2})$,
$0 < y<1$. In its square root replace $\sqrt{1-u}$ by $1-b_{30}(u)$,
obtaining $R$. Then $0\le R-\sqrt X\le\delta e^{-a|k|^2/2}$ with
$\delta=R(0)-\sqrt{X(0)}$ by the increasing remainder. For $B$ the sum
of absolute Gaussian coefficients in $t$ including the constant,
$|g_*|\le e^B-1$. Hence by Parseval and Cauchy–Schwarz subtract from
$\int |K_R|^2g_*$ the error
$$
 (e^B-1)\delta\sqrt{\int_k e^{-a|k|^2}}
 \left(\sqrt{\int_k R^2}+\sqrt{n_x}\right)
$$
to get a lower bound $z$.
The verifier checks $0 < z < n_x$. By the log-sum inequality and $\mathbb E Z/V=n_x$,
$$
T\mathbb E D/V\ge T(\mathbb E Z/V)\log\frac{\mathbb E Z}{\mathbb E Q}\ge-T n_x\log(1-z/n_x).
$$
The right side can therefore be subtracted from the trial free energy per volume.

### Third and fourth entropy powers

The code uses only $m=3,4$ from the following family. For $m=3,4,5,6$, apply Araki–Lieb–Thirring with exponent $m/2$ to get
$\operatorname{Tr}\gamma^m\le\operatorname{Tr}[(P^{m/2}F^{m/2})^2]$.
Use the preceding two-centre argument with $P^m$ in place of $P$, $A=H_m$ and $B=A(\cdot-r)$. Set $\lambda_m=\min(m\lambda,q_3^{1/3})$ for $m=3$ and $\lambda_m=\min(m\lambda,q_2^{1/2})$ for $m=4,5,6$, with $q_j=t_j(H_m)$. Then $\|X_A\|\le\lambda_m<1$ by $H_m\le mh$ and the trace bounds. For the determinant loss, bound the second derivative by $\operatorname{Tr}D_0^2/(1-\lambda_m)^2$. For the gain, retain the linear term $n_y\int(J-H)$. Write
$$
W(r)=\frac{\operatorname{Tr}X_A X_B}{4(1-\lambda_m)^2},\quad
C=n_y(f*f),\qquad j=\lfloor m/2\rfloor.
$$

For even $m$ take $f=1-(1-h)^j$. For odd $m$ use $f=f_m(h)$, $f_m(0)=0$,
$$
 f_m'(u)=\frac m2(1-u)^{j-1}
 \left(1-b_5(u)-\frac{\binom{12}6 u^6}{11\cdot4^6(1-h(0))}\right).
$$
The parenthesis is positive by the endpoint check and at most
$\sqrt{1-u}$ because the omitted coefficients decrease. Use the
finite-box maximum in that check before taking limits. Thus differences
of $f$ are bounded in magnitude by those of $1-(1-h)^{m/2}$.
Consequently $t_m=C(0)-C(r)-W(0)+W(r)$ bounds
$-\log(\mathbb E[P(0)^{m/2}P(r)^{m/2}]/\mathbb E P^m)$ from below.
Compute $z_m$ by the same signed integral with $t_m$ and $X^{m/2}$,
using $X^j$ exactly for even $m$ or $X^j R$ and error constant
$\delta\max(X)^j$ for odd $m$. Replace $n_x$ in the error by
$x_m=\int_k X^m$. The position trace gives an upper bound
$p^{-m}\mathbb E[P^m](x_m-z_m)$ per volume, so the code uses
$U^m e_m(x_m-z_m)$ after checking positivity, or keeps the original
bound if the saving is nonpositive. The finite-box estimates have the
same limits by Gaussian convergence, using the common momentum cutoff.
For signed weights with a constant at infinity this also follows from
local kernel convergence and convergence of the full squared norms
by Parseval, which together control the tails.

## Kinetic saving from the local correlation hole

Consider the down-electron kinetic energy in the purified trial state from `#357520`. On a periodic cubic torus $\mathbb{T}_L^3$ of volume $V = L^3$, let $F_L = (X/p_L)\mathbf{1}_{|k|\le L}$ (with $0 < F_L(k) \le r_{\max} < 1$ verified strictly), $P(x) = \prod_k (1 - h_L(x - y_k))$ where $h_L(r) = \sum_{m\in\mathbb{Z}^3} h(r + mL)$ satisfies $0 < h_L(r) \le h(0) + o(1) < 1$ for all large $L$, and $a = 1 - \sqrt{F_L} P \sqrt{F_L}$.

For each fixed down coordinate $y_j$ and Cartesian direction $\nu \in \{x,y,z\}$, the derivative $Z_{j,\nu} = \partial_{y_j,\nu}\sqrt{a}$ solves the Sylvester equation $\mathcal{S}_a(Z_{j,\nu}) = \partial_{y_j,\nu} a = -B_{j,\nu}$, where $B_{j,\nu} = \sqrt{F_L}(\partial_{y_j,\nu} P)\sqrt{F_L}$. Hence

$$
\|Z_{j,\nu}\|_{\mathrm{HS}}^2 = \langle B_{j,\nu}, \mathcal{S}_a^{-2} B_{j,\nu} \rangle_{\mathrm{HS}},
\qquad
\mathcal{S}_a^2 = L_a + R_a + 2 L_{\sqrt{a}} R_{\sqrt{a}}.
$$

Here `#357520` and `#348678` drop $P$ completely ($a \ge 1 - F_L =: D$), replacing $\mathcal{S}_a^2$ by $\mathcal{M}_0 := \mathcal{S}_D^2$, which discards the local correlation hole around $y_j$.

**Step 2a (Retaining the local hole).** Because $0 < 1 - h_L \le 1$, removing all factors except $k = j$ yields $P(x) \le 1 - h_L(x - y_j)$, so

$$
a \ge D + \sqrt{F_L} h_j \sqrt{F_L}, \qquad h_j(x) := h_L(x - y_j).
$$

Since $a \ge D \ge 0$, operator monotonicity of $\sqrt{\cdot}$ gives $\sqrt{a} \ge \sqrt{D} \ge 0$. Because left and right multiplications commute on Hilbert–Schmidt space,

$$
L_{\sqrt{a}} R_{\sqrt{a}} - L_{\sqrt{D}} R_{\sqrt{D}} = (L_{\sqrt{a}} - L_{\sqrt{D}}) R_{\sqrt{a}} + L_{\sqrt{D}} (R_{\sqrt{a}} - R_{\sqrt{D}}) \ge 0,
$$

and therefore

$$
\mathcal{S}_a^2 \ge \mathcal{M}_0 + L_{\sqrt{F_L} h_j \sqrt{F_L}} + R_{\sqrt{F_L} h_j \sqrt{F_L}}.
$$


### Resolvent projection used here

Work on the real cutoff space in a real basis throughout, so all rank
maps below are real-linear. Put $H=\sqrt F h_j\sqrt F$ and $d=0.29$.
The code verifies $D=1-F>d^2 I$ in the limit with strict slack, hence
also for all large boxes. Write $\Delta=\sqrt a-\sqrt D\ge0$. Expanding
the left and right product and retaining its linear terms gives
$$
\mathcal S_a^2\ge\mathcal M_0+L_{H+2d\Delta}+R_{H+2d\Delta}.
$$
Indeed $L_\Delta R_{\sqrt D}\ge d L_\Delta$ and likewise on the other
side, while $L_\Delta R_\Delta\ge0$.

Since $D+H\le a\le I$, for $t>0$ and $B=D+tI$ we have
$$
 B^{-1}-(a+tI)^{-1}\ge B^{-1}-(B+H)^{-1}
 \ge \frac{d^2+t}{1+t}B^{-1}HB^{-1}.
$$
Conjugate by $B^{1/2}$ and use $I+B^{-1/2}HB^{-1/2}\le
(1+t)I/(d^2+t)$ in the identity $1-(1+x)^{-1}=x/(1+x)$.
Integrate with weight $\sqrt t\,dt/\pi$. By the scalar square-root
integral applied spectrally the left side integrates to $\Delta$.
On a vector $v$, the last term integrates to the squared norm of
$H^{1/2}(D+tI)^{-1}v$ in the measure
$d\mu=\sqrt t(d^2+t)dt/(\pi(1+t))$. Project onto the scalar function
$(d^2+t)^{-1}$. Its squared norm is $1/(1+d)$, while the projected
inner product is $H^{1/2}Jv$ for $J=(1+\sqrt D)^{-1}$. Both follow
from $\int_0^\infty\sqrt t\,dt/(\pi(t+x)(t+1))=1/(1+\sqrt x)$,
by partial fractions after $t=u^2$. Thus
$$
 \Delta\ge (1+d)JHJ,\qquad H+2d\Delta\ge M H M,\quad
 M=\frac{I+\beta J}{\sqrt{1+\beta^2/(2d(1+d))}},\qquad \beta=1/2 .
$$
The last inequality is weighted Cauchy–Schwarz on $H^{1/2}v,H^{1/2}Jv$.
It needs no commutation of position and momentum operators.
The following projection therefore uses $M\sqrt F$ on the hole vectors,
with the other test vectors unchanged.
**Step 2b (Finite-$L$ ball-clipped Bessel inequality).** Fix $\alpha = 1/10$ and define the real orthonormal spherical harmonics $Y_{lm}(\hat r)$ ($\int_{S^2} Y_{lm} Y_{l'm'}\,d\Omega = \delta_{ll'}\delta_{mm'}$) for $l \in \{0,1,2,3\}$ and $|m| \le l$. Set

$$
g_l := \int_0^\infty r^{2l+2} h(r) e^{-2\alpha r^2}\,dr,
\qquad
c_l := g_l^{-1},
\qquad
\phi_{lm, L}(r) := \sqrt{c_l}\, h(r) r^l e^{-\alpha r^2} Y_{lm}(\hat r)\,\mathbf{1}_{|r| \le L/2},
$$

shifted to $y_j$ as $\phi_{lm, j}(x) = \phi_{lm, L}(x - y_j)$ using the centered representative in $[-L/2, L/2]^3$. Since $h$ is a sum of strictly positive Gaussians, $h_L(r) \ge h(r)\mathbf{1}_{|r|\le L/2}$ pointwise. For any $f \in L^2(\mathbb{T}_L^3)$, let $a_{lm} = \langle \phi_{lm, j}, f\rangle$ and put $w = \sum_{l,m} a_{lm} (\phi_{lm, j}/h_j)$. Then $\sum |a_{lm}|^2 = \langle w, f\rangle_{L^2(h_j)} \le \|w\|_{L^2(h_j)} \|f\|_{L^2(h_j)}$, and using $h^2/h_L \le h$ on $B_{L/2}$ plus rotational symmetry of $h(r)e^{-2\alpha r^2}$ on $B_{L/2}$ gives

$$
\|w\|_{L^2(h_j)}^2
\le \int_{B_{L/2}} h(r) \left|\sum_{l,m} a_{lm} \sqrt{c_l}\, r^l e^{-\alpha r^2} Y_{lm}(\hat r)\right|^2 d^3r
= \sum_{l,m} |a_{lm}|^2 c_l \int_0^{L/2} r^{2l+2} h(r) e^{-2\alpha r^2}\,dr
\le \sum_{l,m} |a_{lm}|^2.
$$

Thus $\sum_{l=0}^3 \sum_{m=-l}^l |\phi_{lm, j}\rangle\langle \phi_{lm, j}| \le h_j$ as operators on $L^2(\mathbb{T}_L^3)$ at **every** finite $L > 0$. Setting $u_{lm, j} = M\sqrt{F_L}\phi_{lm, j}$, we obtain

$$
\mathcal{S}_a^2 \ge \mathcal{M}_0 + \mathcal{E}_j,
\qquad
\mathcal{E}_j := \sum_{l=0}^3 \sum_{m=-l}^l \bigl(L_{|u_{lm,j}\rangle\langle u_{lm,j}|} + R_{|u_{lm,j}\rangle\langle u_{lm,j}|}\bigr).
$$

**Step 2c (Exact Woodbury subtraction — separate quadratic terms).** Factor $L_{|u\rangle\langle u|} = \mathcal{L}_u \mathcal{L}_u^*$ where $\mathcal{L}_u(f) = |u\rangle\langle f|$ (adjoint $\mathcal{L}_u^*(X) = X^* u$), and $R_{|u\rangle\langle u|} = \mathcal{R}_u \mathcal{R}_u^*$ where $\mathcal{R}_u(f) = |f\rangle\langle u|$ (adjoint $\mathcal{R}_u^*(X) = X u$). For any finite list of nonzero vectors $\{\psi_{r,j}\}$ grouped by slots $(\mathcal{L}_{lm}, \text{or } \mathcal{R}_{lm})$ with slot-wise Gram matrix $G_{\psi, L}$ (strictly positive definite, block-diagonal across slots), the operator $\mathcal{B}_j : \mathbb{R}^{d_{\rm test}} \to \mathcal{HS}$ whose columns are $E_{r,j} = |u_{lm,j}\rangle\langle \psi_{r,j}|$ or $|\psi_{r,j}\rangle\langle u_{lm,j}|$ satisfies $\mathcal{B}_j G_{\psi, L}^{-1} \mathcal{B}_j^* \le \mathcal{E}_j$. By inversion order reversal and the exact Woodbury identity we get

$$
\mathcal{S}_a^{-2}
\le (\mathcal{M}_0 + \mathcal{B}_j G_{\psi, L}^{-1} \mathcal{B}_j^*)^{-1}
= \mathcal{M}_0^{-1} - \mathcal{M}_0^{-1}\mathcal{B}_j\bigl(G_{\psi, L} + \mathcal{B}_j^* \mathcal{M}_0^{-1}\mathcal{B}_j\bigr)^{-1}\mathcal{B}_j^*\mathcal{M}_0^{-1}.
$$

Taking the inner product with $B_{j,\nu}$ gives

$$
\langle B_{j,\nu}, \mathcal{S}_a^{-2} B_{j,\nu} \rangle_{\mathrm{HS}}
\le \langle B_{j,\nu}, \mathcal{M}_0^{-1} B_{j,\nu} \rangle_{\mathrm{HS}}
- \underbrace{v_{j,\nu}^T T_L^{-1} v_{j,\nu}}_{\ge\, 0\text{ (additive)}},
$$

where $T_L := G_{\psi, L} + \mathcal{B}_j^* \mathcal{M}_0^{-1} \mathcal{B}_j$ is **deterministic and independent of both $y_j$ and $Y_{\setminus j}$** (by translation invariance of $\mathcal{M}_0$ on $\mathbb{T}_L^3$), and $v_{j,\nu} := \mathcal{B}_j^* \mathcal{M}_0^{-1} B_{j,\nu}$.

Because the first term is bounded separately by the $\kappa$ kinetic term minus the Palm covariance saving $S$, and the second term is subtracted from $\mathcal{M}_0^{-1}$ itself before that bound is applied, there is **separate quadratic terms** between $S$ and $S_{\mathrm{hole}}$.

Applying Jensen's inequality to the convex quadratic form $v \mapsto v^T T_L^{-1} v$ under the Palm distribution (averaging over $j$ and dividing by $V n_y$) gives a subtraction from the kinetic energy $\frac{1}{2V}\mathbb{E}\sum_{j,\nu}\|Z_{j,\nu}\|_{\mathrm{HS}}^2$ of at least

$$
S_{\mathrm{hole}, L} = \frac{n_y}{2}\sum_{\nu=1}^3 \bigl(\mathbb{E}_{\mathrm{Palm}}[v_{j,\nu}]\bigr)^T T_L^{-1} \bigl(\mathbb{E}_{\mathrm{Palm}}[v_{j,\nu}]\bigr).
$$

Here $\mathbb{E}_{\mathrm{Palm}}[\partial_{y_j,\nu} P(x)] = p_L \alpha_L(x - y_j)\,\partial_{x,\nu} h_L(x - y_j)$ (since $\partial_{y_j,\nu}(1 - h_L(x - y_j)) = +\partial_{x,\nu} h_L(x - y_j)$ and the conditional mean of $P_{\setminus j}$ given a particle at $y_j$ equals $p_L K_{h,L}(x - y_j, x - y_j)/n_y$). Writing $s = 1/p \in [L_0, U_0]$ (the certified inverse-normalization interval from `#348678`, computed here) and factoring out $p_L = 1/s$, the rescaled mean target is $\bar B_\nu = \sqrt{F_L}(\alpha_L \partial_\nu h_L)\sqrt{F_L}$ and the prefactor becomes $(n_y/2) s^{-2}$.

**Step 2d (Partial-wave block decomposition in the continuum limit).** Fix $\nu = z$ (all three Cartesian directions give identical limits by rotational invariance, multiplying the $\nu = z$ contribution by $3$). For each $l \in \{0,1,2\}$ with $\gamma_l \in \{3/20, 7/50, 9/50\}$ and each $m \in \{-l,\dots,l\}$, define the trial radial functions $\psi_{L, l}(r) = r^{l+1} e^{-\gamma_l r^2}$ and $\psi_{R, l}(r) = r^l e^{-\gamma_l r^2}$, and choose test vectors (shifted to $y_j$ and periodized/cut off to $|k|\le L$) given by

$$
E_{L,m}^{(l)} = |u_{l,m}\rangle\langle \sqrt{F_L}\,\psi_{L,l} Y_{l+1,m}|,
\qquad
E_{R,m}^{(l)} = |\sqrt{F_L}\,\psi_{R,l} Y_{l,m}\rangle\langle u_{l+1,m}|,
$$

together with their adjoints $E'_{L,m}{}^{(l)} = (E_{R,m}^{(l)})^*$ and $E'_{R,m}{}^{(l)} = (E_{L,m}^{(l)})^*$. Notice each slot receives at most two vectors, always of distinct angular momentum ($l' = 0$ vs $l' = 2$ inside $\mathcal{L}_{1,m}, \mathcal{R}_{1,m}$, and $l' = 1$ vs $l' = 3$ inside $\mathcal{L}_{2,m}, \mathcal{R}_{2,m}$).

As $L \to \infty$, by exponential Gaussian decay in both $r$ and $k$ and uniform convergence of the periodised chains in `#357520`, $G_{\psi, L}$ converges to the diagonal matrix of continuum norms $\|\sqrt{F}\psi_{L/R,l}\|_2^2$, and by rotational invariance of $\mathcal{M}_0^{-1}$, the six angular-momentum sectors $(l, l+1)$ and $(l+1, l)$ ($l = 0,1,2$) and all distinct $m$ decouple completely into identical $2\times 2$ blocks

$$
T^{(l)} = \begin{pmatrix} T_{LL}^{(l)} & T_{LR}^{(l)} \\ T_{LR}^{(l)} & T_{RR}^{(l)} \end{pmatrix},
$$

with right-hand side $\gamma_{l,m} (x_L^{(l)}, x_R^{(l)})^T$, where $\gamma_{l,m} = \int_{S^2} Y_{lm}\cos\theta\,Y_{l+1,m}\,d\Omega = \sqrt{\frac{(l+1)^2 - m^2}{(2l+1)(2l+3)}}$ satisfies $\sum_{m=-l}^l \gamma_{l,m}^2 = \frac{l+1}{3}$. Summing over $m$, the two adjoint-symmetric blocks ($E$ and $E'$, factor $2$), and $\nu \in \{x,y,z\}$ (factor $3$) gives the exact continuum factor $2(l+1)$ and the subtraction

$$
S_{\mathrm{hole}} = \frac{n_y}{2 s^2}\sum_{l=0}^2 2(l+1)\,\sup_{y \in \mathbb{R}^2} \frac{(y^T x^{(l)})^2}{y^T T^{(l)} y}.
$$

In `run.py`, we restrict to explicit positive scalar test ratios $y = (1, \rho)^T$ ($\rho = 0, 0.1, \dots, 4.0$), checking strict positivity of denominator and lowered numerator so the strict inequality persists for all sufficiently large $L$.

*($\partial_{x,z} h(r) = -r\cos\theta\,g(r)$ with $g(r) = 2\sum p c e^{-p r^2} > 0$, so $B_z = -\sqrt{F} r\cos\theta\,\alpha g \sqrt{F}$ is self-adjoint. Hermitian transposition preserves real inner products with $B_z$ and swaps ket/bra angular momenta while $\mathcal{M}_0^{-1}$ commutes with Hermitian transposition.)*

**Step 2e (Accounting for $\alpha - 1 - \mathrm{mid}$ via Cauchy–Schwarz).** Write $\bar B_z = B_{\mathrm{mid}} + \delta B$ where $B_{\mathrm{mid}} = \sqrt{F}((1 + \mathrm{mid})\partial_z h)\sqrt{F}$ and $|\alpha - 1 - \mathrm{mid}| \le \mathrm{spread}$. For any $y = (1, \rho)^T$, let $E_y = y_1 E_L^{(l)} + y_2 E_R^{(l)}$ and $T_0^{(l)} = T^{(l)} - \operatorname{diag}(n_{pL}^{(l)}, n_{pR}^{(l)})$. By Cauchy–Schwarz,

$$
|\langle E_y, \mathcal{M}_0^{-1} \delta B\rangle|
\le \sqrt{y^T T_0^{(l)} y}\cdot \sqrt{\langle \delta B, \mathcal{M}_0^{-1} \delta B\rangle}.
$$

Because $W_p(k, k')/(4p^2) \le \sqrt{W_p(k,k)W_p(k',k')}/(4p^2)$, Cauchy–Schwarz in $k$ gives $\sup_q \int_k F(k)F(k-q)/(\sqrt{1-F(k)}+\sqrt{1-F(k-q)})^2 \le \frac{1}{4}\int_k F^2/(1-F) = \kappa$. Therefore

$$
\langle \delta B, \mathcal{M}_0^{-1} \delta B\rangle
\le \kappa \int \mathrm{spread}(r)^2 |\partial_z h(r)|^2\,d^3r
= \frac{\kappa}{3}\int \mathrm{spread}(r)^2 |\nabla h(r)|^2\,d^3r,
$$


Here $\mathrm{mid}=b$ and $\mathrm{spread}=s$ are the fourth-order
midpoint and radius in the Palm estimate. The fifth term remains in
the mean lower bound and in the separate diagonal estimates. This
reduces the number of terms in products of Gaussian sums.

The radial right-hand sides remove the angular coefficient. Use the
$m=0$ component to estimate them and divide by $\gamma_{l,0}\ge1/2$.
Accordingly the verifier doubles the full Hilbert–Schmidt errors from
both the multiplier approximation and the spread. All $m$ then share
the same radial bound. The overall minus sign from the derivative
drops out of the square. A denominator upper bound uses the entire
interval, while the spread correction uses the upper bound for the
denominator minus lower bounds for the two Gram terms.

For the thermodynamic passage, the clipped vectors differ from their
Gaussian periodizations in $L^2$ by exponentially small tails. The
cutoff multipliers converge on each compact momentum set and are
uniformly bounded. Finite diagonal chains converge locally and are
uniformly bounded. The neglected diagonal tails are bounded uniformly
by a geometric series since the norm bound stays strictly below one.
Multiplication by $\nabla h_L$ gives an integrable Gaussian majorant
on centred cubes. Thus the Fourier transforms of the mean derivative
fields converge uniformly on compact sets by dominated convergence
and equicontinuity. The matrix elements after applying the bounded
Sylvester inverse now converge by Riemann sums with Gaussian tails
from the orbitals or $F$. The clipping error follows by Cauchy–Schwarz
and the bounded Hilbert–Schmidt norm of the mean target. The limiting
Gram blocks are strictly positive, so the finite Gram inversions are
legitimate for all sufficiently large boxes.
## Numerical verification

Run `python3 -I run.py` with mpmath. Decimal constants in the witness are exact inputs. The program uses Fraction exponents, integer combinatorics and directed mpmath.iv intervals at 84 decimal digits. It checks signs and compares the complete outward enclosure with the rational target. No stochastic data or exterior assets are used.

* A Gaussian $e^{-p|r|^2}$ integrates to $(\pi/p)^{3/2}$. For the moments weighted by $1/|r|$ and $|r|^2$ the values are $2\pi/p$ and $3(\pi/p)^{3/2}/(2p)$. Multiplication adds rational exponents. A momentum Gaussian has inverse transform $(4\pi p)^{-3/2}e^{-|r|^2/(4p)}$. The convolution in the saving uses $\int_k e^{-a|k|^2-b|k-q|^2}=(4\pi(a+b))^{-3/2}e^{-ab|q|^2/(a+b)}$.
* A chain of $m$ integration vertices gives an exponent $-\sum M_{ij}x_i\cdot x_j+2\sum b_i x_i\cdot r-c|r|^2$. Completing squares by rational elimination gives amplitude $(\pi^m/\det M)^{3/2}$ and rate $c-b^\top M^{-1}b$. Every pivot must be positive. For the centred gradient chains the insertion $x_0\cdot x_j$ multiplies by $3(M^{-1})_{0j}/2$. The derivative of each Gaussian supplies the additional factor $-2p$ times its coordinate.
* An occupation has the form $u=c e^{-a|k|^2}-d e^{-b|k|^2}$ with $c>d>0$ and $b>a>0$. Its maximum is found by differentiating in $|k|^2$. For $u\log u$, expand $\log(1-(d/c)e^{-(b-a)|k|^2})$ through order 90. Omitting the negative remainder increases the integral. Powers use the binomial identity before integration.
* In the down entropy the tail starting at $m=28$ costs at most $\|Y\|_\infty^{26}\int_k Y^2/27$. In the up entropy sum from $m=3$ through 105, use $e_{\min(m,27)}U^m\int_k X^m$ for the $m$th moment. The remaining tail costs at most $e_{27} U^{105}\int_k X^{105}/105$ because $UX\le1$ and $\sum_{m=106}^\infty1/(m(m-1))=1/105$. Apply the improvements for the third and fourth powers described above. For $4\kappa$ the powers of $UX$ through 105 have remaining sum at most $U^2\int_k X^2\,r^{104}/(1-r)$ with $r=\|UX\|_\infty$. The subtraction uses the opposite bound $L_0$.
* For $(1-h)\chi=h-\sum_{j\ge2}h^j/[j(j-1)]$ the subtracted tail from 27 is at most $h^{27}/26$. In $1/(1-h)$ the tail from 26 is at most $h^{26}/(1-h(0))$.
* Put $t=|r|^2$. The terms involving $g-1$ are bounded by the integral on $[0,\infty)$ of
$$ \pi\left[n_x^2-K_X^2+T\sqrt t\,K_X^2\right](e^\psi-1). $$

For each Gaussian sum in $u=r^2$ use rate $p\ge0$ and derivative
coefficients $c(-p)^j/j!$. On each group of eight cells of width
$2^{k-4}$, re-anchor the exponentials at the left edge and use
multiplication by the full and half step exponentials. The fixed-point
grid $2^{-128}$ receives both endpoints rounded outward from their
binary mantissas and exponents. Products take all four corners and
round outwards by integer shifts, with unbounded integers. A full-cell
exponential ranges between its two endpoint values. For $E=e^\psi$
Taylor coefficients obey $jE_j=\sum_{i=1}^j i\psi_i E_{j-i}$.
Multiply series by convolution, integrating orders 0 through 7 from
the midpoint, and order 8 using the entire cell as an enclosure of
the Lagrange coefficient. The eighth power is nonnegative. Integrate
$(u-c)^j$ against $1$ or $\sqrt u$ by binomial expansion about zero,
including the first cell. For the pair integral use $k=0,\ldots,9$
and beyond $A=511.5$ use $|e^\psi-1|\le2C e^{-pu}$ with $C$ the
absolute coefficient sum, $p$ the minimum rate and $Ce^{-pA}<1/2$.
Use $|K_X|\le n_x$ and $\sqrt u\le u$ there. For the entropy integrals
use $k=0,\ldots,10$ with $A=1023.5$ and weight $2\pi\sqrt u$.
For each kernel-square term use the absolute coefficient times
$(e^B-1)e^{-pA}(\sqrt A/p+1/(2\sqrt A p^2))$ before the factor $2\pi$,
by the tangent bound on the square root.

## Rigorous Interval Evaluation of `local_hole_saving`

All calculations execute in `mpmath.iv` (`iv.dps = 84` for the main `#348678` calculation and `spread`/`g_mid` preparation. `iv.dps = 55` inside `local_hole_saving`, with $s$ enclosed in `[L.a, U.b]`).

1. **Positive quadrature for $1/s^2$.** Using $\frac{1}{s^2} = \int_0^\infty t e^{-ts}\,dt$, we place 24 positive nodes/weights $(t_q, w_q)$ on $[0,1]\cup[1,6]\cup[6,40]$ (6, 8, 10 Gauss–Legendre points respectively, and no proof relies on GL optimality). `_certify_inv_s2_quad` certifies directly in `mpmath.iv` via a second-order centered Taylor bound on 200 subintervals that
   $$\left|\frac{1}{s^2} - \sum_{q=1}^{24} w_q e^{-t_q s}\right| \le \varepsilon_s \le 2.2\times 10^{-5}$$
   for all $s \in [2\sqrt{1 - r_{\max}}, 2]$. The residual $\varepsilon_s$ is propagated rigorously into every entry of $T^{(l)}$ via bounds on the squared $k$-space norms $n_{u0}, n_{u1}, n_{pL}, n_{pR}$ and into $x_{L,R}^{(l)}$ via $\varepsilon_s \|E_{L/R}\|_{\mathrm{HS}} \|B_{\mathrm{mid}}\|_{\mathrm{HS}}$, using $\|B_{\mathrm{mid}}\|_{\mathrm{HS}} \le \sqrt{\int_k F^2}\,\|z g_{\mathrm{mid}}\|_2$.
2. **Analyticity strip for $F(k)$.** `_certify_F_strip` encloses $|F(x + i a_k)|$ at $a_k = 0.2$ on $x \in [0, 3]$ with 300 interval boxes and bounds $x \ge 3$ by the triangle inequality, proving $|F(k)| \le F_{\mathrm{strip}} < 1$ on $|\Im k| \le a_k$ by the Maximum Modulus Principle. Hence $\operatorname{Re}(1 - F(k)) > 0$, $\sqrt{1-F(k)}$ is analytic with $\operatorname{Re}\sqrt{1-F(k)} > 0$, and $|e^{-t_q\sqrt{1-F(k)}}| \le 1$ throughout the strip.
3. **Strip trapezoid rules in $k$ and $r$.** Define $a_q(r) = \sqrt{2/\pi}\int_0^\infty k^2 F(k)e^{-t_q\sqrt{1-F(k)}}\hat f_l(k) j_l(kr)\,dk$ using the exact Hankel transform $\hat f_l(k) = k^l (2p)^{-l-3/2} e^{-k^2/(4p)}$ of $r^l e^{-p r^2}$. Using $|j_l(z)| \le e^{|\Im z|}$ (from the Legendre integral representation $j_l(z) = \frac{1}{2i^l}\int_{-1}^1 e^{iz\mu}P_l(\mu)\,d\mu$) gives the following estimates.
   - Every $k$-integrand in $T^{(l)}$ and $a_q, b_q$ is even and analytic on $|\Im k| \le 0.2$. Trapezoid spacing $h_k = 0.05$ ($M_k = 100$, $K_{\max} = 5.0$) gives factor $2/(e^{2\pi a_k/h_k}-1) \approx 2.4\times 10^{-11}$, plus explicit Gaussian line-norm and tail bounds.
   - The $r$-integrand $r^3 g_{\mathrm{mid}}(r) a_{q,\mathrm{trap}}(r) b_{q,\mathrm{trap}}(r)$ is even (since $j_l j_{l+1}$ is odd and $r^3$ is odd) and entire on $|\Im r| \le 0.5$. Spacing $h_r = 0.125$ ($M_r = 112$, $R_{\max} = 14.0$) gives factor $2/(e^{2\pi a_r/h_r}-1) \approx 2.4\times 10^{-11}$, plus explicit coefficient-wise absolute-value (`|c|`, making no sign assumption on `mid`) line-norm and tail bounds.
   - `_jl_iv` evaluates $j_l(z)$ rigorously using the alternating Taylor series with tail bound for $z < 0.8$ and the exact trigonometric expressions for $z \ge 0.8$.


The finite Hankel dot products use the same outward fixed-point
conversion as the entropy integrals. Both inputs are converted to
intervals in units of $2^{-128}$, the four endpoint products give
the extrema, and floor and ceiling division return to the same units.
The integer sums are exact before conversion back to intervals.

For clarity, $\hat f_l$ in a hole column is multiplied additionally by
$M(k)$ from the resolvent projection. Its modulus on the whole strip is
bounded by $C_M=(1+\beta)/\sqrt{1+\beta^2/(2d(1+d))}>1$ since the
principal root has positive real part. Use this bound on each transform,
$C_M^2$ for products and for the squared norms of the hole vectors.
The other squared norms entering the Gram terms are integrated exactly
as finite Gaussian sums. For each quadrature node the multiplier factors
between ket and bra. Thus the Hilbert–Schmidt Gram terms are products
of radial inner products with measure $k^2 F(k)e^{-t_q\sqrt{1-F(k)}}dk$.
In the numerator, transforming both sides back to position space gives
the two Hankel factors above, integrated against $r^3g_{\rm mid}(r)$
after removing the angular coefficient, where
$g_{\rm mid}=(1+\mathrm{mid})\sum_p 2p h_p e^{-pr^2}$.
The ratio test in the code uses the same $c_l^{1/2}$ normalizers on
both sides. Positive quadrature weights are checked after conversion
from exploratory nodes to decimal intervals. The residual test bounds
the value and first derivative at each cell midpoint and the second
derivative on the cell, including the entire infinite-time remainder.

Here are details of the strip bounds. For an even analytic integrand
vanishing at zero, Poisson summation and shifting the nonzero Fourier
frequencies to the two strip edges give a half-line trapezoid error
at most $2/(e^{2\pi a/h}-1)$ times an upper bound on the full boundary
line integral of its absolute value. The shifts are valid by Gaussian
decay. In the line norms use $|x+ia|^m\le2^{m-1}(|x|^m+a^m)$,
$|e^{-p(x+ia)^2}|=e^{pa^2-px^2}$ and integrate the two half lines by
Gaussian moments. Beyond grid endpoint $K$, the omitted trapezoid
sum is bounded by the integral of each decreasing envelope
$x^m e^{-px^2}$ from $K$. For momentum the exponents include at least
$1.144$ and $m\le8,K=5$. For position they include at least $0.112$
and $m=3,K=14$. The tail routine integrates odd powers by parts and
majorizes even powers by the next odd power divided by $K$.

Each Hankel error thus has form $A e^{a_k r}+B$ from line and tail.
Bound the product error by the two single errors times the opposite
exact real-axis absolute integral bound plus their product. To integrate
against $r^3|g_{\rm mid}|$ use
$b r\le pr^2/2+b^2/(2p)$ for $b=a_k,2a_k$. Then for the remaining
finite Hankel sums use $|j_l(kr)|\le e^{k a_r}$ on the position strip,
and one on its real axis. This gives the separate position errors in
the program. No numerical convergence estimate or observed agreement
is used to set the interval.
