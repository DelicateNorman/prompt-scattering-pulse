# Prompt scattering and the energy in a delayed pulse

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Equal contributions. Proposed problem with partial results for review.

## 1. A periodic lossless delay network

Consider two ports carrying complex field envelopes. One round trip takes one unit of time. With the convention $e^{-i\omega t}$ a unit delay multiplies by $z=e^{i\omega}$. Use a symmetric two-by-two rational scattering matrix $S(z)$ analytic on the closed disk and unitary on its boundary. This describes a reciprocal, causal and lossless discrete time response. Contractivity inside follows by applying the maximum principle to scalar matrix elements between unit vectors.

Let $t=S_{12}=\sum_{j\ge0}t_j z^j$ and $\tau=d\arg t(e^{i\theta})/d\theta$. For a unit packet in one time slot, $|t_j|^2$ is the transmitted energy in slot $j$. We impose throughout the entire frequency period
$$
 |t|^2\ge T=9/10,\qquad
 aN\le\tau\le A N,\qquad
 a=9/10,\quad A=11/10,
$$
and require winding number $N\ge1$ for $t$, so the mean group delay is $N$. We allow complex coefficients. There is no material or thickness constraint.

The prompt matrix $S(0)$ acts before any delayed field returns. Its determinant magnitude $r$ is the product of its singular values. We ask how close this prompt response can get to the optimum if at most half the input energy reaches the output in the mean-delay slot. Put
$$
 \Delta_N=\frac1{37}-\sup\{|\det S(0)|:\ S\text{ as above},\ |t_N|^2\le1/2\}.
$$
Only sufficiently large $N$ are needed.

**Question.** Does $N^2\Delta_N$ converge, and if so what is the limit?

**Results.** Without the slot restriction the exact maximum of $r$ is $1/37$ at every order. With the restriction there are constants $0<c<C<\infty$ such that
$$
 c/N^2\le\Delta_N\le C/N^2
$$
for all sufficiently large $N$. The constants are not optimized. Both the winding and the slot constraint refer to the transmission, not to a scattering eigenchannel.

\newpage

## 2. Two conditional variances

Put $B=-\det S$. Unitarity and the inverse formula give $t=B\bar t$ on the circle, so $B=t/\bar t$ there. Thus $B$ is a finite Blaschke product of degree $2N$, and its phase speed is $2\tau$. The factorization follows by removing the disk zeros and applying the maximum principle to the remaining factor and its reciprocal. Multiplication of $S$ by a constant phase allows $B(0)=r\ge0$. Write $u=t(0)$.

For uniform incident frequency the density of $\arg B=v$ relative to $dv/(2\pi)$ is
$$
 F(v)=\sum_{B=e^{iv}}\frac1{2\tau}=\frac{1-r^2}{|e^{iv}-r|^2}.
$$
Indeed change variables on the $2N$ sheets, then compare Fourier moments using the mean-value property of $B^l$. Conditional expectations at $v$ use the weights $1/(2\tau F(v))$. All formulas are continuous locally in $v$ since $\tau>0$.

The conditional variable $e^{-iv/2}t$ is real. Write $x,y$ for its means at $0,\pi$, and $W_0,W_\pi$ for the corresponding second moments. Put $k=(1-r)/(1+r)$, so $F(0)=1/k$ and $F(\pi)=k$. We claim
$$
 x=\frac{2\Re u}{1+r},\qquad y=\frac{2\Im u}{1-r},
 \qquad W_0-x^2=k^2(W_\pi-y^2). \tag{1}
$$
In fact the unnormalized conditional sum of $t$ is
$$
 \frac u{1-r e^{-iv}}+\frac{\bar u e^{iv}}{1-r e^{iv}}.
$$
For $l\ge1$, the averages of $tB^l,t\bar B^l$ are $ur^l,\bar u r^{l-1}$ by analyticity and $t=B\bar t$. Likewise the average of $|t|^2 B^l$ is $u^2r^{l-1}$. With $P$ the mean power, this gives
$$
 W_0=kP+\frac{2\Re(u^2)}{1+r},\qquad
 W_\pi=P/k-\frac{2\Re(u^2)}{1-r}.
$$
Substitution proves (1).

\newpage

### A sharp prompt bound

At $B=1$ exactly $N$ values of $t$ are positive and $N$ negative since the phase increases through $N$ full turns. Choose the overall sign so the conditional probabilities are $(1+d)/2,(1-d)/2$ respectively with $d\ge0$. The positive group has probability at most $k/(2a)$ by the lower delay bound, so $0\le d\le k/a-1$. The two group means are separated by at least $2\sqrt T$. Using (1),
$$
 T[1-(k/a-1)^2]\le T(1-d^2)
 \le W_0-x^2=k^2(W_\pi-y^2)\le k^2.
$$
Solving gives
$$
 k\ge k_*=\frac{2Ta}{T+a^2}=\frac{18}{19},
 \qquad r\le r_*=\frac1{37}.
$$

Write $\delta=r_*-r$. We record uniform consequences as $\delta\to0$, allowing $N$ to vary. All gaps in the chain are $O(\delta)$ by smoothness. Since $d_*=k_*/a-1=1/19>0$, this gives $d=d_*+O(\delta)$. Also $y=O(\sqrt\delta)$. The variance between groups is the product of their probabilities times the squared difference of their means. Both probabilities stay bounded below. Thus the group means differ from $\pm\sqrt T$ by $O(\delta)$ and $x=\sqrt T\,d_*+O(\delta)$.

Let $p_j$ be the angles with $t>0,B=1$ and $q_j$ those with $t<0,B=1$, interlaced so $p_j<q_j<p_{j+1}$. Use lifts with cyclic indexing and one turn added after $N$ indices. At either set write $\lambda=\tau/N$. With $\langle\cdot\rangle$ denoting the arithmetic mean over one set,
$$
 \left\langle |t|-\sqrt T\right\rangle_{p,q}=O(\delta)
 \quad\text{on each set},\qquad
 \langle\lambda-a\rangle_p=O(\delta). \tag{2}
$$
Indeed all conditional weights are comparable to $1/N$, and
$\langle1/\lambda\rangle_p=(1+d)/k=1/a+O(\delta)$.
No upper-delay saturation at the negative set is assumed.

\newpage

## 3. An exact family of two-port cells

In this section fix $d_*=1/19$ and let $k$ equal or slightly exceed $k_*$. Write $R=(1-k)/(1+k)$, $T'=k^2/(1-d_*^2)$ and define
$$
 \begin{aligned}
 D(z)&=1+(1+R)d_*z+Rz^2,\\
 B_k(z)&=\frac{z^2+(1+R)d_*z+R}{D(z)},\\
 t_k(z)&=\frac{\sqrt{T'}(1+R)[z+d_*(1+z^2)/2]}{D(z)},\\
 s_k(z)&=\tfrac i2\sqrt{1-T'}(1+B_k(z)).
 \end{aligned}
$$
Use equal diagonal entries $s_k$ and equal off-diagonal entries $t_k$. The denominator is nonzero on the closed disk by the strict triangle bound. On its boundary $t_k^2=B_k|t_k|^2$ and $s_k^2=-B_k|s_k|^2$. For $z=e^{i\psi}$, $X=\cos\psi$, put $J=(X+d_*)^2+k^2(1-X^2)$. Direct substitution gives
$$
 |t_k|^2=T'\frac{(1+d_* X)^2}{J}
       =1-(1-T')\frac{(X+d_*)^2}{J},\qquad
 \tau_k=k\frac{1+d_* X}{J}.
$$
Thus $|t_k|^2+|s_k|^2=1$ and the columns are orthogonal. The negative determinant is $B_k$. The power is at least $T'$ since $1-T'\ge0$ and $(X+d_*)^2\le J$. The transmission winds once.

At $k_*$, $\tau_k-a$ vanishes only at $X=1$, with a simple zero in $X$, and $\tau_k<A$ strictly. Indeed at $k_*$ we have
$$
 \tau_{k_*}=\frac{342+18X}{325+38X+37X^2}.
$$
The lower comparison factors with a positive linear factor times $1-X$ and the upper comparison has negative discriminant. Since $\tau_k(1)=k/(1+d_*)$, compactness and smoothness give, for $k\ge k_*$ sufficiently close,
$$
 a+c(k-k_*+|1-z|^2)\le \tau_k\le A-c \tag{3}
$$
with a fixed $c>0$. Composing the cell at $k_*$ with $z^N$ proves sharpness in Section 2.
\newpage

## 4. What near equality controls

Suppose $N\to\infty$ and $\delta=o(N^{-2})$. We show $|t_N|$ approaches the magnitude of the first transmission coefficient of the cell in Section 3 at $k_*$. The main difficulty is that (2) controls the delays on only one of two interlaced sets.

Use the root mean square norm on vectors of length $N$. All constants are independent of $N$. Both sets together have consecutive angular gaps between $\pi/(AN)$ and $\pi/(aN)$, by transmission phase advance. A dot denotes differentiation in the variable $N\theta$.

### Uniform smoothness

The boundary functions $S,B$ have bounded derivatives in this scaled variable through any fixed order. Indeed each zero $w$ of $B$ gives a summand $(1-|w|^2)/|e^{i\theta}-w|^2$ in $2\tau$. Evaluating at the nearest boundary point gives $1-|w|\ge1/(2AN)$. For $z=u e^{i\theta}$ with $1-c/N\le u\le1$ and $c$ small, the squared modulus of the corresponding Blaschke factor is
$$
 1-\frac{(1-u^2)(1-|w|^2)}{|1-\bar w z|^2}.
$$
The denominators are comparable to their boundary values, so the sum of all subtracted terms is $O(c)$ by the delay bound. Thus $|B|$ is bounded below there, since the product of $1-\epsilon_j$ is at least $1-\sum\epsilon_j$ for $\epsilon_j\in[0,1]$. The reflection identity $S(z)=[S(1/\bar z)^*]^{-1}$ extends this uniform boundedness across the circle to distance comparable to $1/N$ by the cofactor formula. The identity follows on the circle and hence rationally. Cauchy's estimates prove the assertion.

Consequently $\lambda=\tau/N$ and $b=|t|/\sqrt T$ have uniformly bounded second derivatives since $|t|\ge\sqrt T$. For either nonnegative function $g=\lambda-a,b-1$, Taylor's inequality on the line gives $|\dot g|^2\le Cg$ by taking a step against the derivative. Equation (2) shows $\dot b$ has root mean square $O(\sqrt\delta)$ on both node sets, and $\dot\lambda$ has this bound at the positive nodes.

\newpage

### Two sums of simple poles

Use the analytic functions and kernels
$$
 H_\pm=\frac{1+B\pm2t/\sqrt T}{1-B},
 \qquad K_\xi(z)=\frac{\xi+z}{\xi-z},\qquad |\xi|=1 .
$$
Their boundary values are purely imaginary away from poles. With nodes $\theta_j$ ranging over both sets, one has
$$
 H_\pm(z)=i\Im H_\pm(0)+\sum_j w_j^\pm K_{e^{i\theta_j}}(z),
 \qquad
 w_j^\pm=\frac{1\pm t(e^{i\theta_j})/\sqrt T}{2N\lambda_j}.
 \tag{4}
$$
Indeed these principal parts agree, and subtracting them leaves an analytic function with zero real part on the boundary. The imaginary constants are $O(\sqrt\delta)$ by (1). At the origin $\Re H_+(0)\to 1/a$, $\Re H_-(0)\to1$ since $u\to\sqrt T/37$.

Write regular value for the constant Laurent coefficient in angular displacement. The kernel has boundary value $i\cot((\theta-\theta_j)/2)$ with zero regular value. To bound the regular values of $H_\pm$, let $\varphi$ be transmission phase measured from the node and $\sigma$ the sign there. On the boundary
$$
 H_\pm=i\frac{\cos\varphi\pm\sigma b}{\sin\varphi}.
$$
The regular value divided by $i$ is
$$
 \frac{\pm\sigma\dot b}{\lambda}
 -\frac{(1\pm\sigma b)\dot\lambda}{2\lambda^2}.
$$
It is $O(\sqrt\delta)$ in root mean square for $H_+$ at either set and $H_-$ at the positive set. At negative nodes for $H_+$ use bounded $\dot\lambda$ and $\langle b-1\rangle_q=O(\delta)$ with bounded $b$.

In $H_+$ we can now replace the positive weights by $1/(aN)$ and drop the negative-node weights. In $H_-$ we may drop the positive-node weights, keeping the weights $v_j/N$ at $q_j$ where $v_j=(1+b(q_j))/(2\lambda(q_j))$ is bounded. By (2) each change costs $O(\delta)$ in total absolute weight and hence $O(N\delta)$ at any regular value since distinct nodes have separation at least $c/N$.

\newpage

## 5. Recovering both grids

Define $D(t)=\cot(t/2)$ in this section. From (4), the following three vectors have root mean square $O(\sqrt\delta+N\delta)=o(1/N)$:
$$
 \frac1N\sum_{l\ne j}D(p_j-p_l),\qquad
 \frac1N\sum_l D(q_j-p_l),\qquad
 \frac1N\sum_l v_l D(p_j-q_l).
 \tag{5}
$$

Choose $P_j=\gamma+2\pi j/N$ with $\sum(p_j-P_j)=0$ and put $Q_j=P_j+\pi/N$. For these ideal nodes the unweighted sums vanish by reflection. We claim
$$
 \|p-P\|_{\rm rms}+\|q-Q\|_{\rm rms}=o(1/N),
 \qquad \|v-1\|_{\rm rms}=o(1).
 \tag{6}
$$
For the first vector subtract its ideal value, take the inner product with $p-P$ and pair the terms $j,l$ and $l,j$. The derivative $D'\le-1/2$ along each interpolation since the differences stay strictly between consecutive poles. Thus the normalized inner product is at most
$$
 -\frac1{4N^2}\sum_{j,l}[(p_j-P_j)-(p_l-P_l)]^2
 =-\tfrac12\|p-P\|_{\rm rms}^2.
$$
This proves the first estimate for $p$.

For the second vector use the exact subtraction
$$
 D(q_j-p_l)-D(Q_j-P_l)=-c_{jl}[(q_j-Q_j)-(p_l-P_l)] .
$$
The positive coefficients, averages of $-D'$ along the segment, are comparable to $N^2/(1+|j-l|_N)^2$, where $|\cdot|_N$ is cyclic index distance. This follows from the spacing bounds at both configurations and interlacing, also along the interpolated nodes. Thus each row sum is comparable to $N^2$. Divide by that sum to express $q_j-Q_j$ as a weighted average of the $p_l-P_l$ plus an error of root mean square $o(N^{-2})$. The averaging matrix is bounded on root mean square since its row and column sums are bounded, by the summable squared inverse distance. This proves the assertion for $q$.

\newpage

### The missing weights

The same coefficient comparison in the last vector of (5), with bounded $v_l$, changes its root mean square by at most
$$
 C N(\|p-P\|_{\rm rms}+\|q-Q\|_{\rm rms})=o(1)
$$
on replacing both grids by the ideal ones. The matrix $D(P_j-Q_l)/N$ kills constants and is an isometry on the zero-mean subspace. To check this, its Fourier multipliers are
$$
 h_m=\frac1N\sum_{j=0}^{N-1}
 D(2\pi(j-1/2)/N)e^{-2\pi i mj/N}.
$$
One has $h_0=0$ by pairing. With $z_j=e^{2\pi i(j-1/2)/N}$, use $D=i(z_j+1)/(z_j-1)$. Then $h_m-e^{-i\pi/N}h_{m-1}$ averages $-i(1+z_j)e^{-2\pi i mj/N}$ for $1\le m<N$. This is $-i e^{-i\pi/N}$ at 1 and zero thereafter. Hence $|h_m|=1$ on all nonconstant modes. As the mean of $v$ tends to one by (4) at zero, this proves (6).

### Transmission in slot $N$

Evaluate (4) on $|z|=e^{-1/N}$ with normalized angular measure. Each kernel has modulus $O(N)$, and the $L^1$ norm of its derivative with respect to the node angle is $O(N)$ by integrating $2|z|/|\xi-z|^2$. The weight removals and the node replacements therefore cost $o(1)$ in $L^1$ by (6).

On a uniform grid the $v_j$ can then be replaced by one at cost $o(1)$ in $L^2$. Indeed the coefficients of the error at positive indices $m$ are twice the normalized discrete Fourier coefficients of $v-1$ modulo $N$, up to a phase and the factor $e^{-m/N}$. The sum of squared factors in each residue class is bounded by $1/(1-e^{-2})$. Apply Parseval including the constant term.

\newpage

Put $Z=e^{-iN\gamma}z^N$. The resulting uniform sums give
$$
 H_+=\frac1a\,\frac{1+Z}{1-Z}+o_{L^1}(1),\qquad
 H_-=\frac{1-Z}{1+Z}+o_{L^1}(1).
$$
These are exactly the two functions for the cell of Section 3 at $k_*$ with argument $Z$, as one can check by substitution. Recover the transmission from
$$
 t=\sqrt T\,\frac{H_+-H_-}{H_++H_-+2}.
$$
The denominator has real part at least two since $H_++H_-=2(1+B)/(1-B)$. Thus $t-t_{k_*}(Z)$ tends to zero in $L^1$ on this circle, by subtracting the two identities and using bounded cell transmission. Extraction of coefficient $N$ costs only $e$. We obtain
$$
 |t_N|\longrightarrow |t_{k_*}'(0)|
 =\sqrt T\left(\frac{38}{37}-\frac2{37^2}\right)>0.97 .
 \tag{7}
$$
This contradicts the slot constraint. If the claimed lower bound on $\Delta_N$ failed, a sequence approaching the suprema within $o(N^{-2})$ along a subsequence with $N^2\Delta_N\to0$ would give this contradiction.

For exact equality $\delta=0$ at fixed $N$, the same argument has zero errors in (2), (4)–(6) and the kernel replacements. It gives the exact transmission up to the original phase and angle choices. This rigidity need not determine the individual reflection phases.
\newpage

## 6. Moving energy out of the mean-delay slot

A change of frequency that simply distorts the phase by order one might cost order $1/N$ in the prompt bound. To achieve order $1/N^2$, we arrange that the phase speed is unchanged at all contacts with the lower delay bound.

Fix $0<\alpha<1$ and set
$$
 g(z)=z^{N-1}\frac{z+\alpha}{1+\alpha z},\quad
 p(z)=(1+\alpha z)(g(z)-1),\quad
 C(z)=\frac{zp'(z)}{zp'(z)-Np(z)} .
$$
For $N\ge3$ the $N$ roots $\xi_j$ of $p$ are the distinct points on the circle with $g=1$ by the positive phase derivative of $g$. We have
$$
 \frac{1+C}{1-C}=1-\frac{2zp'}{Np}=\frac1N\sum_j K_{\xi_j}(z).
$$
Thus $C$ is inner, analytic on the closed disk with $C(0)=0$, and the preimages of 1 have angular derivative $N$. Indeed the sum has positive real part inside and purely imaginary values on the circle away from the poles. At the poles, comparison of residues gives the derivative. This also proves degree $N$.

For $z=e^{i\theta}$ put $b=\alpha z/(1+\alpha z)$. The angular phase speed of $g$ is $N-2\Re b$. Differentiating $p$ gives the exact identity
$$
 C=\frac{g-h/N}{1-h/N},\qquad h=g\bar b+b.
$$
In particular $C=g+O(1/N)$ uniformly. With $\psi$ the phase of $C$ modulo $2\pi$ and $\mu=N^{-1}d\psi/d\theta$, we claim
$$
 \mu=1+\frac{2}{N}\Re[(e^{i\psi}-1)\bar b]
           +O(|\psi|/N^2),\qquad -\pi\le\psi\le\pi. \tag{8}
$$

\newpage

### The local cost at the delay minimum

To verify (8), expand $C/g=(1-\bar h/N)/(1-h/N)$. Its phase is $2\Im h/N+O(N^{-2})$ with the same remainder bound after up to two differentiations in $N\theta$. This follows from the convergent logarithm series since $h$ and those derivatives stay bounded. Differentiation gives
$$
 \mu=1+\frac2N\Re[(g-1)\bar b]+O(N^{-2})
$$
with one scaled derivative still controlled, since the scaled derivative of $b$ is $O(1/N)$. Replacing $g$ by $C$ costs $O(N^{-2})$ with that derivative. The resulting remainder vanishes at every $C=1$ by the exact phase speed there. Since $\mu$ is uniformly near one, the scaled distance to the corresponding node is $O(|\psi|)$, proving (8).

Now compose the Section 3 matrix with $C$, using $k=k_*+K/N^2$. Its mean delay is $N$ and its normalized delay is $\mu\tau_k(e^{i\psi})$. The power constraint and upper delay bound hold for large $N$ by (3) and the cell formula. By (3) and (8) any violation of the lower bound would require $|\psi|=O(1/N)$. On this scale set $w=N\psi$. Direct Taylor expansion gives uniformly for bounded $w$
$$
 N^2(\mu\tau_k-a)
 =\frac{K}{1+d_*}+\frac{207}{2000}w^2+2a w\Im b+o(1).
$$
Indeed the quadratic coefficient in $\psi$ is $(112a-18)/800$ from Section 3. Maximizing $|\Im b|$ on the circle gives $\alpha/(1-\alpha^2)$, for instance by mapping the circle under the fractional linear map. Completion of the square proves feasibility for all large $N$ whenever
$$
 K>K_0(\alpha)=
 \frac{2000 a^2(1+d_*)}{207}\frac{\alpha^2}{(1-\alpha^2)^2}.
$$

\newpage

### Slot power and an explicit upper bound

The coefficient of $z^N$ in $t_k(C(z))$ differs by $O(1/N)$ from that in $t_{k_*}(g(z))$ by the uniform circle estimate and smooth dependence of the cell. Only the linear term of the latter composition contributes since $g^2$ starts above degree $N$. Thus
$$
 |t_N|^2\longrightarrow
 \frac9{10}\left(\frac{38}{37}-\frac2{37^2}\right)^2 (1-\alpha^2)^2 .
$$
Taking $\alpha=8/15$ gives a limit between $0.4846$ and $0.4847$. The missing energy is redistributed to other slots and to reflection. Since $C(0)=0$, the prompt determinant magnitude is exactly $(1-k)/(1+k)$. First take the upper limit for fixed $K>K_0$, then let $K$ decrease to the threshold. This proves
$$
 0<\liminf N^2\Delta_N
 \le\limsup N^2\Delta_N
 \le\frac{2K_0(8/15)}{(1+k_*)^2}<2.414 .
$$

The construction has not been optimized over $\alpha$ or over the angular distribution of its nodes. It is not known here whether an optimal sequence can be found within such scalar compositions. The stability argument controls the regime of a vanishing scaled deficit. At a fixed positive scaled deficit, the root mean square angular errors permitted by the argument can be comparable to a whole slot of the angular grid.
\newpage

## 7. Finite networks with rigorous bounds

The file **cases.json** gives rows $[N,K,15\alpha,m]$. For each row the program **verify.py** checks the slot power and ripple with rational and integer arithmetic. Both examples have $\alpha=8/15$ and $K=5$. The bounds are $m<10^{12}|t_N|^2<m+1$ with
$$
 (N,m)=(128,491007187915),\quad(160,489720486247).
$$
The matrix is the cell of Section 3 composed with $C$ of Section 6. Its power floor, winding and prompt determinant follow analytically. Polynomial division to degree $N$ in $t_k(C)/\sqrt{T'}$ computes the desired coefficient without frequency sampling.

For the ripple test write $C=P/D$ using real integer polynomials, with $P=15zp'$, $D=15(zp'-Np)$. On the circle put
$$
 H=|D|^2=|P|^2,\quad G=\Re(P\bar D),\quad
 L=\Re(zP'\bar P-zD'\bar D).
$$
All three are polynomials in $\cos\theta$, by converting the cosine terms with the Chebyshev recurrence. Then $X=G/H$ and $\mu=L/(NH)$. Substitution into the formula in Section 3 and clearing the positive denominators reduces the two ripple comparisons to positivity of real polynomials on $[-1,1]$.

For a polynomial $f$ of degree $m'$ on $[u,v]$, test the coefficients of
$$
 (1+x)^{m'} f((u+vx)/(1+x)).
$$
Nonnegative coefficients with both extremes positive prove strict positivity. On failure, bisect the interval using the same degree parameter and try both halves. The two transforms follow by replacing $x$ with $x/(2+x)$ and $1+2x$, clearing denominators. A depth limit stops inconclusive tests. Six altered rows include an order with excessive delay and a zero correction $K$ that violates the lower delay bound.

The independent script recovers the angles by solving a scalar phase equation and computes $C$ from the sum in Section 6. Its Fourier checks are numerical. It also checks four algebraic identities symbolically. These tests do not decide convergence of the scaled deficit.

\newpage

## 8. Context and scope

The two-port model uses identical time increments and covers a whole free spectral range. The measurement in a time slot is natural for packets that are orthogonal under integer shifts. The prompt and mean-delay responses can be observed by exciting the inputs separately. Maximizing the determinant magnitude of the prompt matrix rewards keeping both prompt singular values large. The pulse constraint tests how much energy can be moved away from a prescribed time of arrival while still maintaining high transmission and small phase-slope variation.

1. Md. Danish Nadeem, [Delay analysis of ring resonator-based beam-forming network in z-domain](https://doi.org/10.24425/opelre.2024.150184), 2024, section on modelling a ring resonator in the z-domain. This gives physical background on delays and discrete transfer functions. Our variable $z$ denotes a delay, reversing a common transform convention.
2. Yixiong Chen, [Physics Commons contribution 7823](https://github.com/OpenRSI-Foundation/physics-commons/issues/7823), [Section 2](https://github.com/Schuture/physics-commons-solutions/blob/63ed8256066cb497a0979fd24e204564942ba480/swarm/PC-012845/solution.md). We use the determinant relation for a reciprocal unitary two-port.
3. X. Zhang and Z. Cui, [Physics Commons contribution 14140](https://github.com/OpenRSI-Foundation/physics-commons/issues/14140), [Sections 2–4 and 8](https://github.com/DelicateNorman/flat-resonance-delay/blob/3f55f2f68ade0020e3afba9195cf277ec0a1d812/submission/proof.md). Our related work considers the delay-bandwidth product for a finite resonance train on a real interval. Its pushforward of harmonic measure suggested using the two conditional moments in Section 2. The polynomial sign test in Section 7 uses the same subdivision method.

Here the total phase is fixed, the response is periodic, and the objective is the prompt determinant with a constraint on one time slot. We allow general reciprocal networks with complex envelope coefficients and do not require equal reflections at the two ports. The explicit examples do have equal reflections. No assertion about realization as a thin dielectric layer, robustness to loss, continuous time outside a chosen envelope model, or arbitrary incommensurate path delays is intended.
