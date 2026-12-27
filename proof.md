# The energy left after collective binding

**Xinglang Zhang and Zhiqing Cui** \hfill Partial results for review

One infinitely heavy impurity in three dimensions binds identical bosons with no direct mutual interaction. The Feshbach molecule can be occupied only once. The resulting exclusion matters even when the probability of molecular occupation is very small.

Use the static two-channel model of Shi, Yoshida, Parish and Levinsen. Count $N$ bath bosons, including any boson in the molecule. With negative effective range $r_0$, set
$$
 b=|r_0|/2,\quad a^{-1}=\kappa+b\kappa^2,\quad
 t=b\kappa,\quad L=\log(1/t),\quad 0<t<1.
$$
Here $a$ is the impurity-boson scattering length and $\kappa>0$ the dimer binding wave number. Use energy units $E_B=\hbar^2\kappa^2/(2m)$ with bath mass $m$. Write $e_N(t)$ for the spectral bottom in these units. A complete form definition follows on page 3.

Take $N\to\infty$ and $t\downarrow0$ with
$$
 \lambda_N=(N-1)/L\longrightarrow\lambda\in(0,\infty),
 \qquad q_N=(1+\pi\lambda_N)^{-1}.
$$

**Question.** Is there a finite function $C(\lambda)$ such that, along every such sequence,
$$
                   e_N(t)+N q_N\longrightarrow C(\lambda)?
$$
If so, determine it, for example by a convergent operator formula. If not, prove failure. The subtraction uses the actual $\lambda_N$, not its limit. Even replacing $N-1$ by $N$ in that subtraction would shift a finite answer.

\newpage

# Results and the remaining scale

We obtain the following estimates, uniform when $\lambda_N$ is in any compact subinterval of $(0,\infty)$:
$$
 \begin{aligned}
 -O(\sqrt N)&\le e_N(t)+Nq_N\le O(\log N),\\
 e_{N-1}(t)-e_N(t)&=q_N^2+O(N^{-1/4}).
 \end{aligned}
 \tag{1}
$$
The second line compares sectors at **the same** $t$. In particular the energy required to remove one boson stays positive in dimer units in this regime. This line requires a separate argument. The errors in the first line are too large to take a discrete derivative.

The first coefficient at fixed count, predicted in Eq. (58) of Yoshida et al., is
$$
          e_N=-N+\frac{\pi N(N-1)}L+O_N(L^{-2}),
$$
with fixed-count estimates supplied in the Commons work discussed on the last page. The second term is now extensive and a fixed-count remainder gives no uniform control. The rational function in (1) agrees to first order in the ratio but replaces a linear extrapolation which would eventually predict a positive ground energy.

## Where the rational function comes from

If the boundary density per label is $p$, the ordinary kinetic energy per particle costs at least $p^2/4$ to leading order. A separate gradient cost near the forbidden pair intersections contributes $\pi\lambda_N p^2/4$. The minimum of
$$
               (1+\pi\lambda_N)p^2/4-p
$$
is $-q_N$ at $p=2q_N$. We show that these two kinetic terms can be counted on disjoint regions and that the averaged pair density needed for the second one is at least $p^2$ up to a controlled error. No independence of the interacting ground state is assumed.

\newpage

# Precise radial model

Use $\nu=dx+t\delta_0$ on the nonnegative half-line. The one-label form and norm are
$$
 \begin{aligned}
 h_t[u]&=\int_0^\infty |u'|^2 dx-(1+t)|u(0)|^2,\\
 \|u\|_\nu^2&=\int_0^\infty |u|^2 dx+t|u(0)|^2 .
 \end{aligned}
$$
The domain is $H^1(0,\infty)$ with the molecular value at the atom equal to the trace. Completing the derivative square gives
$$
 h_t[u]+\|u\|_\nu^2=\int |u'+u|^2 dx.
$$
Thus $e_1=-1$, with orbital proportional to $e^{-x}$.

On $L^2(\nu^{\otimes N})$ take the symmetric tensor form sum, restricted to vectors zero whenever at least two coordinates are at the atom. This means zero in product-measure sense on the forbidden sectors, including the corresponding trace conditions from the faces. Write
$$
 \begin{aligned}
 T&=\sum_i\int|\partial_i\Psi|^2\,dx_i\,d\nu_{\hat i},\\
 P&=\sum_i\int|\Psi|_{x_i=0}^2\,d\nu_{\hat i},\\
 Q_N&=T-(1+t)P .
 \end{aligned}
$$
The hat means product over the remaining labels. Derivatives act only on the open part of their own axis. Define $e_N$ by the infimum on normalized vectors, $e_0=0$. Equivalently take the bottom of the associated operator on the allowed Hilbert subspace. This restricted form is closed by the trace identity and closed sector constraints. It is densely defined there: data on face interiors can be extended through thin collars, with the remaining bulk data approximated away from all faces.

\newpage

# Connection to the impurity Hamiltonian

We use the radial reduction in the earlier Commons submissions by Kuang and Qian. To fix conventions, first work in units $\hbar^2/(2m)=1$. The normalized radial open-channel variable is $u(r)$ with three-dimensional wave $u(r)/(\sqrt{4\pi}\,r)$. For molecular coordinate $d$, coupling sign chosen suitably, the cutoff square in the radial sine transform $f$ is
$$
 \int_0^\infty\left|k f(k)-
       \sqrt{\frac{2}{\pi b}}\,d\,\mathbf1_{k<\Lambda}\right|^2 dk
                      -\frac{1}{ab}|d|^2 .
$$
This is completion of the square in the bare two-channel problem with coupling squared $4\pi/b$ and the detuning in Yoshida et al., Eq. (3). Removing the cutoff gives $d=\sqrt b\,u(0)$: the difference in the square becomes the cosine transform of $u'$. Conversely an $L^2$ difference gives the weak derivative by testing in the open half-line, then fixes the trace.

The cutoff removal respects the exclusion at each fixed count. Subtract $\sqrt{2/(\pi b)}\,d\,\mathbf1_{k>\Lambda}/k$ from the limiting $f$ to obtain the cutoff coordinate. This triangular map and its inverse differ in operator norm from the identity by $O_b(\Lambda^{-1/2})$ and preserve the molecular component. Their tensor products preserve the forbidden-sector zeros. Each positive derivative square then changes only by spectator metrics tending uniformly to the identity. The bounded molecular terms and metric converge likewise, giving the limiting form after a constant shift.

Dilation to $x=\kappa r$ gives page 3. Higher partial waves are free spectators. The radial bottom is nonincreasing by appending a distant free particle, so these other sectors cannot lower it. This reduction defines the model before taking the joint limit; we do not interchange the ultraviolet and particle-number limits.

\newpage

# A box without a binding assumption

Put a Dirichlet wall at $B\ge1$ on each axis. Denote the normalized nonnegative ground vector by $\Psi$ and energy by $e_N^B$. Existence follows from compactness on the bulk box and each one-atom face separately. The bottoms decrease to the half-line infima by coordinate cutoffs, with $N,t$ fixed. We always take this box limit before using an asymptotic bound on $e_N$.

Labelled and symmetric bottoms agree. Replace a vector by the square root of the permutation average of its squared modulus. The norm and potential are preserved; the gradient does not increase by the Euclidean norm inequality, including the traces. This allows labelled trials and makes $\Psi$ also a ground vector of the labelled operator. Appending $j$ independent orbitals proportional to $\sin(\pi x/B)$, zero on the atom, gives
$$
                e_N^B-e_{N-j}^B\le j\pi^2/B^2 .
$$
On the infinite half-line this proves the monotonicity used on page 4.

Put $p=P/N$ for this symmetric $\Psi$. The one-dimensional trace estimate applied with spectator Hilbert space gives
$$
     p\le2\sqrt{T/N},\qquad
     \sup_{x\ge0}\|\Psi(x,\cdot)\|^2\le2\sqrt{T/N}.
$$
We extend by zero past the wall. The free trial estimate and $t<1$ then imply $T\le C N$, $p\le C$, with absolute constants. We need joint marginal bounds as well. A one-coordinate Sobolev estimate alone does not give such bounds in a higher dimensional corner.

\newpage

# Uniform marginal bounds

For each fixed $j\le N$, let $\rho_j(x_1,\ldots,x_j)$ be the squared norm of $\Psi$ in the remaining variables. We use
$$
                 \|\rho_j\|_{L^\infty(\nu^j)}\le C_j
 \tag{2}
$$
uniformly in $t,N,B$. Only $j\le3$ will be needed.

Remove all exclusions except those within the last $N-j$ labels. The resulting heat semigroup dominates the original one on nonnegative data. Indeed the one-body kinetic form with the trace atom is positivity preserving by the absolute-value inequality, as are tensor sums and restrictions. Add a bounded positive multiplication penalty on the newly forbidden sectors, use product splitting of the semigroup and send the penalty to infinity. Monotone convergence of forms gives the restricted semigroup extended by zero. The comparison thus holds also when some selected coordinates are on atoms.

At time one the upper semigroup factors as $j$ independent one-body semigroups and the spectator semigroup. Taking the spectator norm, using positivity in the displayed coordinates and the spectator operator norm, yields
$$
   \sqrt{\rho_j}\le
     e^{e_N^B-e_{N-j}^B}
      (e^{-h_t^B})^{\otimes j}\sqrt{\rho_j}.
$$
Here $h_t^B$ also denotes the one-body operator. For the vector-valued norm step, test against a countable dense set of unit spectator vectors and use scalar positivity.

The one-body factor has a uniform $L^2\to L^\infty$ bound: the spectral theorem bounds both the norm and the shifted square on page 3 after time one, hence the open derivative norm and the supremum including the atom. The tensor bound follows by using the point-evaluation vectors in each slot. Now $\int\rho_j=1$ and page 5 bounds the exponential. This proves (2).

\newpage

# The common scales and an upper bound

Use
$$
 \epsilon=N^{-3},\quad D=N^{-1/2},\quad
 \ell=\log(\epsilon/t)=L-3\log N.
$$
We take $N$ large so $t<\epsilon$ and $\ell$ is comparable to $N$. Constants may depend on the compact interval for $\lambda_N$. Test with the normalized orbital $u_s=c_s e^{-s x}$,
$c_s^2=2s/(1+2st)$, where $s$ is positive and bounded above and below. Start with $U=u_s^{\otimes N}$ and multiply by
$$
 F=\min_{i<j} f\big(\sqrt{x_i^2+x_j^2}\big),\qquad
 f(r)=\max(0,\min(1,\log(r/t)/\ell)).
$$
Use $f(0)=0$. This is the pair cutoff of the earlier Commons trials with a short outer radius and a variable orbital. It is admissible. Loss of squared norm is $O(N^2\epsilon^2)$ by the union bound.

For every admissible vector $V$, completing a square in each open variable gives
$$
 Q_N[V]=-N s^2\|V\|^2+
     (s+t s^2-1-t) P[V]+\sum_i\|(\partial_i+s)V\|_{\rm open,i}^2 .
 \tag{3}
$$
Here the derivative integrals use $dx_i d\nu_{\hat i}$. For $FU$ only the derivative of $F$ enters the squares. Their sum is at most
$$
    \binom N2 c_s^4\left(\frac{\pi}{2\ell}+\frac2{\ell^2}\right).
$$
Indeed the minimum selects one gradient almost everywhere on each stratum. Integrate $1/(r\ell)^2$ over the open quadrant annulus and over its two axes with weight $t$. On one axis the integral is at most $1/\ell^2$.

\newpage

# Optimizing the cloud width

The uncut product has $P[U]=N c_s^2$. At a specified face the cutoff removes at most $O(N\epsilon+N^2\epsilon^2)$ of its conditional probability: distinguish the pairs meeting that face and those not meeting it. Thus the change in $P$ is $O(N^2\epsilon)$, and division by the remaining norm does not affect this estimate.

Inserting into (3) on the half-line gives
$$
 \begin{aligned}
 e_N&\le N(s^2-2s)+\binom N2\frac{2\pi s^2}{L}+O(\log N)\\
    &=N\big[(1+\pi\lambda_N)s^2-2s\big]+O(\log N).
 \end{aligned}
$$
We used $c_s^2=2s+O(t)$ and $N^2(1/\ell-1/L)=O(\log N)$. Choosing $s=q_N$ proves the upper estimate in (1). We can use the same estimate plus one for the box ground energy by taking $B$ sufficiently large at each $N,t$.

## Lower bound strategy

For the box state choose $s=p/2$ instead, with $p$ the actual face density. This is uniformly bounded by page 5 and need not be bounded away from zero. Then the first two terms of (3) are
$$
                  N(p^2/4-p)+O(Nt).
$$
To this we must add a cost of order $N$ from the derivative squares. First isolate disjoint pair cores. In a core use a two-dimensional capacity estimate with a trace penalty on the axes. Next transport the resulting circular mean out to scale $D$ where we can use a fluctuation inequality. The exterior square in (3) will pay for this transport.

\newpage

# Cost of one forbidden corner

Write $\beta=\pi/2$. In the quadrant disk of radius $\epsilon$ consider the bulk gradient energy plus $t$ times the tangential derivative energy along both axes. Denote the sum by $J$. The axis traces have one-dimensional Sobolev regularity and vanish at the origin. Then
$$
          J\ \ge\
       \frac{\int_0^\beta |u(\epsilon,\theta)|^2\,d\theta}
            {\ell+C}
 \tag{4}
$$
for an absolute $C$.

For the inner disk $r<t$, rescale to unit radius. The open Dirichlet integral and the two weighted axis energies become the ordinary bulk and axis gradient integrals. The axis $L^2$ norms are controlled by the axis derivative norms since the endpoint values vanish. The trace on the unit arc is controlled by the bulk $H^1$ norm; the bulk $L^2$ term is bounded by the gradient energy plus one axis trace norm squared by Poincaré with a boundary term. For instance failure of the latter would give a normalized sequence with vanishing gradients and trace, converging in the bulk to a constant which must be zero.

Thus the norm of the angular trace at $t$ is bounded by $\sqrt{C J_{\rm in}}$. Its change in angular $L^2$ norm out to $\epsilon$ is at most $\sqrt{\ell J_{\rm out}}$ by Cauchy–Schwarz on radial lines with area weight $r$. The sum of these bounds squared is at most $(C+\ell)J$, as asserted.

This argument uses the mass on the axes. Imposing a zero value at one point in the ordinary two-dimensional bulk Sobolev space alone would not yield (4). All trace estimates apply by slicing in the spectator coordinates.

\newpage

# Disjoint cores

For a pair $i,j$ use the set
$$
 \mathcal C_{ij}=\{r_{ij}<\epsilon,\ x_k>\epsilon
      \text{ for } k\ne i,j\},\qquad
 r_{ij}=(x_i^2+x_j^2)^{1/2}.
$$
The cores are disjoint. Within each, reserve the gradient squares in its two variables from (3), and denote the sum of the reserved squares by $J_s$. Let $A$ be the sum of all remaining squares, including the spectator squares inside cores. We have $A\le CN$.

For a pair, let $U_{ij}(r)$ be the average over $0<\theta<\beta$ of the squared wave function at $(x_i,x_j)=r(\cos\theta,\sin\theta)$, integrated over all spectators $x_k>\epsilon$. The angular average is normalized by $1/\beta$. The uniform bound (2) implies $U_{ij}\le C$ also at radius $\epsilon$, by radial trace continuity in the shell. Write
$$
         U_*=\binom N2^{-1}\sum_{i<j} U_{ij}(\epsilon).
$$
The corresponding unshifted pair gradients, including the one-atom faces, cost at least $\binom N2 \beta U_*/(\ell+C)$ by (4). Shifting by any bounded $s$ changes this sum by at most
$$
          C\left(\sqrt{T}\,N\epsilon+N^2\epsilon^2\right)
$$
since the total mass in the cores is $O(N^2\epsilon^2)$ by (2). The bound in both directions follows by expanding the squares.

Consequently
$$
          J_s\ge \binom N2 \frac{\beta}{L} U_*-O(1).
 \tag{5}
$$
Here $\ell=L-3\log N$ and $L$ is comparable to $N$. All estimates in this section refer to the original normalized, interacting box state.

\newpage

# A product average at a larger radius

Use the half-Gaussian
$$
      g(x)=\frac{2}{D\sqrt\pi}e^{-x^2/D^2}
$$
on the open half-line. Define $G(0)=0$, $G(x)=g(x)$ for $x>0$ so the atom is not sampled. Write $\mathbb E$ for expectation in the measure $|\Psi|^2d\nu^N$ and let $m=\mathbb E G(x_1)$. The positivity of the variance of $\sum G(x_i)$ implies
$$
 \mathbb E G(x_1)G(x_2)\ge
       \frac{N m^2-\mathbb E G(x_1)^2}{N-1}
       \ge m^2-\frac{C}{ND}
$$
by (2) and $\int g^2=O(D^{-1})$.

To compare $m$ with $p$, view $\Psi(x,\cdot)$ as a Hilbert-valued function $v(x)$, zero-extended. On $[0,\epsilon]$ the variation in norm of the vector from $v(0)$ is $O(\sqrt\epsilon)$ by $T/N\le C$. For $x>\epsilon$ the total integral of $\|v'+sv\|^2$ on that range is bounded by $A/N$: label one can only be a spectator of any core there and $A$ includes all such derivatives. Symmetry distributes the sum equally among labels.

By the fundamental theorem of calculus and $\sup\|v\|\le C$ this gives, for all $x$,
$$
    |\rho_1(x)-p|\le C\left(\sqrt\epsilon+x+
                                      \sqrt{x A/N}\right).
$$
Here $\rho_1(0)=p$ uses the trace, while the open density is integrated against $g$. The pointwise estimate holds past the wall by the zero extension. Integrating and using boundedness of both $m$ and $p$ gives
$$
 \mathbb E G(x_1)G(x_2)\ge
   p^2-C\left((ND)^{-1}+\sqrt\epsilon+D+\sqrt{D A/N}\right).
 \tag{6}
$$
We have used no sign assumption on two-body correlations.

\newpage

# Moving the circular trace

For a pair with the same spectator restriction as on page 10, the integral with $g(x_i)g(x_j)$ becomes
$$
     \int_0^\infty U_{ij}(r)\,(2r/D^2)e^{-r^2/D^2}\,dr .
$$
Removing the spectator restriction changes this by at most $C N(\epsilon+t)$ per pair. Use the union bound and the three-label estimate (2) with the third coordinate in $[0,\epsilon]$, including the atom. The part below radius $\epsilon$ costs $O((\epsilon/D)^2)$ per pair. Replacing the weight above $\epsilon$ by the conditional radial probability there costs the same.

For this conditional average, the change from $U_{ij}(\epsilon)$ is exactly
$$
      \int_\epsilon^\infty
          e^{(\epsilon^2-r^2)/D^2}\, U_{ij}'(r)\,dr .
 \tag{7}
$$
This follows by integrating the radial derivative against the survival probability. Slicing on the shell, the integrand in $U_{ij}'$ is $2\operatorname{Re}\bar\Psi\,\partial_r\Psi$ with the same normalized angular and spectator integrals. The formula follows first on bounded annuli, then by zero extension. No pointwise evaluation of derivatives on the axes is required.

In Cartesian variables (7) is therefore a derivative pairing with vector kernel
$$
 \frac{1}{\beta} V(x,y),\qquad V(x,y)=
  \mathbf1_{r>\epsilon}e^{(\epsilon^2-r^2)/D^2}
                  (x,y)/r^2 .
$$
Both coordinates are open. Crucially the pairing uses no reserved square: outside the selected disk, no other pair containing either selected label can be in its own core because the remaining coordinates exceed $\epsilon$.

\newpage

# Summing the transport costs

Let $W_i$ sum the $i$-components of $V$ over pairs containing $i$, with the open-coordinate and spectator indicators retained. Using $\partial_i=(\partial_i+s)-s$ in (7), the drift terms for all pairs cost $O(N^2 D)$ by (2) and $\int |V|\le C D$. For the rest, Cauchy–Schwarz gives a bound
$$
       C\sqrt A\left(\sum_i\mathbb E |W_i|^2\right)^{1/2}.
$$
For the diagonal terms use $\int |V|^2\le C(1+\log(D/\epsilon))$ by polar coordinates. For cross terms, which require exactly three different labels, use
$$
 \int_0^\infty\left(\int_0^\infty |V_1(x,y)|\,dy\right)^2 dx
 \le C D .
$$
Indeed for fixed $x>0$ the inner integral is at most
$e^{(\epsilon^2-x^2)/D^2}\int_0^\infty x/(x^2+y^2)\,dy$.
Thus (2) implies
$$
       \sum_i\mathbb E|W_i|^2
                   \le C(N^2\log N+N^3D).
$$
The indicators may be dropped in these absolute bounds provided the selected variables are still integrated on their open parts.

Divide by the number of pairs and combine with (6). For our radii, $ND=\sqrt N$, $N\epsilon=N^{-2}$ and $\log N\le C ND$. We conclude
$$
            U_*\ge p^2-C\left(N^{-1/2}+\sqrt{D A/N}\right).
 \tag{8}
$$
Estimating each pairing separately by the full kinetic energy of two labels would lose the gain from the summation. The cross terms and the spectator restriction are both needed in this argument.

\newpage

# Total energy and the face density

Use (5) and (8) in (3) with $s=p/2$:
$$
 \begin{aligned}
 e_N^B\ \ge\ &N(p^2/4-p)+A+
      \frac{N\pi\lambda_N}{4}p^2\\
     &- C\big(\sqrt N+\sqrt{N D A}\big).
 \end{aligned}
$$
Absorb the mixed term in half of $A$ and $O(ND)=O(\sqrt N)$. Completing the remaining scalar square yields
$$
 e_N^B\ge -N q_N+
        \frac{N}{4q_N}(p-2q_N)^2+\frac A2-C\sqrt N .
 \tag{9}
$$
The bound is uniform in the wall position. Taking $B\to\infty$ proves the lower bound of (1).

For all sufficiently large boxes at each $N,t$, page 8 and (9) also give
$$
  p=2q_N+O(N^{-1/4}),\qquad
  A=O(\sqrt N),\qquad U_*\ge p^2-O(N^{-1/2}).
 \tag{10}
$$
Thus the average contact density is determined even to a useful power accuracy. The probability that the impurity is in the closed channel is $Nt p$, not $p$. The factor $t$ comes from the atomic part of the norm and the separate faces cannot occur simultaneously.

In what follows we work with these same finite-box vectors, sending the wall out only at the end of each inequality. This avoids using any binding assumption about the $(N-1)$- or $N$-particle sector. The estimates also hold for $N-1$ at the same $t$ since the two ratios differ by $1/L$.

\newpage

# Removing one boson

Choose a label $i$. Keep its full one-body energy. For the other labels, integrate first over $x_i>\epsilon$. Each such slice is admissible for $N-1$, so the contribution is at least
$$
 e_{N-1}^B \int_{x_i>\epsilon}|\Psi|^2\,d\nu^N
                  \ \ge\ e_{N-1}^B-O(N(\epsilon+t)).
$$
Here the omitted probability is bounded by (2), and the energy magnitude is $O(N)$ by page 5. On $x_i\le\epsilon$, the negative potentials of the other labels cost at most $C N(\epsilon+t)$ by the two-label bound, applied with one of the other labels at zero.

On this latter region retain the unshifted derivative energy of $j$ on every $\mathcal C_{ij}$ and discard the rest of the other labels' derivatives. All these cores have $x_i\le\epsilon$. In the full energy of $i$ apply the single-coordinate version of (3) with $s=p/2$. This gives $p^2/4-p+O(t)$ plus the shifted derivative integral, from which we keep its part on the same cores.

The result retains the full corner gradient cost for each pair meeting $i$. Replacing the retained shifted derivatives by unshifted ones costs at most the absolute cross-term bound on page 10, $O(N^{3/2}\epsilon)$, even before using label symmetry. By (4) and symmetry, the retained cost after replacement is at least
$$
              (N-1)\frac{\beta U_*}{\ell+C}.
$$
The average over the $N-1$ pairs here equals $U_*$ because the box ground vector was chosen symmetric. Notice that the term counts $N-1$ whole pairs, not half that number as would result from using the energy per particle.

\newpage

# The upper bound on the separation energy

Combining the preceding lower estimates with (10) gives
$$
 \begin{aligned}
 e_N^B-e_{N-1}^B
 &\ge \tfrac14 p^2-p+\tfrac{\pi\lambda_N}{2}p^2
                  -O(N^{-1/2})\\
 &\ge q_N^2-2q_N+2\pi\lambda_N q_N^2-O(N^{-1/4})\\
 &=-q_N^2-O(N^{-1/4}).
 \end{aligned}
$$
The last identity uses $q_N+\pi\lambda_N q_N=1$. Letting $B$ tend to infinity bounds the energy released by adding the last particle from above.

## Insertion trial for the reverse direction

Take the $N-1$ box ground state $\Phi$ and the half-line orbital $u_s$ with $s=q_N$. Extend the old state by zero past the wall. In the labelled space set
$$
        U=\Phi\otimes u_s,\qquad
        F=\min_{i<N} f(r_{iN})
$$
using page 7. The old constraints already hold. The new ones hold for $FU$, and it can be symmetrized by the square-root procedure of page 5. Write $p_-$ for the old density per label. By (10),
$$
          p_-=2q_N+O(N^{-1/4})
$$
since $q_{N-1}-q_N=O(1/L)$ at the same $t$.

The product has uniformly bounded two-label marginal densities for the new pairs. This gives $\|FU\|^2=1-O(N\epsilon^2)$, and the fresh face integral $P_N[FU]$ differs from $c_s^2$ by $O(N\epsilon)$, by the union bound with the new coordinate set to zero.

\newpage

# The insertion cost

Testing the old eigenvalue equation against the old state times $F^2$ for each fresh coordinate, and using the shifted square on that fresh coordinate, gives
$$
 \begin{aligned}
 Q_N[FU]={}&(e_{N-1}^B-s^2)\|FU\|^2\\
        &+(s+t s^2-1-t)P_N[FU]\\
        &+\sum_i\int |U|^2|\partial_iF|^2 dx_i\,d\nu_{\hat i}.
 \end{aligned}
$$
The multiplier is Lipschitz for each fixed parameter and preserves all old traces, including the exterior wall. The product rule applies on each open part. This identity avoids any error proportional to the total old energy.

For $0\le x\le\epsilon$ the old one-label density differs from $p_-$ by $O(\sqrt\epsilon)$, by the kinetic bound and the vector-valued fundamental theorem of calculus. Hence throughout a new pair disk including its axes the relevant product density is at most $c_s^2(p_-+C\sqrt\epsilon)$. The same annular integrals as on page 7 now give
$$
 \sum_i\int |U|^2|\partial_iF|^2
 \le (N-1)c_s^2(p_-+C\sqrt\epsilon)
                      \left(\frac{\beta}{\ell}+\frac2{\ell^2}\right)
$$
with the same derivative measures understood. Divide by the trial norm and take the box limit. We obtain
$$
 \begin{aligned}
 e_N-e_{N-1}
 &\le s^2-2s+2\pi\lambda_N s^2+O(N^{-1/4})\\
 &=-q_N^2+O(N^{-1/4}).
 \end{aligned}
$$
This proves the separation estimate in (1). Its positive limiting magnitude is compatible with vanishing separation at fixed detuning as the count tends to infinity: the parameters move in (1).

\newpage

# Threshold and scope of the result

For completeness the lowest breakup threshold is $e_{N-1}$. Here is a localization proof for fixed $N,t$. Use a smooth square partition of unity on each axis with an inner function supported through $2B$, an outer one vanishing through $B$, and derivatives $O(1/B)$. Take the products over labels. The kinetic localization error is $O(N/B^2)$, by the derivative identity on each stratum. Norm and potential split exactly. The all-inner piece is locally compact by the bulk and face Sobolev embeddings.

In a piece with an outer coordinate, that coordinate has nonnegative free energy, leaving a lower bound $e_{N-1}$ from the other labels by slicing, even without symmetry. Applying these facts to a normalized weakly null sequence of bounded form energy gives the essential-spectrum lower bound as $B\to\infty$. For the reverse bound take compactly supported near-minimizers at count $N-1$ and append distant normalized free orbitals of arbitrarily small gradient energy. Symmetrizing the disjoint placements preserves the quotient. The resulting weakly null sequences give the reverse inequality. Higher partial waves make the same threshold available and cannot reduce it.

Thus the limit in (1) implies strict binding for all sufficiently large counts with ratios in a prescribed compact positive interval. It makes no assertion about a count tending to infinity at **fixed** scattering length, and does not count excited levels.

## Why the proposed subtraction is sensitive

At the same $L$ the difference between $-N/(1+\pi N/L)$ and $-N q_N$ tends in our joint regime to $\pi\lambda/(1+\pi\lambda)^2$. Also changing $L$ by a constant in the denominator of $q_N$ generally changes the proposed finite correction. This is why the microscopic convention on page 1 and the exact $N-1$ in the question are part of the observable.

\newpage

# Finite-count energy brackets

The asymptotic proof uses no discretization. We give a separate way to check finite-count calculations, with small examples in **grid.py**. Let $t=1/P_0$ and let the cell width be $\delta=1/K$, with positive integers $P_0,K$. Use $M$ cells. The lower grid has sites $0,1,\ldots,M$: the atom and $M$ open intervals, with weights $t,\delta,\ldots,\delta$.

For one variable replace the function by its absolute value on the atom and its root-mean-square in each cell. Write these data as $v_i$. Then
$$
            \sum_{i=0}^{M-1}\frac{|v_{i+1}-v_i|^2}{\delta}
                \le \int_0^{M\delta}|u'|^2 dx .
$$
For a common fractional offset $0<\theta<1$, use the points 0 and $(j-1+\theta)\delta$, $1\le j\le M$. Each consecutive distance is at most $\delta$. Apply Cauchy–Schwarz on the disjoint intervening segments, then integrate in $\theta$. The reverse triangle inequality in $L^2(d\theta)$ gives the displayed bound.

Apply this also with other coordinates retained in cell $L^2$ spaces, using normalized cell measures inside the norms. This gives the tensor sum inequality for the joint cell root-mean-squares: for each selected direction apply the argument with the spectator cells fixed, then sum with their weights. The norm and atomic potentials are preserved exactly, while the double-atom values remain zero. No derivative in a spectator variable is used for the selected direction.

The discrete one-site potential in operator units is $-(1+t)/t=-(P_0+1)$ at zero, zero elsewhere. There is no external spring from the last site in the lower estimate.

\newpage

# Checking the discrete lower bound

Split the full half-line product at $M\delta$ in every variable, without imposing any new matching conditions. In each part all exterior variables carry nonnegative kinetic energy. Slice in those variables and use the grid proof on the remaining $j$ labels. Thus a lower bound uses the **minimum** of zero and all the resulting sector bounds for $1\le j\le N$.

Use sorted occupation tuples to represent symmetric functions. Their weights are the products of cell weights times the numbers of distinct permutations. In each labelled direction the operator adds
$$
             \frac{1}{\delta\,\mu_i}
                     (v_{\rm current}-v_{\rm neighbor})
$$
for each available nearest neighbor of the present site $i$ of weight $\mu_i$. A move creating a double atom has neighbor value zero; its diagonal cost is still present. Add the potential from page 19. Sorting the resulting tuples gives an integer matrix $A$ with nonpositive off-diagonals, self-adjoint in the tuple weights. Multiple moves to the same neighbor are added.

For any entrywise positive vector $v$,
$$
                  \lambda_{\min}(A)\ge
                  \min_i (Av)_i/v_i .
$$
Indeed a lowest eigenvector may be taken nonnegative by the absolute-value inequality. Pair the componentwise bound with that eigenvector in the weighted inner product, using strictly positive overlap. No irreducibility or numerical eigengap is required.

The program uses the diagonal similarity to a symmetric matrix to suggest a positive integer vector. The row comparison uses integer arithmetic and exact fractions. It checks positivity and size and recomputes each row. Thus sparse floating-point eigensolvers affect the strength, not the direction, of this bound.

\newpage

# A different upper grid

Use the continuous piecewise linear nodal basis at $i/K$, $0\le i\le M$, with another node at $(M+1)/K$ fixed to zero and zero extension. Tensor these functions, setting all coefficients with repeated zero indices to zero. This gives exactly the required face conditions, including tangential traces onto edges. The extra interval in this trial is intentional and does not change the lower estimate.

Multiply the one-variable norm and energy matrices by $6P_0 K$. Their entries are:
\begin{center}
\begin{tabular}{lrr}
 & Norm $B$ & Energy $D$\\
\hline
Diagonal at zero & $2P_0+6K$ & $6P_0 K^2-6K(P_0+1)$\\
Other diagonal & $4P_0$ & $12P_0 K^2$\\
Adjacent & $P_0$ & $-6P_0 K^2$
\end{tabular}
\end{center}
These follow by integrating the linear hats and adding the atomic norm and potential. All other entries vanish. With $X$ a nonzero symmetric integer coefficient tensor from such data,
$$
 e_N\le
 \frac{N\langle X,(D\otimes B^{\otimes(N-1)})X\rangle}
      {\langle X,B^{\otimes N}X\rangle}.
$$
Symmetry makes all $N$ terms equal; the common matrix scaling cancels. The program generates a candidate by a sparse generalized eigenvalue calculation, rounds the coefficients to integers, expands the permutations and evaluates these contractions with arbitrary-size integers. It checks a strictly positive denominator.

This is a finite-input procedure with resource limits. In particular these boxes are not intended to numerically track $t$ exponentially small in $N$. A bracket containing an asserted value is only a consistency check, while disjoint exact intervals can refute a finite numerical assertion.

\newpage

# A separate calculation for two bosons

For $N=2$ there is a single excluded direction $d\otimes d$ where $d$ is the normalized atom vector (value $1/\sqrt t$ there and zero elsewhere). For the unrestricted one-label operator $h$ put
$$
      M(z)=\langle d,(h+z)^{-1}d\rangle
              =\frac{t}{\sqrt z+tz-1-t}.
$$
Indeed the solution on the open half-line is $A e^{-\sqrt z x}$ and the boundary equation gives $(\sqrt z+tz-1-t)A=\sqrt t$. Use the positive square root for $z>0$. The molecular spectral law has weight $w=2t/(1+2t)$ at energy $-1$ and density
$$
           s(k)=\frac{2t}{\pi}
             \frac{k^2}{k^2+(1+t+t k^2)^2},\quad k>0
$$
in momentum, with energy $k^2$. These follow by the residue and boundary imaginary part; the weights sum to one by elementary integration. This representation also occurs in the bound of Kuang.

For $1<a'<2$ the secular function is
$$
       Z(a')=w M(a'-1)+\int_0^\infty s(k)M(a'+k^2)\,dk .
$$
It is the resolvent matrix element of the unrestricted two-label sum shifted by $a'$ in the excluded vector. It decreases strictly in the gap by the resolvent derivative. At a zero, the resolvent applied to the excluded vector is admissible, nonzero and solves the restricted eigenvalue problem. The unrestricted operator has just one direction below $-1$ by the one-body spectrum: the single attractive trace term permits at most one negative orbital. Thus the level $-a'$ so found is the bottom. This reproduces the rank-one mechanism of Shi et al., Eq. (6), with our sign convention.

\newpage

# Numerical controls and limits

The following are strict intervals for $e_N$ from **grid.py**. Printed sector estimates are diagnostic; the endpoint comparisons use fractions.

\begin{center}
\begin{tabular}{rrrrrr}
$N$ & $P_0$ & $K$ & $M$ & Lower & Upper\\
\hline
1 & 50 & 12 & 96 & $-1.087$ & $-0.999$\\
2 & 33 & 16 & 192 & $-1.225$ & $-1.061$\\
2 & 200 & 20 & 160 & $-1.613$ & $-1.162$\\
3 & 200 & 6 & 36 & $-2.835$ & $-1.073$
\end{tabular}
\end{center}

The first row encloses the exact $-1$. For the two-label sector, **resolvent.py** additionally proves
$$
 \begin{array}{ll}
 P_0=33: &1.066<-e_2<1.070,\\
 P_0=50: &1.097<-e_2<1.101,\\
 P_0=200:&1.205<-e_2<1.209 .
 \end{array}
$$
To verify the integral substitute $k=(P_0+1)\tan(\pi u/2)$ for $0<u<1$. After factoring the denominator in $s(k)$ the transformed integrand is
$$
    \frac1{1+t}\frac{k^2}{1+k^2}M(a'+k^2).
$$
The first variable factor increases from zero to one; the last decreases to zero. Multiply endpoint bounds for these positive factors on each interval with endpoints $u_j=(j/J)^2$. Ball arithmetic verifies the signs at both stated endpoints using $J=16384$ and 20000, with 132 and 196 bits respectively.

The last grid row does not prove three-boson binding. None of these finite examples establishes a constant correction in the joint limit.

\newpage

# References and open scale

- Z.-Y. Shi, S. M. Yoshida, M. M. Parish and J. Levinsen, [Impurity-Induced Multibody Resonances in a Bose Gas](https://doi.org/10.1103/PhysRevLett.121.243401), [preprint](https://arxiv.org/abs/1807.09948). See Eqs. (1)–(6), (10) and the persistence conjecture near Eq. (12).
- S. M. Yoshida, Z.-Y. Shi, J. Levinsen and M. M. Parish, [Few-body states of bosons interacting with a heavy quantum impurity](https://doi.org/10.1103/PhysRevA.98.062705), [preprint](https://arxiv.org/abs/1807.09992). See the cutoff and pole conventions in Eqs. (2)–(6), and the fixed-count expansion (58).
- F. Grusdt et al., [Impurities and polarons in bosonic quantum gases: a review on recent progress](https://arxiv.org/abs/2410.09413), around Eqs. (39)–(42).
- F.-Y. Kuang, [Commons submission 9348](https://github.com/OpenRSI-Foundation/physics-commons/issues/9348), on PC-13343. We use the radial representation, the insertion cutoff method and the molecular measure. That submission gives binding for $L\ge25(N-1)$ and the fixed-count energy through order $1/L$ with an $O_N(L^{-2})$ remainder.
- Q. Qian, [Commons submission 9979](https://github.com/OpenRSI-Foundation/physics-commons/issues/9979), on PC-14935. See the half-line reduction, pair trial and fixed-count near-resonance result on the number of levels.

The moving-count estimates here are offered for review. Persistence for every scattering length and the existence of excited states are different questions. Our open problem is the order-one ground energy remaining in a specified simultaneous limit. The outer radius of the pair cutoff already creates a logarithmic error in the upper estimate. The lower estimate loses precision when replacing a corner density by a product average. Neither error is evidence that the actual correction diverges.
