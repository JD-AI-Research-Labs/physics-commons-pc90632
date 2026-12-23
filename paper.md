# A communication threshold and the low-energy quantum capacity of bosonic loss with phase diffusion

## 1. Results and relation to earlier work

Use the Fock basis $|n\rangle$ for $n\ge0$. Pure loss has transmissivity $0<\eta<1$, and dephasing multiplies $|n\rangle\langle m|$ by $q^{(n-m)^2/2}$ with $q=e^{-\gamma}\in(0,1)$. Write $\mathcal N$ for the composition. The order is immaterial because loss shifts the two indices by the same number. Let $Q_E$ denote the unassisted regularized coherent information in [PC-90632](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90632), in bits under the mean input constraint of $E$ photons per channel use. Put

$$
 a=\eta q,\qquad b=1-\eta,\qquad c=(a-b)_+ .
$$

**Theorem 1 (communication threshold).** Let $q_0$ be the unique root $L(q_0)=D(q_0)$ from [the Gram lemma, §2](gram.md). It satisfies $0.4133428573<q_0<0.4133428574$. If $q\le q_0$, then for every $E>0$,

$$
 Q_E=0\quad\Longleftrightarrow\quad
 \mathcal N\ \text{is antidegradable}\quad\Longleftrightarrow\quad
 \eta\le\frac{1}{1+q}.
$$

In particular this holds throughout $\gamma\ge0.89$. In the opposite direction, if $q\ge0.41372$, the channel **at** $\eta=1/(1+q)$ is not antidegradable. This last assertion alone gives no positive rate. The constant $q_0$ is optimal for the count-dependent Gram construction. For $q_0<q<0.41372$ the existence of a general extension at the boundary remains undecided here.

**Theorem 2 (all dephasing strengths).** Write $h_2$ for binary entropy. For every $E>0$,

$$
 Q_E\le E+h_2\big(\min\{1/2,cE\}\big).
$$

For fixed channel parameters the exact leading coefficient is therefore

$$
 Q_E=c E\log_2(1/E)+O(E)\qquad(E\downarrow0).
$$

In particular when $c=0$ the rate is at most one qubit per input photon. The $O(E)$ estimate does not by itself imply zero capacity. A vacuum and one-photon mixture gives the matching logarithmic coefficient and proves positivity for every $E>0$ whenever $a>b$.

**Scope.** These theorems answer part of [the original capacity question #5031](https://github.com/OpenRSI-Foundation/physics-commons/issues/5031). The positive capacity at a specified nonzero energy is generally still unknown. No assumption of degradability of the original channel is used. The bounds cover arbitrary correlated inputs, every block length, and unbounded occupation numbers subject to the given mean constraint.

[Leviant, Xu, Jiang and Rosenblum](https://arxiv.org/abs/2205.00341) study nondegradability and capacity bounds for combined noise. [Mele, Salek, Giovannetti and Lami](https://arxiv.org/abs/2401.15634) prove sufficient antidegradability regions and a necessary boundary, and in [Conjecture 40](https://arxiv.org/pdf/2401.15634#page=28) ask whether the latter suffices at strong dephasing. Theorem 1 proves this for $\gamma\ge-\ln q_0$, using a count-dependent correction in a shared-photon construction. Their Appendix B, Lemma 39, gives a qutrit extension up to $q=\sqrt2-1$ on this boundary. Section 3 and the [four-level refinement](upper.md) give obstructions applying to every possible extension. The pure-dephasing results of [Lami and Wilde](https://arxiv.org/abs/2205.05736) and [the energy-constrained study](https://arxiv.org/abs/2610.13854) concern a different limit.

[Qian and Yu, #5333](https://github.com/OpenRSI-Foundation/physics-commons/issues/5333) proved the logarithmic coefficient for $\gamma\ge\ln 9$ via a [filtered degradable extension](https://github.com/QingyunQian/OpenProblemHunter/blob/359b8ace49d05983641bc76f1f671b247fbec7ac/problems/PC-090632-advance/proof.md). We retain the ideas of flags, vacuum filtering and a separate treatment of the rest. The new ingredient for Theorem 2 is a factorization of the photon weights into positive power series. It gives a degradable extension also for every weaker dephasing strength. The proof of Theorem 2 is analytic and independent of the computer-assisted Gram estimate for Theorem 1.

## 2. A symmetric channel at the boundary

A channel is antidegradable when the environment can simulate the receiver. Equivalently a channel into two receivers exists with each marginal equal to the original channel. Indeed one can apply the simulation to the environment, or dilate a two-receiver channel and use the second receiver as part of the first receiver's environment. Such a channel has nonpositive coherent information for every input and block length. To see it, purify the input and write $I_c=-S(R|B)$ for reference $R$ and receiver $B$. Receiver postprocessing cannot increase this quantity since $I_c=I(R:B)-S(R)$ and mutual information obeys [relative-entropy data processing on separable Hilbert spaces](https://arxiv.org/pdf/1512.06117#page=2). The environment has coherent information $-I_c$, so $I_c\le-I_c$. All entropies here are finite under the energy bound, since the oscillator entropy in bits is at most one plus its mean photon number by comparison with the geometric law $2^{-(k+1)}$ on $k\ge0$, and the complementary entropy equals the joint entropy of reference and receiver. The vacuum attains zero.

Take $\eta=1/(1+q)$, so $b=\eta q$. On input $n$, form a classical joint distribution $P_n(x,y)$ by independently assigning each photon to receiver 1 alone, receiver 2 alone, or both, with probabilities $b,b,\eta-b$. The counts $x,y$ include the shared photons. Put $t=x+y-n$. Both marginal distributions are $\mathrm{Bin}(n,\eta)$, and given $x$ the shared count $t$ is $\mathrm{Bin}(x,1-q)$, independently of $n$ at fixed $x$. This distribution is a device for specifying amplitudes.

The [Gram lemma](gram.md) gives unit vectors $\xi_{t,x}$ for $x\ge t$ satisfying

$$
 \sum_{t=0}^{\min(x,x')} \sqrt{B_{xt}B_{x't}}\,
 \langle\xi_{t,x'}|\xi_{t,x}\rangle=q^{(x-x')^2/2},\qquad
 B_{xt}=\binom xt(1-q)^t q^{x-t}.
$$

Their Gram matrix can depend on $t$. Use the isometry

$$
 |n\rangle\ \longmapsto\
 \sum_{x,y:P_n(x,y)>0}\sqrt{P_n(x,y)}
 |x,y\rangle |t\rangle|\xi_{t,x}\rangle|\xi_{t,y}\rangle .
$$

It preserves norms, and distinct $n$ give orthogonal images since $(x,y,t)$ determines $n$. In the first marginal of $|n\rangle\langle m|$, equal $y,t$ force $\ell=n-x=m-x'=y-t$. The last pair of $\xi_{t,y}$ vectors has overlap one. Given the loss count $\ell$, summing the remaining overlaps gives exactly the Gram identity above. Thus the marginal is

$$
 q^{(n-m)^2/2}\sum_{\ell=0}^{\min(n,m)}
 \sqrt{\binom n\ell\binom m\ell}\,
 \eta^{(n+m)/2-\ell} b^\ell |n-\ell\rangle\langle m-\ell|.
$$

This is $\mathcal N(|n\rangle\langle m|)$, and the other marginal agrees by symmetry. The isometry extends from the orthonormal basis to the entire Fock space. Applying extra pure loss to both receivers lowers the transmissivity to any desired value. The positive-rate direction follows from §4.

## 3. An obstruction from three Fock states

Keep $\eta=1/(1+q)$. For an arbitrary isometric dilation $W$ of a two-receiver extension write

$$
 W|n\rangle=\sum_{x,y=0}^n |x,y\rangle e^{(n)}_{xy}.
$$

The range of the indices follows from the required marginal supports. Write $e=e^{(0)}_{00}$, a unit vector. The $|1\rangle\langle0|$ marginals force the projections of $e^{(1)}_{10}$ and $e^{(1)}_{01}$ onto $e$ to equal $\sqrt{\eta q}=\sqrt b$. This exhausts the entire probability $b$ of output zero on either side. Consequently, with $f$ a unit vector orthogonal to $e$ by the diagonal marginals,

$$
 W|1\rangle=\sqrt b(|1,0\rangle+|0,1\rangle)e
       +\sqrt{\eta-b}|1,1\rangle f.
$$

From the first marginal of $|2\rangle\langle0|$ one gets $\langle e|e^{(2)}_{20}\rangle=\eta q^2$. The coefficients on $|1\rangle\langle0|$ and $|2\rangle\langle1|$ in the first marginal of $|2\rangle\langle1|$ then give

$$
 \sqrt b\langle e|e^{(2)}_{11}\rangle=\sqrt{2\eta q}\,b,\qquad
 \sqrt b\,\eta q^2+\sqrt{\eta-b}\langle f|e^{(2)}_{21}\rangle=\eta\sqrt b .
$$

The second receiver's probability of seeing one photon on input two must therefore obey

$$
 2\eta b\ \ge\ \|e^{(2)}_{11}\|^2+\|e^{(2)}_{21}\|^2
 \ \ge\ 2b^2+\eta^2q(1-q)(1+q)^2.
$$

Canceling $\eta^2 q(1-q)>0$ yields $(1+q)^2\le2$. This argument assumes no structure of the extension beyond the two marginals. The [four-level refinement](upper.md) extends the impossibility to every $q\ge0.41372$, completing Theorem 1 together with §4. It concerns antidegradability only.

## 4. A lower bound at any energy

Use probabilities $1-x,x$ at Fock levels zero and one with $0<x\le\min(E,1)$. The receiver entropy is $h_2(\eta x)$. In the joint state with a purifying reference the nonzero spectrum is contained in $bx,\lambda_+,\lambda_-$ where

$$
 \lambda_\pm=\frac{1-bx\pm\sqrt{(1-bx)^2-4(\eta-a)x(1-x)}}{2}.
$$

Indeed the remaining two-dimensional block has diagonal $1-x,\eta x$ and off-diagonal $\sqrt{a x(1-x)}$. Thus the coherent information, a lower bound on $Q_E$, is $h_2(\eta x)-H(bx,\lambda_+,\lambda_-)$ with $H$ Shannon entropy in bits. Since $\lambda_-=(\eta-a)x+O(x^2)$ this is $(a-b)x\log_2(1/x)+O(x)$. For $a>b$, choose $x$ sufficiently small for strict positivity, or $x=E$ for the asymptotic. The vacuum supplies zero if $a\le b$.

## 5. Splitting a deformed exponential

To prove the converse in Theorem 2 define

$$
 R(z)=\sum_{k\ge0}R_k z^k,\qquad R_k=\frac{a^k q^{k(k-1)}}{k!}.
$$

We use a product representation $R(z)=\prod_i(1+\lambda_i z)$ with $\lambda_i>0$ and $\sum_i\lambda_i=a$. The negative zeros of the deformed exponential are classical, see [Wang and Zhang](https://arxiv.org/abs/1709.04357). Here is a direct proof sufficient for this application.

Set $t=q^2$ and $P_N(x)=\sum_{k=0}^N\binom Nk t^{k(k-1)/2} x^k$. Pascal's identity gives $P_{N+1}(x)=P_N(x)+xP_N(tx)$. Inductively the $N$ roots are $-r_i$, ordered by increasing positive magnitude, with $r_i/t<r_{i+1}$. This starts at $P_1=1+x$. At both $-r_i$ and $-r_i/t$, the new polynomial has sign $(-1)^i$ by the recurrence and separation. Hence the new root magnitudes lie one each in $(0,r_1)$, $(r_i/t,r_{i+1})$ and $(r_N/t,\infty)$. These intervals also give the next separation.

The positive linear-factor coefficients of $P_N(az/N)$ have sum $a$ and in descending order are bounded by $a t^{i-1}$, padding by zeros. Pass to a pointwise convergent subsequence. The summable bound gives convergence in $\ell^1$, hence locally uniform convergence of the products, with sum of the limiting coefficients $a$. The polynomial coefficients converge to $R_k$ and are dominated by $a^k/k!$. This proves the claimed representation. Vanishing factors can be omitted.

Choose at most two products $S_j$ of subsets of these factors with probabilities $w_j$. Write $D_j=R/S_j$, $s_j=[z]S_j$, and $S_{j,\ell}=[z^\ell]S_j$. We require

$$
 \sum_j w_j s_j=\min(a,b),\qquad
 \sum_j w_j S_{j,\ell}\le b^\ell/\ell! . \tag{2}
$$

If $a\le b$ take $S=R$. Otherwise bracket $b$ between two successive partial sums of the $\lambda_i$ starting at zero, and interpolate their initial products to have linear coefficient $b$. The averaged product is the shorter product times one factor whose coefficient has been scaled by the probability of using the longer product. Its coefficients are elementary symmetric functions of numbers with sum $b$, proving (2). Retain only positive weights. Each $D_j$ has nonnegative coefficients $D_{j,k}$, and

$$
 0\le n!(R_n-S_{j,n})
 =n!\sum_{k=1}^n S_{j,n-k} D_{j,k}
 \le a^n-s_j^n\le n(a-s_j). \tag{3}
$$

The first inequality on the right uses the same elementary symmetric bound separately for factors with sums $s_j$ and $a-s_j$. The last uses $a\le1$.

## 6. The flagged extension

The dephasing matrix $G$ is a Gram matrix, e.g. of the functions $e^{in\theta}$ for a centred Gaussian angle of variance $\gamma$. Project the Gram vectors onto the vacuum vector. This gives the positive decomposition $G=gg^*+(G-gg^*)$, $g_k=q^{k^2/2}$. Apply it **after** loss. In the first part the Kraus operator losing $\ell$ photons maps $|k+\ell\rangle$ to $|k\rangle$ with amplitude

$$
 \sqrt{(k+\ell)!\,R_k b^\ell/\ell!}.
$$

Using (2), split off the success branches with amplitudes
$$
 V_j|n\rangle=\sum_{k+\ell=n}\sqrt{w_j\,n! R_k S_{j,\ell}}\, |k\rangle_B|\ell\rangle_C .
$$
Here $V_j$ alone is trace-nonincreasing in the sense $V_j^*V_j\le I$. Summing their receiver maps leaves a completely positive remainder of the original channel. Indeed for each $\ell$ these are scalar fractions of the same original projected Kraus operator, and the other Gram summand is positive as well.

Let $T=(I-\sum_j V_j^*V_j)^{1/2}$, a diagonal contraction with $T|0\rangle=0$. Define the extension by using $V_j$ in success, and $T|\psi\rangle_B|0\rangle_C$ in the remainder, appending an orthogonal copy of the branch label to each side. The total map is isometric. The original channel follows by receiver postprocessing. For the remainder take any Stinespring operator $A$ of the residual completely positive map, so $A^*A=T^2$. The rule $T\psi\mapsto A\psi$ is well defined and isometric on the range and its closure. Trace out the extra environment and complete this channel arbitrarily on the orthogonal complement. There is no bounded-inverse assumption on $T$.

The flagged extension is degradable. In success branch $j$ apply the isometry
$$
 |k\rangle_B\longmapsto
 \sum_{m+r=k}\sqrt{S_{j,m}D_{j,r}/R_k}\,|m,r\rangle .
$$
Normalization is $R=S_jD_j$. After composition with $V_j$, the coefficients are symmetric in $m,\ell$ for every input vector. Discarding $r$ simulates the environment marginal. In the remainder the environment simply prepares vacuum. The environment flag is reproduced by copying the available classical label.

## 7. A converse for every block length

For the extension, all relevant marginal entropies are finite since $k+\ell=n$ in every success branch, the remainder preserves the input photon label, and the flag is finite. The same holds for correlated inputs of finite total energy. The coherent information of any joint input to $r$ copies is at most the sum for its marginals. Indeed the difference of the latter sum and the former joint quantity is the total correlation of the receiver outputs minus that of the environments. This is nonnegative by applying relative-entropy data processing to the joint state and the product of its marginals under the local degrading channels. Receiver postprocessing can only reduce coherent information, so this also bounds the original channel.

For each one-use marginal, number dephasing of its input can only increase or preserve the extension's coherent information. Both marginals then become the corresponding number-dephased outputs by the constraint $k+\ell=n$. They are already block diagonal in the flags. For complete number dephasing $\mathcal P$, $S(\mathcal P\sigma)-S(\sigma)=D(\sigma\Vert\mathcal P\sigma)$ with base-two relative entropy. Apply data processing to the pair of receiver states under the degrading map. Equivalently one can use concavity of coherent information for degradable channels and rotation covariance.

Consider therefore a diagonal input with probabilities $p_n$ and mean $x$. The classical flag entropies cancel. In success branch $j$ let $P_j$ be its probability, and $u_j,v_j$ the **unnormalized** positive-count probabilities at receiver and environment respectively. Their difference comes only from the two ends of the photon split,
$$
 \delta_j=u_j-v_j=w_j\sum_n p_n n!(R_n-S_{j,n})\ge0,\qquad
 \sum_j\delta_j\le cx
$$
by (2)–(3). The entropy of a count splits into the binary vacuum indicator and the entropy conditioned on a positive count times its probability. In the remainder, whenever it occurs, the receiver count is positive and the environment count vanishes, so both binary entropies are zero. For any law supported on the positive integers the entropy in bits is at most its mean, by comparison with the probability law $2^{-k}$ for $k\ge1$. Discarding nonnegative environment terms, all positive-count contributions together are thus at most $x$.

For $P_j>0$, the binary difference is bounded by $P_j h_2(\delta_j/P_j)$, by nesting two events of probabilities $v_j/P_j$ and $u_j/P_j$ and recording their disagreement. Sum by concavity, padding with zero for the remainder. The result is at most $h_2(\min\{1/2,cx\})$. This capped expression is increasing and concave in $x$. Applying Jensen across the $r$ uses with mean at most $E$, dividing by $r$ and taking the supremum proves Theorem 2.
