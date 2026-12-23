# A count-dependent Gram decomposition

This is the computer-assisted part of the symmetric extension in [the main paper](paper.md). Every matrix inequality below means positivity on all finite sections. The [certificate program](certify.py) uses the Python standard library with integer arithmetic, and [the recorded output](check_output.txt) is included. This argument imposes no cutoff on the input photon number.

## 1. Statement

Let $q_0$ be the unique root specified in §2 below. We prove that (1) holds **if and only if** $0<q\le q_0$ within $0<q<1$. This sharpness concerns the Gram representation (1). General two-receiver channels can have other joint distributions. Write $p=1-q$. Put

$$
B_{nt}=\binom nt p^t q^{n-t}\quad(0\le t\le n),\quad
G_{nm}=q^{(n-m)^2/2},\qquad f_{nmt}=\sqrt{B_{nt}B_{mt}} .
$$

Extend $B$ by zero. We construct real positive semidefinite matrices $K_t$ on indices $n\ge t$, each with diagonal one, such that

$$
 G_{nm}=\sum_{t=0}^{\min(n,m)} f_{nmt} K_t(n,m). \tag{1}
$$

The distinction between the matrices matters. Write $F_{nm}=\sum_t f_{nmt}$. A single correlation matrix multiplying $F$ would need entries $G_{nm}/F_{nm}$. Its $01$ entry equals one, forcing identical rows 0 and 1, which generally fails. We instead choose four directions separately in each Gram space and share a single residual matrix.

For $m=n+d$, $d\ge0$, one has

$$
 \frac{F_{n,n+d}}{q^{d/2}}
 = \mathbb E\sqrt{\frac{\binom{n+d}{d}}{\binom{J+d}{d}}},
 \qquad J\sim\mathrm{Bin}(n,q). \tag{2}
$$

Indeed $J=n-t$ counts failures. Thus this ratio lies between 1 and $\sqrt{\binom{n+d}{d}}$ and decreases weakly in $q$. In particular $J_{n,n+d}^*=G_{n,n+d}/F_{n,n+d}$ increases weakly in $q$ and is at most $q^{d(d-1)/2}$. The unscaled affinity $F_{n,n+d}$ increases weakly both with $n$ and with $q$. For the former add an independent Bernoulli trial to both distributions. For the latter thin each success independently to change its probability. Both are common stochastic maps, which increase affinity by Cauchy–Schwarz at each output.

## 2. Four eliminations

For each $n\ge t$ let $c_{nt}$ be the remaining vector length in space $t$, initially one. We assign scalar coordinates $u^i_{nt}$ in mutually orthogonal directions, in order $i=0,1,2,3$. Set $u^i_{nt}=0$ if $n<i$ or $t>i$. At the start of step $i$ define

$$
 A_{nm}=G_{nm}-\sum_{j<i}\sum_t f_{nmt} u^j_{nt}u^j_{mt}.
$$

Use the current lengths throughout each step. Set $u^i_{it}=c_{it}$ for $t\le i$, exhausting row $i$. For $m>i$, put $u^i_{mt}=c_{mt} h_{imt}$ for $t\le i$. In each step first prescribe a few entries of $h$.

* For $i=1$, prescribe $h_{1m0}=0$ since $c_{10}=0$.
* For $i=2,3$ and $m=4,5,6$, prescribe the entries at $t<i$ from the following table, **dividing every integer by 100**. These constants form a witness found through a numerical search. The proof verifies them independently.

| $(i,m)$ | $100h_{im0}$ | $100h_{im1}$ | $100h_{im2}$ |
|---|---:|---:|---:|
| (2,4) | −98 | 95 | |
| (2,5) | −86 | −52 | |
| (2,6) | 62 | −71 | |
| (3,4) | 23 | 98 | 67 |
| (3,5) | 45 | 98 | 1 |
| (3,6) | 44 | 80 | −41 |

Give all remaining entries the common value $r_{im}$ determined by

$$
 \sum_{t\le i} f_{imt}c_{it}c_{mt}h_{imt}=A_{im}.
$$

Update $c_{nt}\gets\sqrt{c_{nt}^2-(u^i_{nt})^2}$ for rows $n\ge i$. The coefficient of $r_{im}$ includes the positive term $f_{imi}$ with untouched lengths. The required tests are $|h_{imt}|\le1$. In particular $r_{0m}=q^{m(m-1)/2}$ and $r_{01}=1$. By construction the weighted inner product in (1) is correct for every pair with smaller index $i$. Later steps leave this pair unchanged.

After step 3 use $A$ with all four directions subtracted. Define the residual matrix on $n,m\ge4$ by

$$
 H_{nm}=\frac{A_{nm}}{\sum_t f_{nmt}c_{nt}c_{mt}} .
$$

The denominator for $n\le m$ is positive by its $t=n$ term. The diagonal is one. If $H$ is positive, vectors with Gram matrix $H$ supply all remaining coordinates, multiplied in space $t$ by $c_{nt}$. This gives
$K_t(n,m)=\sum_{i=0}^3u^i_{nt}u^i_{mt}+c_{nt}c_{mt}H_{nm}$, omitting the last term when either index is smaller than four. The lengths and the identity (1) then hold exactly.

### The exact obstruction at step $(2,3)$

For *any* solution of (1), take weighted vectors of length $\sqrt{B_{nt}}$ in each space $t$. Row zero fixes the projections onto its direction in space zero. The squared length left for row $n$ there is $q^n-q^{n^2}$. Row one is exhausted in space zero. Its direction in space one then fixes another projection for every $n\ge1$ of size $q^{(n-1)^2/2}(1-q^n)/\sqrt p$. In particular its square must be at most $2pq$ for $n=2$, giving $q\le\sqrt2-1$.

After subtracting these two forced projections, the inner product for rows 2 and 3 cannot exceed the sum of products of the remaining lengths in spaces 0, 1, 2. Dividing by $\sqrt q$, this is precisely $L(q)\le D(q)$ where

$$
 \begin{aligned}
 P&=1+q+q^2,\quad U_1=2-(1+q)^2,\quad U_2=3-q^2P^2,\\
 L(q)&=1-q^6-q^2(1-q^2)P,\\
 D(q)&=q^2\sqrt{(1-q^2)(1-q^6)}
       + q p\sqrt{U_1U_2}+\sqrt3\,p^2 .
 \end{aligned}
$$

The first two steps above remove exactly those projections, so our common $r_{23}$ equals $L/D$. Both functions are positive up to $\sqrt2-1$, as follows immediately from $0\le q<0.415$ in the expression for $L$ and the last term of $D$.

There is a unique crossing $q_0$ with

$$
 0.4133428573<q_0<0.4133428574=:Q.
$$

The program bounds $L-D$ strictly below zero on 4,130 intervals of length $10^{-4}$ covering $[0,0.413]$, and verifies opposite signs at the two displayed endpoints. From $0.413$ up to $\sqrt2-1$ the difference is strictly increasing. Indeed $L'>-2$ by differentiating. The first term of $D$ has derivative at most $2q$, and the last is decreasing. On the open interval $0<U_1<0.004$, $U_2>2.5$ and $U_2'<0$, so $(\sqrt{U_1U_2})'<-35$ and $qp>0.24$. Thus $(qp\sqrt{U_1U_2})'<-8$ there. This proves uniqueness and impossibility of (1) beyond $q_0$.

For the rest of the proof assume $0<q\le q_0$. When bounding $r_{23}$, intersect its interval enclosure with $(-\infty,1]$ to retain every $q\le q_0$ in the tested box. This is the only use of the obstruction in the elimination algorithm.

## 3. Reducing the residual to a band matrix

For $m\ge12$ put $\zeta_m=2400q^{(m-3)(m-4)/2}$. We claim $\sum_{i=0}^3 |r_{im}|\le\zeta_m$. Assume the earlier steps are valid. The denominator for step $i$ is at least $p^i\sqrt{\binom mi}q^{(m-i)/2}$. Earlier coordinates in row $i$ have magnitude at most one, and those in row $m$ have magnitude at most $|r_{jm}|$ at step $j$. By (2) and $p^{-3}<6$,

$$
 |r_{im}|\le 6\left(q^{(m-i)(m-i-1)/2}+\sum_{j<i}|r_{jm}|\right).
$$

The four-step geometric recursion has multiplier $7^4-1=2400$. Thus the claim follows inductively, with $\zeta_m\le\zeta_{12}<10^{-10}$. This also proves validity for every such $m$, since all entries there equal $r_{im}$ or zero. For the other rows the tests are certified in §4.

If $m\ge n\ge12$, the residual denominator is at least $(1-2\zeta_{12}^2)F_{nm}$ by the length updates. The numerator differs from $G_{nm}$ by at most $\zeta_m F_{nm}$. Consequently

$$
 |H_{nm}-J^*_{nm}|\le
 \frac{\zeta_{12}+2\zeta_{12}^2}{1-2\zeta_{12}^2}<10^{-9}.
$$

For $m=n+d$, $n\ge4$, $d\ge8$, the denominator is at least $p^{11}q^{d/2}$. For $n\le11$ keep the term $t=n$. For $n\ge12$ use the preceding estimate with $F_{nm}\ge q^{d/2}$ and $1-2\zeta_{12}^2\ge p\ge p^{11}$, since $2\zeta_{12}^2/q=2\cdot2400^2 q^{71}<1$ even at $Q$. Since $m\ge12$ and $F_{nm}\le1$,

$$
 |H_{n,n+d}|\le p^{-11}\big(q^{d(d-1)/2}+2400q^{d^2/2}\big).
$$

The sum over both directions is at most $2(1-Q)^{-11}(Q^{28}+2400Q^{32})/(1-Q^8)<10^{-6}$.

Define $M$ with diagonal one, zero for distances $d>7$, and for $1\le d\le7$ use $H_{n,n+d}$ if $4\le n<12$ and $J^*_{n,n+d}$ otherwise. The symmetric absolute row-sum bound gives $\|M-H\|<0.000002$.

## 4. Finite prefix

The program verifies simultaneously all remaining elimination tests and

$$
 M_{[4,104]}\ \ge\ I/200.
$$

Here are details of the certificate to allow independent implementation.

1. Bisect $[0,Q]$ adaptively. Divide all off-diagonal numerators and denominators by $q^{d/2}$ before interval evaluation. The scaled $G$ is $q^{d(d-1)/2}$ and the scaled weight $f_{n,n+d,t}$ is $\sqrt{\binom nt\binom{n+d}t}\,p^t q^{n-t}$. Zero is included by continuous extension.
2. For $n<12$ and $d\le7$ only rows up to 18 enter. Evaluate the four steps by interval arithmetic, with $r_{01}=1$ exact. Reject a box whenever a denominator cannot be bounded strictly above zero or a required square root cannot be certified real. For $n\ge12$, use (2) to evaluate $J^*$ at the two endpoints. The code bounds each square root of an integer by two consecutive multiples of $1/(10^{10}2^{180})$ using integer square root. Products, reciprocals and square roots in interval operations are rounded outwards in the same units.
3. For each upper-triangular off-diagonal interval take the midpoint rounded down to the same grid and charge its outward radius to **both** endpoint diagonals. The resulting midpoint matrix with these charges subtracted is a lower bound in quadratic form, by $2|x_i x_j|\le |x_i|^2+|x_j|^2$. Subtract $I/200$ as well, rounding down.
4. Certify positive pivots by ordinary symmetric interval elimination on this one matrix. Bandwidth seven is preserved. An inconclusive pivot triggers subdivision. No untested interval is accepted. The full cover used 365 boxes, with largest split depth 20.

## 5. Infinite tail

For $n,m\ge56$ we prove $M\ge I/200$ on this restriction. For $q\le1/10$, (2) with Jensen for $d=1$ gives $J^*_{n,n+1}\le\sqrt{(nq+1)/(n+1)}$. Using $q^{d(d-1)/2}$ for larger distances, the off-diagonal row sum is at most $2(\sqrt{6.6/57}+0.1/(1-0.01))<0.95$.

For $q\in[a,b]$ with positive endpoints, compare with $G$. Its Toeplitz symbol has the uniform lower bound

$$
 m(b)=\prod_{j=1}^\infty(1-b^j)(1-b^{j-1/2})^2 .
$$

Indeed [Jacobi's triple product, DLMF 20.5.9](https://dlmf.nist.gov/20.5.E9) expresses $\sum_{d\in\mathbb Z} q^{d^2/2}e^{id\theta}$ as the product of $(1-q^j)|1+q^{j-1/2}e^{i\theta}|^2$. Integrate against squared finite Fourier polynomials. Using monotonicity of the unscaled affinity, the norm error for the tail is at most

$$
 2\sum_{d=1}^7 b^{d^2/2}\left(\frac1{F_{56,56+d}(a)}-1\right)
 +\frac{2 b^{28}}{1-b^8}.
$$

Here $F(a)$ means evaluation at $q=a$. The program bounds $m(b)$ from below using its first twenty factors and the remaining product bound $1-(b^{21}+2b^{41/2})/(1-b)$. Subtracting the error gives the following lower bounds.

| $a$ | $b$ | Lower bound |
|---:|---:|---:|
| 0.1 | 0.2 | 0.156227 |
| 0.2 | 0.3 | 0.058222 |
| 0.3 | 0.34 | 0.037946 |
| 0.34 | $Q$ | 0.006792 |

## 6. Joining the two estimates

Set $\theta_n=0$ up to 56 and $\theta_n=\pi/2$ from 104 on, interpolating linearly in between. Apply the prefix and tail estimates to the vectors $(x_n\cos\theta_n)$ and $(x_n\sin\theta_n)$. Adding them gives a lower bound $\|x\|^2/200$ for the form with entries $M_{nm}\cos(\theta_n-\theta_m)$. Where the multiplier differs from one and $M_{nm}\ne0$, both indices exceed 12. The lost row sum is at most

$$
 \frac{\pi^2}{96^2}\sum_{d=1}^7 d^2 Q^{d(d-1)/2}<0.0037,
$$

by $1-\cos x\le x^2/2$ and the two directions of each distance. The program uses $\pi^2<10$. Including the replacement error of §3 gives $H>0.0013I$. This establishes (1) for the full countable family.
