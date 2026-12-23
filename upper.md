# A four-level obstruction to antidegradability

**Claim.** At $\eta=1/(1+q)$, no channel with both marginals equal to $\mathcal N$ exists for $10343/25000\le q<1$. Even restricting the input to Fock levels $0,1,2,3$ gives this obstruction. It entails no positive lower bound on the quantum capacity.

We continue [§3 of the paper](paper.md#3-an-obstruction-from-three-fock-states). That section rules out $q>\sqrt2-1$. Suppose a two-receiver extension exists with

$$
 0.41372\le q\le\sqrt2-1 .
$$

We will use the small amount of squared norm left over in the three-level argument to bound how much coherence the extension can retain between levels two and three.

## Marginal constraints

We may assume there is a unitary involution $S$ of the environment exchanging the vectors $e^{(n)}_{xy}$ and $e^{(n)}_{yx}$. Indeed replace each vector by $(e^{(n)}_{xy}\oplus e^{(n)}_{yx})/\sqrt2$ and let $S$ exchange summands. This averages the joint channel with its swap and preserves both marginals. In particular $Se=e$ and $Sf=f$ in the notation of §3.

Use the real inner product $(u,v)=\operatorname{Re}\langle u|v\rangle$. Put

$$
 A^{(n)}_{xy}=\eta^{-n/2}e^{(n)}_{xy},\quad
 X=A^{(2)},\quad Y=A^{(3)},\quad p=1-q,\quad L=\sqrt{3q}.
$$

Each row $x$ of $A^{(n)}$ has squared norm $\binom nx q^{n-x}$, as does column $x$. More generally the first marginal in [§2](paper.md#2-a-symmetric-channel-at-the-boundary) requires

$$
 \sum_y (A^{(n)}_{n-\ell,y},A^{(m)}_{m-\ell,y})
 =\sqrt{\binom n\ell\binom m\ell}\,q^{\ell+(n-m)^2/2}
 \qquad(0\le\ell\le\min(n,m)). \tag{1}
$$

Here $b/\eta=q$ and entries outside the support are zero. With $m=0$ we obtain $(e,X_{20})=q^2$ and $(e,Y_{30})=q^{9/2}$. With $m=1$ the only nonzero entries of $A^{(1)}$ are $\sqrt q\,e$ at $(1,0),(0,1)$ and $\sqrt p\,f$ at $(1,1)$. Thus

$$
 \begin{aligned}
 (e,X_{11})&=\sqrt2\,q, & (e,Y_{21})&=Lq^2,\\
 (f,X_{21})&=t=\sqrt{qp}(1+q), &
 (f,Y_{31})&=s=q^2(1-q^3)/\sqrt p .
 \end{aligned}
$$

Write the second row of $X$ (index one) as

$$
 (X_{10},X_{11},X_{12})=(R_0,\sqrt2\,q e+R_1,t f+R_2).
$$

Since $R_1\perp e$ and $R_2\perp f$, the residual satisfies

$$
 \delta^2=\sum_{i=0}^2\|R_i\|^2
 =2q-2q^2-t^2=qp[2-(1+q)^2].
$$

## Combining all three loss counts

Add (1) for $(n,m)=(2,3)$ at $\ell=0$ and $\ell=2$. This gives

$$
 \begin{aligned}
 \sqrt q+Lq^2={}&(X_{20},Y_{30})+(X_{00},Y_{10})\\
 &+ts+(SR_2,Y_{31})+(SR_0,Y_{11})\\
 &+(X_{22},Y_{32})+(X_{02},Y_{12}).
 \end{aligned}
$$

In the first line remove the known projections of $X_{20},Y_{30}$ on $e$. Apply Cauchy–Schwarz on the remaining pairs, using the column-zero norms and $X_{10}=R_0$. With $A_0=q^{13/2}+\sqrt{(q^2-q^4)(q^3-q^9)}$ the first line is at most

$$
 q^{13/2}+\sqrt{(q^2-q^4-\|R_0\|^2)(q^3-q^9)}
 \le A_0-\frac L4\|R_0\|^2 .
$$

Indeed the tangent bound for the square root subtracts a coefficient $\tfrac12\sqrt{q(1+q^2+q^4)}\ge L/4$.

For the last line use $2(u,v)\le L\|u\|^2+\|v\|^2/L$ on both terms. Column two of $X$ has squared norm one with $\|X_{12}\|^2=t^2+\|R_2\|^2$. Column two of $Y$ has squared norm $3q=L^2$ with $\|Y_{02}\|=\|Y_{20}\|$. Thus the last line is at most

$$
 \frac L2(1-t^2-\|R_2\|^2)+\frac{L^2-\|Y_{20}\|^2-\|Y_{22}\|^2}{2L}. \tag{2}
$$

Now use the remaining equation (1) at $\ell=1$. Setting $v=\sqrt6\,q\sqrt p$ gives

$$
 t(f,Y_{22})+\sum_{i=0}^2(R_i,Y_{2i})
 =\sqrt6\,q^{3/2}-\sqrt2\,q Lq^2=tv .
$$

Consequently

$$
 \|Y_{22}\|^2=\|Y_{22}-vf\|^2+v^2-
 \frac{2v}{t}\sum_{i=0}^2(R_i,Y_{2i}).
$$

Substitute this identity into (2) and put $k=v/(Lt)=\sqrt2/(1+q)\ge1$. The terms involving $R_0,Y_{20}$ and $R_2,Y_{22}$ from (2) obey

$$
 k[(R_0,Y_{20})+(R_2,Y_{22}-vf)]
 -\frac{\|Y_{20}\|^2+\|Y_{22}-vf\|^2}{2L}
 \le\frac{Lk^2}2(\|R_0\|^2+\|R_2\|^2)
$$

by completing squares. The other residual terms share a single column of $Y$. By Cauchy–Schwarz,

$$
 \begin{aligned}
 &(SR_2,Y_{31}-sf)+(SR_0,Y_{11})+k(R_1,Y_{21}-Lq^2 e)\\
 &\hspace{15mm}\le k\delta\sqrt{3q^2-s^2-L^2q^4}.
 \end{aligned}
$$

The projections subtracted here contribute zero by orthogonality. Each of $\|R_0\|^2,\|R_2\|^2$ has a net coefficient at most $Lk^2/2-L/4$. Collecting the bounds and using $v^2/L^2=2qp$ yields the necessary inequality

$$
 \sqrt q\le A_0+ts+\frac L2(2-2q-t^2)
 +k\delta\sqrt{3q^2-s^2-L^2q^4}+\frac{L(2k^2-1)\delta^2}{4}.
$$

## Rational endpoint bounds

Divide by $\sqrt q$ and set $d(q)=k^2\delta^2/q=2(1-q)[2/(1+q)^2-1]$. The right side becomes

$$
 \begin{aligned}
 &q^6+q^2(1-q^2)\big(\sqrt{1+q^2+q^4}+1+q+q^2\big)\\
 &+\tfrac{\sqrt3}{2}(1-q)\big(2-q(1+q)^2\big)\\
 &+\sqrt{d(q)\left[3q^2(1-q^3)-q^4(1-q^3)^2/(1-q)\right]}\\
 &+\tfrac{\sqrt3}{2}q\,d(q)\big(1-(1+q)^2/4\big).
 \end{aligned}
$$

Take each interval $[x,y]$ in the table below. The first line increases up to $0.414214>\sqrt2-1$, since $q^2(1-q^2)$ increases there. The second line and $d(q)$ decrease on the interval under consideration. Evaluate the first line at $y$ and the second at $x$. For the last two lines use the upper bounds

$$
 \sqrt{d(x)\left[3y^2(1-x^3)-x^4(1-y^3)^2/(1-x)\right]},
 \qquad
 \tfrac{\sqrt3}{2}y\,d(x)\big(1-(1+x)^2/4\big).
$$

All entries are in units of $10^{-6}$. The upper bounds for the four lines follow by isolating and squaring one radical each.

| $x$ | $y$ | Line 1 | Line 2 | Line 3 | Line 4 | Sum |
|---:|---:|---:|---:|---:|---:|---:|
| 413720 | 413740 | 385333 | 595642 | 18853 | 147 | 999975 |
| 413740 | 413900 | 385631 | 595589 | 18474 | 141 | 999835 |
| 413900 | 414214 | 386216 | 595169 | 15040 | 94 | 996519 |

Each sum is strictly below one, contradicting the necessary inequality.
