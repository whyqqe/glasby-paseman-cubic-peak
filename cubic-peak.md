# A unique peak for cubed binomial sums at every positive integer weight

**Hanyong Wang**  
15 December 2026 · Research manuscript

## 1. Main result

For integers $m\ge2$, $a\ge1$, set
$$
 A_r=\sum_{j=0}^r\binom mj^3a^{3j},\qquad
 D_r=\sum_{j=0}^r\binom rj^3a^{3j},\qquad x_r=A_r/D_r,\qquad
 k=\left\lfloor\frac{a(m+1)}{2a+1}\right\rfloor .
$$

**Theorem.** The sequence $x_0,\ldots,x_m$ increases strictly to a unique maximum and then decreases strictly. Its maximizing index belongs to $\{k,k+1\}$. In particular [Byun–Poznanović, Conjecture 1.1(c)](https://arxiv.org/html/2604.14639v1) holds at exponent three for every allowed row and integer weight.

We give an independent proof including localization. The tie congruence and reversed-tail method are drawn from the [public congruence note](https://isitsolved.com/journal/2611.00225/a-tie-congruence-and-all-exponent-peak-certificates-for) and [OMA PR 273530](https://github.com/lefttosolve2/open-math-agents/pull/273530). The key quantitative ingredient here is a rational telescoping certificate for a cubic moment. Its finitely many polynomial coefficient checks are given in the companion file `cubic.py`. All computational steps use exact arithmetic.

## 2. The transition

Put $\alpha=a+1$, $b=a(m-r+1)/r$, $\Delta=(2a+1)r-a(m+1)=r(\alpha-b)$ for $1\le r\le m$. We have
$$
 b^3<A_r/A_{r-1}\le1+b^3,\qquad
 \alpha^3(r/(r+1))^2\le D_r/D_{r-1}\le\alpha^3.\tag{1}
$$
For the first bounds compare successive numerator summands, whose forward ratios down to the last are at least $b^3$, and retain the positive initial term. The denominator upper bound follows from Pascal and Minkowski. For the lower bound write $v_i=\binom ri a^i$ and
$r\alpha\binom{r-1}i a^i=(r-i)v_i+(i+1)v_{i+1}$. Divide by $r+1$, cube by convexity and sum. The two weights on each $v_i^3$ sum to $r/(r+1)$.

Write $u_j=\binom m{r-j}a^{r-j}/(\binom mr a^r)$ and $u_{r+1}=0$. With weights proportional to $u_j^3$ on $0\le j\le r$, let $\mu$ be the mean of $j$. For $b>1$ consecutive weight ratios are at most $b^{-3}$, so $\mu\le1/(b^3-1)$ by summing the tail probabilities. Since $u_{j+1}/u_j=(r-j)/(rb+aj)$, taking the expectation of its cube and applying Jensen gives
$$
 (A_r/A_{r-1})^{1/3}\le (rb+a\mu)/(r-\mu).\tag{2}
$$

The step at 1 is strictly increasing. For $r\ge2$, if $x_r\ge x_{r-1}$ then $b^3\ge D_r/D_{r-1}-1$. For $r\ge3$ the right side is at least $8(3/4)^2-1=7/2$. For $r=2$ the same bound follows from (1) when $a\ge2$, and from $D_2/D_1=5$ when $a=1$. Hence $\mu\le2/5$. From (1)–(2) and $(1+1/r)^{-2/3}\ge1-2/(3r)$ we obtain
$$ \Delta\le 2\alpha/3+(2a+1)\mu<2a+1 .\tag{3}$$
For $\Delta\le0$ the step strictly increases by (1). Thus all steps through $k$ increase and all from $k+2$ decrease. It remains to exclude **any** adjacent equality. Since $0\le k<m$ and $\lfloor(a(m+1)+2)/(2a+1)\rfloor$ is either $k$ or $k+1$, this will prove the theorem.

## 3. A uniform denominator certificate

Define
$$ C=\alpha^3D_{r-1}/D_r,\qquad h=\alpha/r .$$
We prove the following bounds.
$$
 \begin{array}{ll}
 |r(C-1)-1|\le 3h/10 & (a\ge7,\ h\le1/4),\\
 |r(C-1)-1|\le h & (a=1,\ h\le1/16).
 \end{array}\tag{4}
$$
Give $i=0,\ldots,r$ probability $\binom ri^3 a^{3(r-i)}/D_r$. Put $t=hi$, $\beta=1/a$, $W=1+\beta$, $V=W-\beta t$, $B=V^3$. Thus $V=\alpha(r-i)/(ar)$. Shifting the index by one gives the exact identities
$$ \mathbb E B=C,\qquad \mathbb E\big[B f(t+h)-t^3 f(t)\big]=0 \tag{5}$$
for any function finite at the required arguments. For example the first identity follows from $(r-i)\binom ri/r=\binom{r-1}i$. The second follows from the ratio of consecutive probabilities and the vanishing endpoint factors.

Here is the rational certificate. The letters in it are local to this section. Primes denote differentiation in $t$. Set
$$
 R=t^2+tV+V^2,\quad P=1+V+V^2,\quad N=P'R-PR',\quad M=\frac{-BN-R^2}{1-t},
$$
$$
 J=\tfrac12(N'R-2NR')WR+M'R-3MR',\qquad
 K=\frac{-BJ-(\beta^2+4\beta+1)R^4/9}{1-t},
$$
$$
 A=PR^4W^2+hMR^2W+h^2K,\quad S=R^5,\qquad
 D=S(t)S(t+h)W^2,
$$
$$
 E=\frac{\big((1-t)PW-h\big)D-B A(t+h)S(t)+t^3 A(t)S(t+h)}{h^2}.
$$
All indicated polynomial divisions have zero remainder. The design starts from $(B-1)\alpha=(1-t)PW$ and $B-t^3=(1-t)WR$. At $h=0$ the leading test function $P/R$ cancels this drift. The next two terms cancel the variations of the first and second errors about $t=1$.

The quadratic form $R$ is positive for real $t$ since $t$ and $V$ cannot both vanish. With $f=A/(SW^2)$, taking expectations in
$$
 h^2 E/D=\alpha(B-1)-h-\big[B f(t+h)-t^3 f(t)\big]
$$
gives $r(C-1)-1=h\,\mathbb E(E/D)$.

We supply a reproducible finite coefficient proof of the necessary pointwise bounds. For $0\le\beta\le1/7$ and $0\le h\le1/4$ take $3D\pm10E$. For $\beta=1$ and $0\le h\le1/16$ take $(D\pm E)|_{\beta=1}$. For a variable $x$ in $[0,1/m]$ and degree $d$ replace each $x^i$ linearly by $m^{d-i}z^i(1+z)^{d-i}$. This evaluates at $z/(m(1+z))$ and multiplies by a positive common denominator. In $t$ use this operation with $m=1$ and separately substitute $t=1+z$. All new variables range over nonnegative reals and endpoints follow by continuity. Every resulting coefficient is nonnegative.

| Polynomials | Terms for each sign on $0\le t\le1$ | Terms for each sign on $t\ge1$ | Negative coefficients |
|---|---:|---:|---:|
| $3D\pm10E$ | 5544 | 5544 | 0 |
| $(D\pm E)|_{\beta=1}$ | 231 | 221 | 0 |

For completeness the checking loop works on sparse rational polynomials. In the bounded substitution it sends the coefficient of $x^i$ to positions $j=i,\ldots,d$ with multipliers $m^{d-i}\binom{d-i}{j-i}$. In the unbounded substitution the multipliers are $\binom ij$ for $0\le j\le i$. A common positive factor 18 is inserted at each step, and integrality is asserted before conversion. The code tests the exact divisions, both signs and both intervals. This proves (4).

## 4. Weights greater than one

At an adjacent tie with $r\ge2$,
$$
 A_{r-1}(D_r-D_{r-1})=\binom mr^3 a^{3r} D_{r-1}.
$$
Since $A_{r-1}\equiv1\bmod a$, we have $a^{3r}\mid D_r-D_{r-1}$. Retaining the first two powers of $a^3$ gives
$$
 a^3\mid 3r^2-3r+1.\tag{6}
$$
Every prime divisor $p$ of $a$ is $1\bmod3$, since $r/(r-1)$ in $\mathbb F_p$ then has order exactly three. In particular $a\ge7$.

Equation (6) implies $r>a^{3/2}/\sqrt3$. If $r<4\alpha$, then $a<48(1+1/a)^2\le48(8/7)^2<63$. Direct remainder checks for $7\le a\le63$, $2\le r<4(a+1)$ yield no solutions of (6). Thus $h\le1/4$. At a tie, (1) gives
$b^3\ge\alpha^3(r/(r+1))^2-1\ge a^3$, using $r\ge4\alpha$. Hence $\mu\le1/(a^3-1)$.

Write $w=r(C-1)$ and $x=3\Delta-\alpha$. Since $b<\alpha C^{-1/3}$ by (1) and $\alpha C^{-1/3}\le(rb+a\mu)/(r-\mu)$ by (2),
$$
 \alpha r(1-C^{-1/3})<\Delta\le
 \alpha r(1-C^{-1/3})+2\alpha\mu.
$$
The inequalities $z/3-2z^2/9\le1-(1+z)^{-1/3}\le z/3$ for $z\ge0$ and (4) imply
$$
 -\frac{3\alpha^2}{10r}-\frac{2\alpha(43/40)^2}{3r}
 \le x\le\frac{3\alpha^2}{10r}+\frac{6\alpha}{a^3-1}.
$$
In particular
$$
 |x|\le\frac{2\alpha^2}{5r}+\frac{6\alpha}{a^3-1}.
 \tag{7}
$$

For $7\le a\le24$, the right side is at most $(a+1)/10+3/20$, whose square plus itself plus one is less than $a$ by checking the endpoints of the convex difference. For $a\ge25$, (6)–(7) give
$$ |x|/\sqrt a \le (2\sqrt3/5)(26/25)^2+3/100 < 4/5,$$
and again $x^2-x+1<a$ since $16a/25+4\sqrt a/5+1<a$. But $x\equiv3r-1\bmod a$, so
$$
 0<x^2-x+1\equiv 3(3r^2-3r+1)\equiv0\pmod a.
$$
This contradiction excludes every $a>1$.

## 5. Unit weight

For $r\ge100$ a tie has $\Delta>0$ by (1). Also (1) gives $\mu\le1/(8(r/(r+1))^2-2)<2/9$. By (3), $\Delta<2$, hence $m=3r-2$. For this row $u_1=1/(2-1/r)$ and $u_{j+1}/u_j\le(r-1)/(2r)$ for $j\ge1$. The geometric bound on $\sum_{j\ge1}u_j^3$ now yields
$$
 \frac{A_r}{A_{r-1}}\ge1+(2-1/r)^3\left(1-\left(\frac{r-1}{2r}\right)^3\right)
 >\frac8{1+1/r-2/r^2}\ge\frac{D_r}{D_{r-1}} .
$$
The last step uses (4). For the strict inequality, multiply the difference after bringing $1+1/r-2/r^2$ to the left by $8r^8$. In $s=r-100$ the resulting polynomial has coefficients in ascending order
$$
 (195575666738102,\ 15718727994781,\ 532573439874,\ 9895723066,\
 109178558,\ 716557,\ 2594,\ 4).
$$
For $2\le r\le99$ we need only $r\le m\le 3r-2$ since $\Delta>0$. The accompanying code performs all 9,800 integer cross-product tests with zero equalities. The step at 1 was already treated. This proves the theorem.

## Scope and reproduction

Run `python cubic.py` with Python 3 and SymPy and with assertions enabled. A second implementation in `cubic_integer.py` uses only the Python standard library. It clears the denominators by scaling $A,E,K$ by 18 and $J$ by 2 before the expansions. It verifies the polynomial divisions by multiplication and reverses the order of the two bounded parameter substitutions. No input data or numerical tolerances enter either test. The last congruence obstruction is also separated for Lean verification. The rational certificate and the passage from the original sums to it are paper and exact-computation arguments. The all-exponent problem remains open in this work.
