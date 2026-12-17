# Exponential decay of classical conditional mutual information in a damped Haar chain

**PC-90222 · Quantum information & computation**

## 1. Statement and proof strategy

Let $0<g=\gamma<3/5$. On the sites $[n]=\{1,\ldots,n\}$ of an open chain start with the projector onto $|0^n\rangle$. At time $t=1,\ldots,d$ apply independent Haar $U(4)$ gates on $(k,k+1)$ with $k\equiv t\bmod 2$, using the identity at all unmatched sites. Apply the channel
$$
 N_g(\rho)=K_0\rho K_0^\dagger+K_1\rho K_1^\dagger,\qquad
 K_0=\operatorname{diag}(1,\sqrt{1-g}),\quad K_1=\sqrt g\,|0\rangle\langle1|
$$
on every site, including the unmatched ones. The gate draws at all times are independent. For the resulting circuit $\mathcal C$, let $X$ be the string obtained by computational basis measurement. Write $X_S$ for a subtuple with all other coordinates marginalized.

Use $H(P)=-\sum_y P(y)\log_2 P(y)$, with $0\log_2 0=0$. For random variables $J,T,V$ define
$$
 I(J:T\mid V)=H(J,V)+H(T,V)-H(J,T,V)-H(V).
$$
All such quantities are evaluated **at fixed gates** before taking expectations.

**Theorem.** For $n\ge2$, $d\ge1$, $\ell\ge1$ and disjoint $A,B,C\subseteq[n]$ with $A,C$ nonempty and $\min_{j\in A,i\in C}|j-i|\ge\ell$,
$$
 \mathbb E_{\mathcal C} I(X_A:X_C\mid X_B)
 \le C_g n^4 e^{-\ell/\xi_g}.
 \tag{1}
$$
One choice of constants is
$$
\begin{aligned}
 K&=\lceil 100/g^2\rceil,& W&=4K,& \epsilon&=g^W,\\
 R&=1+g/3,& L&=1+3g/10,\\
 q&=\max\{(1-\epsilon)^{1/W},\sqrt{L/R}\},&
 M&=\max\{(1-\epsilon)^{-1},\ (4L/\ln 2)\sqrt{R/(R-1)}\},\\
 \xi_g&=-1/\ln q,& C_g&=M/q .
\end{aligned}
\tag{2}
$$
Here $0<q<1$. The constants are conservative, particularly at small damping.

The spatial polynomial zero used below is adapted from Pu et al. [1, Supplement V]. To control the cost of conditioning at weak damping, we track **all marginal sums of squares of Pauli coefficients** on a complex circle. Haar averaging maps these sums to nonnegative linear combinations of one another. A simultaneous bound for them improves after every two layers. Once it reaches a fixed bound, the last Haar layer gives a weighted second moment with cost at most $L$ per observed interior site, strictly below $R$. This argument requires a finite initial number of layers depending only on $g$. At smaller depths a different proof uses lost information at the final classical readout. It allows conditional correlations to cross disjoint light cones.

## 2. Reduction to two sites with a partial interior buffer

We use elementary entropy identities. Expanding the logarithm of a joint probability into marginal and conditional terms gives $H(J,V)=H(V)+H(J\mid V)$, where conditional entropy is the probability-weighted average. Thus $I(J:T\mid V)=H(J\mid V)-H(J\mid V,T)$. Successive differences give the chain rule. Equivalently, CMI is the average over $V$ of the relative entropy of the conditional joint law against the product of its marginals. This follows by expanding the logarithm of the ratio. Nonnegativity follows from $\ln t\le t-1$ applied to the reciprocal ratio on the support of the joint law. The same comparison to the uniform law gives $H(J)\le1$ for binary $J$. These identities include trivial or empty tuples.

We prove for every $j<i$, $r=i-j-1$, and **every** $S\subseteq\{j+1,\ldots,i-1\}$ that
$$
 \mathbb E I(X_j:X_i\mid X_S)\le M q^r .
 \tag{3}
$$
First expand both arguments of (1) by the chain rule in arbitrary fixed orders. There are at most $n^2$ singleton pairs. After swapping arguments if necessary, each term is $I(X_j:X_i\mid X_D)$ with $j<i$, $i-j\ge\ell$ and $D\subseteq[n]\setminus\{j,i\}$. Put
$$
 D_-=D\cap[1,j-1],\quad S=D\cap[j+1,i-1],\quad D_+=D\cap[i+1,n],
$$
using integer intervals. By expanding the exterior parts first in their respective arguments, and dropping nonnegative terms,
$$
 I(X_j:X_i\mid X_D)
 \le I(X_{D_-\cup\{j\}}:X_{\{i\}\cup D_+}\mid X_S).
$$
Now expand the left argument in decreasing site order and the right one in increasing order. Every term conditions only on sites strictly between its two endpoints. The new separation is at least $i-j$. Applying (3) to these at most $n^2$ terms gives a total bound $n^4 M q^{\ell-1}$ for (1). This step uses no monotonicity of CMI under changes of conditioning.

## 3. Depths at most $2K$

This part holds for each gate list. Write $Y$ for the computational outcomes just before the last damping, retaining all earlier damping. The final diagonal is obtained from $Y$ by independent classical channels $0\mapsto0$, $1\mapsto0$ with probability $g$ and $1\mapsto1$ otherwise. Indeed $N_g^*(|0\rangle\langle0|)=\operatorname{diag}(1,g)$ and $N_g^*(|1\rangle\langle1|)=\operatorname{diag}(0,1-g)$ for the trace dual. Use this joint realization of $Y,X$.

Vectors on opposite sides of a gap of $W$ omitted sites are independent, even if one keeps both $Y$ and $X$ on each side. For $Y$, the backward supports of arbitrary diagonal tests on the two sides grow by at most one site per layer. Their starting distance is at least $W+1>2d$. No gate is shared by the two backward computations, since sharing would make the backward supports intersect at its input. Here the trace dual of a map $M$ is defined by $\operatorname{Tr}(O M(H))=\operatorname{Tr}(M^*(O)H)$. The trace duals of unobserved channels send the identity to the identity. Thus the joint test propagates as a product of disjoint tests, and the initial product state factors its expectation. Independent classical readout preserves this independence.

Partition the gap between $j$ and $i$ into $\lfloor r/W\rfloor$ consecutive complete blocks of $W$ sites starting from the right, leaving any remainder on the left. Process the blocks from right to left. At a step let $J=X_j$, let $V$ be all retained noisy conditioning bits to the left of the current block, and let $T$ be the right-hand tuple. Initially $T=X_i$. It will also include the clean bits on the previously processed blocks that were retained in $S$. Write $D$ for the sites in $S$ in the current block, $Y_D$ for the clean bits and $Z=X_D$. Then $(J,V)$ is independent of $T$. The chain rule gives
$$
 I(J:T\mid V,Z)
 = I(J:T\mid V)+I(J:Z\mid V,T)-I(J:Z\mid V)
 \le I(J:Z\mid V,T).
$$

Every input to the channel $Y_D\mapsto Z$ has probability at least $g^{|D|}\ge\epsilon$ of the all-zero output. Subtract the common mass $\epsilon$ there and divide the remaining kernel by $1-\epsilon$. This represents the channel using an independent coin, outputting zeros on the branch of probability $\epsilon$ and using the remaining kernel otherwise. The coin can be taken independent of $(J,V,T,Y_D)$. By the chain rule, adjoining it to $Z$ in the second argument can only increase $I(J:Z\mid V,T)$. The coin itself contributes zero, its constant branch contributes zero, and the other branch contributes at most $I(J:Y_D\mid V,T)$ before weighting. For the latter assertion, add $Y_D$ to the second argument and use conditional independence of the channel output given its input. Consequently
$$
 I(J:T\mid V,Z)\le (1-\epsilon)I(J:Y_D\mid V,T)
 = (1-\epsilon)I(J:T,Y_D\mid V).
 \tag{4}
$$
This holds also for $D=\varnothing$. The right side has the required form for the next block, with $(T,Y_D)$ entirely to its right. The final CMI is at most one bit, so
$$
 I(X_j:X_i\mid X_S)\le (1-\epsilon)^{\lfloor r/W\rfloor}
 \le (1-\epsilon)^{-1}q^r.
$$
In particular, the argument never assumes independence after conditioning on the gap.

## 4. A polynomial with a zero for every intervening site

Assume henceforth $d\ge 2K+1$ and $n\ge3$. When $n=2$, (3) holds simply by the one-bit bound. In this proof the **ends** mean physical sites $1,n$ and **interior** means $2,\ldots,n-1$, regardless of the chosen $j,i$.

At each interior site after every gate layer $t<d$ substitute
$$
 \mathcal M_z=\mathcal R+z(N_g-\mathcal R),\qquad
 \mathcal R(H)=\tau\,\operatorname{Tr}H,\qquad
 \tau=N_g(I/2).
 \tag{5}
$$
Keep every end channel and the entire final layer physical. The maps preserve trace for complex $z$. We require no positivity off the physical point $z=1$. For a set $U$, let $P_U(z;y)$ be the trace with output projector $|y\rangle\langle y|_U\otimes I_{\bar U}$. This is a polynomial in $z$ at each fixed gate list and equals the actual marginal at $1$.

Set $U=\{j,i\}\cup S$. For a string $b$ on $S$ define
$$
 p_{ac}(z)=P_U(z;a,b,c),\qquad
 D_b(z)=p_{00}(z)p_{11}(z)-p_{01}(z)p_{10}(z).
$$
Here $a,c$ are the bits at $j,i$. Then
$$
 z^r\ \text{divides}\ D_b(z).
 \tag{6}
$$

To see this, first use a separate variable $z_k$ for each interior site, common to all its times $t<d$. Set $z_k=0$ for any $j<k<i$. Every connection between successive layers on wire $k$ becomes a trace followed by a fresh preparation, since $(\mathcal R\otimes\mathrm{id})(H)=\tau\otimes\operatorname{Tr}_k H$ with the appropriate tensor order. Split the network into a left and a right part. A gate touching $k$ can use only $k-1$ or only $k+1$ as its partner. Assign it to that partner's side. Every other wire stays on its own side, and all connections at $k$ between layers have been split. The inputs and the final measurement or trace factors are products. Hence for fixed $b$ the scalar for $a,b,c$ factors into a function of $a$ times a function of $c$, even for complex values of the remaining variables. This also holds if $k\notin S$, since the local output is then traced. The determinant vanishes identically when $z_k=0$. Every surviving monomial therefore contains each of the $r$ distinct intervening variables. Specializing them and the other interior variables to $z$ proves (6). No end variable is needed.

## 5. A simultaneous second moment bound

### 5.1. Local transfers

Fix $|z|=R$. Use the Pauli basis $I,X,Y,Z$ with
$$
 X=\begin{pmatrix}0&1\\1&0\end{pmatrix},\quad
 Y=\begin{pmatrix}0&-{\rm i}\\{\rm i}&0\end{pmatrix},\quad
 Z=\operatorname{diag}(1,-1).
$$
For an operator $\rho$ at an intermediate stage, a Pauli string $P$ has coefficient $c_P=\operatorname{Tr}(P\rho)$. The expansion is $\rho=2^{-n}\sum_P c_PP$ by trace orthogonality. For all $T\subseteq[n]$ keep
$$
 F_\rho(T)=\mathbb E\sum_{\operatorname{supp}P\subseteq T}|c_P|^2 ,
 \tag{7}
$$
where support consists of the nonidentity positions. These are sums over strings **supported within** $T$, including the identity. The expectation is over the gates used so far. Initially $F_\rho(T)=2^{|T|}$ since precisely the strings of $I,Z$ contribute, each with coefficient one.

At the ends a matched layer is followed by an unmatched layer whenever a next layer exists. For each matched end at $t<d$, move its next damping to the earlier time immediately after its current damping. This commutes past operations on other sites, and there is no intervening operation at that end. The two compose to $N_G$ with $G=1-(1-g)^2$, as follows from their action on the diagonal and the off-diagonal entries. If site $n$ is initially unmatched its first damping fixes its initial state and is omitted. Thus in the first $d-1$ layers unmatched sites do nothing. When an end is idle in layer $d$, its final damping has already been applied. A matched site at $d$ still gets its ordinary final damping. This rescheduling also works in the interpolated network.

For a site of a matched pair before layer $d$, the map after the gate acts as
$$
 I\longmapsto I+tZ,\quad X\longmapsto z'\sqrt{1-t}\,X,\quad
 Y\longmapsto z'\sqrt{1-t}\,Y,\quad Z\longmapsto z'(1-t)Z ,
$$
with $(t,z')=(g,z)$ in the interior and $(G,1)$ at an end. This follows directly from the two Kraus matrices and (5). In the matrix of this action in the Pauli basis let $a$ be the squared norm of the identity column and $b$ be the mean squared norm of the three other columns. Thus
$$
\begin{array}{c|cc}
 & a & b\\ \hline
 \text{interior} & A_0=1+g^2 & B_0=R^2(1-g)(1-g/3)\\
 \text{end} & E_0=1+G^2 & F_0=(1-G)(1-G/3).
\end{array}
\tag{8}
$$
Restricting the output row to identity gives squared column norms $1,0,0,0$.

**Pair formula.** Consider a fresh Haar gate on a pair $P_0=\{v_1,v_2\}$, followed by the indicated two maps. Write $(a,b),(e,f)$ for its two rows of parameters from (8). For $T$ disjoint from the pair and $J\subseteq P_0$,
$$
 F_{\rm out}(T\cup J)=(m-h)F_{\rm in}(T)+h F_{\rm in}(T\cup P_0),
 \tag{9}
$$
where
$$
\begin{array}{c|cc}
 J & m & h\\ \hline
 \varnothing&1&0\\
 \{v_1\}&a&b/5\\
 \{v_2\}&e&f/5\\
 P_0&ae&D(a,b,e,f)=(3bf+be+af)/5 .
\end{array}
$$

For a proof, fix the past and a Pauli string on all spectator sites. The vector of 16 coefficients on the pair transforms under the gate by unitary conjugation in the orthonormal basis for inner product $\operatorname{Tr}(H^\dagger J)/4$. Thus the identity coordinate stays fixed and the sum of squared moduli on the other 15 stays fixed. After Haar averaging, distinct coordinates have zero cross moment, with conjugation in the second factor. Indeed, left multiplication of the gate by a Pauli preserves Haar measure and changes the two signs differently for a suitable Pauli. At a site where the labels differ, choose a Pauli anticommuting with just one of the two, using identity elsewhere. All 15 nonidentity squared moduli have the same mean because any two such Paulis have the same eigenvalues $+1,-1$ with multiplicities two and are unitarily conjugate. Left invariance again applies. This reasoning works for complex input coefficients.

Consequently only the squared column norms of the subsequent linear map enter. Its identity column contributes $m$. The sum of its other squared column norms divided by 15 gives $h$. For both sites retained this is $((a+3b)(e+3f)-ae)/15$, and for just the first site it is $3b/15$. Summing over spectator strings supported in $T$ proves (9).

We will have $0\le b\le a$, $0\le f\le e$ by (8) and the check below. In particular $0\le h\le m$, since $bf,be,af\le ae$. If before the gate we have
$$
 F_{\rm in}(T')\le\prod_{v\in T'}w_v\qquad\text{for every }T',
 \tag{10}
$$
then after it the bound for $T\cup J$ is
$$
 \left(\prod_{v\in T}w_v\right)\big[m+h(w_{v_1}w_{v_2}-1)\big].
 \tag{11}
$$
Both weights in (9) must be nonnegative to justify this substitution. No independence of input sites is assumed.

### 5.2. A bound that improves every two layers

Set
$$
 w=1+g+x,\qquad u=1+3g/2+x,\qquad s=g^2/100,\qquad 0\le x\le1 .
$$
Use $w$ for an interior weight and $u$ for an end weight. We need nonnegativity of the following polynomials. Within the list write $a=A_0,b=B_0,e=E_0,f=F_0$.
$$
\begin{aligned}
 T_1&=a-b,& T_2&=e-f,\\
 U_1&=w-s-a-b(w^2-1)/5,\\
 U_2&=w-s-a-b(wu-1)/5,\\
 U_3&=u-s-e-f(wu-1)/5,\\
 V_1&=(w-s)^2-a^2-D(a,b,a,b)(w^2-1),\\
 V_2&=(w-s)(u-s)-ae-D(a,b,e,f)(wu-1).
\end{aligned}
\tag{12}
$$

**Arithmetic proof of (12).** Here is a rational certificate with the calculation rule included. Put $H=3/5$. For each univariate polynomial $P$ in the table, remove $g^k$ and expand the remainder in $y=g$ (marked $+$) or $y=H-g$ (marked $-$). The sign specifies the variable only. For coefficients $c_j$ in ascending powers of $y$, set $b_m=c_m$ for the highest index and then compute
$$
 b_j=c_j+H\min(0,b_{j+1})\quad(j=m-1,\ldots,0).
$$
This lower bounds the polynomial after removal of $g^k$ by $b_0$ on $[0,H]$. Indeed at each Horner step the tail bounded below by $b_{j+1}$ is multiplied by $y\in[0,H]$. The entries below use $[x^j]$ for the coefficient of $x^j$.

| $P$ | $k$ | variable | $b_0$ |
|---|---:|:---:|---:|
| $T_1$ | 1 | $+$ | $2/3$ |
| $T_2$ | 1 | $+$ | $188/75$ |
| $U_1(g,0)$ | 1 | $+$ | $17/500$ |
| $U_1(g,1)$ | 0 | $+$ | $2/5$ |
| $U_2(g,0)$ | 1 | $-$ | $5041/62500$ |
| $U_2(g,1)$ | 0 | $+$ | $2/5$ |
| $U_3(g,0)$ | 1 | $-$ | $5687/31250$ |
| $U_3(g,1)$ | 0 | $+$ | $2/5$ |
| $[x^0]V_1$ | 2 | $+$ | $17/150$ |
| $[x^1]V_1$ | 1 | $+$ | $32/15$ |
| $[x^2]V_1$ | 1 | $+$ | $382/375$ |
| $[x^0]V_2$ | 2 | $-$ | $67248973/93750000$ |
| $[x^1]V_2$ | 1 | $+$ | $268/75$ |
| $[x^2]V_2$ | 1 | $+$ | $9/25$ |

For example the first expansion is $(18+39g-2g^2-g^3)/27$. To exhibit the weak-noise margin in the two-site calculation, the ninth expansion is
$$
 \frac{275400+2759400g-3329757g^2-216000g^3+336000g^4
 +104000g^5-12000g^6-12000g^7-2000g^8}{2430000}.
$$
The recursion gives $b_1=42209/150000>0$ and $b_0=17/150$. For the entire table, an equivalent way to reproduce the entries using just polynomial arithmetic is as follows.

~~~text
for each (P,k,variable) above:
    c = coefficient list of P in g, lowest power first
    check the first k entries are zero, then delete them
    if variable is minus:
        replace c by the list whose j-th term is
            (-1)^j * sum over i >= j of c[i] * binomial(i,j) * (3/5)^(i-j)
    for i from length(c)-1 down to 1:
        c[i-1] = c[i-1] + (3/5)*min(0,c[i])
    return c[0]
~~~

In each $U_i$ the quadratic coefficient in $x$ is $-b/5$ or $-f/5$, so its value is at least the linear interpolation of its endpoint values. Both $V_i$ have degree at most two in $x$, with every coefficient nonnegative by the table. This proves (12). The accompanying Lean file also gives explicit nonnegative polynomial decompositions and checks the identities by ring normalization.

**Iteration.** In (10) suppose each weight is bounded by the corresponding value at $x$. Formula (11) increases with the input weights. By (12), after any matched gate the two weights may be replaced by their values at $x'=\max(0,x-s)$. Indeed $U_1,U_2,U_3$ cover the singletons, and $V_1,V_2$ cover the two kinds of pairs. All factors $w-s,u-s$ are positive. There is no pair of two ends for $n\ge3$. For an empty intersection the bound is unchanged. Thus (10) is preserved for **every subset simultaneously** by changing only the two relevant weights. The gates of a layer may be treated one at a time by independence.

Start at $x=1$, which bounds the initial weights of two. Over two successive layers every site is matched at least once. Throughout the two layers every weight stays bounded by its value at the original $x$, and each updated site has the improved bound thereafter, including if updated a second time. So after two layers all weights are bounded at $x'$. After $2K$ layers we reach $x=0$, which is then preserved. Just before the final gates in the rescheduled circuit,
$$
 F_\rho(T)\le (1+g)^{|T\setminus\{1,n\}|}(1+3g/2)^{|T\cap\{1,n\}|}
 \qquad(T\subseteq[n]).
 \tag{13}
$$

## 6. The cost of summing the conditioning outcomes

For each matched site in the final layer put $\nu_v(y)=(1+(-1)^y g)/2$ and $\eta_v=(1-g)/(1+g)$. For each idle site put $\nu_v(y)=1/2$ and $\eta_v=1$, since its damping is included in (13). Write $\nu_U$ for the product reference law on $U$. All its entries are strictly positive. We claim for every $U$ and $|z|=R$ that
$$
 \mathbb E\sum_y \frac{|P_U(z;y)|^2}{\nu_U(y)}\le 4 L^{|U|}.
 \tag{14}
$$

Let $\sigma$ be the operator after the final Haar gates and before the remaining final damping. On a matched site the trace-dual effect is
$\nu_v(y)I+(-1)^y(1-g)Z/2$. On an idle site use $g=0$ in this formula. In the weighted outcome sum the two columns for $I$ and $Z$ are orthogonal, since their cross term is proportional to $\sum_y(-1)^y=0$. Their squared norms with weights $1/\nu_v(y)$ are respectively $1$ and $\eta_v$, the latter from $(1-g)^2\sum_y1/\nu_v(y)/4$. By taking products, the left side of (14) equals
$$
 \mathbb E\sum_{H\subseteq U}
     \left(\prod_{v\in H}\eta_v\right)|\operatorname{Tr}(Z_H\sigma)|^2 ,
 \qquad Z_H=\prod_{v\in H}Z_v .
 \tag{15}
$$
Here $Z_v$ acts as identity away from $v$.

For a final pair $P_0$, set $m=|P_0\cap U|$ and
$$
 \alpha_{P_0}=\frac{\prod_{v\in P_0\cap U}(1+\eta_v)-1}{15}
 \le (2^m-1)/15.
$$
The same Haar calculation as for (9) replaces the local test in (15) by weight one on the identity coefficient and weight $\alpha_{P_0}$ on each of the other 15 **input** squared coefficients. In fact the numerator is exactly the sum of the nonidentity test weights. This replacement is a mixture of testing only the identity with weight $1-\alpha_{P_0}$ and testing all coefficients with weight $\alpha_{P_0}$. For an observed idle site, the test on $I,Z$ can be enlarged to all four coefficients since their squared moduli are nonnegative. On an unobserved idle site the test is just identity.

The final gates are independent. Applying these replacements successively leaves a nonnegative combination of the quantities (7), indexed by the union of the pairs selected for full testing and the observed idle sites. Using (13) in each summand and distributing the products, we obtain an upper bound equal to the product of
$$
 1+\alpha_{P_0}(w_{v_1}w_{v_2}-1)
$$
over final pairs and $w_v$ over observed idle sites, with the weights from (13). In particular this factorization is of the bound, without factorizing the state.

For a pair of interior sites the cost is one if $m=0$. The other two cases are bounded by
$$
 1+\frac{(1+g)^2-1}{15}\le L,\qquad
 1+\frac{(1+g)^2-1}{5}\le L^2 ,
$$
respectively. The differences are $g(5-2g)/30$ and $g(20-11g)/100$, both positive. An end has weight at most two, and a pair containing an end costs at most $1+(4-1)/5\le2$. There are at most two factors involving ends, counting both pairs and idle sites. This proves (14).

## 7. Spatial decay and conversion to bits

Return to $U=\{j,i\}\cup S$. On the circle, $2|D_b(z)|\le\sum_{a,c}|p_{ac}(z)|^2$ by the triangle inequality and $2uv\le u^2+v^2$ for nonnegative $u,v$. As $\nu_U(a,b,c)\le\nu_S(b)$, (14) gives
$$
 \sum_b\frac{\mathbb E|D_b(z)|}{\nu_S(b)}
 \le 2L^{|S|+2}\le 2L^{r+2}.
 \tag{16}
$$

Here is a finite coefficient estimate, avoiding any exchange of infinite series with random averages. Choose an integer $N$ greater than both $r$ and the determinant degree bound $2(n-2)(d-1)$. Write $\omega=\exp(2\pi{\rm i}/N)$. If $D_b(z)=\sum_{k=r}^{N-1}d_k z^k$, then
$$
 d_k=R^{-k}\frac1N\sum_{v=0}^{N-1}\omega^{-vk} D_b(R\omega^v)
$$
by summing the geometric progression of roots of unity. The lower limit $r$ is (6). Apply the triangle inequality to $D_b(1)$, sum with weights $1/\nu_S(b)$, and use (16) at each point. Since $\sum_{k=r}^{N-1}R^{-k}\le R^{-r}R/(R-1)$,
$$
 \sum_b\frac{\mathbb E|D_b(1)|}{\nu_S(b)}
 \le \frac{2L^2 R}{R-1}(L/R)^r .
 \tag{17}
$$
In particular Cauchy–Schwarz over the counting measure on $b$ times the gate law, using $\sum_b \nu_S(b)=1$, gives
$$
 \mathbb E\sum_b\sqrt{|D_b(1)|}
 \le \sqrt{\frac{2L^2R}{R-1}}\, (L/R)^{r/2}.
 \tag{18}
$$

For clarity, we give the binary information estimate used to finish, in the spirit of [1, Lemma 7]. In this paragraph let $p_b$ denote the physical mass of $b$ at fixed gates. Ignore zero-mass strings, whose entire physical table vanishes. In the conditional table given $b$, subtract the product of its marginals. Multiplying out shows that its four entries after subtraction are $D_b(1)/p_b^2$ on the diagonal and its negative off the diagonal. The total variation distance is therefore $\delta_b=2|D_b(1)|/p_b^2$.

Let $h(t)=-t\ln t-(1-t)\ln(1-t)$, continued by zero at the endpoints. For $0\le t\le1$ the increment $h(v+t)-h(v)$ is decreasing in $v$ on $[0,1-t]$ by concavity ($h''(v)=-1/[v(1-v)]$ in the interior). Its endpoint values are $h(t),-h(t)$. Hence $|h(u)-h(v)|\le h(|u-v|)$. Also $h(t)\le2\sqrt t$, since $-\sqrt t\ln t\le2/\mathrm e$ by differentiation and $-(1-t)\ln(1-t)\le t$ by $\ln x\le x-1$.

Put $\pi_c=\Pr(X_i=c\mid b)$, $u_c=\Pr(X_j=1\mid b,X_i=c)$ on the positive-mass terms and $u=\sum_c\pi_c u_c$. Then $\delta_b=\sum_c\pi_c|u_c-u|$ by direct summation. The conditional mutual information in nats is
$$
 h(u)-\sum_c\pi_c h(u_c)
 \le 2\sum_c\pi_c\sqrt{|u_c-u|}
 \le 2\sqrt{\delta_b}
$$
by Cauchy–Schwarz. Weighting by $p_b$ and converting to bits gives at most $2\sqrt{2}\sqrt{|D_b(1)|}/\ln 2$ for this string. Thus (18) gives
$$
 \mathbb E I(X_j:X_i\mid X_S)
 \le \frac{4L}{\ln2}\sqrt{\frac R{R-1}}\,(L/R)^{r/2}.
$$
This proves (3) at all remaining depths. Together with Sections 2 and 3 it proves (1). $\square$

## 8. Relation to prior work and verification scope

Pu et al. [1, Supplement V, Theorem 2, (S54)] treat full intervening buffers, Haar gates on unmatched sites, arbitrary fixed relaxation axis and $3/5\le g<1$. Their stated estimate uses the sufficient bound $(2-g)^2(3-g)/(3(1+g))$ on the fourth power of their rate in (S79). They give $49/50$ at $3/5$ and note a root near $0.5918107$. This is a sufficient cutoff. Their sampling chain rule needs the full intervening outcomes for successive retained sites. Here the spatial zero extends to partial buffers, and (16) only charges for observed sites.

The interpolation about $N_g(I/2)$, the determinant, the connectedness idea behind its zero and the last binary entropy estimate have direct antecedents in [1, (S57), (S66), Lemmas 6–7]. The argument here uses a different bound on the interpolated probabilities. Equations (7)–(14) exploit the pair Haar average and a finite initial depth to reach a small bound on every subset. A weighted second moment then suffices in (16). Equation (4) handles the complementary depth range. We use the computational basis aligned with the damping and do not claim an arbitrary-axis extension.

Lee et al. [2, Definition 1 and Theorems 1–2] use the averaged approximate Markov property as a hypothesis for their simulation results. Mele et al. [3, Theorems 1–2 and Proposition 31] give observable estimates and a separate trace-norm estimate with an exponential size prefactor. The proof above does not require a logarithmic-depth global trace-norm approximation. Other related questions concern depolarizing noise [4], diagonal IQP gates [5] or simulation using spatial Markovianity [6].

`verify_pc90222.py --lean` verifies the Pauli transfer coefficients, 14 Horner certificates, 139 bivariate Bernstein coefficients, 2,702 six-site subset reductions, and compiles `PC90222.lean` (12 ordered-field theorems under Lean 4.35.0, standard axioms only), while `cmi_circuit_crosscheck.py` verifies exact boundary-schedule equivalence across 48 parity combinations, 3,120 determinant zero tables, 1,920 upward-rounded two-copy rational bounds, and 2,304 circuit CMI evaluations.

### References

1. Ling-Yun Pu, Chuan Wang, Xiao-Yu Dong, Yusen Wu and Dingshun Lv, *Efficient Classical Algorithm for Non-Unital Noisy Quantum Circuit Sampling*, [arXiv:2612.01582v1](https://arxiv.org/abs/2612.01582v1), in particular [Supplement V, pp. 37–45](https://arxiv.org/pdf/2612.01582v1#page=37).
2. Su-un Lee, Soumik Ghosh, Changhun Oh, Kyungjoo Noh, Bill Fefferman and Liang Jiang, *Classical simulation of noisy random circuits from exponential decay of correlation*, [arXiv:2510.06328v2](https://arxiv.org/abs/2510.06328v2).
3. Antonio Anna Mele, Armando Angrisani, Soumik Ghosh, Sumeet Khatri, Jens Eisert, Daniel Stilck França and Yihui Quek, *Noise-induced shallow circuits and the absence of barren plateaus*, [arXiv:2403.13927v3](https://arxiv.org/abs/2403.13927v3).
4. Yifan F. Zhang, Su-un Lee, Liang Jiang and Sarang Gopalakrishnan, *Classically Sampling Noisy Quantum Circuits in Quasi-Polynomial Time under Approximate Markovianity*, [arXiv:2510.06324v1](https://arxiv.org/abs/2510.06324v1).
5. Shravan Shravan, Mohsin Raza and Ariel Shlosberg, *Efficient simulation of noisy IQP circuits with amplitude-damping noise*, [arXiv:2604.05036v2](https://arxiv.org/abs/2604.05036v2).
6. Manuel S. Rudolph and Zoë Holmes, *Exploiting system geometry and spatial Markovianity to simulate quantum circuits*, [arXiv:2612.06180v1](https://arxiv.org/abs/2612.06180v1).

The problem is Qingyun Qian's [Physics Commons proposal #2002](https://github.com/OpenRSI-Foundation/physics-commons/issues/2002), with its [maintainer review](https://github.com/OpenRSI-Foundation/physics-commons/issues/2002#issuecomment-7797097482) and [pinned supporting files](https://github.com/QingyunQian/OpenProblemHunter/tree/f7eb9181e0e475ba2742925e38f6007c0e77f19c/proposals/amplitude-damped-circuit-cmi-decay). See also [QIQCOP Zoo, op_72937f30974953ba](https://qiqc-op.com/problem/op_72937f30974953ba/).

