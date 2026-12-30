# Color rotations, spectral gaps, and ground-state entanglement in Motzkin chains

**Abstract.** We study open Motzkin spin chains in which a single local projector couples two flat steps to a normalized color pair. A joint color basis on each matching arc reduces the Hamiltonian to graph Laplacians with diagonal penalties. For a maximally entangled pair of $s\ge2$ colors, penalizing only mismatched peaks in addition to the pairing, exchange, and boundary constraints leaves exponentially many ground states. We bound the first positive energy between $cN^{-15/2}$ and $C/(N^3\log N)$ for chain length $N$, with constants independent of $s$. The normalized projection of the vacuum has half-chain entropy $(2\log s/\sqrt{3\pi})\sqrt N+\tfrac12\log N+O(1)$, whereas a Haar-typical pure ground state obeys a volume law. Penalizing the entire orthogonal complement of the pair state $e$ gives a unique ground state. In this family a single unitary rotates $e$ on every arc and conjugates all bond projectors simultaneously. At fixed area deformation $t>1$, the entropy across cut $k$ is $\min(k,N-k)S(e)+O_{s,t}(1)$, where $S(e)$ is the pair entanglement. The spectrum stays fixed as the optimal matrix product bond dimension at fixed global fidelity varies from bounded to exponential in $N$.

<a name="sec-1"></a>

## 1. Introduction

In a Motzkin spin chain, an up-step and its matching down-step can be far apart even though the Hamiltonian acts only on neighboring sites. If the two steps carry an entangled color state, a cut between them separates the two ends of the pair. A local interaction can create such a pair by coupling two flat steps to a single normalized superposition of colors. How much of the entanglement in the ground state can one then infer from the spectrum of the chain?

The first difficulty arises already on two sites. With $s$ colors, let $e$ be the equal superposition of the $s$ peaks with matching colors. A projector onto the difference between $00$ and $e$ fixes the amplitude along $e$. Even after one excludes mismatched peaks, the $s-1$ orthogonal directions among the same-color peaks have zero energy. For $s\ge2$ these directions generate exponentially many ground states on a long chain. In particular, the two lowest eigenvalues counted with multiplicity coincide. The gap of interest is the first positive energy above the entire ground space.

To estimate this gap, we first match the steps of each uncolored word and choose a joint color basis on the two ends of every arc. The matching is defined on the full Hilbert space, including words with unmatched steps. In this basis the Hamiltonian splits into graph Laplacians with diagonal penalties. The graphs consist of nonnegative paths with prescribed final heights, and the final height can grow with the length $N$ of the chain. A random shortening of a balanced path preserves the uniform measure at each length. It allows us to simulate a valley flip using the moves of the Hamiltonian and to bound the cost uniformly in the final height. For fixed penalty strengths we obtain $cN^{-15/2}\le\Delta_N\le C/(N^3\log N)$.

The same decomposition identifies the ground states by the sequence of letters that cannot be removed by pair annihilation. The vacuum projects onto the component with empty sequence. Its path shapes are uniform, and its mean number of arcs crossing the midpoint is $2\sqrt{N/(3\pi)}+O(1)$. Each such arc contributes $\log s$ to the entropy. The count of the other components gives a different scale for the entropy of a Haar-distributed pure ground state. Its half-chain entropy has the same extensive leading term as the maximum over the ground space. Unmatched steps in these components also determine the response to a field coupled to the step imbalance.

Penalizing every peak direction orthogonal to $e$ leaves a unique ground state. This removes the freedom to choose a vector within a degenerate eigenspace. We can now vary the Hamiltonian by rotating $e$ itself. Acting on each matched arc with the same color rotation gives a single unitary that conjugates all the bond projectors, including those of an area-deformed chain. The sites and their tensor factors remain fixed. The spectra agree for arbitrary common real bond coefficients. For rotations confined to the same-color subspace and equal to the identity on its complement, the equivalence between same-color pair states holds separately in every joint sector of the color charges.

For the uniform projector chain the deformation parameter $t$ fixes the distribution of paths, while the entropy $S(e)$ of one end of a pair determines the color contribution per crossing. At $t=1$ the cut height at the midpoint is of order $\sqrt N$. At fixed $t>1$ the height at any cut stays within a bounded mean distance of its largest possible value. This gives $S_k=\min(k,N-k)S(e)+O_{s,t}(1)$ at the cut after site $k$. A common truncation of the Schmidt expansion at the middle cut controls the ranks at all other cuts, so the change in entanglement also determines the cost of approximating the entire state at fixed fidelity.

<a name="sec-2"></a>

## 2. The gap above the full ground space

We allow independent penalties on mismatched peaks and on the same-color directions orthogonal to the created pair. Varying these penalties changes the kernel. A single estimate on the path graphs will control the positive spectrum in all cases.

### 2.1 The pair projector and the spectral gap

Consider an open chain of $N$ sites with local basis $0,u^a,d^a$, where $1\le a\le s$. The letters denote a flat step, an up-step of color $a$, and a down-step of color $a$, respectively. We write $[v]=|v\rangle\langle v|$ without assuming that $v$ is normalized. For an adjacent up–down pair, called a peak, define
$$
 e=s^{-1/2}\sum_a |u^a d^a\rangle,\quad
 P_{\rm diag}=\sum_a[u^a d^a],\quad P_{ud}=\sum_{a,b}[u^a d^b].
$$
The local operator on each bond is
$$
\begin{split}
 h={}&\frac12\sum_a\bigl([0u^a-u^a0]+[0d^a-d^a0]\bigr)
       +\frac12[00-e]+W,\\
 W={}&\eta(P_{ud}-P_{\rm diag})+\gamma(P_{\rm diag}-[e]).
\end{split} \tag{2.1}
$$
Here $\eta,\gamma\ge0$. The full Hamiltonian is $H=\sum_{i=1}^{N-1}h_{i,i+1}+P_{d,1}+P_{u,N}$. The boundary terms are the projectors onto a down-step at the first site and an up-step at the last site, summed over colors. Thus $\eta$ penalizes mismatched peaks, and $\gamma$ penalizes the same-color peak directions orthogonal to $e$. Keeping the other terms in [Movassagh and Shor, Eqs. (2)–(3)](https://arxiv.org/pdf/1408.1657v3#page=5) and making only the replacement in [Section IV, item 2 of the supplementary material](https://arxiv.org/pdf/1408.1657v3#page=41) gives $(\eta,\gamma)=(1,0)$. Retaining only the exchange, pair-creation, and boundary terms gives $(0,0)$.

**Theorem 2.1.** Let $\Delta_N$ be the minimum energy of $H$ on the orthogonal complement of its entire kernel. Write $w_*=\min(\{1\}\cup\{\eta,\gamma\}\setminus\{0\})$ for the minimum of 1 and all strictly positive penalty strengths. There exist absolute constants $c,C>0$ such that, for all sufficiently large $N$,
$$
 \boxed{\quad c\min\{N^{-15/2},w_*\}\le\Delta_N
           \le\frac{C}{N^3\log N}.\quad} \tag{2.2}
$$
The constants do not depend on the number of colors. For $(\eta,\gamma)=(1,0)$ and $s\ge2$, the zero-energy multiplicity grows exponentially with $N$. Taking $\eta,\gamma>0$ instead gives a unique ground state. The same estimate (2.2) applies in both cases.

More generally, $e$ may be any unit vector in the $u\otimes d$ color space, and $W$ any positive semidefinite operator on that space satisfying $We=0$. Equation (2.2) still holds if $w_*$ is replaced by the minimum of 1 and all positive eigenvalues of $W$. For $N\ge2$, the ground state is unique if and only if $\ker(W|_{ud})=\mathbb C e$.

For $(\eta,\gamma)=(1,0)$ and $s>1$, the matrix element between two distinct same-color peaks is $H_{xy}=1/(2s)>0$. Consequently $I-\beta H$ has negative entries for every $\beta>0$. To obtain a stochastic comparison, we use a basis determined by the matching of the entire word. The key estimate then concerns a move missing from the resulting graph, the replacement of a valley by two flat steps.

### 2.2 The arc basis and the path graphs

Erasing the colors from a basis word gives its shape. At this stage we allow any shape, including paths that go below zero. Read the word from left to right, pushing each $u$ onto a stack and matching each $d$ to the top of the stack, which is then popped. A $d$ read when the stack is empty and any $u$ left on the stack at the end are unmatched. The letter $0$ takes no part in the matching. Call the line joining two matched endpoints an arc. Distinct arcs have disjoint sets of endpoints.

For a fixed shape, choose an orthonormal eigenbasis of $W$ on the two endpoints of each arc, with $e$ as its first vector. These endpoints may be far apart, so the construction depends on the full shape and need not factor into single-site changes of basis. Use the original color basis separately for each unmatched letter. Together, these vectors over all shapes form an orthonormal basis of the full space. Call arcs carrying $e$ ordinary arcs and all other arcs marked arcs. A mark may have zero penalty.

* Exchanging a letter with $0$ preserves the order of the nonzero letters. All color factors on corresponding endpoints are transported unchanged, so the exchange term is exactly $\frac12[x-y]$ on an edge between shapes, with no color multiplicity.
* An adjacent $ud$ pair is always matched. Inserting or deleting it leaves all other matches intact. Thus $\frac12[00-e]$ connects only $00$ and an ordinary peak, again with edge term $\frac12[x-y]$. It vanishes on marked peaks.
* The operator $W$ acts only when the endpoints of a marked arc form an adjacent peak, assigning the eigenvalue of that mark as a penalty. The boundary penalties are also diagonal.

Retain all unmatched letters, the endpoints of every marked arc, and the endpoints of every ordinary arc enclosing a marked arc, together with their order and labels. Call the resulting short word the skeleton $R=r_1\cdots r_D$. Only the relative order is fixed. The site positions can still change. An outer arc enclosing a mark cannot contract to an adjacent pair, so the edges above preserve the skeleton. Every remaining arc lies entirely within one of the gaps. Thus the basis vectors with a given skeleton are exactly those with the following unique representation.
$$
 X_0 r_1 X_1\cdots r_D X_D,\qquad X_i\in\mathcal M_{m_i},\qquad
 \sum_{i=0}^D m_i=N-D, \tag{2.3}
$$
where $\mathcal M_m$ is the set of uncolored Motzkin words of length $m$, namely paths starting at zero, staying nonnegative, and returning to zero with steps in $\{-1,0,1\}$. All their arcs carry $e$. Any such filling preserves the original matching.

Replace each $r_i$ by $u$. Exactly these $D$ letters are now unmatched. This gives a bijection onto the set $\Omega_{N,D}$ of all nonnegative paths of length $N$ from 0 to $D$. To invert the map, locate the unmatched up-steps and restore the skeleton in order. The graph edges are exactly
$$
 0u\leftrightarrow u0,\qquad 0d\leftrightarrow d0,\qquad
 00\leftrightarrow ud. \tag{2.4}
$$
In particular, we must check the reverse direction. An adjacent $ud$ in the auxiliary word is always matched, so neither letter belongs to the skeleton. To exchange $0$ with an unmatched $u$, simply exchange $0$ with the corresponding skeleton letter in the original word.

Besides the graph Laplacian, each block contains only diagonal terms of the form $w\,\mathbf1_{\{m_i=0\}}$. If the first skeleton letter is an unmatched $d$, we penalize $m_0=0$. If the last is an unmatched $u$, we penalize $m_D=0$. A marked arc whose endpoints are consecutive in the skeleton penalizes the corresponding empty gap by its eigenvalue. No other arc can form a penalized adjacent peak. There are no penalties when $D=0$.

The graph (2.4) is connected. Move the flat steps out from between the endpoints of innermost arcs in each block, convert the resulting peaks to $00$, and iterate until only up-steps and flat steps remain. Then move all flat steps to the same end. Each unpenalized block contributes one equal-amplitude zero mode, and each block with a positive penalty has no zero mode. If $W$ is positive definite on $e^\perp$, then any skeleton containing marks has an innermost mark with a positive penalty. For a nonempty skeleton with no marks, the unmatched string is $d^p u^q$, so there is a boundary penalty. Conversely, if a mark has zero penalty, a skeleton consisting of one such marked arc gives another unpenalized block. We give the [count of unpenalized skeletons](#sec-3) after proving the gap estimate.

### 2.3 Uniform shortening of Motzkin words

A valley flip must be routed along the edges in (2.4). This will require moving an up-step past a balanced word without concentrating too many routes on the same edge. We first construct a shortening rule that keeps the word uniform at every intermediate length. Write $M_m=|\mathcal M_m|$. The only growth estimate we need is
$$
 M_m\asymp 3^m(m+1)^{-3/2}. \tag{2.5}
$$
For example, decomposing a word according to an initial flat step or the up–down pair giving the first return to zero yields the generating function $M(z)=1+zM(z)+z^2M(z)^2=(1-z-\sqrt{(1-3z)(1+z)})/(2z^2)$.
The binomial expansion and Stirling's formula give (2.5). Alternatively, choose an even number of positions among the $m$ sites for the nonzero steps, multiply by the corresponding Catalan number, and sum.

**Lemma 2.2.** For $n\ge1$, there is a randomized map taking the uniform law on $\mathcal M_n$ to the uniform law on $\mathcal M_{n-1}$. Each application either deletes one $0$ or contracts one adjacent $ud$ to a single $0$.

Existence also follows from [Fleurat's Theorem 1 on random tree growth](https://arxiv.org/pdf/2411.03065v3#page=7). See [Section 4 of the discussion of the literature and model](../../supplementary/Entangled-pair-chains/文献与模型.md) for the encoding. We give a one-site recursion similar to the [Dyck word growth lemma of Bravyi et al.](https://arxiv.org/pdf/1203.5801#page=8). Both even and odd lengths occur, and the output count must include the flat step left by a contracted peak.

**Proof.** We first show that $r_n=M_n/M_{n-1}$ is nondecreasing. The generating function gives $(n+2)M_n=(2n+1)M_{n-1}+3(n-1)M_{n-2}$ for $n\ge2$. Set $b_n=3n/(n+3/2)$. Then
$$
 b_n\le r_n\le b_{n+1}\qquad(n\ge2).
$$
The base case $r_2=2$ is immediate. The right-hand side of the recurrence, $f_n(r)=(2n+1+3(n-1)/r)/(n+2)$, is decreasing. Substituting the two endpoints of the preceding interval gives $f_n(b_{n-1})=(3n+3/2)/(n+2)\le b_{n+1}$ and $f_n(b_n)=(3n+3/2-3/(2n))/(n+2)\ge b_n$. The latter inequality is equivalent to $n\ge3$. Together with $r_1=1$, this proves monotonicity.

For $n=1$, delete the unique $0$. Suppose the rules have been constructed for smaller lengths. For $0B$, shorten $B$. For $uAdB$, set $i=|A|$ and shorten $A$ with probability $p_i$ or $B$ with probability $1-p_i$. When $i=0$, shortening $A$ means replacing $ud$ by $0$. We must have $p_{n-2}$ equal to 1.

For the probabilities arriving at each output word from all input words to sum to $r_n$, the outputs $0B'$ and $uA'dB'$ with $|A'|=i$ require, respectively,
$$
 p_0=r_n-r_{n-1},\qquad
 p_{i+1}r_{i+1}+(1-p_i)r_{n-2-i}=r_n,\quad 0\le i\le n-3. \tag{2.6}
$$
First treat (2.6) as a recursion over the reals. By monotonicity, forward iteration gives $p_i\ge0$. Adding the column sums gives $r_n M_{n-1}=M_n$. Summing by input rows instead, every row sums to 1 except the $M_{n-2}$ rows with $B$ empty, each of which has weight only $p_{n-2}$. Hence $p_{n-2}=1$. Iterating backward from this endpoint and using $r_n\ge r_{i+1}$ gives $1-p_i\ge0$. This includes the case $n=2$ and proves the lemma.

### 2.4 Transport of an up-step across a balanced path

We shorten one word and grow another on opposite sides of the up-step. Write $\mathcal E_{L,D}(f)=\sum_{\{x,y\}}|f(x)-f(y)|^2$, counting each undirected edge of (2.4) once without dividing by the number of vertices. All constants $C$ below may be taken to be absolute.

**Lemma 2.3.** For every $f:\Omega_{\ell+1,1}\to\mathbb C$,
$$
 \sum_{X\in\mathcal M_\ell}|f(Xu)-f(uX)|^2
 \le C(\ell+1)^{7/2}\mathcal E_{\ell+1,1}(f). \tag{2.7}
$$

**Proof.** Take two independent shortening chains $P_\ell,\ldots,P_0$ and $Q_\ell,\ldots,Q_0$, each starting from a uniform word, and record the operation and position chosen at each step. Use the second chain in reverse. For $k=\ell,\ldots,1$ in turn, connect
$$
 P_k\,u\,Q_{\ell-k}\longrightarrow P_{k-1}\,u\,Q_{\ell-k+1}.
$$
If the operation on the left deletes a $0$, move it to the right. If it contracts a peak, first apply $ud\to00$, retain the left $0$, and move the other one to the right. Use (2.4) to carry the moving $0$ past the central $u$ to the insertion position required by the reverse operation on the right. To pass another $0$, simply change which position is being tracked, without traversing an edge. If the reverse operation on the right expands a $0$ into a peak, insert the moving letter after that $0$ and then apply $00\to ud$. All visited vertices lie in $\Omega_{\ell+1,1}$. The total number of steps is at most $C(\ell+1)^2$.

Consider any edge used. For an exchange edge, delete the $0$ being exchanged. For a pair-creation or annihilation edge, delete one of the two $0$'s at the $00$ end. Either operation uniquely recovers
$$
 P_{k-1}\,u\,Q_{\ell-k}.
$$
The segment to the left of the unique unmatched $u$ has length $k-1$, determining $k$. Within each stage the moving $0$ travels in one direction, so each edge is used at most a constant number of times. By Lemma 2.2 and independence of the two chains, the expected number of uses of this edge is at most $C/(M_{k-1}M_{\ell-k})$. By (2.5),
$$
 \frac{M_\ell}{M_{k-1}M_{\ell-k}}\le C(\ell+1)^{3/2}.
$$
Apply Cauchy–Schwarz along the random path, take expectations, and multiply by $M_\ell$. This gives the independent-endpoint version of (2.7), with the left-hand side replaced by $M_\ell\,\mathbb E|f(Xu)-f(uY)|^2$ for independent uniform $X,Y$. Set $a(X)=f(Xu),\, b(X)=f(uX)$. The mean squared difference for the same $X$ is at most $2\operatorname{Var}a+2\operatorname{Var}b+|\mathbb Ea-\mathbb Eb|^2$, hence at most twice the value for independent endpoints. For $\ell=0$, the left-hand side vanishes. This proves the lemma.

### 2.5 Comparison with single-height dynamics

[Section 4.7 of Freifeld's doctoral dissertation](https://era.ed.ac.uk/server/api/core/bitstreams/ffb07c14-0c70-4ba4-acd6-befbb1490624/content#page=95) proves rapid mixing for a chain on balanced paths that allows valley flips and identifies the congestion problem in simulating these flips by the original moves. We use different update probabilities at the wall, allow arbitrary final height, and complete the comparison with the original graph in Lemma 2.5. On $\Omega_{N,D}$ write $h_0=0,h_N=D$. Each interior site updates at rate 1 by resampling $h_j$ uniformly from the admissible integers. If the neighboring heights are $x,y$, the admissible interval is
$$
 [\max(0,x-1,y-1),\ \min(x+1,y+1)].
$$
The uniform path measure $\pi$ is reversible. Write $L$ for the continuous-time generator.

**Lemma 2.4.** If there is more than one state, the spectral gap of $-L$ is at least $1-\cos(\pi/N)$.

**Proof.** Both endpoints of the interval are nondecreasing in the neighboring heights. Using common clocks and quantiles therefore preserves the pointwise order of two paths. The updated mean is $(x+y)/2+\mathbf1_{\{x=y=0\}}/2$. If $d_j$ denotes the height difference between the upper and lower paths, the indicator correction contributes a nonpositive amount to the expected difference after the update. Since $d_0=d_N=0$,
$$
 \frac{d}{dt}\mathbb E\sum_j d_j\sin\frac{\pi j}{N}
 \le -\left(1-\cos\frac{\pi}{N}\right)
       \mathbb E\sum_j d_j\sin\frac{\pi j}{N}.
$$
The maximal path $h_j=\min(j,D+N-j)$ and the minimal path $h_j=\max(0,D-N+j)$ bound every initial condition. Until these paths coalesce, their weighted distance is at least $\sin(\pi/N)$. Thus the difference between the laws from any two initial conditions decays exponentially at the indicated rate, with a prefactor that may depend on $N$. Apply this conclusion to any nonconstant eigenfunction at two initial states where its values differ. This gives the claimed gap and rules out nonconstant zero modes. The lemma follows.

**Lemma 2.5.** For every $0\le D\le N$,
$$
 |\Omega_{N,D}|\langle f,-Lf\rangle_\pi
       \le C N^{11/2}\mathcal E_{N,D}(f). \tag{2.8}
$$

**Proof.** A single-height update replaces two adjacent steps while preserving their sum. When the two neighboring heights differ by 2, there is no move. A difference of 1 permits only a flat-step exchange. For equal heights, the update chooses among the admissible members of $ud,00,du$. Each transition has rate at most 1. Routing $du\leftrightarrow ud$ through $00$ leaves only the additional edges $du\leftrightarrow00$ to control. For each such valley, let $du$ occupy positions $j,j+1$, and let the up-step matching the down-step be at $i<j$. Nonnegativity of the path ensures that this $i$ exists. The segment has the form $uXdu$, where $X\in\mathcal M_{j-i-1}$. Keeping the prefix and suffix fixed, decompose the difference along
$$
 uXdu\longrightarrow Xudu\longrightarrow X00u
       \longrightarrow X0u0\longrightarrow Xu00
       \longrightarrow uX00. \tag{2.9}
$$
The first and last arrows each use (2.7), while the middle three arrows are actual edges. For fixed $i,j$ and fixed letters outside the segment, sum over all $X$ together. In both applications of (2.7), every nonnegative relative path on $[i,j-1]$ with final height 1 is admissible because the starting baseline is nonnegative and the net rise over the interval is unchanged. Each middle arrow is injective in $X$, so each edge of the three-step detour is counted only a bounded number of times.

For fixed $i,j$ and a fixed arrow, the letters outside the segment can be read off from the full edge, so summing over prefixes and suffixes introduces no additional multiplicity. Bound the square of the sum of the five differences by a constant times the sum of their squares. Finally, sum over at most $N^2$ choices of $i,j$. The total cost is at most $CN^{7/2+2}$. This proves (2.8) and the lemma.

### 2.6 Positive energies in all blocks

The comparison controls fluctuations inside each block, while a positive diagonal penalty must also control the constant component. For the fluctuations, Lemmas 2.4 and 2.5 give
$$
 \operatorname{Var}_\pi f\le
 C N^{15/2}\frac{\mathcal E_{N,D}(f)}{2|\Omega_{N,D}|}. \tag{2.10}
$$
For a singleton block, the left-hand side is zero and (2.10) still holds. The fraction on the right is exactly the quadratic form of the block Hamiltonian without penalties, in the uniform probability inner product. For an unpenalized block, this already controls every vector orthogonal to the zero mode of the block.

A block with a positive penalty has $D\ge1$. Choose any penalized empty-gap event $A=\{m_i=0\}$ and another index $j\ne i$. Fix the words in all other gaps and set $l=m_i+m_j$. By (2.5),
$$
 \pi(A\mid \text{words in the other gaps})=\frac{M_l}{\sum_{a=0}^l M_a M_{l-a}}\ge c_0>0.
$$
Equivalently, the denominator is exactly $M_{l+2}-M_{l+1}$. Write $\bar f=\mathbb E_\pi f$. Then
$$
 c_0|\bar f|^2\le2\mathbb E_\pi\mathbf1_A|f|^2+2\operatorname{Var}_\pi f.
$$
Combining this inequality with (2.10) gives the lower bound $c\min\{w_*,N^{-15/2}\}$ for arbitrary $f$. Taking the orthogonal direct sum over all blocks gives the left-hand side of (2.2).

For the upper bound, take the block whose skeleton consists of a single unmatched $d$. It has no zero mode. Its graph and boundary penalty are exactly those of the single unmatched down-step block of the ordinary single-color Motzkin chain, and all $W$ terms vanish. Applying the [one-defect trial state in Sec. 7.4](../01-Path-chain-spectra/paper.md#sec-7) with $s=1,t=1$ gives the upper bound in (2.2). The [inverse-cubic estimate](../01-Path-chain-spectra/paper.md#sec-6) gives the weaker bound $CN^{-3}$ by a shorter argument. This proves the theorem.

The variational upper bound uses a sector with one unmatched step. [Integer inertia counts for 28 short-chain matrices](../../supplementary/Entangled-pair-chains/checks/README.md) place the lowest excitation in this sector or its reflection in the cases tested. The bounds above leave both the ordering of sectors at general $N$ and the exact dynamical exponent undetermined.

<a name="sec-3"></a>

## 3. Ground-state degeneracy and entanglement

The spectral estimate treats every unpenalized block on the same footing. Entanglement distinguishes these blocks. In particular, the vacuum lies in a single block, so projecting it onto the kernel samples only one of the possible zero modes.

We now set $\gamma=0$ and take $\eta=1$ or $0$, retaining both boundary projectors unless stated otherwise. Denote this Hamiltonian by $H_N$. All logarithms are natural.

To distinguish the normalized pair from the direction penalized by the projector, write $|\Phi\rangle=e$ and denote the penalized direction by $|\phi\rangle$. Explicitly,
$$
 |\phi\rangle=\frac{|00\rangle-|\Phi\rangle}{\sqrt2},
 \qquad
 |\Phi\rangle=\frac1{\sqrt s}\sum_{a=1}^s |u^a d^a\rangle .
$$
Each exchange and boundary projector still has coefficient one. The two choices of $\eta$ differ only in the penalty for adjacent mismatched peaks $u^a d^b$ with $a\ne b$. Let $r$ be the dimension of the unpenalized peak subspace orthogonal to $\Phi$, and put $\lambda=s+\sqrt r$. The counting argument below gives the following growth constants.

| Version | $r$ | Growth constant $\lambda$ for the dimension of the kernel | $\lambda$ for two colors |
| --- | ---: | ---: | ---: |
| Mismatched peaks penalized | $s-1$ | $s+\sqrt{s-1}$ | $3$ |
| Mismatched peaks unpenalized | $s^2-1$ | $s+\sqrt{s^2-1}$ | $2+\sqrt3$ |

The distinction between the two choices matters for the proposals that motivate the model. In their [proposal with two types of parentheses, pp. 3–4](https://arxiv.org/pdf/1203.5801#page=3), Bravyi et al. described flat-step exchanges and the creation of a normalized entangled pair from $00$. They anticipated square-root growth of the half-chain entropy and an inverse-polynomial lower bound on the gap. In [Section IV, item 2 of the supplementary material, p. 41](https://arxiv.org/pdf/1408.1657v3#page=41), Movassagh and Shor specified a single $\phi$ and posed the gap question. Neither prescription excludes all the orthogonal color directions. With either value of $\eta$ above, $E_1=E_2=0$ for $s\ge2$ and $N\ge2$ when eigenvalues are counted with multiplicity. To identify the state exhibiting the proposed entropy law, we must therefore resolve the kernel.

### 3.1 Admissible skeletons

In the arc basis, choose the first vector to be $\Phi$, followed by an orthonormal basis of the $s-1$ orthogonal same-color directions and the mismatched-color basis vectors. These diagonalize the peak penalty for both choices of $\eta$. Each unmatched step still carries its own color label.

The edge terms equate the amplitudes at the ends of each flat-step exchange and at $00$ and a peak in state $\Phi$. A single penalized word therefore forces all zero-energy amplitudes on its connected component to vanish. On an unpenalized component the normalized constant vector is a zero mode.

For counting purposes, the skeleton has a useful description by deletion. Erase the flat steps and repeatedly delete innermost arcs labeled $\Phi$. An arc disappears precisely when it and every arc inside it carry $\Phi$, so the result is independent of the order of deletion. This leaves the marked arcs, all arcs enclosing them, and the unmatched letters. The connected components at length $N$ are thus indexed by skeletons of length $k\le N$, since any shorter skeleton can be padded with flat steps.

Two conditions determine whether a nonempty skeleton contributes a zero mode.

1. The first letter must be $u$ and the last $d$. If either condition fails, moving flat steps aside triggers a boundary penalty. When both hold, newly inserted removable arcs can expose only $u$ at the far left and $d$ at the far right, so the boundary penalties always vanish.
2. The color of every adjacent $ud$ in the skeleton must be one of the $r$ allowed orthogonal directions. Every arc other than an adjacent peak encloses at least one peak that cannot be eliminated. Its endpoints can never become adjacent, so any of the $s^2$ color directions is allowed on such an arc. Each unmatched letter has $s$ choices.

The empty skeleton always contributes one zero mode. The boundary penalties cannot exclude every unmatched letter. For example, if the last pair of $uud$ carries an allowed orthogonal direction, the initial $u$ can never reach the right end. Even when mismatched peaks are penalized, protected outer arcs can have mismatched colors.

### 3.2 Exact degeneracy

Let $g_k$ count admissible skeletons of length $k$, and write $D_N=\dim\ker H_N=\sum_{k=0}^N g_k$. Clearly $g_0=1,\ g_1=0$. A shape of length $k\ge2$ starting with $u$ and ending with $d$ that has $j$ peaks changes direction $2j-1$ times and has color multiplicity $r^j s^{k-2j}$. Choosing the positions of these changes among the $k-1$ gaps gives
$$
 \begin{aligned}
 g_k
 &=\sum_{j\ge1}\binom{k-1}{2j-1}r^j s^{k-2j}\\
 &=\frac{\sqrt r}{2}\left[\lambda^{k-1}-\mu^{k-1}\right],
 \qquad \mu=s-\sqrt r .
 \end{aligned}
$$
The sum is restricted to $2j\le k$. Hence
$$
 \boxed{\displaystyle
 \sum_{N\ge0} D_N z^N
 =\frac{(1-sz)^2}{(1-z)\big[(1-sz)^2-rz^2\big]}}
 \qquad
 D_N\sim\frac{\sqrt r}{2(\lambda-1)}\,\lambda^N
 \quad(s\ge2).
$$
For example, with two colors and a penalty for mismatched peaks, $D_N=(3^N+3-2N)/4$. For one color, $r=0$ and the generating function reduces to $1/(1-z)$, so the ground state is unique at every length.

The rank of a reduced state on $m$ sites can be bounded using the dimension $B_m$ of the kernel at length $m$ with both boundary penalties removed. The first and last letters are then unrestricted. Assign weight $s$ to every letter and multiply by an additional $r/s^2$ at each transition from $u$ to $d$. This gives the correct color multiplicity. The number of skeletons of length $k\ge1$ is therefore
$$
 (s,s)
 \begin{pmatrix}s&r/s\\s&s\end{pmatrix}^{k-1}
 \binom{1}{1}.
$$
Including the empty skeleton and summing through length $m$ gives
$$
 \sum_{m\ge0} B_m z^m =
 \frac{1}{(1-z)\big[(1-sz)^2-rz^2\big]} .
$$
In particular, $B_m=O(\lambda^m)$ for fixed $s\ge2$. The boundary penalties change the constant prefactor in the degeneracy but preserve the zero-temperature entropy per site $\lim N^{-1}\log D_N=\log\lambda$.

### 3.3 The projection of the vacuum and the cut height

Let $P_N$ be the projector onto the kernel. The vacuum occurs only in the component with the empty skeleton. Every uncolored Motzkin path $w$ occurs once in this component, with color state $\Phi$ on each arc. If the number of paths is $M_N$, then
$$
 |\Omega_N\rangle=\frac{P_N|0^N\rangle}{\|P_N|0^N\rangle\|}
 =\frac1{\sqrt{M_N}}\sum_w |w;\Phi\text{ on every arc}\rangle .
$$
A specific colored word with $j$ arcs and matching colors on every arc has amplitude $s^{-j/2}/\sqrt{M_N}$. Thus a measurement of the path shape gives a uniform distribution, while the weights of individual colored words depend on the number of arcs. The uniform measure on shapes fixes the coefficient of the square-root term in the entropy.

Adding projectors onto the $r$ allowed orthogonal directions on each bond, with arbitrary positive coefficients, removes every nonempty admissible skeleton because each contains an adjacent peak. The state $\Omega_N$ survives as the unique ground state. A separate projector along $|00\rangle-|u^a d^a\rangle$ for each color would impose a different constraint. It would equate the amplitude of each same-color peak to that of $00$, whereas the ratio in $\Omega_N$ is $s^{-1/2}$.

Cut after site $m=\lfloor N/2\rfloor$ and set $n=N-m$. Let $A_{\ell,h}$ be the number of uncolored walks of length $\ell$ starting at zero, staying nonnegative, and ending at $h$. The distribution of the height at the cut and the nonzero spectrum of the reduced density matrix are, respectively,
$$
 p_h=\frac{A_{m,h}A_{n,h}}{M_N},
 \qquad
 \frac{p_h}{s^h}\quad\text{each repeated }s^h\text{ times}.
$$
Indeed, once the height $h$ and the color sequence of the $h$ arcs crossing the cut are fixed, the sums over the two halves are independent. The unmatched letters on either half determine the height and color sequence, so the resulting vectors are orthogonal on each side separately. Each arc crossing the cut contributes $\log s$ to the entropy. Hence
$$
 S(\Omega_N)=H(p)+\mathbb E[h]\log s
 =\boxed{\displaystyle
 \frac{2\log s}{\sqrt{3\pi}}\sqrt N+\frac12\log N
 +\gamma-\frac12+\frac12\log\frac{\pi}{3}-\log s+o(1)} .
$$
Here $H(p)=-\sum_h p_h\log p_h$, and in this entropy formula $\gamma$ denotes Euler's constant. The same symbol used for a penalty in the Hamiltonian is set to zero in the present model. For one color, only logarithmic growth remains.

#### Derivation of the height asymptotics

Write $T_\ell(j)=[z^j](1+z+z^{-1})^\ell$. Reflecting paths at their first crossing of the lower boundary and then differentiating the Laurent polynomial gives the successive identities
$$
 A_{\ell,h}=T_\ell(h)-T_\ell(h+2)
 =\frac{h+1}{\ell+1}T_{\ell+1}(h+1).
$$
Set $b_\ell(j)=3^{-\ell}T_\ell(j)$ and $k=h+1$. Then $p_{k-1}$ is proportional to $k^2 b_{m+1}(k)b_{n+1}(k)$. To control the mean and the entropy, it suffices to use the two uniform estimates
$$
 b_\ell(k)=\sqrt{\frac{3}{4\pi\ell}}e^{-3k^2/(4\ell)}
   +O(\ell^{-3/2}),
 \qquad
 b_\ell(k)\le C\ell^{-1/2}e^{-ck^2/\ell}.
$$
The first estimate follows from Fourier inversion. Near zero, the logarithm of the characteristic function $(1+2\cos t)/3$ is $-t^2/3+O(t^4)$. The integral error is bounded by $C\ell\int t^4 e^{-c\ell t^2}\,dt$, and the contribution away from zero is exponentially small. For the second estimate, express the walk law as the convolution of two segments of nearly equal length. The absolute displacement of at least one segment is at least $|k|/2$. Apply the Gaussian tail bound for bounded independent increments to that segment and the maximal point probability from the first estimate to the other.

Replace the two factors $b$ by their Gaussian approximations one at a time, retaining a Gaussian upper bound on the other factor at each step. Thus, for $x=k/\sqrt N$,
$$
 b_{m+1}(k)b_{n+1}(k)
 =\frac{3}{2\pi N}e^{-3x^2}+O(N^{-2}e^{-c'x^2}).
$$
Normalize using the trapezoidal rule with mesh $N^{-1/2}$. Both $x^2e^{-3x^2}$ and $x^3e^{-3x^2}$ vanish at the endpoints and have absolutely integrable second derivatives, so the quadrature error is $O(N^{-1})$. Therefore
$$
 p_{k-1}=N^{-1/2}f(x)+O(N^{-3/2}x^2e^{-c''x^2}),
 \qquad
 f(x)=\frac{4\cdot3^{3/2}}{\sqrt\pi}x^2e^{-3x^2},\quad x\ge0 .
$$
This yields $\mathbb E[h]=2\sqrt{N/(3\pi)}-1+O(N^{-1/2})$. For the entropy, substitute $\sqrt N p_{k-1}$ into $-y\log y$ and form a Riemann sum. The Gaussian tail bound and the inequality $|y\log y|\le C\sqrt y$ for bounded $y$ give uniform control of the tails. Hence $H(p)-\tfrac12\log N\to-\int f\log f$. Under the density $f$, the variable $3x^2$ follows a gamma distribution with shape parameter $3/2$ and unit rate, so the integral equals $\gamma-\tfrac12+\tfrac12\log(\pi/3)$.

### 3.4 Extremal and typical entanglement

We return to the full kernel with $\gamma=0$ and fix $s\ge2$. A single marked peak can prevent the annihilation of every arc enclosing it. This permits very different entropies even among fully matched words. Set $\omega=e^{2\pi i/s}$. The state
$$
 |\chi\rangle=s^{-1/2}\sum_{a=1}^s\omega^a|u^a d^a\rangle
$$
is allowed in both versions and is orthogonal to $\Phi$. On an even chain, $|\chi\rangle^{\otimes N/2}$ has zero energy for every term. Any cut severs at most one dimer, so its entropy is at most $\log s$. The shape $u^{N/2}d^{N/2}$ has just one adjacent peak at the center. Put $\chi$ on this peak and $\Phi$ on the other nested arcs. Again every term has zero energy, and the half-chain entropy is exactly $(N/2)\log s$. In both examples every arc has matching colors at its endpoints.

We can also determine the leading term of the maximum half-chain entropy. Let $\mathcal F_j$ be the space spanned by admissible skeletons of length exactly $j$ with no flat steps. Its dimension is $g_j$. Each vector in it is itself a zero mode at length $j$. If $m,n\ge2$, then
$$
 \mathcal F_m\otimes\mathcal F_n\subseteq\ker H_N .
$$
Indeed, the junction is always $du$, so all local terms across the cut vanish. The counting formula gives $g_{m+1}\ge s g_m$. A product state realizes zero entropy across the cut. Alternatively, choose $g_m$ orthonormal basis vectors on each side and pair them one to one to construct a maximally entangled state with entropy $\log g_m=m\log\lambda+O(1)$. Conversely, every zero mode of the full chain is annihilated by all terms internal to the left side, so the left reduced state has rank at most $B_m$. Thus
$$
 \min_{\psi\in\ker H_N} S(\psi)=0,\qquad
 \max_{\psi\in\ker H_N} S(\psi)=m\log\lambda+O(1)
 \qquad(m=\lfloor N/2\rfloor\ge2),
$$
where the extrema are taken over normalized pure states.

**Typical pure states attain the same leading term.** Draw $\psi$ from Haar measure on the unit sphere of the complex kernel. It belongs to the tensor product of the kernels of the internal terms on the two sides, with dimensions $B_m,B_n$ on the left and right. Take a Euclidean $1/4$-net on the unit sphere of each space. Comparing volumes of disjoint small balls bounds the number of pairs of net points by $9^{2(B_m+B_n)}$. For each fixed unit product vector $v$, project it onto the kernel and apply the tail probability for the squared modulus of a single coordinate on the complex unit sphere. This gives
$$
 \Pr\{|\langle v|\psi\rangle|^2>t\}\le(1-t)^{D_N-1},
 \qquad 0<t<1 .
$$
The maximum absolute overlap with a product vector is at most twice the maximum over the nets, since the errors in approximating the left and right vectors each contribute at most $1/4$ of the global maximum. Set $t=C\lambda^{-m}$ and take a union bound over all pairs of net points. Since $D_N\asymp\lambda^N$ and $B_m+B_n=O(\lambda^n)$, choosing a sufficiently large fixed $C$ ensures that, except on an event of probability at most $\exp(-c\lambda^n)$, the largest squared Schmidt coefficient is at most $4C\lambda^{-m}$. Together with the rank bound, this gives
$$
 S(\psi)=m\log\lambda+O(1).
$$
On the same event, the largest squared Schmidt coefficient gives a lower bound on the Rényi entropy of order infinity, while the rank gives an upper bound on the entropy of order zero. All Rényi entropies of nonnegative order therefore have the same leading term simultaneously. This typicality statement depends on the specified pure-state distribution. Projecting the vacuum, sampling from a skeleton basis, and taking the uniform mixture on the kernel all give different ensembles or states.

### 3.5 Field response from unmatched letters

An allowed peak can also shield unmatched steps from the boundary penalties. This gives access to large values of the conserved step imbalance $Q=\#u-\#d$. For $s\ge2,\ N\ge2$, a string of $N-2$ letters $u$ of arbitrary colors followed by one pair in state $\chi$ gives a zero mode with $Q=N-2$. Placing $\chi$ first and following it with only $d$'s gives the opposite imbalance. The boundary penalties reduce the maximum zero-energy imbalance by just two units from full polarization. Indeed, the sector $Q=N$ has energy one, while $Q=N-1$ allows only one flat step and $N-1$ letters $u$, so the right boundary penalty and flat-step exchange terms cannot all vanish. Reflection and interchange of $u,d$ give the negative-imbalance case.

We now use $h$ for the field strength and write the Hamiltonian as $H_N-hQ$. Using $H_N\ge0$ and the two zero modes above immediately gives
$$
 -|h|N\le E_0(H_N-hQ)\le-|h|(N-2),
 \qquad \lim_{N\to\infty}\frac{E_0(H_N-hQ)}N=-|h|.
$$
Since $[H_N,Q]=0$, every ground state at nonzero field is supported only on $\operatorname{sgn}(h)Q\in\{N-2,N-1,N\}$, and the imbalance per site tends to $\operatorname{sgn}h$. The field here couples to the operator assigning $+1$ to every up-step and $-1$ to every down-step, with no additional color weights.

#### Two level crossings on finite chains

We can sharpen this result to an exact formula at every finite length. Set $a=|h|$ and let $\delta_N$ be the lowest energy in the sector $Q=N-1$. Index the basis by the distance in sites $j=0,\ldots,N-1$ of the unique flat step from the right boundary, with the remaining colors fixed in order. The corresponding matrix is
$$
 K=\tfrac12 L(P_N)+\operatorname{diag}(0,1,\ldots,1),
$$
where $P_N$ here denotes the path graph on $N$ vertices and $L(P_N)$ is its Laplacian with unit edge weights. The single-flat-step problem also appears in the [analysis of the uncolored open chain by Padmanabhan et al.](https://arxiv.org/pdf/2612.36700). For nonzero field only the three imbalance sectors identified above can minimize the energy. Including the zero-field value by continuity gives
$$
 E_0(H_N-hQ)=-aN+\min\{2a,\ a+\delta_N,\ 1\}.
$$
Set $v_j=3^{-j}$. Direct calculation shows that $(K-I/3)v$ is nonzero only at the last site, where it equals $-3^{-N}$. The Rayleigh quotient of the trial vector gives the left-hand inequality below. Next take $w_j=3^{-j}+3^{j+1-2N}$. Then $(K-I/3)w=-4\cdot 9^{-N}e_0$. Take the inner product with the strictly positive lowest eigenvector and retain only the first site in the denominator to obtain the right-hand inequality in
$$
 \frac{8}{3(9^N-1)}\le\frac13-\delta_N\le\frac{4}{9^N+3}.
$$
Thus, for a positive field, as $a$ increases the imbalance takes the successive values $N-2,N-1,N$. The two crossings occur at $\delta_N,1-\delta_N$, which approach $1/3,2/3$, respectively, with errors of order $O(9^{-N})$. These crossings change the imbalance by only finitely many units and leave the thermodynamic energy density unchanged.

### 3.6 Finite-size checks

We imposed the vanishing-amplitude, exchange-equality, and pair-projection constraints directly on the original $(2s+1)^N$ words. If the word $w$ contains $j$ nonflat steps, writing its amplitude as $s^{j/4}c_w$ turns the pair constraint into the integer relation $c_{x00y}=\sum_a c_{xu^ad^ay}$. Integer elimination on these constraints, followed by subtraction of the rank from the total number of columns, gives the table below. This calculation did not use the block decomposition based on arc matching.

| $s$ | Mismatched peaks penalized | $D_N$ with boundary penalties, starting at $N=1$ | $B_N$ without boundary penalties, starting at $N=1$ |
| ---: | --- | --- | --- |
| 1 | No mismatched peaks | 1, 1, 1, 1, 1 | 3, 6, 10, 15, 21 |
| 2 | Yes | 1, 2, 6, 19, 59 | 5, 18, 58, 179, 543 |
| 2 | No | 1, 4, 16, 61, 229 | 5, 20, 76, 285, 1065 |
| 3 | Yes | 1, 3, 15, 73 | 7, 36, 168, 757 |
| 3 | No | 1, 9, 57, 337 | 7, 42, 246, 1435 |

Both columns agree throughout with the coefficients of the corresponding generating functions. We also used the three-term recurrence for nonnegative walks to compute the half-chain entropy of the two-color state with empty skeleton. At $N=64,256,1024$, the values are $5.178058,9.441469,17.340516$, respectively. Subtracting the asymptotic expression for the vacuum projection, including the constant term, gives residuals of $0.078972,0.036719,0.017586$, respectively. These finite-length calculations check the coefficients and normalization. The estimates above establish the asymptotic results.

<a name="sec-4"></a>

## 4. Isospectral chains with unique ground states

The variety of entanglement laws in the preceding model leaves open how much of that variety depends on degeneracy. We now remove every nonempty skeleton from the kernel by choosing $W=P_{ud}-[e]$. For the maximally entangled pair at zero area bias this is the choice $(\eta,\gamma)=(1,1)$. We also allow the pair state $e$ to vary and introduce an area weight.

The arc basis previously used to diagonalize $W$ now gives a unitary relating different Hamiltonians. This unitary acts on the full spin space, so it compares all energy levels, including multiplicities, at each finite $N$. The site Hilbert spaces, their grouping into tensor factors, and the boundary terms remain fixed.

We distinguish two statements. Simultaneous conjugation of the local projectors implies isospectrality under arbitrary common real reweightings of the bonds. The unique ground state and its entanglement law below refer to the translation-invariant bulk with unit bond coefficients.

### 4.1 The area-deformed projector chain

Keep the single-site basis $0,u^a,d^a$ with $s\ge2$. Let $P_u,P_d$ be the projectors onto the up-step and down-step subspaces, so $P_{ud}=P_u\otimes P_d$. For a unit vector $e\in\operatorname{ran}P_{ud}$ and a deformation parameter $t>0$, set
$$
\begin{aligned}
 h(e,t)={}&\frac{1}{1+t^2}\sum_{a=1}^s
  \bigl([u^a0-t0u^a]+[0d^a-td^a0]\bigr)\\
 &+[00]+P_{ud}-\frac{[00+t e]}{1+t^2},\\
 H_N(e,t)={}&P_{d,1}+\sum_{i=1}^{N-1}h_{i,i+1}(e,t)+P_{u,N}.
\end{aligned}\tag{4.1}
$$
The first line is a sum of mutually orthogonal rank-one projectors. The remaining part of the bond acts on the orthogonal subspace spanned by $00$ and all peaks. It subtracts one rank-one projector from the identity on this subspace and equals
$$
 \frac{[e-t00]}{1+t^2}+P_{ud}-[e]. \tag{4.2}
$$
Thus $h(e,t)^2=h(e,t)$. If the coefficients of $e$ are real and nonnegative, all off-diagonal entries of (4.1) in the specified product basis are nonpositive.

Our two main choices are
$$
 e_{\rm p}=|u^1d^1\rangle,\qquad
 e_{\rm m}=s^{-1/2}\sum_{a=1}^s|u^a d^a\rangle .
$$
More generally, we can take $e_c=\sum_a c_a|u^a d^a\rangle$ with $\sum_a |c_a|^2=1$. Here $e_{\rm m}$ is the state denoted by $\Phi$ in the kernel calculation. As $e$ changes, only the allowed direction $00+t e$ in the subspace of two flat steps and peaks changes.

Equation (4.1) uses the [area deformation of Zhang, Ahmadain, and Klich](https://arxiv.org/pdf/1606.07795#page=6). Their original paper assigns a separate pairing term to each color. In (4.2) the amplitude of a single normalized color state relative to that of $00$ is fixed at $t$, and all other color directions incur a penalty. We return to the separate pairing terms when comparing the spectral gaps.

### 4.2 Simultaneous conjugation of the bond projectors

**Theorem 4.1.** The color space of $ud$ has dimension $s^2$. For any unitary $V$ on this space and each chain length, there is a single unitary $U_N(V)$ independent of the parameters $e,t$ such that
$$
 U_N(V)\,h_{i,i+1}(e,t)\,U_N(V)^\dagger
      =h_{i,i+1}(Ve,t) \qquad (1\le i<N). \tag{4.3}
$$
It commutes with $P_u,P_d,[0]$ at every site and hence preserves the boundary penalties and the total step imbalance $Q$. If $V$ acts by a rotation on $\operatorname{span}\{|u^a d^a\rangle\}_a$ and by the identity on its orthogonal complement, then $U_N(V)$ also commutes with the total charge of each color,
$$
 Q_a=\sum_{i=1}^N\bigl([u^a]_i-[d^a]_i\bigr)
$$
Here $Q=\sum_a Q_a$. For a same-color state $e_c$, each pair component has zero charge for every color, so the Hamiltonian conserves all $Q_a$. Any two such states can be related by a $V$ of the restricted form above. The corresponding Hamiltonians therefore have identical spectra in every joint charge sector. For unrestricted $e$ and $V$ the assertion concerns the full spectrum and the sectors of $Q$.

**Proof.** Use the orthogonal decomposition by uncolored shapes introduced for the gap estimate. Crucially, the stack matching on a shape $w$ is defined even if $w$ drops below zero or has unmatched steps. We use all of these shapes in constructing the unitary.

On the color space of a given shape, $U_N(V)$ applies $V$ once to the two endpoints of each arc and acts as the identity on unmatched steps. Arcs may be nested, but their endpoints are disjoint, so the product of these operations is unitary. Their direct sum over all shapes defines $U_N(V)$. Commutation with the single-site shape projectors follows immediately. For the special choice of $V$ in the theorem, each color pair that participates in the mixing contributes zero to every $Q_a$, so the total charges are also conserved.

Exchanging $0$ with an adjacent nonflat step preserves the order of the nonflat steps. The matching simply moves with the steps. Thus the map in the exchange term that transports colors between the two shapes intertwines the corresponding product unitaries. The diagonal part depends only on the shape. The entire exchange projector is therefore invariant.

For the pairing term, if sites $i,i+1$ carry the steps $ud$, the two steps must be matched to each other. Replacing them by $00$ leaves all other arcs and unmatched letters unchanged. Thus on the direct sum over local shapes $00$ and $ud$ with the exterior shape fixed, the global unitary is exactly
$$
 U_{\rm outside}\otimes(1_{00}\oplus V).
$$
Exterior arcs may enclose this bond, but the exterior action is the same for both shapes. Hence $[00+t e]$ maps to $[00+tVe]$, proving (4.3). ∎

**Shape observables.** Let $D$ be any diagonal operator that depends only on the shape. We may allow time-dependent bond coefficients, independent values of $t_i$ on different bonds, and additional shape potentials. Provided we make the same choices for both chains, the same unitary implements (4.3) at every time. It therefore intertwines the two time evolutions as well. For corresponding ground states or thermal states, or for evolution from the all-empty state, the two chains give identical correlation functions of any number of operators $D$ in any time ordering, identical joint probabilities for successive shape measurements, and identical responses of corresponding local energies. To see this, conjugate each time-evolution segment and each measurement operator separately and use cyclicity of the trace or invariance of the inner product. This result does not cover site-by-site measurements that resolve colors.

### 4.3 The unique ground state and its Schmidt spectrum

Only the balanced Motzkin shapes $w\in\mathcal M_N$ occur in the ground state. Write $h_j(w)$ for the height after step $j$ and set $A(w)=\sum_{j=1}^N h_j(w)$. Let $|w;e\rangle$ be the unit vector of shape $w$ with color state $e$ on every arc. For each $e,t$, the unique normalized ground state, up to an overall phase, is
$$
 |\Omega_N(e,t)\rangle=
 \frac{\sum_{w\in\mathcal M_N}t^{A(w)}|w;e\rangle}
      {\sqrt{\sum_{w\in\mathcal M_N}t^{2A(w)}}}. \tag{4.4}
$$

Each exchange or pair creation changes the area by one unit, and (4.1) fixes the amplitude on the higher-area shape to be $t$ times the other amplitude. Thus every bond annihilates (4.4), and neither boundary incurs a penalty. To prove uniqueness, Theorem 4.1 allows us to take $e=e_{\rm p}$. The ordinary peak $u^1d^1$ can then be converted to $00$ and back. Every other adjacent peak incurs a penalty, and the amplitude ratios along all exchange and conversion edges are nonzero. If a matched pair has colors other than $(1,1)$, choose an innermost such pair. Successively convert all ordinary arcs inside it to flat steps and move the flat steps out to bring its endpoints together. The corresponding coefficient of the original shape must therefore vanish. If all arcs are ordinary, they can all be removed. If unmatched letters remain, the first unmatched down-step or the last unmatched up-step can reach a boundary where it incurs a penalty. All other words reduce to the all-empty word, so one coefficient determines all their amplitudes. This also proves that the model is frustration free.

The same height decomposition that gave the entropy of the vacuum projection applies for any $t>0$. At the cut after site $k$ the shape and height probabilities are related by
$$
 p_h=\Pr\{h_k=h\},\qquad
 \Pr(w)=\frac{t^{2A(w)}}{\sum_{v\in\mathcal M_N}t^{2A(v)}}.
$$
Here $\lambda=(\lambda_a)$ denotes the distribution of squared Schmidt coefficients of $e$, in place of the growth constant used in the counting problem. The nonzero eigenvalues of the reduced density matrix on the left, counted with multiplicity, are precisely
$$
 \left\{p_h\,\lambda_{a_1}\cdots\lambda_{a_h}:
  0\le h\le\min(k,N-k),\quad a_i\in\operatorname{supp}\lambda\right\}. \tag{4.5}
$$
Indeed, at fixed height $h$, exactly $h$ arcs cross the cut, and each remaining arc lies entirely on one side. The area is additive, so the two sides can be summed over independently. Take a Schmidt decomposition on each crossing arc. On each side, read off the unmatched letters and the color basis labels at their endpoints in stack order. Distinct values of $h$ or distinct label strings give orthogonal vectors on each side. This proves (4.5) and, with natural logarithms, gives
$$
 S_k(\Omega_N(e,t))=H(p)+\mathbb E[h_k]\,S(e),\qquad
 S(e)=-\sum_a\lambda_a\log\lambda_a . \tag{4.6}
$$
Here $p$ depends only on $k,N,t$. All dependence on $e$ enters the entropy through the contribution of one crossing arc. At $t=1$ and $e=e_{\rm m}$ the state (4.4) coincides with the normalized vacuum projection computed above.

### 4.4 Area and volume laws at fixed spectrum

**Theorem 4.2.** Fix $t>1$ and put $b_k=\min(k,N-k)$. Uniformly over all lengths and cuts,
$$
 \boxed{S_k(\Omega_N(e,t))=b_k S(e)+O_{s,t}(1).} \tag{4.7}
$$
For $e_{\rm p}$, the entropy is uniformly bounded across every cut. For $e_{\rm m}$, the half-chain entropy is $\lfloor N/2\rfloor\log s+O_t(1+\log s)$. Even if we restrict the same-color coefficients $c_a$ to be nonnegative, we can vary $S(e_c)$ continuously over $[0,\log s]$. By Theorem 4.1, every energy level stays fixed throughout this variation, even in each joint charge sector.

**Proof.** Write $m=\lfloor N/2\rfloor$ and set $q=t^{-2}<1$. Take the highest path $u^m0^{N-2m}d^m$ as the reference. Define the height deficit $R_j=b_j-h_j$ and the area deficit $D=\sum_j R_j$. For step values $\sigma_i\in\{1,0,-1\}$, summing from the left and right ends separately gives
$$
 D=\sum_{i=1}^{m}(m+1-i)(1-\sigma_i)
   +\sum_{i=m+1}^{N}(i-m-1)(1+\sigma_i). \tag{4.8}
$$
The denominator in the normalized shape weight $q^D/\sum q^D$ is at least 1. Dropping the constraints on the shape yields
$$
 \mathbb E q^{-D/2}
 \le 3\prod_{j=1}^\infty(1+q^{j/2}+q^j)^2=:C_t<\infty . \tag{4.9}
$$
On the left, the deficit in each height increment is at most 2. Thus, given $R_m=r$, even assigning all the deficits to positions of least weight gives $D\ge r^2/4$. On the left half, $R_j$ is nondecreasing in $j$, and on the right half it is nondecreasing from right to left. At odd lengths, $R_{m+1}\le R_m+1$. It follows that
$$
 \Pr\{\max_j R_j\ge r+1\}\le C_t q^{r^2/8}. \tag{4.10}
$$
Hence $\mathbb E R_k=O_t(1)$ and $H(p)=H(R_k)=O_t(1)$. The latter estimate also follows directly by comparison with a geometric distribution. Substitution into (4.6) proves the theorem. ∎

**Entropies of other orders.** For each fixed $\alpha>0$ (including $\infty$), the same conclusion holds with both entropies in (4.7) replaced by the corresponding Rényi entropies. For $\alpha\ne1,\infty$, dividing $\operatorname{tr}\rho^\alpha$ by $(\sum_a\lambda_a^\alpha)^{b_k}$ gives $\sum_r\Pr(R_k=r)^\alpha(\sum_a\lambda_a^\alpha)^{-r}$. Equation (4.10) bounds this sum uniformly from above. A bounded value of $r$ with probability uniformly bounded away from zero gives a lower bound. For $\alpha=\infty$, take the largest eigenvalue directly. Order zero is exceptional. Even for a product color state, $b_k+1$ heights have positive probability, so the order-zero entropy is $\log(b_k+1)$.

### 4.5 Site permutations and matrix product approximations

#### Single-site invariants

A change in which sites lie on each side of a cut can change its entropy. To test for equivalence under such a rearrangement, we use an invariant independent of the ordering of the sites. Let $S_i^{(1)}$ be the entropy of the single-site reduced state and $\sigma_i$ the random step value. Since every shape in (4.4) ends at height zero, tracing out the other sites removes all coherence between different step values. For a given step value, tracing over the shapes at the other sites also retains only terms with identical shapes. The single-site color states at the two endpoints of an arc are the two reduced states of $e$. Thus
$$
 S_i^{(1)}=H(\sigma_i)+\Pr(\sigma_i\ne0)S(e).
$$
At a site a distance $d$ from the center, a single deviation of the step value from the highest path implies $D\ge d-O(1)$ by (4.8). By (4.9), the probability of such a deviation decays exponentially in $d$. Hence $\sum_i H(\sigma_i)=O_t(1)$, and the expected total number of flat steps is also $O_t(1)$. It follows that
$$
 \sum_{i=1}^N S_i^{(1)}=N S(e)+O_{s,t}(1). \tag{4.11}
$$
This sum is invariant under arbitrary single-site unitaries and site permutations. At any $N\ge2$, the difference between the sums for two members of the family is $(\sum_i\Pr(\sigma_i\ne0))(S(e)-S(f))$, whose first factor is strictly positive. The two operations therefore cannot transform one state into another with a different value of $S(e)$. Allowing a global transpose as well does not change this conclusion. For the two endpoint models under consideration, the single-site ranks alone rule out equivalence for every $N\ge2$. For the product color state the rank is 2 at the ends and 3 in the interior. For the maximally entangled color state it is $s+1$ at the ends and $2s+1$ in the interior. Indeed, each allowed step value at each site occurs with positive probability, and the reduced color ranks of nonflat steps are 1 and $s$, respectively. In particular, the distinction does not arise from redefining the half-chain by reordering the sites of a single chain.

Likewise, any unitary circuit of nearest-neighbor two-site gates that maps the $e_{\rm p}$ ground state to the $e_{\rm m}$ ground state must have depth $\Omega_s(N)$. At most one gate per layer crosses the central cut, and one gate changes the entanglement entropy by at most $2\log(2s+1)$. To obtain the latter bound, remove the site immediately to the left of the cut. The reduced state on the remaining left block is unchanged, so the bound follows from subadditivity and the triangle inequality for entropy.

#### Matrix product states at fixed global fidelity

The central cut gives a necessary rank for any approximation. For an upper bound we need one approximation whose ranks obey the desired bound at every cut. Let $B_\epsilon$ be the smallest possible maximum bond dimension of an open-boundary matrix product state with squared overlap at least $1-\epsilon$ with the ground state. For $0<\epsilon<1$,
$$
\begin{aligned}
 B_\epsilon(e_{\rm p})&\le C_t\bigl(1+\sqrt{\log(1/\epsilon)}\bigr),\\
 c_{s,t}(1-\epsilon)s^m\le B_\epsilon(e_{\rm m})
 &\le (s^{m+1}-1)/(s-1).
\end{aligned}\tag{4.12}
$$
For the first line, truncate to $R_m\le L$ and renormalize. By (4.10), it suffices to take $L=O_t(1+\sqrt{\log(1/\epsilon)})$. At most $L+2$ heights remain at any cut. Given the height at the cut, the central truncation condition constrains only the side containing the center, so the decomposition in (4.5) still has just one term per height. Successive Schmidt decompositions give the desired matrix product state. A single truncation thus controls the error over the entire chain.

The upper bound in the second line follows directly from the exact rank in (4.5). The largest eigenvalue at the central cut satisfies
$$
 \max_r \Pr(R_m=r)\,s^{-m+r}\le C_{s,t}s^{-m},
$$
because the Gaussian tail bound (4.10) dominates $s^r$. The squared overlap of a state of Schmidt rank at most $B$ with the target is bounded above by the sum of the largest $B$ eigenvalues, giving the lower bound.

### 4.6 Optimal bond dimension for general pair states

For nonuniform Schmidt weights we can sharpen (4.12). Draw $A$ according to $\Pr(A=a)=\lambda_a$. The self-information of a single pair, $Y=-\log\lambda_A$, has mean $S=S(e)$ and variance $V_e$. In this calculation $\Phi$ denotes the standard normal distribution function. We continue to write $e_{\rm m}$ for the maximally entangled pair. Fix $0<\epsilon<1$ and $t>1$. If $V_e>0$, then
$$
 \boxed{\log B_\epsilon(e)
  =mS+\sqrt{m V_e}\,\Phi^{-1}(1-\epsilon)-\tfrac12\log m+O_{e,t,\epsilon}(1).} \tag{4.13}
$$
If $V_e=0$, the nonzero weights are uniform on their support. In this case $\log B_\epsilon=mS+O_{e,t,\epsilon}(1)$. For a support of size 1, use the first line of (4.12). Otherwise, replace $s$ by the support size in the proof of the second line.

At a single cut, compressing the string of independent colors is a classical fixed-length coding problem. The third-order term is known in this setting. See the [earlier results cited in Theorem 1 of Chen, Effros, and Kostina](https://arxiv.org/pdf/1902.03366#page=3) and the [second-order asymptotic analysis of Datta and Leditzky](https://arxiv.org/abs/1403.2543). Here we must also show that after truncation at the central cut, the ranks at all other cuts simultaneously satisfy the bound to the precision of (4.13).

**Proof.** Sample a Schmidt label at the central cut with probabilities given by the eigenvalues in (4.5). First draw $r=R_m$, then draw $h=m-r$ independent colors. Write $T_h=\sum_{j=1}^h Y_j$, $z=\Phi^{-1}(1-\epsilon)$, and $x_0=mS+\sqrt{mV_e}\,z$. For any fixed $a\ge0$,
$$
 \Pr\{r\le m/2,\ T_{m-r}+ar\le x\}
   =\Phi\!\left(\frac{x-mS}{\sqrt{mV_e}}\right)+O_{a,e,t}(m^{-1/2})
 \tag{4.14}
$$
uniformly in real $x$. Indeed, for $r\le m/2$ we can apply the [Berry–Esseen theorem](https://www.math.uci.edu/~rvershyn/papers/berry-esseen.pdf) because the finite color support ensures a finite third absolute central moment. Replacing the mean and standard deviation of the resulting normal distribution by $mS,\sqrt{mV_e}$ changes its distribution function by at most $C(r/\sqrt m+r/m)$ uniformly. This follows from boundedness of the normal density and of $|x|\Phi'(x)$. Average using (4.10). The remaining tail is negligible.

Take $a=0$. There are fixed constants $C_-,c>0$ such that $\Pr(T_{m-r}\le x_0-C_-)\le1-\epsilon-c/\sqrt m$. Indeed, since $\Phi'(z)>0$, a sufficiently large constant shift dominates the error in (4.14). Each remaining Schmidt weight is at most $e^{-x_0+C_-}$. Hence attaining the required squared overlap takes at least $c\,e^{x_0-C_-}/\sqrt m$ directions.

For the upper bound, fix $a>\log s$ and retain only terms in the central Schmidt decomposition satisfying
$$
 r\le m/2,\qquad T_{m-r}\le x_0+C_+-ar .
$$
By (4.14), for a sufficiently large fixed $C_+$, the retained squared coefficients sum to at least $1-\epsilon$. For every $h\ge m/2$, the number of color strings of length $h$ with self-information at most $x$ is bounded by $Ce^x/\sqrt m$. To see this, partition $(-\infty,x]$ into unit intervals. By Berry–Esseen, the probability of the $j$th interval $(x-j-1,x-j]$ is at most $C/\sqrt m$, and each string in it has probability at least $e^{-x+j}$. Summing over $j\ge0$ gives the bound.

Now consider an arbitrary cut $k$. Given $R_m=r$, its height can take only the nonnegative values in $b_k-r-1,\ldots,b_k$. Order the colors of crossing arcs from outermost to innermost. The arcs crossing both $k$ and the central cut form a prefix of the central string. Any other arc crossing $k$ must close with a down step in the left half if $k<m$, or open with an up step in the right half if $k>m$. There are at most $r+1$ such arcs, since the numbers of down steps in the left half and up steps in the right half are at most $r/2,(r+1)/2$, respectively. Thus for a given central string, the number of label strings at cut $k$ is at most $(r+2)^2s^{r+1}$, including the choices of height and number of extra arcs.

Once the label string at cut $k$ is fixed, the side containing the center alone determines whether a term survives the central truncation. The internal shapes and colors on the other side remain unrestricted and can still be combined into one vector. The rank at the cut is therefore at most the number of label strings counted above. Summing over all possible central strings gives
$$
 \operatorname{rank}\rho_k
 \le\frac{C e^{x_0+C_+}}{\sqrt m}\sum_{r\ge0}(r+2)^2s^{r+1}e^{-ar}
 \le C'\frac{e^{x_0}}{\sqrt m}.
$$
The same truncated state satisfies these bounds at all cuts simultaneously. Successive Schmidt decompositions, together with the lower bound, give (4.13). ∎

### 4.7 The common gap and the choice of pairing term

**Fixed area bias.** Fix $t>1$. The lowest positive energy of (4.1) is the same for all $e$. For sufficiently large $N$, it equals exactly the lowest positive energy of the single-color deformed Motzkin chain of the same length. Specifically,
$$
 \Delta_N=\bigl(K_N^{(1)}+o(1)\bigr)t^{-N^2/4-N-1/2},
 \qquad \operatorname{mult}(\Delta_N)=2s, \tag{4.15}
$$
where $K_N^{(1)}$ is the positive four-periodic prefactor in [Eq. (4.5) of the spectral gap theorem for the deformed Motzkin chain](../01-Path-chain-spectra/paper.md#sec-4) at color parameter 1. The comparison with the single-color chain serves only to determine the common gap. Its local dimension differs from that in (4.1).

To deduce (4.15) from the single-color result, return to the arc basis with first vector $e$. The ordinary peak couples to $00$ through the single-color projector, while every marked peak costs one unit of energy. Exchanges preserve the matching and transport colors unchanged. Thus the block with no marks or unmatched steps is the balanced single-color block. The unmarked blocks with exactly one unmatched step are copies of the single-color one-step block, with $s$ copies for each orientation. Among the remaining blocks, suppose first that a mark is present. Choose an innermost marked arc. Freeze the segment from the start of the chain through its left endpoint and the segment beyond the ordinary path immediately following its right endpoint. Fix the full color label of the marked arc. The path inside the arc, the ordinary path immediately to its right, and the marked right endpoint together yield a shorter operator with one unmatched down step and a penalty of 1 when the path on the left is empty. In the absence of marks, take the first unmatched down step and the two ordinary paths flanking it, or use the reflected construction. By [Section 4.7 of the companion paper on Fredkin and Motzkin spectra](../01-Path-chain-spectra/paper.md#sec-4), all these blocks of length at most $N-1$ have lower bound $c_t t^{-(N-1)^2/4-(N-1)-1/2}$, without requiring the counting parameter to equal the number of colors. The positive spectrum of the balanced block satisfies the same bound. The unmarked one-step blocks therefore give (4.15).

**Critical point.** At $t=1$ the projector chain (4.1) falls under the [gap bound above the full kernel](#sec-2) with $W=P_{ud}-[e]$. Hence $cN^{-15/2}\le\Delta_N\le C/(N^3\log N)$. Combining (4.6) with the [cut-height asymptotics for uniform shapes](#sec-3) gives
$$
 S_m=\frac{2\sqrt N}{\sqrt{3\pi}}S(e)+\tfrac12\log N+O_s(1).
$$
At criticality the product and maximally entangled pairs thus give logarithmic and square-root growth, respectively, at the same spectrum.

**Separate pairing terms for each color.** Write $P_{\rm diag}=\sum_a[u^a d^a]$. Replace the second line of (4.1) by
$$
 \frac{[e_c-\sqrt s\,t\,00]+P_{\rm diag}-[e_c]}{1+t^2}
       +P_{ud}-P_{\rm diag} \tag{4.16}
$$
With $c_a=1/\sqrt s$, this gives exactly the [original colored deformed chain of Zhang et al.](https://arxiv.org/pdf/1606.07795#page=6). Rotations of the same-color subspace extended by the identity on its complement still give simultaneous conjugation of the bond terms. In this version the shape amplitude is $s^{p(w)/2}t^{A(w)}$, where $p(w)$ is the number of matched pairs. Relative to the highest path, the extra probability factor is $s^{p(w)-m}\le1$, so the proofs of (4.9)–(4.13) remain valid. The common gap is given by (4.15) with $K_N^{(1)}$ replaced by the corresponding $K_N^{(s)}$. The bond terms of this original model generally fail to be projectors. The normalization in (4.1) ensures that every bond remains an orthogonal projector throughout the rotation.

### 4.8 Relation to earlier constructions

[Salberger and Korepin](https://arxiv.org/pdf/1605.03842#page=15) organized a joint color basis by matching arcs in §3.1 of their work on the Fredkin chain. [Cotler, Penington, and Ranard](https://arxiv.org/pdf/1702.06142) studied the recovery of local structure from spectral data and exceptions to it. The [two-dimensional model of Zhang and Klich](https://arxiv.org/pdf/2210.03038#page=9) includes nonuniform color states and an entropy decomposition similar to (4.6). For the present nearest-neighbor chain the crucial step is the identity (4.3) on the full Hilbert space. Creating or removing an adjacent arc preserves all exterior matches, even when an exterior arc encloses the bond. This gives the same exterior unitary on both sides of the local move and establishes the equivalence on every bond without regrouping sites. A [comparison with related dualities, folding constructions, and history states](../../supplementary/Isospectral-spin-chains/文献核对.md) details which data these constructions preserve.

The [numerical checks of individual bonds](../../supplementary/Isospectral-spin-chains/checks/README.md) use the original tensor product basis and include complex color unitaries and spectra resolved by color charge. They provide finite-size tests independent of the proof of (4.3).

<a name="sec-5"></a>

## 5. Conclusions

The effect of a color degree of freedom depends on which peak directions the local Hamiltonian penalizes. With a single pair constraint and no penalty on the orthogonal same-color directions, the reduced words enumerate an exponentially degenerate ground space for $s\ge2$. The square-root entropy law describes the projection of the vacuum. The first positive energy is bounded uniformly in the number of colors, although the critical bounds leave its exact exponent and the identity of the lowest excited sector open.

With unit penalties on the full orthogonal complement, the arc rotation instead relates Hamiltonians with unique ground states. It fixes each site’s step projectors and simultaneously intertwines all local energy terms. Even within the same-color family, where the spectra agree separately in every joint charge sector, the entropy per crossing arc can take any value from zero to $\log s$. At fixed $t>1$ this freedom changes both the leading half-chain entropy and the exponential rate of the optimal bond dimension at fixed fidelity. The comparison keeps the tensor decomposition into sites fixed. It extends to arbitrary shared real bond weights at the level of spectra, while the ground-state formulas refer to the uniform chains.
