# Path defects, spectra, and entanglement in Fredkin and Motzkin chains

**Abstract.** We decompose colored Fredkin and Motzkin chains by matching the steps of a path and resolving the color state of each pair. For open chains with unit boundary penalties and fixed area deformation $t>1$, the lowest excitations have two unmatched steps in Fredkin and one in Motzkin. At length $2n$ the Fredkin gap satisfies $-\log_t\Delta=n^2/2+n+O_t(1)$ uniformly in the number $s$ of colors. We determine its parity-dependent prefactor. At length $N$ and fixed $s$, the Motzkin gap is $(K_N+o(1))t^{-N^2/4-N-1/2}$ with $K_N$ of least period four. The respective multiplicities are $2s^2$ and $2s$ for sufficiently long chains. For fixed $s,A_0$ and $|\log t|\le A_0N^{-3/2}$, nested arcs give an upper bound $C_{s,A_0}/(N^3\log N)$ on both gaps. For $s\ge2$, replacing the separate Motzkin pairing terms by one projector can leave exponentially many zero modes. Even when extra penalties restore uniqueness, the spectrum does not determine ground-state entanglement. A rotation on each arc conjugates every bond projector simultaneously while the half-chain entropy at fixed $t>1$ varies from bounded to extensive.

<a name="sec-1"></a>

## 1. Introduction

In a colored Fredkin or Motzkin chain, two sites far apart can form a matched pair. The distance between them matters in two ways. To remove the pair by a local move in the Motzkin chain, one must first bring the endpoints together. To compute the entanglement across a cut between them, one needs the color state shared by the endpoints. We use the same matching of steps to determine which defects give the lowest excitations and to ask how much of the ground-state entanglement is fixed by the energy spectrum.

Read an up-step and a down-step as $+1$ and $-1$, respectively. Whenever a down-step has an earlier unmatched up-step, pair it with the most recent one and draw an arc between the two sites. Flat steps, present only in Motzkin, do not enter the matching. The rule applies to every basis word, including those that go below zero or end at nonzero height. On a matched arc the distinguished color state is initially the uniform superposition of the $s$ equal-color pairs. An orthogonal color state marks the arc. The ground states of the standard open chains contain neither marks nor unmatched steps. The lowest excitations can occur entirely outside this support.

Let $N$ be the number of sites and $A$ the sum of the heights after successive steps. A Fredkin move carries a peak, an adjacent up–down pair, past one step and changes $A$ by two. A Motzkin move exchanges a flat step with a nonflat step or converts two flat steps into a peak, changing $A$ by one. With the same local amplitude ratio $t$, the amplitudes of individual correctly colored ground-state paths are proportional to $t^{A/2}$ and $t^A$, respectively. Factoring out these amplitudes writes the energy of the moves as a sum of squared differences with edge weights called conductances.

At fixed $t>1$, a long balanced interval concentrates near a single mountain of nested pairs. Exposing an unmatched step to a boundary penalty requires transferring the mountain past the step. In [Section 2](#sec-2) and [Section 3](#sec-3) we estimate the loss of area and sum the resistances of the transfers near an equal division of the Fredkin pairs. Two unmatched steps of the same orientation give the first $2s^2$ excitations at length $2n$. Each endpoint of a marked arc contributes the same leading energy as one such excitation, giving a further $s^2-1$ states at asymptotically twice the gap.

In [Section 4](#sec-4) a single flat step can cross an unmatched Motzkin step. The parities of the two remaining intervals enter the conductances separately, producing a period-four coefficient. The $2s$ lowest excitations carry nonzero magnetization in one color. For $s\ge2$ and unit boundary penalties, imposing zero magnetization in every color selects a marked arc instead. Its endpoints concentrate at the ends of the chain. [Section 5](#sec-5) uses this localization to determine the half-chain entropy through its constant term.

Near $t=1$ the mountain estimate loses uniformity. In [Section 6](#sec-6) and [Section 7](#sec-7) we measure the sizes of balanced intervals by their arc spans. Averaging over separated ranges of nested spans reduces the variational energy by a factor of order $\log N$ throughout $|\log t|\le A_0N^{-3/2}$. Counting the color sequences of $O(\sqrt N)$ unmatched steps gives at least $\exp(c_s\sqrt N)$ positive eigenvalues at or below $C_{s,A_0}N^{-5/2}/\log N$ for $s\ge2$. On a critical ring the boundary penalties disappear. In [Section 8](#sec-8) antisymmetry under the exchange of two intervals makes the trial state orthogonal to the zero mode in its sector.

For the standard Motzkin chain, each color has its own pairing term. What changes if two flat steps couple instead to just one normalized pair $e$? [Section 9](#sec-9) uses the same arc decomposition to bound the gap above the entire kernel at $t=1$. If only mismatched peaks are penalized in addition to the pairing, exchange, and boundary terms, then for the uniform equal-color pair and $s\ge2$ the kernel grows exponentially. [Section 10](#sec-10) shows that the vacuum projection and a typical pure ground state have different entropy laws.

Finally, penalizing every direction orthogonal to $e$ in the peak space gives a unique ground state. In [Section 11](#sec-11) this penalty is the orthogonal projector $W=P_{ud}-[e]$ onto the complement of $e$ in the peak space. A single unitary acting on matched pairs rotates $e$ and conjugates every bond projector. At fixed $t$ the number of arcs crossing a cut has the same distribution throughout the family, while the entropy contributed by each crossing can vary from zero to $\log s$. The resulting chains have the same spectrum on the same sites, even though their ground states can require exponentially different bond dimensions at fixed fidelity.

<a name="sec-2"></a>

## 2. Area loss and the Fredkin gap

We first bound the energy cost of exposing a path defect to a penalty. Moving a peak through an interval changes both its height and the area of the rest of the path. Keeping track of the peak during the crossing will be necessary even for the term linear in the chain length.

### 2.1 Two-sided bounds for the full gap

Consider the Zhang–Klich deformed Fredkin chain of length $2n$ with both boundary penalties included. Let $s$ be the number of colors and $t$ the amplitude ratio in the three-site projectors. Write $\Delta_{n,s}(t)$ for the smallest positive eigenvalue on the full Hilbert space.

**Theorem.** For each $t>1$ there exist constants $0<c_t\le C_t<\infty$ such that for all integers $n\ge2,\ s\ge1$,

$$
c_t\,t^{-B_n}\le\Delta_{n,s}(t)\le C_t\,t^{-B_n},
\qquad B_n=\left\lfloor\frac{(n+1)^2}{2}\right\rfloor-2 .
\tag{2.1}
$$

Thus $-\log_t\Delta_{n,s}=n^2/2+n+O_t(1)$. Even the multiplicative constants can be chosen independently of the number of colors. We do not require uniformity as $t$ approaches 1. The floor and the subtraction of 2 record the exact area difference attained by the paths below. Equation (2.1) itself determines the logarithm only up to a bounded remainder.

The dominant scale already appears in the uncolored chain. Suppose that two unmatched down-steps lie at the right end, preceded by $n-1$ nested pairs of parentheses. To expose the first unmatched step to the left boundary penalty, we must move the pairs past it one at a time. At some point the two sides hold nearly equal numbers of pairs, and the pair crossing the separator must contract to two adjacent sites. This accounts for both the quadratic and the linear terms. For the lower bound, we must also show that we can eliminate every other defect and suppress fluctuations within the correctly matched subspace at no greater cost.

### 2.2 Model and quadratic form

We take the uniform parameters of [Zhang and Klich, Eqs. (2.1)–(2.7)](https://arxiv.org/pdf/1702.03581) and follow the explicit conventions for site indices and color sums in [Pei, Eq. (1.1)](https://hexagonmath.org/pdf/2612.06287v1#page=2). The single-site basis consists of $u^c,d^c$ for $1\le c\le s$. Write $[v]=|v\rangle\langle v|$, with no normalization factor in the brackets, and set $p_c=u^cd^c$. On each triple of consecutive sites, sum over $a,b,c$ and include the term

$$
\frac{[u^a u^b d^c-t u^b d^c u^a]+[u^b d^c d^a-t d^a u^b d^c]}{1+t^2}.
\tag{2.2}
$$

On each pair of adjacent sites, add $\sum_{b\ne c}[u^b d^c]+\frac12\sum_{b,c}[p_b-p_c]$. Add $\sum_c[d^c]$ at the leftmost site and $\sum_c[u^c]$ at the rightmost site. The sum of all these terms is $H$. Equation (2.2) allows an adjacent pair $ud$ to move past a single letter, carrying both colors with it. If two three-site terms connect the same pair of words, we count both.

Ignoring colors, read $u,d$ as $+1,-1$, respectively, starting at height 0. Let $h_i$ be the height after step $i$ and define the signed area by $A(w)=\sum_{i=1}^{2n}h_i$. At fixed net height this differs from the trapezoidal area by a constant. Set

$$
\mu(w)=t^{A(w)},\qquad \psi(w)=\sqrt{\mu(w)}f(w),\qquad
\mathcal E(f)=\langle\psi,H\psi\rangle .
$$

The higher- and lower-area endpoints $x,y$ in (2.2) satisfy $A(x)-A(y)=2$. The corresponding contribution to the energy is

$$
c(x,y)|f(x)-f(y)|^2,\qquad
c(x,y)=\frac{\mu(x)}{1+t^2}=\frac{t^2}{1+t^2}\mu(y).
\tag{2.3}
$$

Each undirected edge that recolors an adjacent peak of matching colors contributes $\mu(x)|f(x)-f(y)|^2$. Each occurrence of an adjacent peak of mismatched colors, an initial $d$, or a final $u$ contributes $\mu(w)|f(w)|^2$. Below, $C_t$ may increase from line to line.

Match parentheses in last-in, first-out order, marking a down-step as unmatched whenever the stack is empty. Call a word a **good block** if it starts at its own baseline, never falls below it, returns to it at the end, and has matching colors at the two ends of every pair. The empty block qualifies. Let $G$ be the set of good words of full length. Each move in (2.2) preserves the transported pair and the original matching among all other letters. Recoloring also preserves whether a word is good or bad. Thus no edge joins $G$ to its complement. The operator $H$ annihilates $\sqrt{\mu}\,\mathbf1_G$. It suffices to prove

$$
\inf_{z\in\mathbb C}\sum_{w\in G}\mu(w)|f(w)-z|^2+
\sum_{w\notin G}\mu(w)|f(w)|^2\le C_t\,t^{B_n}\mathcal E(f).
\tag{2.4}
$$

This inequality also proves uniqueness of the zero mode.

### 2.3 Rearranging a good block into a mountain

Call $M_a=u^a d^a$ a mountain of $a$ pairs. Here powers indicate repeated letters, and we temporarily suppress the colors of the pairs. Set $q=t^{-2}$ and $P_t=\prod_{j\ge1}(1-q^j)^{-1}<\infty$. For uncolored Dyck shapes $D$ with $a$ pairs, we have

$$
A(D)=a^2-2I(D),\qquad \sum_D t^{A(D)-a^2}\le P_t ,
\tag{2.5}
$$

Here $I(D)$ counts inversions. Each $u$ forms an inversion with every $d$ to the left of that $u$. For each $u$ in turn, record the number of letters $d$ to its left. The resulting nondecreasing integer sequence sums to $I$ and determines the shape uniquely. Removing the leading zeros and reversing the sequence gives an integer partition, proving (2.5). When we put the good block back into the original word, neither the baseline nor the exterior letters affect relative areas.

Fix the position and length of the good block. The following rearrangement gives a path from any shape $D$ to $M_a$. Denote the final word by $\widehat w$. Each step simply transports the colors. For a fixed initial shape, the correspondence between initial and current colorings is bijective at every fixed step.

* An irreducible nonempty Dyck word has the form $uD'd$. Recursively rearrange its interior. For a reducible word, split it at the first return to the baseline and rearrange the two parts separately.
* To merge two adjacent mountains, remove the adjacent peak $ud$ at the summit of the smaller mountain and move it along the slopes to the summit of the other. If the mountains have $x\ge y\ge1$ pairs, one transfer changes the area by $(x+1)^2+(y-1)^2-x^2-y^2\ge2$. The loss during the transfer is at most $2(y-1)$. Repeat until the smaller mountain disappears. In a tie, always take the peak from the right mountain.

No completed stage of the recursion decreases the area, so $A\ge A(w)-2a$ throughout the path. The procedure returns immediately on an empty block. For $a\ge1$, each merge takes at most $a^2$ steps, and there are at most $a-1$ merges. The total path length is at most $a^3$.

For any fixed position and length, allow arbitrary letters outside the block. Let $\mathcal W_a$ consist of words with a good block at the specified position and $\mathcal M_a$ of words with a correctly colored mountain there. Equations (2.3)–(2.5) give

$$
\begin{aligned}
\sum_{\mathcal W_a}\mu(w)|f(w)-f(\widehat w)|^2
  &\le R_a\mathcal E(f),\qquad R_a=C_t(1+a)^6(4t^2)^a,\\
\sum_{\mathcal W_a}\mu(w)|g(\widehat w)|^2
  &\le P_t\sum_{\mathcal M_a}\mu(v)|g(v)|^2 .
\end{aligned}
\tag{2.6}
$$

For the first line, fix the shape and apply Cauchy–Schwarz along the path. The cost is at most the square of the path length times $C_t t^{2a}$. At each step, the current word uniquely determines both the initial coloring and the exterior letters. Summing over these data therefore costs at most one copy of the total energy. Finally, there are at most $4^a$ shapes. For the second line, fix the exterior and the final coloring. Each initial shape admits exactly one initial coloring, so (2.5) applies. If we impose a further restriction on the exterior, both lines hold under the same restriction. We use the crude exponential cost in the first line only for the rearrangement. The constant in the second line is essential to the final scale.

### 2.4 Moving past a down-step

Consider $M_a d$ at a specified position, with arbitrary color on the separating step. Repeatedly transfer the peak of the left mountain to the summit of the right mountain until the word becomes $dM_a$. Leave all exterior letters unchanged. Suppose we have transferred $k$ pairs, where $0\le k<a$. The next pair first crosses $a-k-1$ letters $d$, then the separator $d$, and finally $k$ letters $u$. Each step in the first part decreases the area by 2, and each in the second part increases it by 2. Relative to the initial area, the loss is greatest just after the pair crosses the separator and equals

$$
L_a(k)=a^2-(a-k-1)^2-k^2+2k+1
       =\frac{a^2}{2}+2a-2(k-a/2)^2 .
\tag{2.7}
$$

Indeed, the mountains then have sizes $a-k-1$ and $k$, and the right mountain and the moving peak sit on a baseline one unit lower. The moving peak contributes $1-2=-1$, and the contribution of the separator cancels in the difference. Define

$$
D_a=\lfloor a^2/2\rfloor+2a=B_{a+1}.
$$

For $a\ge1$, the maximum of (2.7) over integers $0\le k<a$ is $D_a$. The final loss is $2a\le D_a$. For each edge $e$, let $\ell_e$ be the initial area minus the smaller of the areas at its endpoints. Summing a geometric series within each transfer and a Gaussian sum over transfers gives

$$
\sum_e t^{\ell_e/2}+t^a\le C_t\,t^{D_a/2}.
\tag{2.8}
$$

More explicitly, the sum over edges in a single transfer is at most $2t^{L_a(k)/2}/(1-t^{-1})$, and $\sum_{k=0}^{a-1}t^{(L_a(k)-D_a)/2}$ is uniformly bounded in $a$. For $a=0$ only the endpoint remains, so (2.8) still holds.

Suppose each starting word leads to an endpoint that incurs a specified penalty. Take the $\ell^2$ norm over all starting words with their initial weights. At every step, the map from the coloring and exterior letters to the current word is injective. By (2.3), the norm of the difference at that step is at most $\sqrt{1+t^{-2}}\,t^{\ell_e/2}\sqrt{\mathcal E(f)}$. The norm of the final function values is at most $t^a\sqrt{\mathcal E(f)}$. Applying the $\ell^2$ triangle inequality along the path, using (2.8), and squaring gives

$$
\sum_{\text{specified starts }v}\mu(v)|f(v)|^2
\le C_t\,t^{D_a}\mathcal E(f).
\tag{2.9}
$$

We need no assumption that edges used at different times are disjoint. The transformation $\sigma$ that reverses the word and interchanges $u,d$ satisfies $A(\sigma w)=A(w)-(2n+1)h_{2n}(w)$. Each path has fixed net height. We may therefore reflect the paths separately for each net height and sum the resulting bounds, or apply the same estimate directly to the reflected paths with the original word weights. Thus the estimate also holds for $uM_a\to M_a u$.

### 2.5 Paths with unmatched steps or color mismatches

Every bad word belongs to at least one of the following classes.

1. If a matched pair has different colors at its ends, choose such a pair containing no other mismatch. It has the form $u^i W d^j$, where $i\ne j$ and $W$ is a good block. Rearrange $W$ and use (2.9) to move the mountain past $d^j$, bringing $u^i d^j$ together. Here $i,j$ denote colors.
2. If every matched pair has matching colors and there is an unmatched $d$, the prefix preceding the first such $d$ is a good block $W$. Rearrange it and move it past $d$ to incur the left boundary penalty.
3. Each remaining bad word has an unmatched $u$. The suffix following the last such $u$ is a good block. Use the reflected path to incur the right boundary penalty.

For a fixed class, position, and $a=|W|/2$, apply $|f(w)|^2\le2|f(w)-f(\widehat w)|^2+2|f(\widehat w)|^2$ followed by (2.6) and (2.9). The cost is at most $(2R_a+C_t t^{D_a})\mathcal E(f)$. We have already summed over all colors together, so summation over $i,j$ introduces no further color factor. There are at most $2(n-a)-1$ possible positions for a mismatch and two choices of boundary, with $0\le a\le n-1$. Thus

$$
\sum_{w\notin G}\mu(w)|f(w)|^2
\le \sum_{a=0}^{n-1}(2(n-a)+1)(2R_a+C_t t^{D_a})\mathcal E(f)
\le C_t t^{B_n}\mathcal E(f).
\tag{2.10}
$$

The last step uses the uniform boundedness of $R_a/t^{D_a}$ and the inequality $D_{a+1}-D_a\ge2$. Counting a bad word more than once can only increase the right-hand side.

### 2.6 Fluctuations in the correctly matched subspace

First apply (2.6) to good words of full length. It remains to control the variance over colorings of the mountain. Let $z$ be the mean of $f$ over the $s^n$ mountain colorings. Start with a mountain of $n$ pairs and successively transfer peaks from the left mountain to the summit of the right mountain, this time with no separator between them. As each pair passes through the baseline between the mountains, resample its color independently and uniformly. Reserve a recoloring step for each transfer and count the difference as zero if the color stays the same. The transfers end with a single mountain again. Every pair has been recolored exactly once, so the final coloring is uniform and independent of the initial one.

After $k$ transfers, the loss when the next pair reaches the baseline is

$$
J_n(k)=n^2-(n-k-1)^2-k^2-1
       =\frac{n^2}{2}+n-\frac32-2(k-(n-1)/2)^2 .
\tag{2.11}
$$

Thus $\max_k J_n(k)=B_n$. Each transfer adds at most one recoloring at the baseline. As in (2.8), we obtain $\sum_e t^{\ell_e/2}\le C_t t^{B_n/2}$, using the common area of the two endpoints for each recoloring edge.

Let $X,Y$ be the independent uniform initial and final mountain colorings. At any fixed step the intermediate word is uniform over the good colorings of its current shape, since the pairs still draw their colors from distinct independent uniform variables. Equation (2.3) controls the moves. At a recoloring step, conditional on all other colors, the old and new colors are independent and uniform. Thus $s^n$ times the mean squared difference is the sum over all other colors of $\frac1s\sum_{i,j}|f_i-f_j|^2$. This is at most twice the sum of squared differences over the corresponding undirected recoloring edges. Consequently,

$$
\begin{aligned}
\left(\sum_{v\in\mathcal M_n}\mu(v)|f(v)-z|^2\right)^{1/2}
&=\left(\tfrac12 s^n t^{n^2}\,\mathbb E|f(X)-f(Y)|^2\right)^{1/2}\\
&\le C_t\sum_e t^{\ell_e/2}\sqrt{\mathcal E(f)}
\le C_t t^{B_n/2}\sqrt{\mathcal E(f)} .
\end{aligned}
\tag{2.12}
$$

Taking $g=f-z$ in the second line of (2.6) and combining the first line with (2.12) and $R_n\le C_t t^{B_n}$ gives the good-word term in (2.4). Together with (2.10), this proves the lower bound on the full spectral gap.

### 2.7 A trial state with two unmatched steps

Consider words with exactly two unmatched letters $d$, no unmatched $u$, and matching colors on all paired parentheses. Fix each unmatched step to have color 1. The matching rule gives the unique decomposition

$$
w=A\,d\,B\,d\,C,\qquad |A|/2=k,\quad |B|/2=h,\quad |C|/2=l,\quad k+h+l=m=n-1 .
$$

This set is closed under all moves and recolorings. Choose $K$ to be a positive integer nearest to $m/2$. Take $f=\mathbf1_{\{k\ge K\}}$ on this set and zero elsewhere. Its support is orthogonal to the zero mode. Every word in the support begins with $u$, ends with $d$, and incurs no diagonal penalty. Only a swap of the first separator with a peak can change $k$. The higher-area endpoint of an edge leaving the support must have the form

$$
A'\,(ud)\,d\,B\,d\,C,\qquad |A'|/2=K-1,\quad h+l=b=m-K .
\tag{2.13}
$$

The two ends of the peak have the same color. The first separator is exactly at site $2K+1$, and each higher-area endpoint has exactly one projector crossing the boundary of the support. The pattern $uudd$ that could give a multiple edge would require a $u$ immediately to the left of the peak, whereas $A'$ is either empty or ends in $d$. Let $\mu_*$ be the weight of any $M_m d d$. Then $\|\psi\|^2\ge s^m\mu_*$. For fixed $h,l$, the maximum area in (2.13) relative to $M_m d d$ is

$$
(K-1)^2+1+h^2-2h+l^2-4l-m^2
=-D_m+2-2l(h+1).
\tag{2.14}
$$

This is the higher-area endpoint in (2.7) at $k=b$, with the last segment two levels lower. Each shape admits exactly $s^m$ colorings. By (2.3), (2.5), and (2.14),

$$
\frac{\mathcal E(f)}{\|\psi\|^2}
\le \frac{P_t^3}{1+t^2} t^{-D_m+2}
       \sum_{l=0}^{b}t^{-2l(b-l+1)}
\le \frac{P_t^3}{(1+t^{-2})(1-t^{-2})}\,t^{-B_n}.
\tag{2.15}
$$

This gives the other inequality in (2.1) and completes the proof.

### 2.8 Relation to known bounds

[Zhang and Klich, Theorems 3 and 4](https://arxiv.org/pdf/1702.03581) give an upper bound of order $t^{-n^2/2}$ with a factor of $(4s)^n$ in the colored case and an upper bound of $t^{-n+1}$ in the uncolored case. The direction of the inequality in the uncolored theorem follows directly from their Eq. (4.10). [Udagawa and Katsura, Section 3](https://arxiv.org/pdf/1701.00346) give a variational upper bound of $O_t(t^{-2n})$. On page 9, in connection with Fig. 4, they conjecture that the negative logarithm of the gap grows linearly with the length of the uncolored chain. Equation (2.1) gives quadratic growth, consistent with their variational inequality. Our trial state retains the idea of a net imbalance of two steps. We impose a cutoff on the length of the first segment and remove the moving peak when counting shapes that cross the cutoff. The main task in the lower bound is to control both the removal of arbitrary defects and recoloring within the good words at this same scale.

The distinction between the full chain and a restriction to balanced paths is already visible for $s=1$. In the uncolored Dyck subspace the rearrangement in Section 2.3 gives the larger lower bound $1/R_n$ on the positive gap. A trial state with two unmatched steps lies outside that subspace. For the full chain, (2.1) fixes the scale but leaves a bounded factor undetermined. To resolve the [lowest levels](#sec-3), we need the [parity-dependent coefficient](../../supplementary/Fredkin-chain/复核/上界独立推导.md) of the energy of a defect.

<a name="sec-3"></a>

## 3. Parity and multiplicities of the lowest Fredkin levels

The trial function with two unmatched down-steps jumps at a single cut. A lower energy is possible if the change is distributed among the nearby cuts and along the two slopes on either side of each crossing. For the [Fredkin Hamiltonian of Section 2.2](#sec-2), the relevant local problem has just one unmatched step and a penalty at one end. Its [parity-dependent coefficient](../../supplementary/Fredkin-chain/复核/上界独立推导.md) also enters the energy of a marked arc, once for each of its endpoints.

**Lowest levels and their multiplicities.** Keep $t>1$ and $q=t^{-2}$. Set $m=n-1$ and $\epsilon=m\bmod2$. Define the scale $\rho_r$ in terms of the number $r$ of pairs, so that $\rho_m=t^{-B_n}$. The scale and its coefficient are

$$
\rho_r=q^{r+\lfloor r^2/4\rfloor},\qquad
P=\prod_{a\ge1}(1-q^a)^{-1},\qquad
C_\epsilon=\frac{(1-q)P}{2(1+q)\sum_{j\in\mathbb Z}q^{j(j-\epsilon)}} .
$$

Number the eigenvalues on the full Hilbert space of the chain of length $2n$ in nondecreasing order, counting multiplicities and starting with $E_0=0$. For all sufficiently large $n$, the first eigenvalues are as follows.

| Index | Energy | Subspace containing the states |
|---|---|---|
| $0$ | $0$, simple | Weighted Dyck state with equal amplitudes for all colorings |
| $1,\ldots,2s^2$ | Exactly degenerate at $(C_\epsilon+o(1))\rho_m$ | Exactly two unmatched steps in the same direction, with the color of every matched pair in the equal-amplitude state |
| $2s^2+1,\ldots,3s^2-1$ | Each with energy $(2C_\epsilon+o(1))\rho_m$ | Fully matched, with the color of exactly one pair orthogonal to the equal-amplitude state |
| $3s^2$ | $\asymp_t\rho_{m-1}$ | Lowest energy outside the first group of low-lying levels |

The third row is empty for the uncolored chain. For the colored chain, the $s(s-1)$ different-color directions and the $s-1$ orthogonal same-color directions in that row have the same leading term. We make no claim of exact degeneracy at finite size. All comparison constants, error bounds, and thresholds for sufficiently large sizes can be chosen uniformly for $s\ge1$.

The ratio of $E_{3s^2}$ to the gap grows exponentially with chain length, since $\rho_{m-1}/\rho_m=q^{-1-\lfloor m/2\rfloor}$. The higher energy scale itself still tends to zero.

### 3.1 One-sided absorption estimates with and without a constraint

At fixed numbers of up- and down-steps, the weight $t^{A(v)}$ is proportional to $q^{I(v)}$, where $I(v)$ counts the inversions in which a $d$ precedes a $u$. Use the common factor to normalize a mountain to weight one. For the amplitude $q^{I(v)/2}f(v)$, every three-site edge then has conductance equal to the smaller endpoint weight divided by $1+q$. Let $|X|_p$ denote the number of pairs in a Dyck word $X$.

Let $\lambda_r$ be the lowest energy of the sum of all three-site terms on words $X d Y$ and a unit penalty when $X$ is empty, where $X,Y$ are Dyck words with a total of $r$ pairs. By [Sections 3–4 of the derivation of the parity-dependent coefficients](../../supplementary/Fredkin-chain/复核/上界独立推导.md),

$$
\lambda_r=(C_{r\bmod2}+o(1))\rho_r,\qquad
\inf_{0\le r\le h}\lambda_r\ge c_t\rho_h .
\tag{3.1}
$$

**Origin of the coefficient.** We give the resistance calculation since the same local estimate will be used at both ends of a marked arc. Write $r=2a+\eta$ with $\eta\in\{0,1\}$ and let $k$ count the pairs to the left of the unmatched $d$. For $l$ pairs the partition sum is $Z_l=\sum_{X:|X|_p=l}q^{I(X)}$ over Dyck words. The partitions in the inversion count exhaust all finite partitions as $l$ increases, so $Z_l\uparrow P$. Layer $k$ has weight $q^{(k+1)(r-k)}Z_k Z_{r-k}$. All layers other than $k=r$ together weigh $O_t(rq^r)$.

Remove the peak that crosses the separator from layer $k$ to layer $k-1$. If the residual words are $U,V$ with $k-1,r-k$ pairs, the crossing conductance is $\rho_r q^{-e_k+I(U)+I(V)}/(1+q)$, where $e_k=\lfloor r^2/4\rfloor-k(r-k)$ and $e_{a+j}=j(j-\eta)$. Continue the peak up the two slopes for $J$ steps on each side of the crossing. In units of the resistance of the crossing edge the series resistance is $R_J=1+\sum_{h=1}^J(q^h+q^{h-1})$, tending to $2/(1-q)$.

For the upper bound, take the increments $\delta_{a+j}=q^{j(j-\eta)}/\Theta_{\eta,K}$ for $|j|\le K$, with $\Theta_{\eta,K}=\sum_{|j|\le K}q^{j(j-\eta)}$, and zero increments elsewhere. Write $F_k=\sum_{l\le k}\delta_l$. For $0\le i<J$, set $x_i=R_J^{-1}\sum_{h=i+1}^Jq^h$ and $y_i=R_J^{-1}\sum_{h=i+1}^Jq^{h-1}$, extending both sequences by zero. If $a_X$ counts final consecutive down-steps in $X$ and $b_Y$ counts initial consecutive up-steps in $Y$, the trial value on $X d Y$ is $F_k-\delta_k x_{a_X-1}+\delta_{k+1}y_{b_Y-1}$. When both residual runs are longer than $J$, the increments along the retained part of the path are proportional to resistance. After removing the peak, a repeated projector can contribute only when a residual run is short. For fixed $J$ the weight of these words tends to zero, since an initial up-run or final down-run of length at most $J$ in a Dyck word with $l$ pairs requires at least $l-J$ inversions. Summing the crossings and the two slopes gives energy $(P^2/((1+q)R_J\Theta_{\eta,K})+o(1))\rho_r$ and squared norm $P+o(1)$. The same upper estimate holds with a second unmatched $d$ to the right. The right-hand partition sum then becomes $\sum_{b=0}^l q^{(b+1)(l-b)}Z_bZ_{l-b}=Z_l+o(1)$, and crossing that second separator with a single initial peak has negligible weight.

For the reverse inequality take a nonnegative unit vector of energy $O_t(\rho_r)$. Replace its value on each layer by the value at the two mountains, using the squared error estimate below. The boundary penalty forces the value at $k=0$ to be $o(1)$. The resistance bound for successive mountains makes the variations outside $|k-a|\le K$ summable with a Gaussian tail, and normalization fixes the value at $k=r$ to $P^{-1/2}+o(1)$. Inside the window retain only paths with $I(U),I(V)\le L$. They use disjoint projectors, since the terminal run on the left or initial run on the right identifies the step number, and deleting the peak recovers the two words. Continuing to the summits and rearranging the bounded regions of deviation shows that the path endpoints differ from the respective mountain values by $O_{t,L}(q^{J/2})+o(1)$. Weighted Cauchy–Schwarz on each path and then across layers gives a lower bound on the normalized energy. Up to the endpoint errors and the Gaussian tails, its coefficient is $P_L^2/((1+q)R_J\Theta_{\eta,K}P)$, where $P_L$ is the partition sum restricted to at most $L$ inversions. The factor $1/P$ is the limiting squared difference of the two outer values. First send $r$ to infinity at fixed parity and then let $J,L,K$ tend to infinity in that order. This proves the one-sided estimate.

**Changes at the end of the interval.** The first estimate remains valid if we multiply the three-site energy within the layer where $Y$ is empty by $1/2$. In the lower bound, the energy cost of rearranging shapes at most doubles, as do the resistances connecting single mountains in neighboring layers. The paths of finite depth that ultimately determine the leading coefficient all lie in layers with $|X|_p=r/2+O(1)$, so their resistances remain unchanged. The upper bound follows immediately from the decrease in energy. Denote the modified lowest energy by $\widetilde\lambda_r$.

For functions on these words and every $r\ge1$, we also need to prove

$$
 f(M_r d)=0\quad\Longrightarrow\quad
 \|q^{I/2}f\|^2\le C_t\rho_{r-1}^{-1}\mathcal E_r(f).
\tag{3.2}
$$

Here $\mathcal E_r$ is the unmodified one-sided absorption energy. Set $F_k=f(M_k dM_{r-k})$. First use [Eq. (12) of the same derivation](../../supplementary/Fredkin-chain/复核/上界独立推导.md) to replace the function on each layer by $F_k$. The total weighted squared error is at most $C_t(r+1)^7(4/q)^r\mathcal E_r$. The resistance of the path that transfers one peak at a time gives

$$
 |F_k-F_{k-1}|\le C_t\,q^{(\lfloor r^2/4\rfloor-k(r-k))/2}
              \sqrt{\mathcal E_r/\rho_r}.
$$

The Gaussian sum is bounded and $F_r=0$, so $|F_k|^2\le C_t\mathcal E_r/\rho_r$ for all indices. The other layers have total weight $O_t(rq^r)$. Combining $rq^r/\rho_r=O_t(1/\rho_{r-1})$ with the crude exponential error estimate $(r+1)^7(4/q)^r=O_t(1/\rho_{r-1})$ gives (3.2).

### 3.2 A lower bound outside the candidate subspaces

Match the steps of each shape using a stack. On each matched pair, take $s^{-1/2}\sum_c|cc\rangle$ together with an orthonormal basis of its orthogonal complement. The complement splits into $s(s-1)$ different-color directions and $s-1$ same-color directions. Call a label in the orthogonal complement a **mark**. On an adjacent peak the penalty energies in the unmarked, different-color, and orthogonal same-color sectors are $0,1,s$, respectively. The three-site terms transport the label of the entire pair, as proved in the [color decomposition](../../supplementary/Fredkin-chain/复核/下界独立推导.md). In the restrictions below we retain only complete positive semidefinite projectors, always keeping both endpoints connected by each projector.

**No marks.** The fully matched subspace has a unique zero mode. On its orthogonal complement, the shape rearrangement gives an energy of at least $c_t(n+1)^{-7}(q/4)^n\gg\rho_{m-1}$. If there is an unmatched $d$, the word begins with $X d Y$, where $d$ is the first unmatched down-step and $Y$ extends up to the second unmatched step, excluding that step. Fix the suffix and retain the three-site terms in this interval and the left boundary penalty. This gives (3.1). If at least four steps are unmatched, then $r=|X|_p+|Y|_p\le m-1$. If the unmatched steps have directions $d,u$, the suffix is $uZ$. An empty $Z$ gives a right boundary penalty of 1 directly, and otherwise we still have $r\le m-1$. If the only unmatched steps are letters $u$, reverse the word and interchange up- and down-steps.

This leaves $X d Y d Z$ and its reflection. Each choice of orientation and of colors for the unmatched steps gives a separate copy of the same matrix. For nonempty $Z$, (3.1) again gives the lower bound $c_t\rho_{m-1}$. In the block with empty $Z$, (3.2) gives the same bound if $f(M_m d d)=0$. We have imposed just one linear constraint on each matrix. By the min–max principle, at most one eigenvalue lies below $c_t\rho_{m-1}$. By (3.1) and the [trial function with two unmatched down-steps](../../supplementary/Fredkin-chain/复核/上界独立推导.md), this eigenvalue is $(C_\epsilon+o(1))\rho_m$. The $2s^2$ matrices are identical, so their lowest eigenvalues coincide exactly.

**One or more marks.** If there are $a\ge1$ marks, designate one mark in each basis vector to track. Summing over all $a$ choices with coefficient $1/\sqrt a$ gives an isometric embedding. The three-site moves transport the designation along with the mark, preserving the three-site quadratic form. Retain only a unit penalty when the designated mark forms an adjacent peak. For each shape and position of the designated arc, replace the vector of amplitudes for the remaining labels by its norm. Since the permutations along three-site edges are unitary and $\|v-tUw\|\ge|\|v\|-t\|w\||$, this cannot increase the energy. It also preserves the total mass of any subset defined by the position of the designated arc.

Write the designated arc as $\underline u\,X\,\underline d$. Take the longest Dyck prefix $Y$ to the right of $\underline d$. Freeze $\underline u$ and everything to its left, and freeze the suffix after $Y$. In the interval $X\,\underline d\,Y$, the only unmatched down-step is $\underline d$, and the peak penalty applies exactly when $X$ is empty. The three-site moves in the interval preserve the designated pairing in the full word and the frozen parts on both sides. This yields a disjoint family of one-sided absorption problems. If the full word has any unmatched steps, then $r\le m-1$. Even if the word is fully matched, $r=m$ is possible only when the designated arc starts at the first site. Thus

$$
\mathcal E\ge c_t\rho_{m-1}\,
\|\mathbf1_{\{\text{designated arc starts after the first site}\}}\psi\|^2 .
\tag{3.3}
$$

Reflection gives the corresponding estimate at the last site. For $a\ge2$, the fraction of the mass for which the designated arc starts at the first site is at most $1/a$. We therefore have the desired lower bound on the entire subspace.

Only fully matched words with exactly one mark remain. Fix each of the $s^2-1$ possible labels in turn. If the amplitude of the vector in this block vanishes at $\underline u M_m\underline d$, apply (3.2) to the block with $r=m$ and (3.1) to the other blocks. This gives the lower bound $c_t\rho_{m-1}$. Apart from the zero mode, at most $2s^2+(s^2-1)$ low-energy directions remain.

### 3.3 Bounds from both ends for states with one mark

Take a unit vector of energy $O_t(\rho_m)$ in a block with one mark. By (3.3) and its reflection, the mass for which the marked arc starts at the first site and the mass for which it ends at the last site are each $1-o(1)$. Use $\underline u X\underline d Y$ as coordinates in the first block and $L\underline u X\underline d$ in the second. In each block retain all edges and the unit penalty of the one-sided absorption problem. The blocks intersect only where the marked arc joins the first and last sites, and the only shared edges are internal to $X$. Halving the conductance of these edges in each block avoids counting any energy twice. For $m\ge1$ the intersection contains no penalty for an adjacent marked pair. The version of (3.1) with halved conductances gives

$$
\mathcal E\ge(2-o(1))\widetilde\lambda_m=(2C_\epsilon-o(1))\rho_m .
\tag{3.4}
$$

The argument applies to any penalty coefficient of at least 1 for an adjacent marked pair.

### 3.4 A trial state attaining twice the coefficient

We construct a function for each end of the marked arc. As long as the arc encloses at least one pair of parentheses, it cannot move as a whole. If no other arc encloses it, deleting its left endpoint turns its right endpoint into an unmatched down-step. Moves in which the left endpoint crosses an adjacent peak disappear entirely upon deletion. We therefore pay only for moving the other endpoint. The same construction works in reverse.

Specifically, let $\phi(X d Y)$ be the [one-sided trial function in Eq. (9)](../../supplementary/Fredkin-chain/复核/上界独立推导.md) with no second separator ($h=0$ in that notation) and fixed cutoff widths $K,J$. We have $0\le\phi\le1$ because its value lies between $F_{|X|_p-1}$ and $F_{|X|_p+1}$, using the nearest endpoint value for indices outside the range. For a constant $c_K$ depending only on $K$, the function equals 1 when $|Y|_p<m/2-c_K$ and 0 when $|Y|_p>m/2+c_K$. Its value changes only on edges near $|Y|_p=m/2+O_K(1)$.

Every word in which no outer pair encloses the designated arc has a unique decomposition

$$
L\,\underline u\,A\,\underline d\,R,\qquad
i=|L|_p,\quad k=|A|_p,\quad j=|R|_p,\quad i+k+j=m .
$$

Here $L,A,R$ are Dyck words. A star denotes reversal followed by interchange of up- and down-steps. On these words set

$$
g=\mathbf1_{\{k\ge\lceil m/4\rceil\}}\,
    \phi(LA\,d\,R)\,\phi(R^* A^*\,d\,L^*).
\tag{3.5}
$$

Set the function to zero elsewhere. An adjacent marked pair never contributes a penalty. Since $g=1$ when $i=j=0$, the squared norm is at least $Z_m=\sum_{A:|A|_p=m}q^{I(A)}\to P$. We estimate the trial energy in three steps.

**Edges at the cutoff.** When the marked pair itself is not an adjacent peak, transferring another peak preserves the set of arcs enclosing the mark. Deleting the moving peak verifies this directly. The extra boundary of the support therefore lies entirely at $k=\lceil m/4\rceil+O(1)$. If the function is nonzero at one endpoint, then $i,j\le m/2+O_K(1)$ and $i+j=3m/4+O(1)$. The weights satisfy

$$
q^{I(L\underline u A\underline d R)}
=q^{(k+1)(i+j)+ij+I(L)+I(A)+I(R)} .
\tag{3.6}
$$

Here $ij\ge m^2/8-O_K(m)$, so the exponent is at least $5m^2/16-O_K(m)$. For each triple, summing over the shapes introduces a factor of at most $P^3$. Both the number of triples and the degree of each word grow at most polynomially. Hence the total energy at the cutoff is $o(\rho_m)$.

**Each remaining edge changes at most one factor.** A change in the first factor requires $j=m/2+O_K(1)$, and a change in the second requires $i=m/2+O_K(1)$. These conditions cannot both hold when $k\ge m/4-O(1)$. Thus the edge energy of the product is at most that of the factor that changes.

**Multiplicity after deleting an endpoint.** We estimate only the first factor, since reflection gives the other one. After deleting $\underline u$, moves across it become the identity and each remaining three-site move gives a three-site term in $LA\,d\,R$. Set $V=LA$. By (3.6),

$$
q^{I(L\underline u A\underline d R)}=q^i q^{I(VdR)} .
\tag{3.7}
$$

Fix an image edge. Specifying $i$ fixes the cut in $V=LA$, leaving at most one original edge. Here we count individual three-site projectors. Letters on opposite sides of the deleted site that become adjacent upon deletion cannot both belong to an original three-site move that survives deletion. Thus the contribution from $i=0$ is at most the full energy $\mathcal E_m(\phi)$.

Set $b=\lceil m/4\rceil$. For $i\ge1$, any original edge requires $V$ to return to the baseline at step $2i$. For each image edge with nonzero energy, remove the moving peak as in the [count for the one-sided trial function](../../supplementary/Fredkin-chain/复核/上界独立推导.md). For edges between layers and edges changing the length of the final run of $V$, the removed peak lies within the last $J+2$ sites. When the length of the initial run of $R$ changes, the left word remains intact. Since $|A|_p\ge b$, the left word still begins with $L$ after the removal. If it has $a$ pairs, then $a-i\ge b-1$. This word is a concatenation of two Dyck words, with total weight at most $P^2q^{i(a-i)}$. For fixed $J,K$, the conductance factors obtained by removing the peak are all $O_{q,J,K}(\rho_m)$, the total weight of the right words is bounded, and each resulting shape corresponds to at most a bounded number of projectors. Including the factor $q^i$ from (3.7), the extra contribution from all positive $i$ is at most $C_{q,J,K}\rho_m\sum_{i\ge1}q^{ib}=o(\rho_m)$.

The energy of the first factor is at most $\mathcal E_m(\phi)+o(\rho_m)$. Adding the contributions from the two ends, using the lower bound on the squared norm just after (3.5), and finally letting $J,K$ tend to infinity gives

$$
\limsup_{m\bmod2=\epsilon}\frac{\inf\operatorname{spec} H_{\text{one mark, fixed label}}}{\rho_m}
\le 2C_\epsilon .
$$

Together with (3.4), this gives exactly $s^2-1$ such low-energy states, separated from the excitations with two unmatched steps.

### 3.5 The next energy scale

Section 3.2 gives $E_{3s^2}\ge c_t\rho_{m-1}$. For the reverse bound, take four unmatched letters $d$ and leave all remaining $m-1$ pairs unmarked. The word has the form $A d B d C d D d E$. As in [the two-step trial state in Section 2.7](#sec-2), make a single cut according to whether $|A|_p$ reaches a positive integer nearest to $(m-1)/2$. A crossing of the cut again requires us to remove an adjacent peak. The part to the right of the first separator now has three unmatched down-steps, and the total inversion weight for $l$ pairs is uniformly bounded. Indeed, let $Z_l^{(b)}$ denote the total weight with $b$ unmatched down-steps and no unmatched up-steps. Splitting at the first separator gives

$$
Z_l^{(b)}=\sum_{a=0}^l q^{(a+1)(l-a)}Z_a Z_{l-a}^{(b-1)} .
$$

Starting from $Z_l^{(0)}\le P$, each induction step introduces a factor of at most $P/(1-q)$. The Rayleigh quotient of the trial function with a single cut is therefore $O_t(\rho_{m-1})$. The vector is orthogonal to the invariant subspaces containing all the preceding low-energy states. This gives the required upper bound and completes the proof.

<a name="sec-4"></a>

## 4. Flat steps and the period-four Motzkin gap coefficient

A Fredkin separator can exchange places only with a peak. Allowing flat steps changes both the elementary transfer and the available defect sectors. A single unmatched down-step is now compatible with either parity of the total length, and it can exchange places with just one flat step. We therefore measure interval lengths in sites throughout the Motzkin calculation. We keep $q=t^{-2}$ and use $\rho_N$ below for the new energy scale indexed by the number of sites.

### 4.1 Bond Hamiltonian and gap asymptotics

We take the nearest-neighbor interactions of [Zhang, Ahmadain, and Klich, Theorem 1](https://arxiv.org/pdf/1606.07795#page=6). The original theorem treats even lengths. We extend the same local terms to odd lengths. In the previous convention for $[v]$, with single-site basis $0,u^a,d^a$ for $1\le a\le s$, the term on each bond of the $N$-site chain is

$$
h=\frac{1}{1+t^2}\sum_{a=1}^s
\bigl([u^a0-t0u^a]+[0d^a-td^a0]+[u^ad^a-t00]\bigr)
+\sum_{a\ne b}[u^ad^b] .
\tag{4.1}
$$

A word incurs a unit penalty for a $d$ at the left end and a unit penalty for a $u$ at the right end. Denote the smallest positive eigenvalue of this Hamiltonian by $\Delta_N$. The ground-state amplitude on a correctly colored Motzkin path is proportional to $t^A$. The corresponding squared weight is $t^{2A}$, since a move now changes $A$ by one. Hard boundary conditions mean compressing the entire quadratic form to the common kernel of the two boundary penalties. Projectors connecting to a forbidden state retain their diagonal contributions.

**Theorem.** Fix $t>1$ and an integer $s\ge1$. The following conclusions hold for unit boundary penalties, for penalties increased independently to arbitrary coefficients $\ge1$, and for hard boundary conditions. The chain length $N$ may be odd or even. With $q=t^{-2}$, we have

$$
\Delta_N=(K_N+o(1))\,\rho_N,\qquad
\rho_N=q^{N^2/8+N/2+1/4}.
\tag{4.2}
$$

Here $K_N$ is a positive sequence of period four given by (4.5) below. Thus

$$
-\log_t\Delta_N=N^2/4+N+O_{s,t}(1).
$$

For unit penalties and for equally increased penalties at the two ends, including hard boundary conditions, the lowest positive energy level has multiplicity exactly $2s$ for all sufficiently large $N$. The states have one unmatched step in either direction, and the color of every matched pair lies in the equal-amplitude direction. If the boundary strengths differ, these $2s$ energies still have the same leading term. Counting the unique zero mode and including multiplicities, the eigenvalue at position $2s+2$ is of order $\rho_{N-1}$.

#### Even and odd partition sums

Let $\mathcal M_l$ be the set of uncolored Motzkin paths of length $l$. These paths allow flat steps, begin and end at height 0, and remain nonnegative throughout. For $X\in\mathcal M_l$, let $p(X)$ count the matched pairs and let $A(X)$ be the area. Define

$$
w_l(X)=s^{p(X)-l/2}q^{\,l^2/4-A(X)},\qquad
Z_l=\sum_{X\in\mathcal M_l}w_l(X),\qquad
P_\eta=\lim_{a\to\infty}Z_{2a+\eta}\quad(\eta=0,1).
\tag{4.3}
$$

In $P_{[a]}$, the notation $[a]$ means $a\bmod2$. Set $F(x)=1+s^{-1/2}x+x^2$ and let $[z^0]$ extract the constant term of a Laurent expansion. The two limits are

$$
\begin{aligned}
P_0&=[z^0]\prod_{h=0}^\infty F(q^{h+1/2}z)F(q^{h+1/2}/z),\\
P_1&=q^{1/4}[z^0](z+s^{-1/2}+z^{-1})
          \prod_{h=1}^\infty F(q^hz)F(q^h/z).
\end{aligned}
\tag{4.4}
$$

In terms of these two numbers, the coefficient is

$$
\boxed{\;
K_N=\frac{1-q}{2(1+q)\sqrt{s}\,P_{[N-1]}}
\left(\sum_{j\in\mathbb Z}
\frac{q^{(j-N/2)^2/2}}{P_{[N-2-j]}P_{[j]}}\right)^{-1}.
\;}
\tag{4.5}
$$

For odd $N$, the product in the denominator is always $P_0P_1$. For even lengths, the two sets of lattice points exchange roles according to the parity of $N/2$, giving the dependence on the length modulo 4. The sum converges absolutely in every case. Below we take limits with $N\bmod4$ fixed.

In fact, the least period is 4. Write $G(z)=\sum_r g_r z^r$ for the product inside the constant-term operator in the first line of (4.4). The identity $F(x)=x^2F(x^{-1})$ gives $G(qz)=q^{-1}z^{-2}G(z)$. In (4.4), $P_1$ also equals $q^{1/4}[z^0]zG(q^{1/2}z)=q^{-1/4}g_{-1}$, so $g_r=P_{[r]}q^{r^2/4}$. At $z=-q^{1/4}$, pairing the terms $r=2l$ and $r=-2l-1$ gives

$$
0<G(-q^{1/4})=(P_0-P_1)\sum_{l\in\mathbb Z}q^{l^2+l/2}.
$$

Positivity follows from $F(-x)>0$ for each factor and absolute convergence of the product. Thus $P_0>P_1$. Moreover, $\sum_{r\in\mathbb Z}(-1)^r q^{r^2/2}>0$, as follows, for example, by applying Poisson summation to a Gaussian. Substitution into (4.5) gives $K_{4a}>K_{4a+2}$, ruling out period 2.

### 4.2 The invariant sequence of steps and arc labels

Skip the flat steps and match the other letters by the stack rule. Each arc carries the same three color subspaces as in the Fredkin calculation. The distinction here is that a peak can disappear. To see which arcs survive, use the following basis for the two endpoint colors.

* The vector $e=s^{-1/2}\sum_a|aa\rangle$.
* The $s-1$ directions perpendicular to $e$ in the same-color subspace.
* The different-color basis vectors $|ab\rangle$ with $a\ne b$.

We call the last two classes marked. Equation (4.1) gives three rules for the local action.

1. Exchanging a flat step with a nonflat step only moves an endpoint. The matching and the labels remain unchanged.
2. The coupling of an adjacent peak to $00$ is nonzero only in the span of $e,00$. On this two-dimensional space, the local term is $[e-\sqrt{s}t\,00]/(1+t^2)$. An adjacent marked peak has penalty energy $1/(1+t^2)$ in the orthogonal same-color sector and $1$ in the different-color sector.
3. An unmatched step can never disappear. A marked arc cannot disappear either. No arc enclosing it can contract to an adjacent peak, so all such outer arcs also persist.

Call the unmatched steps, the endpoints of marked arcs, and the endpoints of all arcs enclosing them fixed letters. Their relative order and color labels are fixed, although their positions may change. Delete the flat steps and all matched pairs outside this list. The resulting ordered word with labels is invariant. Indeed, a new arc comes from two adjacent flat steps, so it is unmarked and contains no preexisting fixed letter. The reverse operation can remove only an arc of this kind. No remaining arc can span a fixed letter, since it would then span an unmatched step, cross a fixed arc, or enclose a mark. Thus the intervals between consecutive fixed letters and at the two ends are filled by ordinary paths in $\mathcal M_l$, with each pair in the state $e$. Conversely, every such filling preserves the same fixed word. We call this invariant word, with its ordered color labels, the skeleton of the path.

Each fixed word defines a separate problem on shapes. In any gap, start with the innermost arcs of the ordinary path, move the flat steps out of each arc, and convert the resulting peak into $00$. Repeat until only flat steps remain. Flat steps can then cross any fixed letter, so the graph for a fixed word is connected. When there are no fixed letters, the zero mode with positive weights constructed in the next section is unique. If there are fixed letters, we can expose an innermost mark, push the first unmatched $d$ to the left end, or use the reflected construction for $u$. The block therefore contains a positive penalty and has no zero mode. Compression to hard boundary conditions creates no additional zero modes.

### 4.3 Weights and counting near a single mountain

On the entire graph of shapes for a fixed word, let $p$ count only removable matched pairs and let $A$ be the signed area starting from height 0. Take the weight $w=s^p q^{-A}$, allowing a common multiplicative constant in each block. Writing the amplitude as $\sqrt w f$ gives the squared norm $\sum w|f|^2$. By (4.1), the quadratic form for each move is the squared difference of the function values at its endpoints times the conductance. If $v$ is the endpoint with smaller area, then

$$
c=\begin{cases}
 w(v)/(1+q), &\text{exchange of a flat and a nonflat step},\\
 s\,w(v)/(1+q),&00\longleftrightarrow ud .
\end{cases}
\tag{4.6}
$$

Both types of edges change the area by 1. The second type also changes the number of removable pairs. The diagonal penalties are multiplied by $w|f|^2$ as usual.

We now prove (4.4). A balanced word of length $l$ has step values $\sigma_i\in\{1,0,-1\}$, so $A=\sum_{i=1}^l((l+1)/2-i)\sigma_i$. Relative to the highest mountain, the loss at each site to the left of the center is $(1-\sigma_i)|(l+1)/2-i|$, and the loss at each site to the right is $(1+\sigma_i)|(l+1)/2-i|$. The highest mountain is

$$
T_l=u^{\lfloor l/2\rfloor}0^{l\bmod2}d^{\lfloor l/2\rfloor},
\qquad A(T_l)=\lfloor l^2/4\rfloor .
$$

Each flat step contributes an additional factor $s^{-1/2}$. Use $z$ to track the total deviation of step values on the left from all up-steps minus the total deviation on the right from all down-steps. For even lengths, the condition that the step values sum to zero selects exactly the constant term. For odd lengths we must also include the central step, which gives $z+s^{-1/2}+z^{-1}$. Since $l^2/4$ exceeds the maximum area by $1/4$, we also obtain a factor of $q^{1/4}$.

Dropping the nonnegativity condition gives the corresponding finite products. The products converge absolutely on $|z|=1$ and all their coefficients are nonnegative. Consider any configuration whose deviations occur only within a finite distance of the center and whose step values sum to zero. Adding sufficiently many initial letters $u$ and final letters $d$ puts it in $\mathcal M_l$. Thus nonnegativity does not change the limit, and $Z_l$ is uniformly bounded above and bounded away from zero for both parities. Write $P_{\eta,L}$ for the limiting weight when deviations are allowed only at distance at most $L$ from the center. Then $P_{\eta,L}\uparrow P_\eta$. In particular, for any fixed $J$, the total weight of words whose initial run of $u$ or final run of $d$ has length at most $J$ tends to zero as the word length grows.

### 4.4 Conductances across one unmatched step

We first work in a block with exactly one unmatched $d$ and no marks. Set $m=N-1$. The shape is $A d B$ with $|A|=k,\ |B|=j=m-k$. Here and below we measure lengths in sites. The left boundary penalty applies when $k=0$. For any fixed coefficient $\beta>0$ of this penalty, denote the lowest energy by $\lambda_N(\beta)$. Removing the constant area contribution of the separator itself, choose the normalization

$$
w(A d B)=q^{(k/2+1)j}w_k(A)w_j(B).
\tag{4.7}
$$

This follows because the baseline of the right segment is one unit lower and $m^2/4-k^2/4-j^2/4=kj/2$. The total weight of the block is $P_{[m]}+o(1)$. The layers other than $k=m$ have total weight $O_{s,t}(m q^{(m+1)/2})$, since $1\le j\le m$ implies $(k/2+1)j\ge(m+1)/2$.

The only move from layer $k$ to layer $k-1$ is

$$
H_0=X\,0\,d\,Y\quad\longleftrightarrow\quad L_0=X\,d\,0\,Y,
\quad |X|=i=k-1,\quad |Y|=j=m-k.
\tag{4.8}
$$

After removing the contribution of the separator itself, the area at the lower endpoint is $A(X)+A(Y)-j-1$. By (4.6), the conductance is

$$
\begin{aligned}
 c_{X,Y}&=a_k\,w_i(X)w_j(Y),\\
 a_k&=\frac{q^{m^2/4-i^2/4-j^2/4+j+1}}{(1+q)\sqrt s}
 =\frac{\rho_N}{(1+q)\sqrt s\, b_k},\qquad b_k=q^{(j-N/2)^2/2}.
\end{aligned}
\tag{4.9}
$$

Since $i+j=N-2$, the last equality follows by completing the square. This gives both the quadratic and linear terms in (4.2). The factor $1/\sqrt s$ arises because the site crossing the separator is a flat step and carries no color of its own.

Move the flat step in $H_0$ to the left across $r$ consecutive letters $d$ to obtain $H_r$. Move the flat step in $L_0$ to the right across $r$ consecutive letters $u$ to obtain $L_r$. The conductances at step $r$ on the two sides are $c_{X,Y} q^{-r}$ and $c_{X,Y} q^{1-r}$, respectively. Taking $J$ steps on each side gives a total series resistance of $R_J/c_{X,Y}$, where

$$
R_J=1+\sum_{r=1}^J(q^r+q^{r-1})\longrightarrow 2/(1-q).
\tag{4.10}
$$

### 4.5 A lower bound from disjoint paths

#### 4.5.1 Replacing the function on each layer by its value at the mountain

We can rearrange any ordinary path of length $l$ into $T_l$ using $O((l+1)^3)$ internal moves. During the rearrangement, the area never falls more than $3l+3$ below its initial value, and the number of pairs $p$ never falls more than 1 below its initial value. We proceed as follows.

* If there are at least two flat steps, choose two consecutive ones in the subsequence of flat steps. Move the lower one next to the higher one. It crosses only nonflat steps, with a temporary loss of at most $l$ and no net loss of area on arrival. Convert $00$ into a peak, increasing the area by 1. Repeat until at most one flat step remains.
* Temporarily move the remaining flat step, if any, to the far left at a cost of at most $l$. Recursively rearrange the remaining Dyck word into a single mountain by splitting at the first return. To merge adjacent mountains, transfer a pair from the summit of the smaller to the summit of the larger. The area drops by at most $l$ during the transfer and increases overall. To move an adjacent peak past a single letter using (4.1), first turn the peak into $00$, move the flat steps past the letter one at a time, and convert them back into a peak. The intermediate area falls at most 1 below the smaller of the two endpoint areas of this exchange. Finally, move any remaining flat step to the summit.

Within each layer, rearrange the two segments in succession. Each attains its maximum area at the endpoint. Write $F_k=f(T_k d T_{m-k})$. Using (4.6) to sum the differences along the path and then squaring costs at most the square of the path length times $C_{s,t}q^{-3m-3}$. There are at most $(m+1)3^m$ starting words, so

$$
\sum w(A d B)|f(A d B)-F_k|^2
 \le C_{s,t}(m+1)^7 3^m q^{-3m}\,\mathcal E(f).
\tag{4.11}
$$

The same argument applies to a single balanced interval. Subtracting the weighted mean gives a squared error no larger than subtracting the value at the specified mountain. Thus the positive gap of the block without fixed letters is at least $\exp[-O_{s,t}(N)]$.

#### 4.5.2 Energy cost of moving one flat step across the separator

Take a positive unit vector of energy $O_{s,t}(\rho_N)$. Taking absolute values cannot increase the energy. If the lowest energy is of higher order, the lower bound holds automatically. By (4.11), the error within each layer tends to zero in the weighted norm. In (4.8), take $X=T_i,Y=T_j$. Move the flat step up the slopes on both sides to the summits, converting two flat steps into a pair whenever they meet. The endpoints of the path are the pairs of single mountains in neighboring layers. The resistance is at most $C_{s,t}/a_k$, since $w_i(T_i),w_j(T_j)$ are uniformly bounded away from zero, (4.10) converges, and (4.6) also controls the final conversion into a peak. Weighted Cauchy–Schwarz along the path gives

$$
|F_k-F_{k-1}|\le C_{s,t}\sqrt{b_k}\sqrt{\mathcal E(f)/\rho_N}.
\tag{4.12}
$$

If edges repeat, summing $c^{-1/2}$ on each side as a geometric series gives the same conclusion. The boundary penalty gives $\beta q^m w_m(T_m)|F_0|^2\le \mathcal E(f)$, so $F_0=o(1)$. The sum $\sum_k\sqrt{b_k}$ is uniformly bounded, so all the function values at the mountains are uniformly bounded as well. By (4.7), (4.11), and normalization,

$$
 F_m=P_{[m]}^{-1/2}+o(1).
\tag{4.13}
$$

Fix $K,J,L\ge1$ and retain the central cuts $\mathcal K=\{1\le k\le m:\ |m-k-N/2|\le K\}$. For each cut, take only $X,Y$ that coincide with the mountain outside a distance $L$ from the center, and follow the finite segment $H_J\to L_J$ of (4.10). For sufficiently large $N$, all these steps exist and distinct paths share no edges. The unique unmatched step determines the edge between layers. An internal edge on the left moves a flat step near the end of $A$. The number of consecutive final letters $d$ determines the step index, and deleting the flat step recovers $X$. The same argument applies to internal edges on the right. Even within a common layer, neighboring cuts use edges in different intervals.

The endpoint values of a finite segment satisfy

$$
 |f(H_J)-F_k|+|f(L_J)-F_{k-1}|
 \le C_{s,t,L}q^{J/2}+o(1).
\tag{4.14}
$$

To prove this, continue moving the flat step along the slope toward the center until it is within distance $L+2$ of the center. By (4.10), the total resistance of the additional steps is at most $C_t q^J/c_{X,Y}$, and $w_i(X)w_j(Y)$ has a positive lower bound depending only on $s,t,L$. At the end of these moves, each segment differs from a single mountain only within distance $O(L+1)$ of its center. Remove equal numbers of initial letters $u$ and final letters $d$, leaving a short balanced word of length $O(L+1)$. Retaining an extra $2L+4$ sites on each side of the region of deviations ensures that the short word remains nonnegative, since the sum of the absolute deviations of the step values is bounded and each segment remains balanced. More directly, if the region of deviations has length $b$, it suffices to keep $b$ up-steps on the left and as many down-steps on the right. Apply the rearrangement of Section 4.5.1 to the short word. The number of extra steps and the losses in area and pair count depend only on $L$. The total resistances of these edges on the two sides are at most constant multiples of $q^{-(k/2+1)j}$ and $q^{-((k-1)/2+1)(j+1)}$, respectively. In a fixed central window, both tend to zero after multiplication by $\rho_N$, since the difference of the exponents is $N/4+O_K(1)$. This proves (4.14). The extensions serve only to compare function values, so they may overlap.

#### 4.5.3 Summing the contributions

Apply (4.10) to each of the edge-disjoint finite paths, substitute (4.14), and sum using (4.9). This gives

$$
\frac{\mathcal E(f)}{\rho_N}\ge
\frac{1}{(1+q)\sqrt{s}\,R_J}
\sum_{k\in\mathcal K}
 \frac{P_{[i],L}P_{[j],L}}{b_k}|F_k-F_{k-1}|^2
-O_{s,t,K,L}(q^{J/2})-o(1).
\tag{4.15}
$$

Let $k_-,k_+$ be the endpoints of the window. Another application of Cauchy–Schwarz bounds the sum from below by

$$
\frac{|F_{k_+}-F_{k_- -1}|^2}
{\displaystyle\sum_{k\in\mathcal K} b_k/(P_{[i],L}P_{[j],L})}.
$$

By (4.12), the sum of the increments in the two discarded tails is bounded by $C_{s,t}\sum_{k\notin\mathcal K}\sqrt{b_k}$, which tends to zero uniformly as $K\to\infty$. Taking the limits in the order $N\to\infty,\ J\to\infty,\ L\to\infty,\ K\to\infty$ and using (4.13) gives

$$
\lambda_N(\beta)\ge (K_N-o(1))\rho_N .
\tag{4.16}
$$

### 4.6 A trial function attaining the exact coefficient

In the same window, set

$$
 S_K=\sum_{k\in\mathcal K}\frac{b_k}{P_{[i]}P_{[j]}},
\qquad
\delta_k=\frac{b_k}{P_{[i]}P_{[j]}S_K}\quad(k\in\mathcal K).
$$

Set $\delta_k$ to zero outside the window and outside the range of layers. Let $G_k=\sum_{l\le k}\delta_l$. Define

$$
 x_r=R_J^{-1}\sum_{h=r+1}^J q^h,\qquad
 y_r=R_J^{-1}\sum_{h=r+1}^J q^{h-1}\qquad (r\ge0),
$$

An empty sum is zero. Let $a(A)$ count the consecutive final letters $d$ and $b(B)$ the consecutive initial letters $u$, with value 0 for the empty word. On layer $k$, set

$$
 g(A d B)=G_k-\delta_k x_{a(A)}+\delta_{k+1}y_{b(B)} .
\tag{4.17}
$$

This function takes values between 0 and 1. It is identically zero at $k=0$ and identically 1 at $k=m$, so its squared norm tends to $P_{[m]}$. It satisfies the hard boundary conditions directly. We first hold $K,J$ fixed in the estimates below. All relevant layers are in the central window or adjacent to it.

**Moves of the separator.** On the edge in (4.8), the function value at the higher endpoint minus that at the lower endpoint is

$$
\delta_k(1-x_0-y_0)+\delta_{k+1}y_{b(Y)}+\delta_{k-1}x_{a(X)} .
$$

By the tail estimate following (4.4), the last two terms are nonzero only on words that still have a short initial or final run after the flat step is removed. Their total conductance is $o(\rho_N)$. The total conductance for the main term is $a_k Z_i Z_j$.

**Changes in the final run of the left segment.** Only $0d\leftrightarrow d0$ and $ud\leftrightarrow00$ can change the length of the final run of $d$. For the first type, an edge between run lengths $r$ and $r-1$ moves a flat step along the final run of $d$ in $X$, where $1\le r\le J$ and $a(X)\ge r$. Its conductance is $c_{X,Y}q^{-r}$. For the second type, the lower endpoint has the form $U00d^{r-1}dY$, where the last explicitly displayed $d$ is the separator. Deleting the second flat step yields $X=U0d^{r-1}$, so $a(X)=r-1$. By (4.6), the conductance of this conversion edge is $s q^{-r}c_{X,Y}$. The extra factor $s$ is fixed and the weight of short final runs tends to zero. The combined conductance of the two types of edges is therefore

$$
 a_k q^{-r}(P_{[i]}P_{[j]}+o(1)).
$$

For both types, the squared difference of the function values is $\delta_k^2(x_r-x_{r-1})^2$.

**Changes in the initial run of the right segment.** Reflect the argument on layer $k-1$. The exchange edge has conductance $c_{X,Y}q^{1-r}$ with $b(Y)\ge r$. For a peak conversion, the right word at the lower endpoint is $u^{r-1}00U$. Deleting one flat step gives $Y=u^{r-1}0U$, so $b(Y)=r-1$. The conductance is $s q^{1-r}c_{X,Y}$, and this contribution is again negligible. The total conductance is $a_k q^{1-r}(P_{[i]}P_{[j]}+o(1))$ and the squared difference is $\delta_k^2(y_r-y_{r-1})^2$. Terms within a layer that leave both run lengths unchanged contribute zero energy to (4.17).

Using $1-x_0-y_0=1/R_J$ and summing the three classes gives

$$
\begin{aligned}
\mathcal E(g)
&=\sum_{k\in\mathcal K}a_k P_{[i]}P_{[j]}\delta_k^2
\left[\frac1{R_J^2}+\sum_{r=1}^J\frac{q^r+q^{r-1}}{R_J^2}\right]+o(\rho_N)\\
&=\frac{\rho_N}{(1+q)\sqrt{s}\,R_J S_K}+o(\rho_N).
\end{aligned}
\tag{4.18}
$$

Divide by the squared norm, first take $N\to\infty$, and then let $J,K$ tend to infinity. This gives the upper bound matching (4.16).

### 4.7 From one unmatched step to the full spectrum

First take unit penalties at both ends. Suppose the invariant word contains exactly $D$ fixed letters. By (4.16), (4.18), and strict positivity in each finite block, for $\beta_0=1/(1+t^2)$ we have

$$
\min_{1\le l\le N-1}\lambda_l(\beta_0)\ge c_{s,t}\rho_{N-1}.
\tag{4.19}
$$

If $D\ge2$ and there is a mark, choose a marked arc containing no other mark. Its endpoints are consecutive in the fixed word. Let $A$ be the ordinary path inside it and $B$ the ordinary path immediately following its right endpoint, extending up to the next fixed letter or the end of the chain. In the chosen basis for arc colors, freeze the left endpoint and everything to its left, as well as the shapes and labels after $B$. Retain the color factor of the entire marked arc. Keep all two-site terms within $A\,\underline d\,B$ and the penalty for the mark when $A$ is empty. This block is precisely the problem with one unmatched step, of length $l\le N-D+1$ and penalty coefficient at least $\beta_0$. The internal exchange $0\underline d\leftrightarrow\underline d0$ moves only the right endpoint and allows the lengths of the two segments to change, so the entire problem with one unmatched step is retained. Blocks with different frozen data are orthogonal, and each discarded projector is positive semidefinite.

If there are no marks, all fixed letters are unmatched steps, with a run of $d$ followed by a run of $u$, either of which may be empty. If a $d$ occurs, take the first $d$ and the two adjacent ordinary paths on either side. Make the same block decomposition using the left boundary penalty. Otherwise use the reflected construction. Thus the lower bound (4.19) applies to all blocks with $D\ge2$. The estimate following (4.11) excludes the positive-energy part of the block with $D=0$ from this low-energy range.

The case $D=1$ gives exactly $2s$ independent blocks. It remains to show that the second eigenvalue of each block is at least $c_{s,t}\rho_{N-1}$. Impose the single linear constraint $f(T_m d)=0$ in a down-step block and its reflection in an up-step block. Equation (4.12) holds for arbitrary energies. Since $F_m=0$ and the Gaussian sum is bounded, $|F_k|^2\le C_{s,t}\mathcal E/\rho_N$ for every layer. Using the layer weights in (4.7) and then (4.11) gives

$$
\|\psi\|^2\le C_{s,t}
\left[(m+1)^7 3^m q^{-3m}+\frac{m q^{(m+1)/2}}{\rho_N}\right]\mathcal E
\le C'_{s,t}\rho_{N-1}^{-1}\mathcal E .
$$

Here $\rho_N/\rho_{N-1}=q^{N/4+3/8}$. By the min–max principle, at most one eigenvalue in each block can lie below this bound. Equations (4.16)–(4.18) show that each block has exactly one such eigenvalue. With unit penalties the blocks are equivalent under color permutations and reversal combined with interchange of up- and down-steps. Hence the first positive eigenvalue has multiplicity exactly $2s$.

Finally, we give an upper bound for the next energy scale. Take the block $A d B d C$ with two unmatched down-steps and total ordinary length $N-2$. Let $g$ jump from 0 to 1 as $|A|$ crosses the single cut nearest the center in (4.9), replacing $N$ there by $N-1$. Remove the constant area contribution of the second separator as well. When the ordinary segments to the right of the first separator have total length $j$, the normalized total weight contributed by $B d C$ is

$$
 \sum_{l=0}^j q^{((j-l)/2+1)l}Z_{j-l}Z_l .
$$

This sum is uniformly bounded because the extra exponent is at least $l$. The conductance across the cut is therefore computed as in (4.9), with this sum replacing $Z_j$. The weight of $T_{N-2}d d$ gives a positive lower bound on the squared norm, and the quotient is $O_{s,t}(\rho_{N-1})$. The trial vector is orthogonal to all lower blocks.

Increasing the boundary penalties or compressing to hard boundary conditions preserves the zero mode and, by the min–max principle, all lower bounds. Both trial functions above vanish on penalized words, so all upper bounds also survive. Identical boundary conditions at the two ends preserve the equivalence of reflected blocks. This proves the theorem.

### 4.8 Dependence on size and color number

The Fredkin bound was uniform in $s$. In the Motzkin calculation the error terms may depend on the fixed number of colors and on $t>1$, with no uniformity as $t\downarrow1$ or $s\to\infty$. The restriction to sufficiently large sizes is essential. For example, with hard boundary conditions at $N=2$, the states $u^a0$, $0d^a$, and the orthogonal complement of the equal-amplitude state among same-color peaks all have energy $1/(1+t^2)$, with total multiplicity $3s-1$. The proof makes no general claim about the ordering of the lowest excitations at all small sizes.

<a name="sec-5"></a>

## 5. Neutral Motzkin excitations and half-chain entropy

Each of the $2s$ blocks contributing to the lowest Motzkin level has one unmatched step and a nonzero magnetization in one color. Removing these states by imposing zero magnetization in each color raises the first excitation to the next scale. The structure of this excitation also determines how much entanglement the two ends of the chain share. [Logarić et al., Fig. 2 and Section II.3](https://arxiv.org/html/2610.32037v1#S2.SS3) observed a volume law numerically in this sector. We compute the constant term as well as the extensive term, and use the same excited-state vector to bound the energy variance under the local Hermitian deformation in their Eq. (20).

### 5.1 Gap and eigenstates at zero magnetization in each color

Let $H_0$ be the [Motzkin Hamiltonian](#sec-4) with unit boundary penalties and fixed $s\ge2$, $t>1$. We retain the Motzkin scale $\rho_l=q^{l^2/8+l/2+1/4}$ and the period-four coefficient $K_l$ from Eq. (4.5) above. Write $\Omega_N$ for the normalized ground state. The color charges and their joint neutral subspace are

$$
Q_a=\sum_i\bigl([u^a]_i-[d^a]_i\bigr),\qquad
\mathcal H_{\rm neu}=\bigcap_a\ker Q_a .
$$

The Hamiltonian $H_0$ preserves this subspace. Write $\delta_N$ for its smallest positive eigenvalue there. All entropies below use natural logarithms.

**Theorem.** For all sufficiently large $N$, the multiplicity of $\delta_N$ is exactly $s-1$, and

$$
\delta_N=(2K_{N-1}+o(1))\rho_{N-1}.
\tag{5.1}
$$

With $N$ denoting the total number of sites, (5.1) gives $\delta_N/(8Ns\,t^{-N^2/3})\to\infty$, which is incompatible with the bound as quoted in [Logarić et al., Eq. (19)](https://arxiv.org/html/2610.32037v1#S2.E19). The cited result of [Levine and Movassagh, Theorem 1](https://arxiv.org/pdf/1611.03147#page=13) uses the half-chain length $n$, so for $N=2n$ its upper bound is $4Ns\,t^{-N^2/12}$. The [comparison of length conventions](../../supplementary/Motzkin-chain/文献核对.md) gives the conversion explicitly.

Each normalized first excited state is represented by a unit vector $\alpha\in\mathbb C^s$ satisfying $\sum_a\alpha_a=0$. With an appropriate choice of global phase,

$$
\left\|\psi_{N,\alpha}-\sum_{a=1}^s\alpha_a
 |u^a\rangle_1\,|\Omega_{N-2}\rangle_{2,\ldots,N-1}\,|d^a\rangle_N\right\|
 \le C_{s,t}\,e^{-c_t N}.
\tag{5.2}
$$

Let $S$ be the von Neumann entropy of the first half of the chain and $\mathsf H$ the Shannon entropy. Then

$$
 S(\psi_{N,\alpha})=S(\Omega_N)-\log s+\mathsf H((|\alpha_a|^2)_a)+o(1)
 =\lfloor N/2\rfloor\log s+O_{s,t}(1).
\tag{5.3}
$$

Section 5.5 gives a convergent expression for the constant term. In particular, **for $s=2$ the first excited state in this sector is unique, and the difference between its half-chain entropy and that of the ground state tends to zero**. Its color coefficients at the two ends are $(1,-1)/\sqrt2$. The first excitation on the full Hilbert space has one unmatched step and lies outside this sector.

### 5.2 Exclusion of other neutral sectors

Apply the arc decomposition in Section 4.2 of the Motzkin gap calculation. After we delete the flat steps and all unmarked pairs that can be converted into flat steps, the directions, labels, and order of the remaining letters are fixed. There are two kinds of single marks. A different-color state $|ab\rangle$ has charge $\mathbf e_a-\mathbf e_b$, and an orthogonal same-color direction $\sum_a\alpha_a|aa\rangle$ has zero charge. When the marked pair forms a peak, the latter direction has penalty coefficient $\beta_*=1/(1+t^2)$. Let $D$ count the fixed letters.

* In the block with $D=0$, every energy apart from the unique zero mode is at least $\exp[-O_{s,t}(N)]$ by the rearrangement estimate (4.11). A block with $D=1$ has one nonzero color charge.
* For $D\ge3$, the block decomposition in Section 4.7 of the same calculation gives an energy of at least $c_{s,t}\rho_{N-2}$ in every block.
* For $D=2$ with two unmatched steps, neutrality requires the directions $d,u$ in that order and the same color for both. Write the word as $A d B u C$. If $C$ is empty, the last site incurs a unit penalty. For nonempty $C$, fix $uC$ and retain the left segment $A d B$ and the penalty at the first site. The segment has length at most $N-2$, so the lower bound is again $c_{s,t}\rho_{N-2}$. We may discard the positive semidefinite projectors between groups.

Only one class remains. It has a single marked pair with no enclosing arc, and its mark lies in the orthogonal complement of the equal-amplitude vector in the same-color subspace. The matrix is identical for every basis direction. As in the singly marked Fredkin sector, the shapes are

$$
L\,\underline u\,A\,\underline d\,R,\qquad
|L|=i,\quad |A|=k,\quad |R|=j,\qquad i+k+j=m=N-2 .
\tag{5.4}
$$

Each of the three ordinary words may be empty. In this block the marked pair cannot turn into flat steps and incurs a penalty only at $k=0$. Below we measure all lengths in sites.

### 5.3 The two endpoint contributions

Suppose a unit vector in this block has energy $O(\rho_{N-1})$. Fix $L\underline u$ and retain all projectors in $A\underline d R$ together with the penalty for the mark. For $i>0$ this gives the problem with one unmatched step on a chain of length at most $N-2$. Consequently,

$$
 \Pr(i>0)+\Pr(j>0)\le C_{s,t}\,\rho_{N-1}/\rho_{N-2}.
\tag{5.5}
$$

Reflection gives the second term. The right-hand side is exponentially small.

In the block decompositions below, we discard the entire quadratic form of each projector connecting different groups, including its diagonal contribution. The block with $i=0$ then coincides with the problem with one unmatched step, length $N-1$, and left boundary penalty $\beta_*$. The block with $j=0$ is its reflection. The two blocks share edges only within the layer $i=j=0$. Halving the conductances in this layer in each block ensures that the sum of the two quadratic forms is at most the original form. After halving, the lowest energy of the problem with one unmatched step is still $(K_{N-1}+o(1))\rho_{N-1}$. Indeed, the rearrangement, resistance, and endpoint estimates (4.11), (4.12), and (4.14) for one unmatched step lose at most a constant factor. The final lower bound in (4.15) sums only over edges in the central window and avoids the layer with halved conductances entirely. The upper bound follows directly by monotonicity of the energy. By (5.5), the sum of the squared norms in the two blocks is $2-o(1)$, giving the lower bound in (5.1).

For the matching upper bound, take the trial function $\phi$ for one unmatched step from Eq. (4.17), with total length $N-1$ and initially fixed $K,J$. Let a star denote reversal followed by interchange of $u,d$. Set $b=\lceil m/4\rceil$ and take

$$
 g=\mathbf1_{\{k\ge b\}}\,
     \phi(LA\,d\,R)\,\phi(R^*A^*\,d\,L^*).
\tag{5.6}
$$

The first factor deletes the left endpoint of the marked arc. The second deletes the right endpoint and reflects the word. Both factors equal 1 when $i=j=0$. Using the balanced-path weights $w_l$ in Eq. (4.3), normalize the weights of the shapes in (5.4) as

$$
 w=q^{(k/2+1)(i+j)+ij/2} w_i(L) w_k(A) w_j(R)
   =q^i w_{\rm one}(LA\,d\,R),
\tag{5.7}
$$

Here $w_{\rm one}$ is the one-defect weight in Eq. (4.7). The first equality follows because the interior is one unit higher than the exterior, and the second uses $A(LA)=A(L)+A(A)$. Thus the squared norm is at least $Z_m\to P_{[m]}$. The penalty for a marked peak vanishes on this trial state.

On edges at the cutoff, $k=m/4+O(1)$. If the function is nonzero at one endpoint, then $i,j\le m/2+O_K(1)$ and $i+j=3m/4+O(1)$. Thus $ij\ge m^2/8-O_K(m)$, and the explicit exponent in (5.7) is at least $5m^2/32-O_K(m)$. The partition sums in Eq. (4.3) are uniformly bounded, and both the number of length triples and the number of edges per word grow at most polynomially. The total energy of the cutoff edges is $o(\rho_{N-1})$.

In the retained region, a change in the first factor requires $j=m/2+O_K(1)$ and a change in the second requires $i=m/2+O_K(1)$. Since $k\ge b$, the two cannot occur together. Both factors lie in $[0,1]$, so we can bound the energy separately by the contribution of whichever factor changes.

Consider the first factor. When a flat step crosses the left endpoint of the marked arc, deleting that endpoint leaves the word unchanged by the move. All other edges project to actual two-site edges in $LA\,d\,R$. By (5.7), their conductances are those of the image edges multiplied by $q^i$. For fixed $i$, every image edge has at most one preimage, since the position of the cut in $V=LA$ is then determined. The contribution from $i=0$ is at most the trial energy for one unmatched step. For $i\ge1$, remove the moving flat step as in the conductance count in Section 4.6 of the Motzkin gap calculation. On a peak conversion edge, take the endpoint containing $00$ and delete the designated flat step of the two. If the deleted site lies in the left word, it must be within $O(J+1)$ of its end. Thus the resulting left word still begins with $L$. If its length is $a$, then $a-i\ge b-1$, and the total weight of left words returning to the baseline at site $i$ is

$$
 q^{i(a-i)/2} Z_i Z_{a-i}\le C_{s,t}q^{i(b-1)/2}.
$$

The total weight of the right words is bounded. For a fixed window and depth, the conductance coefficient after removing the flat step is $O_{s,t,K,J}(\rho_{N-1})$, and each remaining shape corresponds to a bounded number of projectors. Multiplying by $q^i$ from (5.7) and summing over $i\ge1$ gives an extra contribution of $O_{s,t,K,J}(\rho_{N-1} q^{(b+1)/2})$. The second factor is symmetric. Apply the trial energy estimate (4.18) for one unmatched step, divide by $Z_m$, and take $N\to\infty$ followed by $J,K\to\infty$. This gives the upper bound in (5.1).

### 5.4 Concentration of the marked arc at the boundaries

The argument in Section 4.2 for a fixed sequence of labels shows that the graph of mark positions is connected. For each fixed direction of the mark, the off-diagonal entries are nonpositive, so the Perron–Frobenius theorem gives a simple lowest eigenvalue. The different directions of the mark have identical shape matrices. Thus the lowest neutral excitation has multiplicity exactly $s-1$.

By (5.5), the norm of the projection outside $i=j=0$ is $O_{s,t}((\rho_{N-1}/\rho_{N-2})^{1/2})$. Within $i=j=0$, retain only the terms internal to $A$. The bound for a balanced interval following Eq. (4.11) gives an energy of at least $\exp[-O_{s,t}(N)]$ on the orthogonal complement of the ground state in the space of unmarked, balanced shapes of this segment. The squared norm of the projection onto that complement is therefore at most $\exp[O_{s,t}(N)]\delta_N$. The only remaining direction is the weighted Motzkin ground state of $A$. Returning to the original color basis gives the color factor $\sum_a\alpha_a|aa\rangle$ for the mark, proving (5.2).

The energy distribution among the bonds will also enter the variance estimate. Let $\mathcal E_{\rm swap}$ be the expectation of the sum of all terms in the original Hamiltonian that exchange a flat step with a nonflat step. In an exact lowest neutral excited state,

$$
\mathcal E_{\rm swap}=(1-o(1))\delta_N.
\tag{5.8}
$$

In the lower bound of Section 5.3, all leading contributions to the problem with one unmatched step come from the short paths in the central window summed in Eq. (4.15). These paths use only exchanges of flat steps. The extensions and rearrangements serve only to control the endpoint values. The short paths for the two restricted blocks lie in their respective central windows and share no edges. Thus the sum of the two exchange energies alone is at least $(2K_{N-1}-o(1))\rho_{N-1}$. The total energy and nonnegativity of all other terms give (5.8). This argument also applies to linear combinations of mark directions, since the sum of exchange terms preserves the label of the mark.

### 5.5 Half-chain entropy and its constant term

At the middle cut, the left segment has length $a=\lfloor N/2\rfloor$ and the right segment length $a+\eta$, where $\eta=N\bmod 2$. Fix the height $h$ at the cut and the ordered string of colors crossing it. Superpose the allowed left and right half-paths separately. Conditional on these data, the halves are independent because areas add. Superpositions with different heights or different color strings are orthogonal on both sides. At fixed height, all $s^h$ weights are equal. In the entropy calculation $D$ denotes the height deficit $a-h$, replacing the earlier count of fixed letters. Write $p_N$ for its ground-state distribution. This Schmidt decomposition gives

$$
 S(\Omega_N)=a\log s+\mathsf H(p_N)-\mathbb E_{p_N}D\log s .
\tag{5.9}
$$

Equation (5.9) separates the entropy of the height itself from the color entropy of the crossing arcs. Each such arc contributes $\log s$ because its endpoints share the uniform equal-color state. In [Section 11](#sec-11) we allow that pair state to vary and obtain different entropies even for chains with identical height distributions.

The products for the two partition sums in Eq. (4.4) also give the limiting distribution of $D$. Set $F(x)=1+s^{-1/2}x+x^2$ and define

$$
 u_r=[z^r]\prod_{h=0}^\infty F(q^{h+1/2}z),\qquad
 v_r=[z^r]\prod_{h=1}^\infty F(q^hz).
$$

Take coefficients with negative indices to be zero. The limiting distributions are

$$
 p^{(0)}_r=\frac{u_r^2}{P_0},\qquad
 p^{(1)}_r=\frac{q^{1/4}v_r(v_{r-1}+s^{-1/2}v_r+v_{r+1})}{P_1}.
\tag{5.10}
$$

The deficit in the sum of step values on the left relative to an all-up path is exactly $D$. For even $N$, the deviation of the right half from an all-down path is also $D$. For odd lengths, the central step lies in the right half. When its value is $1,0,-1$, the deviation of the rest of the right half is $D-1,D,D+1$, respectively. A flat central step contributes an additional factor $s^{-1/2}$. Every configuration in a fixed central window satisfies the nonnegativity condition after sufficiently extending the two ends, so (5.10) gives the pointwise limits.

These power series converge at every fixed positive real argument. Taking $z=2$ to increase the weight of the left-half deficit and using the single mountain to bound the denominator away from zero yields $\sup_N\mathbb E[2^D]<\infty$. Both the mean and the entropy therefore converge. For the entropy, the inequality $-x\log x\le C\sqrt{x}$ gives a uniform tail bound. Thus

$$
 S(\Omega_N)=a\log s+\mathsf H(p^{(\eta)})
                  -\mathbb E_{p^{(\eta)}}D\log s+o(1).
\tag{5.11}
$$

The approximating state in (5.2) has a tensor product structure and entropy $S(\Omega_{N-2})+\mathsf H((|\alpha_a|^2)_a)$. The trace distance between the reduced density matrices is bounded by the norm error in (5.2). By the [finite-dimensional entropy continuity bound](https://arxiv.org/abs/quant-ph/0610146), the entropy error is at most this distance times $a\log(2s+1)$ plus the binary entropy of the distance, which tends to zero. Since $N$ and $N-2$ have the same parity, the constant terms in (5.11) cancel, giving (5.3).

### 5.6 Energy variance under a local Hermitian deformation

Following [Logarić et al., Eq. (20)](https://arxiv.org/html/2610.32037v1#S2.SS3), denote the full bulk term on bond $i$ by $D_i$, use a fixed two-site Hermitian matrix $h$ on every bond, and set

$$
 H_{\rm S}=H_{\partial}+\sum_i D_i h D_i .
$$

For $s>1$, the operator $D_i$ is generally not a projector because the peak terms for the different colors share $00$. By the local color decomposition in Section 4.2 of the Motzkin gap calculation, $0\le D_i\le M I$ with $M=(1+st^2)/(1+t^2)$. Write $B=\|h\|$ and take all expectations below in $\psi=\psi_{N,\alpha}$. Set

$$
 \Phi_c=(|u^c0\rangle-t|0u^c\rangle)/\sqrt{1+t^2},\qquad
 \Psi_c=(|0d^c\rangle-t|d^c0\rangle)/\sqrt{1+t^2}.
$$

Let $b(h)$ be the minimum of $2s$ nonnegative numbers. For each color $c$, the two numbers are

$$
 \sum_{a\ne b,\ a\ne c}|\langle u^a d^b|h|\Phi_c\rangle|^2,\qquad
 \sum_{a\ne b,\ b\ne c}|\langle u^a d^b|h|\Psi_c\rangle|^2 .
$$

If $b(h)>0$, then

$$
 (b(h)-o(1))\,\delta_N
 \ \le\ \operatorname{Var}_\psi(H_{\rm S})\
 \le B^2 M^2(\delta_N^2+4 M\delta_N).
\tag{5.12}
$$

In the space of real symmetric or complex Hermitian matrices with zero diagonal, the exceptional set $b(h)=0$ is a finite union of proper linear subspaces and has Lebesgue measure zero. Each column has at least one allowed row, and the relevant matrix element can be chosen nonzero independently of the diagonal. A hypothesis is needed for a positive lower bound on the variance, as the example $h=0$ shows.

**Upper bound.** Treat the two boundary penalties as separate positive terms and use the common notation $D_i$ for all terms. The boundary penalties annihilate $\psi$. Write $R_i=D_i h D_i$ for bulk terms and $R_i=D_i$ for boundary penalties. We have $|\langle H_{\rm S}\rangle|\le BM\delta_N$ and $\sum_i\|R_i\psi\|^2\le B^2 M^3\delta_N$. Each term overlaps at most two distinct neighbors. Thus the total contribution of the diagonal and overlapping terms in the expansion of the square is at most $3B^2 M^3\delta_N$. For disjoint bulk terms, the inequalities $-BM D_i\le R_i\le BM D_i$ and the disjoint tensor supports give

$$
 |\langle R_iR_j\rangle|\le B^2 M^2\langle D_iD_j\rangle .
$$

Expectations of disjoint terms involving a boundary penalty vanish. In the expansion of $\|H_0\psi\|^2=\delta_N^2$, the distinct overlapping ordered pairs contribute at least $-2\sum_i\|D_i\psi\|^2$. After subtracting the diagonal terms, the sum of the expectations of $D_iD_j$ over disjoint pairs is at most $\delta_N^2+\sum_i\|D_i\psi\|^2\le\delta_N^2+M\delta_N$. Combining these estimates gives the right-hand side of (5.12).

**Lower bound.** Project onto the space where the total magnetization is $\sum_a Q_a=\pm1$ and the full color-charge vector differs from every $\pm\mathbf e_c$. This projection annihilates $\psi$, so the squared norm of the projection of $H_{\rm S}\psi$ is a lower bound on the variance. The two outer factors $D_i$ restrict the two-site types at the input and output, respectively. Every physical word in $\psi$ is correctly colored. The only possible local inputs are $\Phi_c,\Psi_c$ and charge-zero combinations of same-color peaks and pairs of flat steps. If the input charge is zero, an output of exchange type necessarily has total color charge $\pm\mathbf e_c$ and is excluded. If both input and output are of exchange type, the total magnetization can change only by $0,\pm2$.

The remaining transitions are precisely those from exchange inputs to adjacent peaks of different colors. For $\Phi_c\to u^a d^b$, the total color charge is $\mathbf e_a-\mathbf e_b-\mathbf e_c$, and the projection retains the output when $a\ne c$. For $\Psi_c$ the charge is $\mathbf e_a-\mathbf e_b+\mathbf e_c$, and the projection retains the output when $b\ne c$. The operator $D_i$ acts as the identity on all these input and output directions. Each output word has exactly one adjacent peak of different colors. Indeed, the inserted $ud$ cannot form another peak on either neighboring bond, and all other adjacent letters are unchanged. This unique peak determines $i,a,b$, and the color charge then determines the input type and $c$. The contributions are therefore pairwise orthogonal. The projected squared norm is at least $b(h)\mathcal E_{\rm swap}$. Substitution of (5.8) gives the left-hand side of (5.12).

For a deterministic example, take the color indices cyclically and set

$$
 h_*=\sum_c |u^{c+1}d^c\rangle(\langle0d^c|+\langle u^c0|)+\text{Hermitian conjugate}.
$$

The condition $b(h)>0$ is only sufficient. In the output of $h_*$ on $\Psi_c$, the second color is precisely $c$, so $b(h_*)=0$. The conjugate term vanishes on the input. The position and colors of the mismatched peak and the sign of the total magnetization distinguish the remaining outputs. They are pairwise orthogonal even without the color-charge projection above, so $\operatorname{Var}_\psi H_{\rm S}(h_*)=\mathcal E_{\rm swap}/(1+t^2)$.

Set $\hbar=1$. Applying $1-\cos x\le x^2/2$ to the difference of two independent samples from the spectral distribution, scaled by time, gives $1-|\langle\psi,e^{-i\tau H_{\rm S}}\psi\rangle|^2\le \tau^2\operatorname{Var}_\psi H_{\rm S}$. Thus the time required for the fidelity loss to reach any fixed positive value is bounded below by a quantity of order $\delta_N^{-1/2}$. The variance determines the initial curvature and gives this lower bound. It establishes neither a matching upper bound on the actual relaxation time nor exponential decay of the fidelity at long times.

<a name="sec-6"></a>

## 6. Arc spans and low-energy states in the critical window

The fixed-$t$ proofs compare a low-energy vector with its value at a single mountain in each interval. Their constants involve partition sums that grow without bound as $q=t^{-2}$ tends to one from below. In the critical window we keep the decomposition into intervals but allow their shapes to fluctuate. The fraction of the total squared arc span carried by one interval gives a first variational bound. The estimates on the interval lengths will also enter the sharper construction with several arc scales.

### 6.1 Uniform variational bounds for open chains

Use the same local bases, color terms, and boundary penalties as for the [Fredkin chain](#sec-2) and [Motzkin chain](#sec-4) above. For either model let $N$ denote the total number of sites and $\Delta_N$ the first positive eigenvalue on the full Hilbert space. Fredkin requires even $N$. We take $N$ sufficiently large and consider first $t=1$, then $|\log t|\le A_0N^{-3/2}$ for fixed $A_0$.

**Theorem 6.1.** For any fixed number of colors $s\ge1$, both chains satisfy
$$
\boxed{\quad \Delta_N\le C_s N^{-3}.\quad}
\tag{6.1}
$$
This bound holds for unit boundary penalties, for arbitrary positive boundary penalty strengths, and for compression to the subspace satisfying the hard boundary conditions. When $s\ge2$, the first positive energy is at most $C_s N^{-3}$ even on the subspace where the numbers of up-steps and down-steps agree separately for each color. For every fixed $A_0<\infty$, all these bounds hold uniformly for $|\log t|\le A_0 N^{-3/2}$, with constants that may depend on $A_0,s$.

**Theorem 6.2.** Fix $R>0$. Suppose that $1\le r\le R\sqrt N$, with $r$ even in the Fredkin case. In the subspace with exactly $r$ unmatched down-steps and no unmatched up-steps, each prescribed color sequence of the unmatched steps admits a normalized trial state satisfying
$$
 \langle H\rangle\le C_{s,R,A_0}\, r N^{-3}.
\tag{6.2}
$$
The same bound holds in the reflected sector where all unmatched steps point up. Thus, for $s\ge2$, at least $\exp(c_s\sqrt N)$ positive eigenvalues, counted with multiplicity, are at most $C_{s,A_0}N^{-5/2}$. For a single color, the count is at least $c\sqrt N$. For each fixed $k$, the $k$th positive eigenvalue is $O_{k,s,A_0}(N^{-3})$. These statements hold for all sufficiently large $N$. The constants need not be uniform as $R$ or $A_0$ tends to infinity.

If the full spectral gap has the form $\Delta_N=N^{-z+o(1)}$, then (6.1) implies $z\ge3$. We do not assume the existence of a power law or prove that $z=3$. The full spectral gap with boundary penalties, the gap at zero magnetization in each color, and excitations at specified momenta on a periodic chain require separate statements.

#### Arc spans as a measure of block size

An unmatched step acts as a separator between two balanced paths, often one large and one small. A local move can shift the separator by one or two sites while leaving large families of nested parentheses intact. We measure a block by its length plus the sum of the squared spans of its matching arcs. Moving a separator transfers only a flat step or a pair of adjacent parentheses, so its effect on this sum is bounded. A substantial change in the relative sizes of two large blocks requires changes in many long arcs as well. The energy estimate below combines local changes in long arcs with the probability that several large blocks occur simultaneously.

### 6.2 Positive and negative moments for a balanced block

Let $X$ be a path of $\ell$ steps that starts at 0, stays nonnegative, and returns to 0. Fredkin paths use only $u,d$, while Motzkin paths also allow $0$. Suppress the colors and put each matched pair in the normalized equal-amplitude superposition of same-color assignments. Under the uniform measure on colored paths, the resulting shape has weight $s^{p(X)}$, where $p(X)$ is the number of matched pairs. Let $W_\ell$ be the sum of these weights. Set
$$
 \Lambda=2\sqrt s+\mathbf1_{\rm Motzkin},
 \qquad \Pr(\xi=1)=\Pr(\xi=-1)=\sqrt s/\Lambda ,
$$
and assign the remaining probability to a zero step. Then $W_\ell/\Lambda^\ell$ is the probability that the walk with independent increments forms a nonnegative bridge of this length. For Fredkin, we consider only admissible even lengths. Define
$$
 G(X)=\ell+\sum_{\alpha\subset X}d_\alpha^2,\qquad
 d_\alpha=\text{right endpoint index}-\text{left endpoint index}+1,
\tag{6.3}
$$
where the sum runs over all matching arcs. Set $G=0$ for the empty word.

**Lemma 6.1.** For every fixed $p>0$,
$$
 W_\ell/\Lambda^\ell\asymp_s(1+\ell)^{-3/2},\qquad
 \sup_{\ell\ge1}\mathbb E_\ell
 \left[\left(\frac{G}{\ell^{5/2}}\right)^p+
 \left(\frac{\ell^{5/2}}G\right)^p\right]<\infty .
\tag{6.4}
$$
Here $\mathbb E_\ell$ denotes expectation conditional on the path being balanced. If we multiply the shape weights by $\exp(\theta A(X))$, the ratio of the tilted partition function to its untilted value is uniformly bounded above and away from zero for $|\theta|\ell^{3/2}\le C$. The moment bounds in (6.4) also hold uniformly in this range. Here $A(X)$ is the area of the path.

**Proof.** Write $p_a(x)$ for the endpoint probability of the walk with independent increments. By reflection at the first visit to $-1$, the probability of going from 0 to a nonnegative $x$ while staying nonnegative is $K_a(0,x)=p_a(x)-p_a(x+2)$. Thus
$$
 \sum_{x\ge0}K_a(0,x)\le C_s(1+a)^{-1/2},\qquad
 \sup_{x\ge0}K_a(0,x)\le C_s(1+a)^{-1}.
\tag{6.5}
$$
The sum in the first bound telescopes to $p_a(0)+p_a(1)$. For Fourier inversion, the characteristic function of a step is $\varphi(u)=1-2p_+(1-\cos u)$, where $p_+=\sqrt{s}/\Lambda$. On $[-\pi,\pi]$, the modulus $|\varphi|$ attains 1 only at 0 and, in the absence of flat steps, at $\pm\pi$. It admits a Gaussian upper bound near each such point. In the second bound the integrand has the additional factor $1-e^{2iu}$, which vanishes to first order at these points. Integration gives both orders in (6.5).

Append a $d$ to a nonnegative bridge of length $\ell$. Every sequence of $\ell+1$ steps with sum $-1$ has exactly one cyclic shift that stays nonnegative until the final step. It begins just after the cumulative height first attains its global minimum. Hence
$$
 W_\ell/\Lambda^\ell=p_{\ell+1}(-1)/((\ell+1)p_+).
$$
For admissible lengths, $p_{\ell+1}(-1)\asymp_s(1+\ell)^{-1/2}$. In the absence of flat steps, this follows from the central binomial coefficient estimate. When flat steps are allowed, condition on the number of nonflat steps. This number has a binomial distribution and, with probability bounded away from zero, is odd and of order $\ell+1$. The same binomial coefficient estimate then applies. Fourier inversion gives the upper bound.

The cyclic shift also yields a tail bound for the maximum height $H$. On the first half of a bridge with sum $-1$, the density of the increment law relative to the independent increment law is bounded by a constant. Indeed, the upper bound on the endpoint probability for the remaining half has the same order as $p_{\ell+1}(-1)$. The same argument applies to the second half read backward. Apply the exponential martingale bound for the maximum of a walk with bounded, mean-zero increments. Since the height after the cyclic shift is at most the range of the original bridge plus 1, we obtain
$$
 \Pr_\ell(H>x\sqrt\ell)\le C_s e^{-c_s x^2}\quad(x\ge0).
\tag{6.6}
$$
The positive moment bounds and the exponential moment bounds for the area follow from $\sum_\alpha d_\alpha=A+p(X)$, $G\le \ell+\ell(A+p(X))$, and $A\le\ell H$.

For negative moments, we need to control the probability that $G$ is small. Under the balanced path law, the probability of any event determined by the increments of the middle segment of approximately $\ell/2$ steps is at most a constant times its probability under independent increments. Indeed, fix the increments of this segment and let $y$ be their net displacement. If the remaining segments on the left and right have lengths $a,b$ of at least $\ell/5$ each, then by (6.5) the probability of completing the bridge is at most
$$
 \sum_{x\ge0} K_a(0,x)K_b(0,x+y)\le C_s \ell^{-3/2}
$$
where we set the kernel to zero for negative endpoints. Dividing by the probability of a nonnegative bridge gives the uniform density bound.

Divide the middle segment into $h$ disjoint subintervals of equal length $l\asymp\ell/h$, discarding the remainder. Take $1\le h\le c\ell$ with the constant chosen so that $l$ is sufficiently large. For the unconstrained walk, the subintervals are independent. On each, the following event has probability at least $p_s>0$. The net rise in the first half is at least $3\sqrt l$, and the minimum displacement in the second half relative to the midpoint is at least $-2\sqrt l$. The central limit theorem gives a positive lower bound on the probability of the first condition, and Kolmogorov's maximal inequality gives one for the second. If the event occurs on any subinterval, then in the full nonnegative bridge there are at least $\lfloor\sqrt l\rfloor$ levels above the starting height of that subinterval at each of which an arc opens in the first half and spans the entire second half. Take the last upcrossing of each such level in the first half. Thus $G\ge c' l^{5/2}$. The density bound for the middle segment gives
$$
 \Pr_\ell\{G<c''(\ell/h)^{5/2}\}\le C_s(1-p_s)^h.
\tag{6.7}
$$
Integrating this tail bound yields all negative moments. More explicitly, $(\ell^{5/2}/G)^{2/5}$ is deterministically bounded by $\ell^{3/5}$, so (6.7) covers its entire nontrivial tail for sufficiently large $\ell$. Small lengths affect only the constants.

Finally, when $|\theta|\ell^{3/2}\le C$, (6.6) gives $\mathbb E_\ell e^{2|\theta|A}\le C_{s,C}$. Jensen's inequality bounds the normalizing factor away from zero, and Cauchy–Schwarz bounds each tilted moment in terms of the untilted moment of twice the order. This proves the lemma.

### 6.3 Block lengths in the presence of many separators

Let $L$ be the total length of $b$ ordinary blocks. At criticality, take the block lengths to be independent random variables $X_i$ with distribution
$$
 \pi_l=\frac{W_l/\Lambda^l}{\sum_{a\ge0}W_a/\Lambda^a},
$$
and then condition on $S_b=\sum_i X_i=L$. The denominator is finite. By (6.4), $\pi_l\asymp_s(1+l)^{-3/2}$ on the admissible lengths. Take $2\le b\le C_0\sqrt L$, let $M=\max_i X_i$, and let $I$ be the index attaining the maximum, choosing the first in case of a tie.

**Lemma 6.2.** The constants depend only on $s,C_0$. For all sufficiently large admissible $L$,
$$
\begin{aligned}
 \Pr(S_b=L)&\asymp bL^{-3/2},\\
 \Pr(X_1\ge 3L/4\mid S_b=L)&\ge c/b,\\
 \mathbb E[M^{-5}\mid S_b=L]&\le C L^{-5},\\
 \mathbb E[M^{-5}\sum_{i\ne I}X_i^{5/2}\mid S_b=L]&\le C bL^{-3}.
\end{aligned}
\tag{6.8}
$$

**Proof.** First require all blocks except one designated block to have length at most $\varepsilon L$. The probability of this event is at least $(1-C/\sqrt{\varepsilon L})^{b-1}$, which is bounded away from zero for fixed $\varepsilon>0$ and sufficiently large $L$. Conditional on this event, the mean total length of the remaining blocks is at most $C b\sqrt{\varepsilon L}$. Choose $\varepsilon$ small enough that their sum is at most $L/4$ with conditional probability at least $1/2$. The probability that the designated block supplies exactly the missing length is at least $cL^{-3/2}$. In the Fredkin case, the missing length is automatically even. The events for distinct choices of the designated block are disjoint, which gives the lower bound in the first line.

Group the possible maxima into ranges $m/2<M\le m$ for $m=L, L/2, L/4,\ldots$, keeping only $m\ge1$. Once we designate a longest block, its length is fixed by the other blocks, and its probability factor is at most $C m^{-3/2}$. The other lengths are all at most $m$ and sum to at least $L-m$. We use the estimates
$$
 \mathbb E[e^{X_1/m};X_1\le m]\le 1+C/\sqrt m,\qquad
 \mathbb E[X_1^{5/2}e^{X_1/m};X_1\le m]\le C m^2 ,
$$
The first follows from $e^x-1\le(e-1)x$ for $0\le x\le1$, and the second follows by direct summation. Thus the total unconditional probability in each group is at most
$$
 C b m^{-3/2}\exp(-L/m+C b/\sqrt m)
 \le C' b m^{-3/2}e^{-L/(2m)} .
\tag{6.9}
$$
Inserting the factor $\sum_{i\ne I}X_i^{5/2}$ costs at most an additional factor $C b m^2$, by applying the second truncated moment estimate above to each of the other blocks in turn. In case of ties we may overcount by summing over all possible choices of a longest block. Summing (6.9) over the dyadic ranges gives the upper bound in the first line. Together with the designated-block construction, this yields the second line. Multiplying by $M^{-5}\le 32m^{-5}$, dividing by the lower bound in the first line, and summing gives the last two lines. Here we used $\sum_m(L/m)^a e^{-L/(2m)}=O_a(1)$ for every fixed $a$. This proves the lemma.

**Small deformations.** The $r$ unmatched steps pointing in the same direction leave $b=r+1$ intervening blocks of total length $L=N-r$. The contribution of the unmatched steps and the block baselines to the total area has absolute value at most $rN$. In the parameter range of the theorem, the resulting factors in the ratio of unnormalized weights are bounded above and away from zero by fixed constants. The internal weight of each ordinary block acquires a factor $e^{\theta A_i}$, where $\theta=\log t$ for Fredkin and $\theta=2\log t$ for Motzkin. To avoid multiplying a separate constant for each block, set $u_i=(X_i/N)^{3/2}$, so that $\sum_i u_i\le1$. Conditional on the lengths, (6.6) and convexity give
$$
 \mathbb E\exp\left(|\theta|\sum_i A_i\right)
 \le 1-\sum_i u_i+\sum_{i:X_i>0}u_i\,\mathbb E\exp(2A_0 A_i/X_i^{3/2})\le C .
\tag{6.10}
$$
Jensen's inequality gives the bound in the other direction. Thus the ratio of the joint law of the lengths to their conditional law at criticality is uniformly bounded above and away from zero. Given the lengths, the blocks remain independent with the tilted laws of Lemma 6.1.

### 6.4 Trial states and local energy

Under the stack matching rule, a word with exactly $r$ unmatched down-steps and no unmatched up-steps has the form
$$
 A_1 d A_2 d\cdots d A_b,\qquad b=r+1.
$$
Fix the ordered color sequence of the unmatched steps and put each ordinary matched pair in the state $s^{-1/2}\sum_a|aa\rangle$. For Fredkin, the three-site terms preserve the colors of whole arcs, and the recoloring terms annihilate the equal-amplitude direction. For Motzkin, the terms relating two flat steps to a peak couple the flat steps only to the equal-amplitude peak direction, with matrix $[e-\sqrt s t\,00]/(1+t^2)$. Thus each color sequence gives an invariant subspace, and we can take the shape weights to be
$$
 \mu(w)\propto s^{\sum_i p(A_i)}e^{\theta A(w)},\qquad \sum_w\mu(w)=1 .
$$
Write the amplitude as $\sqrt{\mu(w)}f(w)$. Each move contributes the squared difference of the function at the two endpoints times a conductance bounded by $C_{s,A_0}$ times the weight at either endpoint. This follows directly from the transformations of the [three-site projectors](#sec-2) and [two-site projectors](#sec-4). We count repeated projectors between the same shapes separately.

Write $g_i=G(A_i)$ and $G_*=\sum_i g_i$, and take the trial function
$$
 f=\frac{g_1}{G_*}.
\tag{6.11}
$$
If the first site is an unmatched $d$, then $A_1$ is empty and $f=0$. The last site cannot be $u$. Thus the boundary penalties contribute nothing, and the same trial state is admissible under hard boundary conditions. We show in Section 6.5 that this subspace contains no zero mode.

**Norm.** Fix a length configuration with $X_1\ge3L/4$. The negative moments in Lemma 6.1 imply that $g_1\ge cL^{5/2}$ with conditional probability at least $3/4$. The positive moments and $\sum_i X_i^{5/2}\le L^{5/2}$ imply that $G_*\le C L^{5/2}$ with probability at least $3/4$. By (6.8) and (6.10),
$$
 \mathbb E_\mu f^2\ge c/b .
\tag{6.12}
$$

**Internal moves.** Let $d g_i$ denote the change in a single move within block $i$. For every fixed word,
$$
 \sum_{\text{internal moves in block }i} |d g_i|^2\le C_s g_i .
\tag{6.13}
$$
When an adjacent peak in the Fredkin chain crosses another letter, the peak retains span 2. The letter it crosses is an endpoint of another arc. Only that arc changes span, by 2, so $|d g_i|$ is at most a constant times the original span of that arc. Each endpoint is adjacent to only a bounded number of movable peaks. In the Motzkin chain, a flat step crossing an endpoint changes the span of just one arc by 1. Converting two flat steps to a peak or vice versa adds or removes a single term $2^2$, and the block length bounds the number of possible positions. This proves (6.13).

The totals $G_*,G_*'$ before and after the move are comparable up to a constant factor, since both are at least $L$ and a move changes the total by at most $C L$. Write $B=G_*-g_1$. For a change in the first block, $|df|=B|d g_1|/(G_*G_*')$. For a change in any other block, use $g_1$ in place of $B$ and the increment of that block in the numerator. Combining this with (6.13), we bound the sum of squared differences from internal moves by
$$
 C\frac{B^2g_1+g_1^2 B}{G_*^4}=C\frac{g_1 B}{G_*^3}.
\tag{6.14}
$$

**Moves across separators.** In the Fredkin chain, each such move transfers a peak of span 2, decreasing one $g_i$ by $2+4=6$ and increasing another by 6. In the Motzkin chain, each move transfers a flat step, and the corresponding changes have magnitude 1. The total $G_*$ is unchanged. Only moves next to the first separator can change (6.11), so the sum of squared differences is at most $C/G_*^2$.

### 6.5 Total energy and eigenvalue counts

By (6.10), when estimating a nonnegative quantity we may return to the critical length distribution at the cost of a fixed factor while retaining the tilted conditional shape laws given the lengths. This mixed law is symmetric under all permutations of the $b$ blocks. Denote its expectation by $\mathbb E'$. Then
$$
 \mathbb E_\mu\frac{g_1 B}{G_*^3}
 \le \frac{C}{b}\mathbb E'\frac{\sum_i g_i(G_*-g_i)}{G_*^3}
 \le \frac{2C}{b}\mathbb E'\frac{\sum_{i\ne I}g_i}{g_I^2}.
\tag{6.15}
$$
For the last step, observe that each product $g_i g_j$ with $i\ne j$ has at least one index different from $I$. Given all the lengths, the index $I$ is fixed and the $g_i$ are independent. By (6.4) and (6.8), the rightmost expression is at most
$$
 \frac{C'}b\ \mathbb E\!\left[M^{-5}\sum_{i\ne I}X_i^{5/2}\,\middle|\,S_b=L\right]
 \le C'' L^{-3}.
$$
Similarly, $\mathbb E_\mu G_*^{-2}\le C\mathbb E [M^{-5}\mid S_b=L]\le C' L^{-5}$. Thus the full energy numerator is $O(L^{-3})$. Combining this with (6.12) and $L=N-r\asymp N$ gives (6.2).

The same estimates hold in the reflected sector. Different directions, counts, or color sequences of the unmatched steps give mutually orthogonal invariant subspaces. Within each such subspace, the zero-energy relations of the original model propagate amplitudes by positive ratios. We can rearrange the interior one block at a time to expose an unmatched step at the boundary, so none of these subspaces contains a zero mode. The min–max principle therefore lets us count their contributions to the positive spectrum separately. Choosing $r$ in $\Theta(\sqrt N)$ with the required parity yields $2s^r$ low-energy directions. For a single color, sum over all admissible $r$. For a fixed index in the positive spectrum, finitely many fixed values of $r$ suffice. Taking $r=2$ for Fredkin and $r=1$ for Motzkin proves the full-spectrum part of (6.1).

### 6.6 Zero magnetization in each color

Suppose $s\ge2$. Construct a color basis on the two endpoints of each matched pair. For ordinary arcs use the equal-amplitude direction $e=s^{-1/2}\sum_a|aa\rangle$, and also introduce $e'=(|11\rangle-|22\rangle)/\sqrt2$. Mark just one arc with $e'$ and keep all others in $e$. Every physical word occurring in this subspace is balanced separately in each color, and the subspace is orthogonal to the ground state with every arc in $e$.

Assign amplitudes to words in which the marked arc is outermost. Their shapes have the form
$$
 L_1\,\underline u\,L_2\,\underline d\,L_3 .
$$
We sum over shapes and choices of the marked arc. For a fixed shape, marking different arcs gives mutually orthogonal color vectors because $e\perp e'$. The three balanced blocks have total length $N-2$. Take weights proportional to $s^{\sum_i p(L_i)}e^{\theta A}$ and multiply their square roots by $G(L_2)/\sum_i G(L_i)$ to obtain the amplitudes. Set the amplitude to zero when the marked arc is not outermost. When the marked arc forms a peak, $L_2$ is empty, so the penalty on the mark contributes nothing. All physical words satisfy the original boundary constraints.

In the Motzkin chain, the marked arc cannot be annihilated. In the Fredkin chain, the nesting of the marked arc relative to enclosing arcs can change only when the mark itself moves across a step as an adjacent peak. The function then vanishes both before and after the move. If a different peak moves, deleting that peak leaves identical words at the two ends of the move, so the outermost status of the mark is preserved. Thus every contributing move occurs within one of the three blocks or crosses one of the two marked endpoints. Apply (6.13), (6.14), and the estimate for moves across separators, respectively. The height shift due to the mark affects only the constants, and the length distribution still satisfies (6.10). Take $b=3$ and use the second block in place of the first. Equations (6.12)–(6.15) give a Rayleigh quotient of $O_{s,A_0}(N^{-3})$. Finally, the ordinary arcs inside the mark can be moved out one peak at a time in the Fredkin chain. In the Motzkin chain, convert each peak to flat steps and move them out. Continue until the marked endpoints are adjacent. The penalty energies of $e'$ are then $s$ and $1/(1+t^2)$, respectively. The corresponding coefficient of any zero mode must vanish, and the nonzero amplitude ratios propagate this conclusion back to the original word. For the hard boundary projection $P$, positive semidefiniteness gives $\ker(PHP|_{\mathrm{ran}P})=\ker H\cap\mathrm{ran}P$. These trial states are therefore orthogonal to the entire kernel. This proves Theorem 6.1.

### 6.7 Comparison with previous bounds

In [Eqs. (2)–(3)](https://arxiv.org/pdf/1408.1657#page=5), Movassagh and Shor include a separate $00\leftrightarrow u^a d^a$ projector for each color, giving exactly the Motzkin model used here at $t=1$. In [Section IV, open problem 6](https://arxiv.org/pdf/1408.1657#page=42), they ask whether one can improve the upper bound for the model with boundaries to $O(n^{-3})$. Their total length is $2n$, so the open-chain estimate in Theorem 6.1 gives the order they proposed. [Section 9](#sec-9) identifies which trial states still apply when a single projector creates a normalized color pair.

In [Theorems 1.1–1.2 of the public manuscript](https://github.com/CraneBW/fredkin-gap/blob/main/paper/main.tex#L73-L100), CraneBW already uses a quadratic function of arc length in the uncolored Dyck subspace of the open chain and discusses the limitations of trial functions that sum additively over all arcs. Our trial state takes a nonlinear ratio over several intervals separated by unmatched steps or by a single mark. The estimates depend on negative moments of the denominator and on the probability that several large blocks occur simultaneously. This trial function lies outside that additive space.

The $5/2$ bound of [McCarthy et al.](https://arxiv.org/abs/2407.11110) concerns related conserved quantities and excitations on periodic chains. The open-chain result (6.1) does not directly give a result in the zero-magnetization sector of a periodic chain. [Adhikari and Beach](https://arxiv.org/abs/2011.07110) obtained a numerical estimate of about $3.16$ for the Fredkin chain. Our one-sided bound is consistent with this estimate and does not distinguish $3$ from $3.16$.

<a name="sec-7"></a>

## 7. A logarithmic improvement from nested arcs

For a fixed number of defects, the preceding ratio of squared arc spans gives a Rayleigh quotient of order at most $N^{-3}$. To lower this bound, we estimate the span of a long arc by the positions of shorter arcs inside it. We can then average over a logarithmic number of length scales while keeping the energy contributions of distinct scales disjoint.

We retain the open chains and the normalization of the local terms used above. Fix $s\ge1$ and take $N$ sufficiently large, with $N$ even for Fredkin and either parity allowed for Motzkin. At $t=1$ the full gap satisfies
$$
\boxed{\displaystyle \Delta_N\le \frac{C_s}{N^3\log N}.}
\tag{7.1}
$$
The two boundary penalties annihilate the trial states used for this bound, so the estimate also holds for strengthened penalties and for hard boundary conditions. For $s\ge2$, (7.1) holds both in the subspace of correctly colored balanced paths and in the sector with zero magnetization in each color. In the smaller balanced subspace with equal amplitudes for all valid colorings of each shape, write $\Delta_N^{\mathrm{bal}}$ for the first positive energy. Without using a color mark we obtain
$$
\boxed{\displaystyle \Delta_N^{\mathrm{bal}}\le \frac{C_s}{N^{5/2}\log N}.}
\tag{7.2}
$$
In particular, (7.2) applies to the single-color balanced sector. Both bounds hold throughout $|\log t|\le B N^{-3/2}$ for fixed $B$, with constants depending on $s$ and $B$. The factor $1/\log N$ does not imply a strict increase of the dynamical exponent.

For each length scale, the first and last groups of inner arcs in that range locate the two ends of a long arc. A peak or a flat step passing one of the long arc's endpoints leaves these locations unchanged. The estimate changes only if the move affects the shorter arcs used to locate the ends. By separating the ranges of lengths, we ensure that a single move can affect at most one scale.

### 7.1 Estimating spans from inner arcs

In a balanced block $W$ of length $m$, let $\ell_e=j_e-i_e+1$ be the span of a matched arc $e=(i_e,j_e)$. Write $x\prec e$ when $x$ is strictly nested inside $e$. Let $b$ be the continuous piecewise linear function equal to one on $[5/4,7/4]$ and zero outside $[1,2]$, with linear interpolation on the two remaining intervals. Here $L$ denotes an arc scale. Set
$$
\mathcal L_N=\{4^j:L_0\le4^j\le\sqrt N\},\qquad
L\in\mathcal L_N,\qquad K=\sqrt L,\qquad
w_x=b(\ell_x/L)^2 .
$$
Choose $L_0$ fixed and sufficiently large. For each arc $e$, place weights only at the **left endpoints** of its strict inner arcs, giving the measure
$$
\mu_e=\sum_{x\prec e}w_x\,\delta_{i_x}.
$$
At the gap between steps $u$ and $u+1$, denote the masses on the two sides by
$$
A_e(u)=\mu_e((-\infty,u]),\qquad B_e(u)=\mu_e((u,\infty)).
$$
Let $\rho(v)=\min(1,v/K)$ and define
$$
T_e=\sum_{u\in\mathbb Z}
\big[\rho(A_e(u))+\rho(B_e(u))-1\big]_+,\qquad
G_L(W)=\sum_e T_e^2,\qquad G_*(W)=\sum_e\ell_e^2 .
\tag{7.3}
$$
A gap contributes one if the mass on each side is at least $K$, and zero if either side has no mass. Thus $0\le T_e\le\ell_e$. The empty block has $G_L=0$, and translating an entire block leaves $G_L$ unchanged. Here $G_*(W)$ is the unweighted sum of squared spans within a single block, used only for comparison.

In Fredkin a peak moves past one letter. In Motzkin a flat step passes one letter, or two flat steps convert to a same-color peak and back. Recoloring, creating, or removing a peak leaves $G_L$ in (7.3) unchanged. If the letter crossed by a move belongs to a matched arc $x$, only the span of $x$ can change, by at most two sites. The moving peak has weight zero. All weighted endpoints strictly inside $x$ remain in place, so $T_x$ is unchanged. A nonzero $\Delta T_e$ is possible only for an arc $e$ strictly enclosing $x$, and only if
$$
\ell_x\in [L-2,2L+2].
\tag{7.4}
$$
If a peak or a flat step crosses a defect separating two blocks, it moves from the edge of one block to the edge of the other. All $G_L$ remain unchanged. The ranges in (7.4) are disjoint for distinct $L$. Consequently the increments at different scales are orthogonal on each edge, regardless of any statistical dependence between the observables.

### 7.2 A deterministic gradient estimate at one scale

Write $\mathcal D_L(W)=\sum_{W'\sim W}|G_L(W')-G_L(W)|^2$, counting each permitted local move within the block. At fixed $s$, both the local coefficients and the number of possible moves at any one endpoint are bounded by constants.

Let $a$ denote the left or right side. In the interior $i_e+1,\ldots,j_e-1$ of $e$, let $I_e^a(v)$ be the longest consecutive segment starting on side $a$ with $\mu_e$-mass at most $v$. Write $D_e^a(v)=|I_e^a(v)|$ and set
$$
M=K+6,\qquad D_e^a=D_e^a(2M),\qquad
R_e^a=\text{height range on }I_e^a(2M),
$$
where the range includes the height just before the first step of the segment. We claim that
$$
\mathcal D_L(W)\le C_s\sum_e\ell_e^2\,Q_e,\qquad
Q_e=\sum_a(1+D_e^a/L)^3\,\frac{1+R_e^a}{\sqrt L}.
\tag{7.5}
$$

Consider one move and use the values before the move to estimate its effect. Set $V_x=w_x+L^{-2}$. The Lipschitz bound on $b$ gives
$$
|w'_x-w_x|\le C\sqrt{V_x}/L,\qquad w_x+w'_x\le C\sqrt{V_x}.
$$
The left endpoint sweeps across at most two gaps. At every other gap the change in its contribution is bounded by $C\sqrt{V_x}/(KL)$. If the change arises from the left mass $A_e(u)$, a nonzero contribution requires $A_e(u)\le K+1$ and $i_x\le u$. Both $u$ and $i_x$ then belong to $I_e^{\mathrm{left}}(M)$. The same argument for the right mass uses the site $u+1$ immediately to the right of the gap. At a swept gap the change is at most $C\sqrt{V_x}/K$. At least one side must have had mass at most $K+1$ before the move, since otherwise both sides remain saturated. Each site carries mass at most one. Extending the segment by at most two steps towards $i_x$ therefore keeps the mass below $M$. It follows that
$$
|\Delta T_e|\le\frac{C\sqrt{V_x}}{K}
\sum_a {\bf1}_{i_x\in I_e^a(M)}
\left(1+\frac{D_e^a(M)}L\right).
\tag{7.6}
$$

The strict ancestors of $x$ are totally ordered by inclusion. Using $|\Delta(T_e^2)|\le2\ell_e|\Delta T_e|$ and bounding the squares for the two sides separately, we find
$$
\mathcal D_L(W)\le \frac{C_s}{K^2}
\sum_a\sum_x V_x
\left[
\sum_{e\succ x}\ell_e\,{\bf1}_{i_x\in I_e^a(M)}
\left(1+\frac{D_e^a(M)}L\right)
\right]^2 .
\tag{7.7}
$$
Expand the square and group each pair of ancestors by the outer arc $e$. Write $e'$ for the inner arc, allowing $e'=e$. Fix a side $a$. When both terms occur, two bounds apply.

* $D_{e'}^a(M)\le D_e^a(2M)$. Starting on side $a$ of $e$, we pass through mass at most $M$ before reaching the interior of $e'$, since we have not yet reached $i_x$. In the strict interior of $e'$ the measures $\mu_e$ and $\mu_{e'}$ agree. Traversing $I_{e'}^a(M)$ adds at most another $M$.
* Given $e,x$, there are at most $1+R_e^a$ choices of $e'$. For the left side, each strictly inner $e'$ opens in the prefix and is still open just before $i_x$. The number of such open up-steps is at most the height range of the prefix. Reading the path backwards gives the corresponding estimate on the right.

We also have $\ell_{e'}\le\ell_e$ and
$$
\sum_{x\prec e\,:\,i_x\in I_e^a(M)} V_x
\le M+D_e^a/L^2
$$
Substitution into (7.7) proves (7.5). Summing the cross terms for a common outer arc before taking expectations preserves the conditional distribution inside the arc. This avoids a maximum over all positions.

### 7.3 Uniform moment estimates for balanced blocks

Write $\mathbb E_m$ for expectation under the uniform law on correctly colored balanced blocks of admissible length $m$. As in the preceding block estimates, erasing the colors gives a symmetric walk with independent increments conditioned to stay nonnegative and return to zero at time $m$. Each sign has probability $1/2$ for Fredkin and $\sqrt s/(1+2\sqrt s)$ for Motzkin, with the remaining probability assigned to flat steps. Constants may depend on $s$ and on the fixed moment order $p$.

#### 7.3.1 Local estimates for the walk

Let $S_k$ be the unconditioned walk and $p_k(j)=\Pr(S_k=j)$. By reflection, the probability of going from zero to $j\ge0$ in $k$ steps while remaining nonnegative is $p_k(j)-p_k(j+2)$. Summing over $j$ gives a survival probability of at most $C/\sqrt{1+k}$. Weighting the same sum by $j+1$ gives one. We also have
$$
p_k(j)-p_k(j+2)\le C(j+1)(1+k)^{-3/2},\qquad
p_m(0)-p_m(2)\asymp (1+m)^{-3/2}.
\tag{7.8}
$$
For the walk without flat steps these estimates follow from ratios of binomial coefficients and Stirling's formula. In the presence of flat steps, condition first on the number of nonflat steps and use binomial concentration and the probability of an even count.

In the conditioned walk of length $m$, take a segment of $r$ steps preceded by at least $c r$ steps and followed by at least $c m$ steps, where $c>0$ is fixed. For an event $E$ determined by the increments in this segment,
$$
\Pr_m(E)\le C_c\,\mathbb E\big[{\bf1}_E(1+|S_r|/\sqrt r)\big]
\le C'_c\Pr(E)^{1/2}.
\tag{7.9}
$$
Indeed, fix the increments and the starting height $j$ of the segment. The probability of completing the path from $j+S_r$ to zero without going below zero is bounded by (7.8). In the sum over starting heights with the nonnegative prefix weights, the term $j+1$ contributes one and the term $|S_r|$ is multiplied by the survival probability of the prefix. Dividing by the nonnegative bridge probability in (7.8) gives the first estimate. Cauchy–Schwarz gives the second.

The maximal displacement of the unconditioned walk has a Gaussian upper tail. Split the first half into ranges $[2^k,2^{k+1})$, apply (7.9) to each, and sum their height ranges. The $L^p$ norm of the height range of the first $r\le m/2$ steps under the conditioned law is at most $C_p\sqrt r$. Treat the first step separately and truncate the last range if needed. Reversing the path and interchanging up- and down-steps gives the same bound for suffixes. Adding the two halves covers prefixes and suffixes of every length $1\le r\le m$. The constant on each dyadic range can be taken to be $C\sqrt p$, so the maximum height $H_m$ satisfies
$$
\|H_m\|_{L^p(\Pr_m)}\le C\sqrt{pm},\qquad p\ge1 .
\tag{7.10}
$$

#### 7.3.2 Finding enough inner arcs

There is a constant $\eta>0$ such that any $2h$ consecutive steps of the unconditioned walk contain, with probability at least $\eta$, more than $4\sqrt h$ matched arcs that open in the first $h/8$ steps and close between steps $3h/2$ and $13h/8$. Here $h$ is a sufficiently large integer. Rounding the endpoints has no effect on the estimates.

Divide time by $h$ and divide the displacement from the starting height by $\sqrt h$. Consider a piecewise linear path that rises from zero to 10 by time $1/8$, stays at 10 until time $3/2$, descends to zero by time $13/8$, and remains there. The probability of staying within $1/4$ of this path throughout the interval has a uniform positive lower bound. This follows from the invariance principle and the positive probability that Brownian motion lies in any open uniform neighborhood of the given path. At every integer height between $\sqrt h$ and $7\sqrt h$, take the last upcrossing before the plateau and the first downcrossing after it. They form a matched arc independently of the steps outside the interval. Each such span belongs to $[5h/4,7h/4]$.

In particular, with $h=L$ a successful interval contains mass greater than $2M$. Among the first $r$ steps of a conditioned path of length $m$, place disjoint intervals of length $2L$ between positions approximately $r/4$ and $r/2$. These intervals are independent under the unconditioned law, and (7.9) bounds the probability that all fail under the conditioned law by $C\exp(-c r/L)$. For a prescribed arc $e$, conditional on its occurrence, the strict interior has exactly the conditioned path law of its length. Applying the argument at either end gives
$$
\Pr(D_e^a\ge r\mid e\text{ occurs})\le C\exp(-c r/L).
\tag{7.11}
$$
Split the possible values of $D_e^a$ at $L,2L,4L,\ldots$. On each interval, combine the Cauchy–Schwarz inequality with (7.11) and the moment bounds for the height ranges of prefixes and suffixes. This gives
$$
\mathbb E_m(Q_e^p\mid e\text{ occurs})\le C_p .
\tag{7.12}
$$
The endpoints of $e$ can be any pair of sites that can be matched. The constants are independent of $L,m,e$.

#### 7.3.3 Positive and negative moments

The sum of arc spans is at most $m(1+H_m)$. Combining (7.10) with the gradient estimate gives
$$
\|G_L\|_p\le\|G_*\|_p\le C_p(1+m)^{5/2},\qquad
\|\mathcal D_L\|_p\le C_p(1+m)^{5/2}.
\tag{7.13}
$$
For $p\ge1$, the second bound follows from (7.5). Weighted Hölder and Cauchy–Schwarz give
$$
\begin{aligned}
\mathbb E_m\left(\sum_e\ell_e^2 Q_e\right)^p
&\le \mathbb E_m\sum_e\ell_e^2 G_*^{p-1}Q_e^p\\
&\le(\mathbb E_mG_*^{2p-1})^{1/2}
\left(\mathbb E_m\sum_e\ell_e^2 Q_e^{2p}\right)^{1/2}.
\end{aligned}
$$
Apply (7.12) to each possible pair of endpoints separately. The expression under the second square root is at most $C_p\mathbb E_mG_*$, which gives the asserted power.

Fix $c_0>0$. For $m\ge c_0N$ and $L\le\sqrt N$ we also have
$$
\mathbb E_m(1+G_L)^{-p}\le C_{p,c_0}m^{-5p/2}.
\tag{7.14}
$$
To prove (7.14), first require the plateau event above in an unconditioned segment of $2h$ steps. Also require that each of $[h/4,h/2]$ and $[h,5h/4]$ contain mass at least $K$ from arcs lying entirely in that interval. For $h\ge C_0L$, the unconditional failure probability in either interval is at most $C\exp(-c h/L)$, by placing independent segments of length $2L$ inside it. For sufficiently large $C_0$, the union bound gives probability at least $\eta-2C\exp(-c h/L)\ge\eta/2$ for all three conditions together. Each arc spanning the plateau has $T_e\ge h/2-O(1)$, so these arcs contribute at least $c h^{5/2}$ in total.

Place $k$ disjoint test segments of this kind in the middle half of the block, with $h=\lfloor m/(8k)\rfloor$. By independence before conditioning and by (7.9),
$$
\Pr_m\left(G_L<c_1(m/k)^{5/2}\right)
\le C e^{-c_2 k},\qquad 1\le k\le k_*=\lfloor c_3m/L\rfloor ,
\tag{7.15}
$$
where $c_3>0$ is chosen small enough to ensure $h\ge C_0L$. Sum over the successive thresholds. Below the smallest threshold use $(1+G_L)^{-p}\le1$, giving a contribution at most $C e^{-c_2 k_*}$. Since $k_*\ge c\sqrt N$, this proves (7.14).

### 7.4 The open chain with a fixed number of defects

Separate a fixed number $d$ of correctly colored balanced blocks $W_1,\ldots,W_d$ by a prescribed sequence of defect letters. Use $a$ for the index of the block that must be nonempty for the trial function to be nonzero. We use the following choices.

* For Fredkin take $W_1 d^1 W_2 d^1 W_3$ and $a=1$.
* For Motzkin take $W_1 d^1 W_2$ and $a=1$.
* For either chain with $s\ge2$ we can also take $W_1 u^1 W_2 u^2 W_3 d^1 W_4 d^2 W_5$ and $a=3$. Both nested arcs have mismatched colors, but the up- and down-step counts agree for each color. Only the inner arc can become an adjacent mismatched peak.

The unmatched steps or mismatched arcs determine each decomposition uniquely. In Fredkin an adjacent mismatched peak can itself move past another letter. This case needs separate treatment. When the two letters of the inner mismatched peak move together, removing that peak leaves the same matching among all remaining letters. The new word still has an adjacent mismatched peak. The reverse edge has the same property. Setting the trial function to zero on every word with an adjacent mismatched peak removes the energy contribution of all such edges. The remaining moves preserve the sequence of defect letters. They either act inside a block or move a same-color peak or flat step past a defect. Both the mismatch penalties and the endpoint penalties act only where the trial function vanishes.

At $t=1$ use the uniform measure on the colored words in this decomposition. Put $g_i=G_L(W_i)$ and set
$$
f_L=\frac{g_a}{1+\sum_i g_i},\qquad
f=\frac1{|\mathcal L_N|}\sum_{L\in\mathcal L_N} f_L.
\tag{7.16}
$$
Set the function to zero outside the selected decomposition. If the inner mismatched arc is a peak, $W_3$ is empty and (7.16) vanishes as required. These trial states are orthogonal to the full kernel. Indeed, for any $t>0$ the zero-energy conditions propagate amplitudes along moves by nonzero ratios. Moving peaks one at a time, or converting them to flat steps and moving those out, exposes an unmatched step at a boundary or brings the ends of the innermost mismatched arc together. The corresponding coordinates of every zero mode must vanish. For correctly colored balanced paths, peak moves and recoloring give connectivity in Fredkin. In Motzkin the paths are connected by moving flat steps and converting peaks to pairs of flat steps and back. The zero mode is therefore unique. For the hard boundary projection $P$, positive semidefiniteness gives $\ker(PHP|_{\mathrm{ran}P})=\ker H\cap\mathrm{ran}P$.

Conditional on the lengths $m_i$, the blocks are independent and each is uniform over correctly colored paths of its length. Equivalently, each uncolored shape is weighted by its number of valid colorings. Write $n_i=1+m_i$ and $Y_i=1+\sum_{j\ne i}g_j$. An edge on which $f_L$ changes affects just one $g_i$. Orient the edge from the endpoint with the smaller denominator. Evaluating the bound at that endpoint gives
$$
|\Delta f_L|\le
\frac{Y_i|\Delta g_i|}{(1+\sum_jg_j)^2}.
$$
We may bound the sum over these edges by the sum over all directed moves. By (7.13), (7.14), and Hölder's inequality, the mean energy per word at fixed lengths is at most
$$
\begin{aligned}
C_s\sum_i\mathbb E\left[
\frac{Y_i^2\mathcal D_L(W_i)}{(1+\sum_jg_j)^4}\,\middle|\,(m_j)\right]
&\le C_s N^{-10}\sum_i n_i^{5/2}\left(1+\sum_{j\ne i} n_j^5\right).
\end{aligned}
\tag{7.17}
$$
Apply (7.14) to the longest block, whose length is at least $c_dN$. The three factors in the expectation can each be estimated using their third moments.

It remains to average over lengths. Removing the common exponential factor per site leaves a balanced-block count comparable to $(1+m)^{-3/2}$ on the admissible lengths, by (7.8). Its $d$-fold convolution at fixed total length is comparable to $N^{-3/2}$. For the lower bound give all available sites to one block. For the upper bound select a longest block and sum the remaining summable factors. Thus the probability that the designated block occupies all available sites is bounded away from zero. On this event (7.14) gives $\mathbb E f_L\ge1-CN^{-5/2}$, so $\mathbb E f^2\ge c_s$ on the full set of words with the prescribed defects.

Let $R$ be the second largest of the $n_i$. After selecting a longest block, the joint probabilities of the remaining lengths are bounded by $C_d\prod_{i\ne\mathrm{longest}}n_i^{-3/2}$. Thus $\Pr(R\ge r)\le C_d r^{-1/2}$ and $\mathbb E R^q\le C_q N^{q-1/2}$ for every moment order $q>1/2$. The average of (7.17) is at most
$$
C_s N^{-10}\left[N^{5/2}(1+\mathbb E R^5)+N^5\mathbb E R^{5/2}\right]
\le C_sN^{-3}.
$$
By (7.4), at most one scale has a nonzero increment on each contributing edge. The energy of the average in (7.16) is therefore exactly the sum of the individual energies divided by $|\mathcal L_N|^2$. The norm lower bound and $|\mathcal L_N|\asymp\log N$ give (7.1).

For $s\ge2$ the same bound (7.1) holds even in the correctly colored balanced subspace. Use the [outermost marked arc construction](#sec-6) with the same-color direction $e'=(|11\rangle-|22\rangle)/\sqrt2$ on one outermost arc and the equal-amplitude same-color direction on every other arc. The sum runs over shapes and choices of the marked arc, giving mutually orthogonal terms. Take $a=2$ in (7.16) for the three resulting blocks. When the ends of the mark are adjacent, the middle block is empty and the penalty vanishes. In Fredkin a marked peak moving inside another arc still has zero amplitude at both endpoints of the move. In Motzkin the marked direction decouples from $00$. All other moves within blocks or across endpoints obey the estimates above. The fixed direction $e'$ already specifies the marked color state. Every word in the resulting state is correctly colored, and the state is orthogonal to the zero mode.

### 7.5 Balanced paths with equal amplitudes over colorings

Now omit all defects and color marks. Set $\bar G=|\mathcal L_N|^{-1}\sum_L G_L$. By (7.4) and (7.13), its mean energy per word is at most $C_sN^{5/2}/\log N$. By (7.14) and Jensen's inequality, $\mathbb E_N\bar G\ge c_sN^{5/2}$. On the event $H_N\le\delta\sqrt N$ we have $\bar G\le G_*\le N^2(1+\delta\sqrt N)$. For sufficiently small fixed $\delta>0$ and sufficiently large $N$, the right-hand side is at most half the mean.

The conditional probability of this low-height event has a positive lower bound depending only on $\delta,s$. Compress the transition matrix of the walk to $0,\ldots,h$, where $h=\lfloor\delta\sqrt N\rfloor$. If $p$ is the up-step probability, the first sine mode contributes the following amount to the $(0,0)$ entry of the $N$th power of the compressed matrix.
$$
\frac{2}{h+2}\sin^2\!\frac{\pi}{h+2}
\left(1-2p+2p\cos\frac{\pi}{h+2}\right)^N
\ge c_{\delta,s} N^{-3/2}.
$$
For even $N$ all other modes contribute nonnegatively. Only Motzkin admits odd lengths. Its negative eigenvalues are uniformly bounded away from $-1$, giving an exponentially small total contribution. Dividing by the bridge probability in (7.8) gives the desired probability bound. Hence $\operatorname{Var}_N(\bar G)\ge c_sN^5$. Taking $\bar G-\mathbb E_N\bar G$ as the trial function proves (7.2).

### 7.6 Uniformity in the critical window

Write $B$ for the window parameter previously denoted by $A_0$. For fixed $B$ the same upper bounds hold uniformly when $|\log t|\le B N^{-3/2}$. The constants may now depend on $B$. Apply the ground-state transformation for the respective model, multiplying the trial amplitudes of the colored words by $t^{A/2}$ for Fredkin and $t^A$ for Motzkin, where $A$ is the signed area of the entire word. Each edge energy is a bounded local coefficient times the squared difference of function values, weighted by $t^A$ for Fredkin or $t^{2A}$ for Motzkin at one endpoint. For a prescribed defect sequence and fixed lengths,
$$
|A|\le N(C_d+\max_i H_{m_i}).
$$
By (7.10), the squared amplitude factors and their reciprocals have uniformly bounded moments of every fixed order. The normalization at fixed lengths is therefore bounded above and away from zero. Hölder's inequality with four factors retains the powers in (7.17). By Cauchy–Schwarz and the reciprocal moment bound, an event of probability bounded away from zero under the original law retains that property under the new law. Hölder's inequality also gives (7.14) under the tilted law. Thus the length estimates, the lower norm bound and the variance bound for the balanced subspace persist. In that subspace we center the observable using the new mean. Orthogonality of the increments on each edge is independent of the measure.

### 7.7 Many unmatched steps and the number of low-energy states

The logarithmic improvement extends to the [trial states with many unmatched steps](#sec-6). Fix $R>0$ and take $1\le r\le R\sqrt N$ unmatched steps in the same direction, with $r$ even for Fredkin. For each prescribed sequence of their colors there is a normalized trial state satisfying
$$
\langle H\rangle\le C_{s,R,B}\frac{r}{N^3\log N}.
\tag{7.18}
$$
Throughout the same critical window, at least $\exp(c_s\sqrt N)$ positive eigenvalues for $s\ge2$ and at least $c\sqrt N$ for $s=1$ lie at or below $C_{s,B}N^{-5/2}/\log N$, counting multiplicities.

Take $d=r+1$ blocks, let $m_*=\max_i m_i$ and let $I$ be an index attaining this maximum. Only in this many-block argument, average over the reduced range $L_0\le L=4^j\le N^{1/5}$. Since $m_*\ge c_R\sqrt N$, we now have $L\le\sqrt{m_*}$ for large $N$, and we can apply (7.14) to the longest block with ambient length $m_*$ and $c_0=1$. Set $S=1+\sum_i g_i$. Compute the increments of all $f_{L,a}=g_a/S$ on the same internal edge, starting from the endpoint with smaller $S$. A move in block $i$ gives
$$
\sum_a|\Delta f_{L,a}|^2
\le 2\frac{(S-g_i)^2|\Delta g_i|^2}{S^4}.
$$
If $i\ne I$, bound the right-hand side by $2|\Delta g_i|^2/S^2$. If $i=I$, use $2(1+\sum_{j\ne I}g_j)|\Delta g_I|^2/S^3$. Since $G_L$ and $\mathcal D_L$ vanish on an empty block, the bounds for these two quantities in (7.13) can be written with $C_pm_i^{5/2}$ on the right. At fixed lengths, (7.13), (7.14), and Hölder's inequality bound the mean internal energy summed over the choices of numerator by
$$
C m_*^{-5}\left(1+\sum_{i\ne I}m_i^{5/2}\right).
$$
Moves between blocks preserve every $g_i$. We sum over $a$ only for internal edges. The other choices of numerator are never used to bound boundary penalties.

By the preceding lemma on the lengths of many blocks, averaging over the lengths gives at most $CdN^{-3}$. At criticality, orienting from the smaller denominator and then summing over all directed internal moves gives an upper bound symmetric under block permutations. Each $a$ receives a fraction $1/d$ of this bound. Hence $a=1$, the choice used for unmatched down-steps, costs at most $CN^{-3}$. In the critical window replace the length distribution by its critical law, retaining the area tilt in each conditional block law. The comparison costs a bounded factor. This mixed law is still symmetric, and (7.13) and (7.14) still apply. The constants are uniform by $\sum_i(m_i/N)^{3/2}\le1$ and convexity of the exponential, as in the preceding length estimate.

The first block occupies at least $3/4$ of the available length with probability at least $c/d$. Given such lengths, (7.14) gives $g_1\ge c'N^{5/2}$ with probability at least $3/4$, while (7.13) and $\sum_i m_i^{5/2}\le N^{5/2}$ give $S\le C'N^{5/2}$ with probability at least $3/4$. The conditional mean of $f_{L,1}$ at each scale is therefore bounded away from zero. Jensen's inequality gives a squared norm of at least $c''/d$ for the average. For unmatched up-steps use the reflected construction with the last block. Since the number of retained scales is still of order $\log N$, the orthogonality in (7.4) gives (7.18). Distinct directions, counts and color sequences of the unmatched steps give mutually orthogonal invariant subspaces, yielding the stated eigenvalue counts.

<a name="sec-8"></a>

## 8. Two distinguishable unmatched steps on a critical ring

The open-chain argument used the boundary penalty to exclude a zero mode in each sector with unmatched steps. To isolate the effect of removing that penalty, set $t=1$ and sum the same bulk interactions around a ring. Consider the sector with two more down-steps than up-steps, corresponding to $S^z=-1$ for the single-color Fredkin chain. For the Fredkin chain with any fixed number of colors we obtain a positive-energy eigenstate at momentum $\pi$ with energy at most $C_s/(N^3\log N)$. For Motzkin we require $s\ge2$ and give the two unmatched steps different colors. The bound then holds at momentum zero.

### 8.1 Cyclic matching and labeling

Repeatedly delete flat steps and cyclically adjacent $ud$ pairs until only two $d$'s remain. Both the matching and the positions of these two steps are unique. Indeed, any two deletable pairs of adjacent parentheses are disjoint, so deleting one leaves the other deletable. The claim follows by induction. Equivalently, starting at each $u$, proceed in the positive direction and close the pair on first returning to the height just before that step. Every $u$ has a closing step because the net height change around the ring is negative. The two remaining $d$'s separate two balanced blocks.

In the Fredkin chain, both blocks between the two $d$'s have even length, so one step occupies an odd site and the other an even site. An unmatched step moves only two sites at a time. Give the two steps the same color and label the one at the even site as the first. The Motzkin chain allows flat steps, so we use distinct colors 1 and 2 and label the step of color 1 as the first. For every other pair, take the equal-amplitude superposition of all same-color assignments. Let $A,B$ be the two balanced blocks read in the positive direction around the ring, starting just after the first $d$. The position of the first $d$ and the blocks $A,B$ determine the entire word uniquely. The number of possible positions is $N/2$ for Fredkin and $N$ for Motzkin, independently of the two block lengths.

### 8.2 The zero mode of the invariant sector

The chosen subspace is invariant. For fixed positions of the two separating steps, the ordinary shape moves connect all shapes within each block. In the Motzkin case, each block can be reduced to a string of flat steps. In the Fredkin case, it can be reduced to a string of consecutive peaks. Transferring a peak or a flat step from one side to the other connects all admissible pairs of block lengths. Moreover, moving the same peak or flat step past both separators and back into its original block shifts both separators by two sites or one site, respectively. Within an ordinary block, the peak or flat step can be moved to either prescribed end. For sufficiently large $N$, at least one such peak or flat step is available. Thus the first $d$ can reach every admissible position, and the graph is connected.

In the equal-amplitude color basis, the zero mode spans a unique direction with shape coefficients proportional to $s^{(p(A)+p(B))/2}$. The coordinates include both block shapes and the position of the first $d$. The factor arises because each ordinary arc admits $s$ valid colorings. It is constant for the Fredkin chain. Since the chosen subspace is invariant under a self-adjoint matrix, the orthogonal complement of this mode within the subspace is orthogonal to every other zero mode in the full space.

### 8.3 Antisymmetric trial state

On a ring neither block is singled out by a boundary. Taking a difference of the two block observables makes the trial state antisymmetric under exchange of the two labels. For the [nested-arc observables](#sec-7) of the preceding section we use the full range $L_0\le L=4^j\le\sqrt N$, since there are just two blocks. Multiply the normalized zero mode in the chosen sector by
$$
 f=\frac{1}{|\mathcal L_N|}\sum_{L\in\mathcal L_N}
 \frac{G_L(A)-G_L(B)}{1+G_L(A)+G_L(B)} .
$$
Interchanging the two blocks reverses the sign of $f$. Symmetry of the measure therefore gives orthogonality to the zero mode. The event that one of the blocks is empty has probability bounded uniformly away from zero. The negative-moment estimate for the long block implies that the conditional mean of the absolute value on this event tends to 1, so the squared norm is bounded away from zero. A separator move transfers only a flat step or an adjacent peak at the edge of a block, leaving all $G_L$ unchanged.

For internal moves, apply the conditional energy estimate (7.17) to the two blocks. At a fixed scale and lengths $m_1,m_2$, write $n_i=1+m_i$. The estimate bounds the mean energy by $C_s N^{-10}\sum_{i=1}^2 n_i^{5/2}(1+n_{3-i}^5)$. The shorter of the two $n_i$ has tail probability at most $C_s r^{-1/2}$ above $r$, by the balanced-block count. Averaging the conditional bound therefore gives $O_s(N^{-3})$ per scale. Since each edge contributes at most once, the energy of the average is the sum of the individual energies divided by $|\mathcal L_N|^2$. With $|\mathcal L_N|\asymp\log N$ and the norm bound above, the Rayleigh quotient is $O_s(N^{-3}/\log N)$.

For Fredkin, translation by one site interchanges the parity labels and reverses the sign of $f$, giving momentum $\pi$. For Motzkin with distinct color labels, translation preserves the labels, giving momentum zero. The variational principle in each momentum sector now gives the stated positive-energy eigenstate.

The variational problem at zero magnetization and the smallest nonzero momentum on a periodic chain is a separate question. Other magnetization sectors of multicolor periodic models may have lower energies. For example, [Srinivasan, Kundu, and Balram](https://arxiv.org/abs/2612.18751) obtained an inverse-fourth-power upper bound in a high-magnetization sector of the multicolor periodic Motzkin chain. We make no claim of optimality over the full spectrum.

<a name="sec-9"></a>

## 9. The Motzkin gap with a single pair projector

We return to the open Motzkin chain with unit boundary penalties and $t=1$. In (4.1) each of the $s$ same-color peaks couples separately to $00$. On the span of $00$ and the normalized equal-color pair $e$, the resulting term is $[e-\sqrt{s}\,00]/2$. It also assigns energy $1/2$ to every orthogonal same-color peak. We now replace the sum of pairing terms by $[e-00]/2$ and specify the penalties on the remaining peak directions independently. This changes both the weights of the path shapes and the possible zero modes.

The [skeleton decomposition of Section 4.2](#sec-4) survives this change. The blocks now correspond to graphs of Motzkin paths with equal edge weights and diagonal penalties. The [one-step trial state of Section 7.4](#sec-7) gives the upper bound on the first positive energy. For the lower bound we compare the moves on each graph with updates of a single path height, uniformly in the length of the skeleton.

### 9.1 The pair projector and the spectral gap

On the $N$ sites we keep the basis $0,u^a,d^a$ for $1\le a\le s$ and the convention $[v]=|v\rangle\langle v|$. Define the pair state and the projectors onto the same-color and full peak spaces by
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
\end{split} \tag{9.1}
$$
Here $\eta,\gamma\ge0$. The full Hamiltonian is $H=\sum_{i=1}^{N-1}h_{i,i+1}+P_{d,1}+P_{u,N}$. The boundary terms are the projectors onto a down-step at the first site and an up-step at the last site, summed over colors. Thus $\eta$ penalizes mismatched peaks, and $\gamma$ penalizes the same-color peak directions orthogonal to $e$. Keeping the other terms in [Movassagh and Shor, Eqs. (2)–(3)](https://arxiv.org/pdf/1408.1657v3#page=5) and making only the replacement in [Section IV, item 2 of the supplementary material](https://arxiv.org/pdf/1408.1657v3#page=41) gives $(\eta,\gamma)=(1,0)$. Retaining only the exchange, pair-creation, and boundary terms gives $(0,0)$.

**Theorem 9.1.** Let $\Delta_N$ be the minimum energy of $H$ on the orthogonal complement of its entire kernel. Write $w_*=\min(\{1\}\cup\{\eta,\gamma\}\setminus\{0\})$ for the minimum of 1 and all strictly positive penalty strengths. There exist absolute constants $c,C>0$ such that, for all sufficiently large $N$,
$$
 \boxed{\quad c\min\{N^{-15/2},w_*\}\le\Delta_N
           \le\frac{C}{N^3\log N}.\quad} \tag{9.2}
$$
The constants do not depend on the number of colors. For $(\eta,\gamma)=(1,0)$ and $s\ge2$, the zero-energy multiplicity grows exponentially with $N$. Taking $\eta,\gamma>0$ instead gives a unique ground state. The same estimate (9.2) applies in both cases.

More generally, $e$ may be any unit vector in the $u\otimes d$ color space, and $W$ any positive semidefinite operator on that space satisfying $We=0$. Equation (9.2) still holds if $w_*$ is replaced by the minimum of 1 and all positive eigenvalues of $W$. For $N\ge2$, the ground state is unique if and only if $\ker(W|_{ud})=\mathbb C e$.

For $(\eta,\gamma)=(1,0)$ and $s>1$, the matrix element between two distinct same-color peaks is $H_{xy}=1/(2s)>0$. Consequently $I-\beta H$ has negative entries for every $\beta>0$. To obtain a stochastic comparison, we use a basis determined by the matching of the entire word. The key estimate then concerns a move missing from the resulting graph, the replacement of a valley by two flat steps.

### 9.2 The arc basis and the path graphs

Use the stack matching of [Section 4.2](#sec-4) on every uncolored shape. A down-step encountered with an empty stack and any up-steps left on the stack at the end are unmatched, even on paths that go below zero.

For a fixed shape, choose an orthonormal eigenbasis of $W$ on the two endpoints of each arc, with $e$ as its first vector. These endpoints may be far apart, so the construction depends on the full shape and need not factor into single-site changes of basis. Use the original color basis separately for each unmatched letter. Together, these vectors over all shapes form an orthonormal basis of the full space. Call arcs carrying $e$ ordinary arcs and all other arcs marked arcs. A mark may have zero penalty.

* Exchanging a letter with $0$ preserves the order of the nonzero letters. All color factors on corresponding endpoints are transported unchanged, so the exchange term is exactly $\frac12[x-y]$ on an edge between shapes, with no color multiplicity.
* An adjacent $ud$ pair is always matched. Inserting or deleting it leaves all other matches intact. Thus $\frac12[00-e]$ connects only $00$ and an ordinary peak, again with edge term $\frac12[x-y]$. It vanishes on marked peaks.
* The operator $W$ acts only when the endpoints of a marked arc form an adjacent peak, assigning the eigenvalue of that mark as a penalty. The boundary penalties are also diagonal.

As in Section 4.2, the skeleton $R=r_1\cdots r_D$ retains the unmatched letters, the endpoints of every mark and of every arc enclosing a mark, and their color labels. An enclosing arc cannot contract to an adjacent pair. The moves therefore preserve the skeleton even when the mark costs zero energy. All other arcs are confined to single gaps, so the basis vectors in a block have the unique form
$$
 X_0 r_1 X_1\cdots r_D X_D,\qquad X_i\in\mathcal M_{m_i},\qquad
 \sum_{i=0}^D m_i=N-D, \tag{9.3}
$$
where $\mathcal M_m$ is the set of balanced Motzkin paths of length $m$ from (4.3). All their arcs carry $e$. Any such filling preserves the original matching.

Replace each $r_i$ by $u$. Exactly these $D$ letters are now unmatched. This gives a bijection onto the set $\Omega_{N,D}$ of all nonnegative paths of length $N$ from 0 to $D$. To invert the map, locate the unmatched up-steps and restore the skeleton in order. The graph edges are exactly
$$
 0u\leftrightarrow u0,\qquad 0d\leftrightarrow d0,\qquad
 00\leftrightarrow ud. \tag{9.4}
$$
In particular, we must check the reverse direction. An adjacent $ud$ in the auxiliary word is always matched, so neither letter belongs to the skeleton. To exchange $0$ with an unmatched $u$, simply exchange $0$ with the corresponding skeleton letter in the original word.

Besides the graph Laplacian, each block contains only diagonal terms of the form $w\,\mathbf1_{\{m_i=0\}}$. If the first skeleton letter is an unmatched $d$, we penalize $m_0=0$. If the last is an unmatched $u$, we penalize $m_D=0$. A marked arc whose endpoints are consecutive in the skeleton penalizes the corresponding empty gap by its eigenvalue. No other arc can form a penalized adjacent peak. There are no penalties when $D=0$.

The graph (9.4) is connected. Move the flat steps out from between the endpoints of innermost arcs in each block, convert the resulting peaks to $00$, and iterate until only up-steps and flat steps remain. Then move all flat steps to the same end. Each unpenalized block contributes one equal-amplitude zero mode, and each block with a positive penalty has no zero mode. If $W$ is positive definite on $e^\perp$, then any skeleton containing marks has an innermost mark with a positive penalty. For a nonempty skeleton with no marks, the unmatched string is $d^p u^q$, so there is a boundary penalty. Conversely, if a mark has zero penalty, a skeleton consisting of one such marked arc gives another unpenalized block. We give the [count of unpenalized skeletons](#sec-10) after proving the gap estimate.

### 9.3 Uniform shortening of Motzkin words

A valley flip must be routed along the edges in (9.4). This will require moving an up-step past a balanced word without concentrating too many routes on the same edge. We first construct a shortening rule that keeps the word uniform at every intermediate length. Write $M_m=|\mathcal M_m|$. The only growth estimate we need is
$$
 M_m\asymp 3^m(m+1)^{-3/2}. \tag{9.5}
$$
For example, decomposing a word according to an initial flat step or the up–down pair giving the first return to zero yields the generating function $M(z)=1+zM(z)+z^2M(z)^2=(1-z-\sqrt{(1-3z)(1+z)})/(2z^2)$.
The binomial expansion and Stirling's formula give (9.5). Alternatively, choose an even number of positions among the $m$ sites for the nonzero steps, multiply by the corresponding Catalan number, and sum.

**Lemma 9.2.** For $n\ge1$, there is a randomized map taking the uniform law on $\mathcal M_n$ to the uniform law on $\mathcal M_{n-1}$. Each application either deletes one $0$ or contracts one adjacent $ud$ to a single $0$.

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
 p_{i+1}r_{i+1}+(1-p_i)r_{n-2-i}=r_n,\quad 0\le i\le n-3. \tag{9.6}
$$
First treat (9.6) as a recursion over the reals. By monotonicity, forward iteration gives $p_i\ge0$. Adding the column sums gives $r_n M_{n-1}=M_n$. Summing by input rows instead, every row sums to 1 except the $M_{n-2}$ rows with $B$ empty, each of which has weight only $p_{n-2}$. Hence $p_{n-2}=1$. Iterating backward from this endpoint and using $r_n\ge r_{i+1}$ gives $1-p_i\ge0$. This includes the case $n=2$ and proves the lemma.

### 9.4 Transport of an up-step across a balanced path

We shorten one word and grow another on opposite sides of the up-step. Write $\mathcal E_{L,D}(f)=\sum_{\{x,y\}}|f(x)-f(y)|^2$, counting each undirected edge of (9.4) once without dividing by the number of vertices. All constants $C$ below may be taken to be absolute.

**Lemma 9.3.** For every $f:\Omega_{\ell+1,1}\to\mathbb C$,
$$
 \sum_{X\in\mathcal M_\ell}|f(Xu)-f(uX)|^2
 \le C(\ell+1)^{7/2}\mathcal E_{\ell+1,1}(f). \tag{9.7}
$$

**Proof.** Take two independent shortening chains $P_\ell,\ldots,P_0$ and $Q_\ell,\ldots,Q_0$, each starting from a uniform word, and record the operation and position chosen at each step. Use the second chain in reverse. For $k=\ell,\ldots,1$ in turn, connect
$$
 P_k\,u\,Q_{\ell-k}\longrightarrow P_{k-1}\,u\,Q_{\ell-k+1}.
$$
If the operation on the left deletes a $0$, move it to the right. If it contracts a peak, first apply $ud\to00$, retain the left $0$, and move the other one to the right. Use (9.4) to carry the moving $0$ past the central $u$ to the insertion position required by the reverse operation on the right. To pass another $0$, simply change which position is being tracked, without traversing an edge. If the reverse operation on the right expands a $0$ into a peak, insert the moving letter after that $0$ and then apply $00\to ud$. All visited vertices lie in $\Omega_{\ell+1,1}$. The total number of steps is at most $C(\ell+1)^2$.

Consider any edge used. For an exchange edge, delete the $0$ being exchanged. For a pair-creation or annihilation edge, delete one of the two $0$'s at the $00$ end. Either operation uniquely recovers
$$
 P_{k-1}\,u\,Q_{\ell-k}.
$$
The segment to the left of the unique unmatched $u$ has length $k-1$, determining $k$. Within each stage the moving $0$ travels in one direction, so each edge is used at most a constant number of times. By Lemma 9.2 and independence of the two chains, the expected number of uses of this edge is at most $C/(M_{k-1}M_{\ell-k})$. By (9.5),
$$
 \frac{M_\ell}{M_{k-1}M_{\ell-k}}\le C(\ell+1)^{3/2}.
$$
Apply Cauchy–Schwarz along the random path, take expectations, and multiply by $M_\ell$. This gives the independent-endpoint version of (9.7), with the left-hand side replaced by $M_\ell\,\mathbb E|f(Xu)-f(uY)|^2$ for independent uniform $X,Y$. Set $a(X)=f(Xu),\, b(X)=f(uX)$. The mean squared difference for the same $X$ is at most $2\operatorname{Var}a+2\operatorname{Var}b+|\mathbb Ea-\mathbb Eb|^2$, hence at most twice the value for independent endpoints. For $\ell=0$, the left-hand side vanishes. This proves the lemma.

### 9.5 Comparison with single-height dynamics

[Section 4.7 of Freifeld's doctoral dissertation](https://era.ed.ac.uk/server/api/core/bitstreams/ffb07c14-0c70-4ba4-acd6-befbb1490624/content#page=95) proves rapid mixing for a chain on balanced paths that allows valley flips and identifies the congestion problem in simulating these flips by the original moves. We use different update probabilities at the wall, allow arbitrary final height, and complete the comparison with the original graph in Lemma 9.5. On $\Omega_{N,D}$ write $h_0=0,h_N=D$. Each interior site updates at rate 1 by resampling $h_j$ uniformly from the admissible integers. If the neighboring heights are $x,y$, the admissible interval is
$$
 [\max(0,x-1,y-1),\ \min(x+1,y+1)].
$$
The uniform path measure $\pi$ is reversible. Write $L$ for the continuous-time generator.

**Lemma 9.4.** If there is more than one state, the spectral gap of $-L$ is at least $1-\cos(\pi/N)$.

**Proof.** Both endpoints of the interval are nondecreasing in the neighboring heights. Using common clocks and quantiles therefore preserves the pointwise order of two paths. The updated mean is $(x+y)/2+\mathbf1_{\{x=y=0\}}/2$. If $d_j$ denotes the height difference between the upper and lower paths, the indicator correction contributes a nonpositive amount to the expected difference after the update. Since $d_0=d_N=0$,
$$
 \frac{d}{dt}\mathbb E\sum_j d_j\sin\frac{\pi j}{N}
 \le -\left(1-\cos\frac{\pi}{N}\right)
       \mathbb E\sum_j d_j\sin\frac{\pi j}{N}.
$$
The maximal path $h_j=\min(j,D+N-j)$ and the minimal path $h_j=\max(0,D-N+j)$ bound every initial condition. Until these paths coalesce, their weighted distance is at least $\sin(\pi/N)$. Thus the difference between the laws from any two initial conditions decays exponentially at the indicated rate, with a prefactor that may depend on $N$. Apply this conclusion to any nonconstant eigenfunction at two initial states where its values differ. This gives the claimed gap and rules out nonconstant zero modes. The lemma follows.

**Lemma 9.5.** For every $0\le D\le N$,
$$
 |\Omega_{N,D}|\langle f,-Lf\rangle_\pi
       \le C N^{11/2}\mathcal E_{N,D}(f). \tag{9.8}
$$

**Proof.** A single-height update replaces two adjacent steps while preserving their sum. When the two neighboring heights differ by 2, there is no move. A difference of 1 permits only a flat-step exchange. For equal heights, the update chooses among the admissible members of $ud,00,du$. Each transition has rate at most 1. Routing $du\leftrightarrow ud$ through $00$ leaves only the additional edges $du\leftrightarrow00$ to control. For each such valley, let $du$ occupy positions $j,j+1$, and let the up-step matching the down-step be at $i<j$. Nonnegativity of the path ensures that this $i$ exists. The segment has the form $uXdu$, where $X\in\mathcal M_{j-i-1}$. Keeping the prefix and suffix fixed, decompose the difference along
$$
 uXdu\longrightarrow Xudu\longrightarrow X00u
       \longrightarrow X0u0\longrightarrow Xu00
       \longrightarrow uX00. \tag{9.9}
$$
The first and last arrows each use (9.7), while the middle three arrows are actual edges. For fixed $i,j$ and fixed letters outside the segment, sum over all $X$ together. In both applications of (9.7), every nonnegative relative path on $[i,j-1]$ with final height 1 is admissible because the starting baseline is nonnegative and the net rise over the interval is unchanged. Each middle arrow is injective in $X$, so each edge of the three-step detour is counted only a bounded number of times.

For fixed $i,j$ and a fixed arrow, the letters outside the segment can be read off from the full edge, so summing over prefixes and suffixes introduces no additional multiplicity. Bound the square of the sum of the five differences by a constant times the sum of their squares. Finally, sum over at most $N^2$ choices of $i,j$. The total cost is at most $CN^{7/2+2}$. This proves (9.8) and the lemma.

### 9.6 Positive energies in all blocks

The comparison controls fluctuations inside each block, while a positive diagonal penalty must also control the constant component. For the fluctuations, Lemmas 9.4 and 9.5 give
$$
 \operatorname{Var}_\pi f\le
 C N^{15/2}\frac{\mathcal E_{N,D}(f)}{2|\Omega_{N,D}|}. \tag{9.10}
$$
For a singleton block, the left-hand side is zero and (9.10) still holds. The fraction on the right is exactly the quadratic form of the block Hamiltonian without penalties, in the uniform probability inner product. For an unpenalized block, this already controls every vector orthogonal to the zero mode of the block.

A block with a positive penalty has $D\ge1$. Choose any penalized empty-gap event $A=\{m_i=0\}$ and another index $j\ne i$. Fix the words in all other gaps and set $l=m_i+m_j$. By (9.5),
$$
 \pi(A\mid \text{words in the other gaps})=\frac{M_l}{\sum_{a=0}^l M_a M_{l-a}}\ge c_0>0.
$$
Equivalently, the denominator is exactly $M_{l+2}-M_{l+1}$. Write $\bar f=\mathbb E_\pi f$. Then
$$
 c_0|\bar f|^2\le2\mathbb E_\pi\mathbf1_A|f|^2+2\operatorname{Var}_\pi f.
$$
Combining this inequality with (9.10) gives the lower bound $c\min\{w_*,N^{-15/2}\}$ for arbitrary $f$. Taking the orthogonal direct sum over all blocks gives the left-hand side of (9.2).

For the upper bound choose a skeleton consisting of one unmatched $d$ of prescribed color. Its left boundary penalty excludes a zero mode. Since there are no marks, $W$ vanishes throughout this block. Each ordinary peak has just one normalized color direction and couples to $00$ with amplitude ratio one, so the block equals the one-down-step block of (4.1) with $s=1,t=1$, independently of the physical color dimension. The [trial state of Section 7.4](#sec-7) gives the upper bound in (9.2) with an absolute constant. The shorter [argument of Section 6](#sec-6) already gives $CN^{-3}$. This proves Theorem 9.1.

The variational upper bound uses a sector with one unmatched step. [Integer inertia counts for 28 short-chain matrices](../../supplementary/Entangled-pair-chains/checks/README.md) place the lowest excitation in this sector or its reflection in the cases tested. The bounds above leave both the ordering of sectors at general $N$ and the exact dynamical exponent undetermined.

<a name="sec-10"></a>

## 10. Ground-state degeneracy and entanglement

By Section 9.2 each unpenalized skeleton contributes one zero mode. We count these skeletons and compare two ways of selecting a ground state. The vacuum projects onto a single block. A Haar-distributed pure state samples the full kernel.

In (9.1) set $\gamma=0$ and take $\eta=1$ or $0$. Denote this Hamiltonian by $H_N$ and keep both boundary projectors unless stated otherwise. Entropies use natural logarithms.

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

The distinction between the two choices matters for the proposals that motivate the model. In their [proposal with two types of parentheses, pp. 3–4](https://arxiv.org/pdf/1203.5801#page=3), Bravyi et al. described flat-step exchanges and the creation of a normalized entangled pair from $00$. They anticipated square-root growth of the half-chain entropy and an inverse-polynomial lower bound on the gap. In [Section IV, item 2 of the supplementary material, p. 41](https://arxiv.org/pdf/1408.1657v3#page=41), Movassagh and Shor specified a single $\phi$ and posed the gap question. Neither prescription excludes all the orthogonal color directions. With either value of $\eta$ above, $E_0=E_1=0$ for $s\ge2$ and $N\ge2$ when eigenvalues are counted with multiplicity. To identify the state exhibiting the proposed entropy law, we must therefore resolve the kernel.

### 10.1 Admissible skeletons

Use the eigenbasis of $W$ from Section 9.2, ordered as $\Phi$, the $s-1$ orthogonal same-color directions, and the mismatched-color basis vectors. Every unmatched letter keeps its own color. Connectivity and the equality of amplitudes along every edge reduce the zero-mode count to the number of skeletons on which all penalties vanish.

For counting purposes, the skeleton has a useful description by deletion. Erase the flat steps and repeatedly delete innermost arcs labeled $\Phi$. An arc disappears precisely when it and every arc inside it carry $\Phi$, so the result is independent of the order of deletion. This leaves the marked arcs, all arcs enclosing them, and the unmatched letters. The connected components at length $N$ are thus indexed by skeletons of length $k\le N$, since any shorter skeleton can be padded with flat steps.

Two conditions determine whether a nonempty skeleton contributes a zero mode.

1. The first letter must be $u$ and the last $d$. If either condition fails, moving flat steps aside triggers a boundary penalty. When both hold, newly inserted removable arcs can expose only $u$ at the far left and $d$ at the far right, so the boundary penalties always vanish.
2. The color of every adjacent $ud$ in the skeleton must be one of the $r$ allowed orthogonal directions. Every arc other than an adjacent peak encloses at least one peak that cannot be eliminated. Its endpoints can never become adjacent, so any of the $s^2$ color directions is allowed on such an arc. Each unmatched letter has $s$ choices.

The empty skeleton always contributes one zero mode. The boundary penalties cannot exclude every unmatched letter. For example, if the last pair of $uud$ carries an allowed orthogonal direction, the initial $u$ can never reach the right end. Even when mismatched peaks are penalized, protected outer arcs can have mismatched colors.

### 10.2 Exact degeneracy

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

### 10.3 The projection of the vacuum and the cut height

Let $P_N$ be the projector onto the kernel. The vacuum occurs only in the component with the empty skeleton. Every uncolored Motzkin path $w$ occurs once in this component, with color state $\Phi$ on each arc. If the number of paths is $M_N$, then
$$
 |\Omega_N^{\rm vac}\rangle=\frac{P_N|0^N\rangle}{\|P_N|0^N\rangle\|}
 =\frac1{\sqrt{M_N}}\sum_w |w;\Phi\text{ on every arc}\rangle .
$$
A specific colored word with $j$ arcs and matching colors on every arc has amplitude $s^{-j/2}/\sqrt{M_N}$. Thus a measurement of the path shape gives a uniform distribution, while the weights of individual colored words depend on the number of arcs. The uniform measure on shapes fixes the coefficient of the square-root term in the entropy.

Adding projectors onto the $r$ allowed orthogonal directions on each bond, with arbitrary positive coefficients, removes every nonempty admissible skeleton since each contains an adjacent peak. This leaves $\Omega_N^{\rm vac}$ as the unique ground state. By contrast, (4.1) at $t=1$ equates the amplitude of each same-color peak to that of $00$. Its probability weight on a shape with $j$ arcs is proportional to $s^j$. Here the ratio $s^{-1/2}$ per colored peak cancels this multiplicity.

Cut after site $m=\lfloor N/2\rfloor$ and set $n=N-m$. Let $A_{\ell,h}$ be the number of uncolored walks of length $\ell$ starting at zero, staying nonnegative, and ending at $h$. The distribution of the height at the cut and the nonzero spectrum of the reduced density matrix are, respectively,
$$
 p_h=\frac{A_{m,h}A_{n,h}}{M_N},
 \qquad
 \frac{p_h}{s^h}\quad\text{each repeated }s^h\text{ times}.
$$
The [Schmidt decomposition of Section 5.5](#sec-5) applies with the uniform shape law. Fixing the height and the color sequence of the crossing arcs makes the two half-path sums independent. The unmatched letters within each half recover both labels, giving orthogonal vectors on either side. Each crossing contributes $\log s$, so
$$
 S(\Omega_N^{\rm vac})=H(p)+\mathbb E[h]\log s
 =\boxed{\displaystyle
 \frac{2\log s}{\sqrt{3\pi}}\sqrt N+\frac12\log N
 +\gamma_{\rm E}-\frac12+\frac12\log\frac{\pi}{3}-\log s+o(1)} .
$$
Here $H(p)=-\sum_h p_h\log p_h$ and $\gamma_{\rm E}$ is Euler's constant. For one color, only logarithmic growth remains.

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
This yields $\mathbb E[h]=2\sqrt{N/(3\pi)}-1+O(N^{-1/2})$. For the entropy, substitute $\sqrt N p_{k-1}$ into $-y\log y$ and form a Riemann sum. The Gaussian tail bound and the inequality $|y\log y|\le C\sqrt y$ for bounded $y$ give uniform control of the tails. Hence $H(p)-\tfrac12\log N\to-\int f\log f$. Under the density $f$, the variable $3x^2$ follows a gamma distribution with shape parameter $3/2$ and unit rate, so the integral equals $\gamma_{\rm E}-\tfrac12+\tfrac12\log(\pi/3)$.

### 10.4 Extremal and typical entanglement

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

### 10.5 Field response from unmatched letters

An allowed peak can also shield unmatched steps from the boundary penalties. This gives access to large values of the conserved step imbalance $Q=\#u-\#d$. For $s\ge2,\ N\ge2$, a string of $N-2$ letters $u$ of arbitrary colors followed by one pair in state $\chi$ gives a zero mode with $Q=N-2$. Placing $\chi$ first and following it with only $d$'s gives the opposite imbalance. The boundary penalties reduce the maximum zero-energy imbalance by just two units from full polarization. Indeed, the sector $Q=N$ has energy one, while $Q=N-1$ allows only one flat step and $N-1$ letters $u$, so the right boundary penalty and flat-step exchange terms cannot all vanish. Reflection and interchange of $u,d$ give the negative-imbalance case.

We now use $h$ for the field strength and write the Hamiltonian as $H_N-hQ$. Using $H_N\ge0$ and the two zero modes above immediately gives
$$
 -|h|N\le E_0(H_N-hQ)\le-|h|(N-2),
 \qquad \lim_{N\to\infty}\frac{E_0(H_N-hQ)}N=-|h|.
$$
Since $[H_N,Q]=0$, every ground state at nonzero field is supported only on $\operatorname{sgn}(h)Q\in\{N-2,N-1,N\}$, and the imbalance per site tends to $\operatorname{sgn}h$. The field here couples to the operator assigning $+1$ to every up-step and $-1$ to every down-step, with no additional color weights.

#### Two level crossings on finite chains

We can sharpen this result to an exact formula at every finite length. Set $a=|h|$ and let $\varepsilon_N$ be the lowest energy in the sector $Q=N-1$. Index the basis by the distance in sites $j=0,\ldots,N-1$ of the unique flat step from the right boundary, with the remaining colors fixed in order. The corresponding matrix is
$$
 K=\tfrac12 L(P_N)+\operatorname{diag}(0,1,\ldots,1),
$$
where $P_N$ here denotes the path graph on $N$ vertices and $L(P_N)$ is its Laplacian with unit edge weights. The single-flat-step problem also appears in the [analysis of the uncolored open chain by Padmanabhan et al.](https://arxiv.org/pdf/2612.36700). For nonzero field only the three imbalance sectors identified above can minimize the energy. Including the zero-field value by continuity gives
$$
 E_0(H_N-hQ)=-aN+\min\{2a,\ a+\varepsilon_N,\ 1\}.
$$
Set $v_j=3^{-j}$. Direct calculation shows that $(K-I/3)v$ is nonzero only at the last site, where it equals $-3^{-N}$. The Rayleigh quotient of the trial vector gives the left-hand inequality below. Next take $w_j=3^{-j}+3^{j+1-2N}$. Then $(K-I/3)w=-4\cdot 9^{-N}e_0$. Take the inner product with the strictly positive lowest eigenvector and retain only the first site in the denominator to obtain the right-hand inequality in
$$
 \frac{8}{3(9^N-1)}\le\frac13-\varepsilon_N\le\frac{4}{9^N+3}.
$$
Thus, for a positive field, as $a$ increases the imbalance takes the successive values $N-2,N-1,N$. The two crossings occur at $\varepsilon_N,1-\varepsilon_N$, which approach $1/3,2/3$, respectively, with errors of order $O(9^{-N})$. These crossings change the imbalance by only finitely many units and leave the thermodynamic energy density unchanged.

### 10.6 Finite-size checks

We imposed the vanishing-amplitude, exchange-equality, and pair-projection constraints directly on the original $(2s+1)^N$ words. If the word $w$ contains $j$ nonflat steps, writing its amplitude as $s^{j/4}c_w$ turns the pair constraint into the integer relation $c_{x00y}=\sum_a c_{xu^ad^ay}$. Integer elimination on these constraints, followed by subtraction of the rank from the total number of columns, gives the table below. This calculation did not use the block decomposition based on arc matching.

| $s$ | Mismatched peaks penalized | $D_N$ with boundary penalties, starting at $N=1$ | $B_N$ without boundary penalties, starting at $N=1$ |
| ---: | --- | --- | --- |
| 1 | No mismatched peaks | 1, 1, 1, 1, 1 | 3, 6, 10, 15, 21 |
| 2 | Yes | 1, 2, 6, 19, 59 | 5, 18, 58, 179, 543 |
| 2 | No | 1, 4, 16, 61, 229 | 5, 20, 76, 285, 1065 |
| 3 | Yes | 1, 3, 15, 73 | 7, 36, 168, 757 |
| 3 | No | 1, 9, 57, 337 | 7, 42, 246, 1435 |

Both columns agree throughout with the coefficients of the corresponding generating functions. We also used the three-term recurrence for nonnegative walks to compute the half-chain entropy of the two-color state with empty skeleton. At $N=64,256,1024$, the values are $5.178058,9.441469,17.340516$, respectively. Subtracting the asymptotic expression for the vacuum projection, including the constant term, gives residuals of $0.078972,0.036719,0.017586$, respectively. These finite-length calculations check the coefficients and normalization. The estimates above establish the asymptotic results.

<a name="sec-11"></a>

## 11. Color rotations at fixed spectrum

Section 10 varied the state within one kernel. To test whether the spectrum fixes the entanglement of a unique ground state, set $W=P_{ud}-[e]$ and vary $e$. At $t=1$ and for the uniform equal-color pair this is (9.1) with $(\eta,\gamma)=(1,1)$. We now allow an area deformation. The same arc decomposition gives a unitary on the full Hilbert space for each finite $N$, with the sites, their tensor factors and the boundary terms fixed.

Simultaneous conjugation of the bond projectors preserves the spectrum under arbitrary common real bond weights. We use unit bond weights for the statements about the ground state and its entanglement.

### 11.1 The area-deformed projector chain

Keep the single-site basis $0,u^a,d^a$ with $s\ge2$. Let $P_u,P_d$ be the projectors onto the up-step and down-step subspaces, so $P_{ud}=P_u\otimes P_d$. For a unit vector $e\in\operatorname{ran}P_{ud}$ and a deformation parameter $t>0$, set
$$
\begin{aligned}
 h(e,t)={}&\frac{1}{1+t^2}\sum_{a=1}^s
  \bigl([u^a0-t0u^a]+[0d^a-td^a0]\bigr)\\
 &+[00]+P_{ud}-\frac{[00+t e]}{1+t^2},\\
 H_N(e,t)={}&P_{d,1}+\sum_{i=1}^{N-1}h_{i,i+1}(e,t)+P_{u,N}.
\end{aligned}\tag{11.1}
$$
The first line is a sum of mutually orthogonal rank-one projectors. The remaining part of the bond acts on the orthogonal subspace spanned by $00$ and all peaks. It subtracts one rank-one projector from the identity on this subspace and equals
$$
 \frac{[e-t00]}{1+t^2}+P_{ud}-[e]. \tag{11.2}
$$
Thus $h(e,t)^2=h(e,t)$. If the coefficients of $e$ are real and nonnegative, all off-diagonal entries of (11.1) in the specified product basis are nonpositive.

Our two main choices are
$$
 e_{\rm p}=|u^1d^1\rangle,\qquad
 e_{\rm m}=s^{-1/2}\sum_{a=1}^s|u^a d^a\rangle .
$$
More generally, we can take $e_c=\sum_a c_a|u^a d^a\rangle$ with $\sum_a |c_a|^2=1$. Here $e_{\rm m}$ is the state denoted by $\Phi$ in the kernel calculation. As $e$ changes, only the allowed direction $00+t e$ in the subspace of two flat steps and peaks changes.

The exchange terms use the [area deformation of Zhang, Ahmadain, and Klich](https://arxiv.org/pdf/1606.07795#page=6). For a normalized pair the ratio of peak to flat-pair amplitudes in (11.2) is $t$. In (4.1) the corresponding ratio along the uniform equal-color direction is $\sqrt{s}\,t$. We compare the two gaps in Section 11.7.

### 11.2 Simultaneous conjugation of the bond projectors

**Theorem 11.1.** The color space of $ud$ has dimension $s^2$. For any unitary $V$ on this space and each chain length, there is a single unitary $U_N(V)$ independent of the parameters $e,t$ such that
$$
 U_N(V)\,h_{i,i+1}(e,t)\,U_N(V)^\dagger
      =h_{i,i+1}(Ve,t) \qquad (1\le i<N). \tag{11.3}
$$
It commutes with $P_u,P_d,[0]$ at every site and hence preserves the boundary penalties and the total step imbalance $Q$. If $V$ acts by a rotation on $\operatorname{span}\{|u^a d^a\rangle\}_a$ and by the identity on its orthogonal complement, then $U_N(V)$ also commutes with the total charge of each color,
$$
 Q_a=\sum_{i=1}^N\bigl([u^a]_i-[d^a]_i\bigr)
$$
Here $Q=\sum_a Q_a$. For a same-color state $e_c$, each pair component has zero charge for every color, so the Hamiltonian conserves all $Q_a$. Any two such states can be related by a $V$ of the restricted form above. The corresponding Hamiltonians therefore have identical spectra in every joint charge sector. For unrestricted $e$ and $V$ the assertion concerns the full spectrum and the sectors of $Q$.

**Proof.** Apply the [shape decomposition of Section 9.2](#sec-9) before imposing any boundary or color constraints. This includes paths that drop below zero or have unmatched steps.

On the color space of a given shape, $U_N(V)$ applies $V$ once to the two endpoints of each arc and acts as the identity on unmatched steps. Arcs may be nested, but their endpoints are disjoint, so the product of these operations is unitary. Their direct sum over all shapes defines $U_N(V)$. Commutation with the single-site shape projectors follows immediately. For the special choice of $V$ in the theorem, each color pair that participates in the mixing contributes zero to every $Q_a$, so the total charges are also conserved.

Exchanging $0$ with an adjacent nonflat step preserves the order of the nonflat steps. The matching simply moves with the steps. Thus the map in the exchange term that transports colors between the two shapes intertwines the corresponding product unitaries. The diagonal part depends only on the shape. The entire exchange projector is therefore invariant.

For the pairing term, if sites $i,i+1$ carry the steps $ud$, the two steps must be matched to each other. Replacing them by $00$ leaves all other arcs and unmatched letters unchanged. Thus on the direct sum over local shapes $00$ and $ud$ with the exterior shape fixed, the global unitary is exactly
$$
 U_{\rm outside}\otimes(1_{00}\oplus V).
$$
Exterior arcs may enclose this bond, but the exterior action is the same for both shapes. Hence $[00+t e]$ maps to $[00+tVe]$, proving (11.3). ∎

**Shape observables.** Let $D$ be any diagonal operator that depends only on the shape. We may allow time-dependent bond coefficients, independent values of $t_i$ on different bonds, and additional shape potentials. Provided we make the same choices for both chains, the same unitary implements (11.3) at every time. It therefore intertwines the two time evolutions as well. For corresponding ground states or thermal states, or for evolution from the all-empty state, the two chains give identical correlation functions of any number of operators $D$ in any time ordering, identical joint probabilities for successive shape measurements, and identical responses of corresponding local energies. To see this, conjugate each time-evolution segment and each measurement operator separately and use cyclicity of the trace or invariance of the inner product. This result does not cover site-by-site measurements that resolve colors.

### 11.3 The unique ground state and its Schmidt spectrum

Write $|w;e\rangle$ for the unit vector on a balanced Motzkin shape $w\in\mathcal M_N$ with color state $e$ on every arc. With $A(w)=\sum_{j=1}^N h_j(w)$ as before, the unique normalized ground state up to an overall phase is
$$
 |\Omega_N(e,t)\rangle=
 \frac{\sum_{w\in\mathcal M_N}t^{A(w)}|w;e\rangle}
      {\sqrt{\sum_{w\in\mathcal M_N}t^{2A(w)}}}. \tag{11.4}
$$

Each exchange or pair creation changes $A$ by one, so the ratios of amplitudes in (11.4) annihilate every bond. Both boundary terms vanish as well. To see uniqueness, use the skeletons of Section 9.2 with ordinary color direction $e$. For $t>0$ the graph is unchanged, and its edge constraints relate amplitudes by nonzero factors. Every nonempty skeleton can expose an innermost mark or, if unmarked, an unmatched step at a penalized boundary. A zero mode must vanish there and hence throughout the block. In the empty skeleton every path reduces to the vacuum, so its amplitude fixes all others. This also proves frustration freeness.

The height decomposition of Sections 5.5 and 10.3 applies for any $t>0$. At the cut after site $k$ the shape and height probabilities satisfy
$$
 p_h=\Pr\{h_k=h\},\qquad
 \Pr(w)=\frac{t^{2A(w)}}{\sum_{v\in\mathcal M_N}t^{2A(v)}}.
$$
Here $\lambda=(\lambda_a)$ denotes the distribution of squared Schmidt coefficients of $e$, in place of the growth constant used in the counting problem. The nonzero eigenvalues of the reduced density matrix on the left, counted with multiplicity, are precisely
$$
 \left\{p_h\,\lambda_{a_1}\cdots\lambda_{a_h}:
  0\le h\le\min(k,N-k),\quad a_i\in\operatorname{supp}\lambda\right\}. \tag{11.5}
$$
Indeed, at fixed height $h$, exactly $h$ arcs cross the cut, and each remaining arc lies entirely on one side. The area is additive, so the two sides can be summed over independently. Take a Schmidt decomposition on each crossing arc. On each side, read off the unmatched letters and the color basis labels at their endpoints in stack order. Distinct values of $h$ or distinct label strings give orthogonal vectors on each side. This proves (11.5) and, with natural logarithms, gives
$$
 S_k(\Omega_N(e,t))=H(p)+\mathbb E[h_k]\,S(e),\qquad
 S(e)=-\sum_a\lambda_a\log\lambda_a . \tag{11.6}
$$
Here $p$ depends only on $k,N,t$. All dependence on $e$ enters the entropy through the contribution of one crossing arc. At $t=1$ and $e=e_{\rm m}$ the state (11.4) coincides with the normalized vacuum projection computed above.

### 11.4 Area and volume laws at fixed spectrum

**Theorem 11.2.** Fix $t>1$ and put $b_k=\min(k,N-k)$. Uniformly over all lengths and cuts,
$$
 \boxed{S_k(\Omega_N(e,t))=b_k S(e)+O_{s,t}(1).} \tag{11.7}
$$
For $e_{\rm p}$, the entropy is uniformly bounded across every cut. For $e_{\rm m}$, the half-chain entropy is $\lfloor N/2\rfloor\log s+O_t(1+\log s)$. Even if we restrict the same-color coefficients $c_a$ to be nonnegative, we can vary $S(e_c)$ continuously over $[0,\log s]$. By Theorem 11.1, every energy level stays fixed throughout this variation, even in each joint charge sector.

**Proof.** Write $m=\lfloor N/2\rfloor$ and set $q=t^{-2}<1$. Take the highest path $u^m0^{N-2m}d^m$ as the reference. Define the height deficit $R_j=b_j-h_j$ and the area deficit $D=\sum_j R_j$. For step values $\sigma_i\in\{1,0,-1\}$, summing from the left and right ends separately gives
$$
 D=\sum_{i=1}^{m}(m+1-i)(1-\sigma_i)
   +\sum_{i=m+1}^{N}(i-m-1)(1+\sigma_i). \tag{11.8}
$$
The denominator in the normalized shape weight $q^D/\sum q^D$ is at least 1. Dropping the constraints on the shape yields
$$
 \mathbb E q^{-D/2}
 \le 3\prod_{j=1}^\infty(1+q^{j/2}+q^j)^2=:C_t<\infty . \tag{11.9}
$$
On the left, the deficit in each height increment is at most 2. Thus, given $R_m=r$, even assigning all the deficits to positions of least weight gives $D\ge r^2/4$. On the left half, $R_j$ is nondecreasing in $j$, and on the right half it is nondecreasing from right to left. At odd lengths, $R_{m+1}\le R_m+1$. It follows that
$$
 \Pr\{\max_j R_j\ge r+1\}\le C_t q^{r^2/8}. \tag{11.10}
$$
Hence $\mathbb E R_k=O_t(1)$ and $H(p)=H(R_k)=O_t(1)$. The latter estimate also follows directly by comparison with a geometric distribution. Substitution into (11.6) proves the theorem. ∎

**Entropies of other orders.** For each fixed $\alpha>0$ (including $\infty$), the same conclusion holds with both entropies in (11.7) replaced by the corresponding Rényi entropies. For $\alpha\ne1,\infty$, dividing $\operatorname{tr}\rho^\alpha$ by $(\sum_a\lambda_a^\alpha)^{b_k}$ gives $\sum_r\Pr(R_k=r)^\alpha(\sum_a\lambda_a^\alpha)^{-r}$. Equation (11.10) bounds this sum uniformly from above. A bounded value of $r$ with probability uniformly bounded away from zero gives a lower bound. For $\alpha=\infty$, take the largest eigenvalue directly. Order zero is exceptional. Even for a product color state, $b_k+1$ heights have positive probability, so the order-zero entropy is $\log(b_k+1)$.

### 11.5 Site permutations and matrix product approximations

#### Single-site invariants

A change in which sites lie on each side of a cut can change its entropy. To test for equivalence under such a rearrangement, we use an invariant independent of the ordering of the sites. Let $S_i^{(1)}$ be the entropy of the single-site reduced state and $\sigma_i$ the random step value. Since every shape in (11.4) ends at height zero, tracing out the other sites removes all coherence between different step values. For a given step value, tracing over the shapes at the other sites also retains only terms with identical shapes. The single-site color states at the two endpoints of an arc are the two reduced states of $e$. Thus
$$
 S_i^{(1)}=H(\sigma_i)+\Pr(\sigma_i\ne0)S(e).
$$
At a site a distance $d$ from the center, a single deviation of the step value from the highest path implies $D\ge d-O(1)$ by (11.8). By (11.9), the probability of such a deviation decays exponentially in $d$. Hence $\sum_i H(\sigma_i)=O_t(1)$, and the expected total number of flat steps is also $O_t(1)$. It follows that
$$
 \sum_{i=1}^N S_i^{(1)}=N S(e)+O_{s,t}(1). \tag{11.11}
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
\end{aligned}\tag{11.12}
$$
For the first line, truncate to $R_m\le L$ and renormalize. By (11.10), it suffices to take $L=O_t(1+\sqrt{\log(1/\epsilon)})$. At most $L+2$ heights remain at any cut. Given the height at the cut, the central truncation condition constrains only the side containing the center, so the decomposition in (11.5) still has just one term per height. Successive Schmidt decompositions give the desired matrix product state. A single truncation thus controls the error over the entire chain.

The upper bound in the second line follows directly from the exact rank in (11.5). The largest eigenvalue at the central cut satisfies
$$
 \max_r \Pr(R_m=r)\,s^{-m+r}\le C_{s,t}s^{-m},
$$
because the Gaussian tail bound (11.10) dominates $s^r$. The squared overlap of a state of Schmidt rank at most $B$ with the target is bounded above by the sum of the largest $B$ eigenvalues, giving the lower bound.

### 11.6 Optimal bond dimension for general pair states

For nonuniform Schmidt weights we can sharpen (11.12). Draw $A$ according to $\Pr(A=a)=\lambda_a$. The self-information of a single pair, $Y=-\log\lambda_A$, has mean $S=S(e)$ and variance $V_e$. In this calculation $\Phi$ denotes the standard normal distribution function. We continue to write $e_{\rm m}$ for the maximally entangled pair. Fix $0<\epsilon<1$ and $t>1$. If $V_e>0$, then
$$
 \boxed{\log B_\epsilon(e)
  =mS+\sqrt{m V_e}\,\Phi^{-1}(1-\epsilon)-\tfrac12\log m+O_{e,t,\epsilon}(1).} \tag{11.13}
$$
If $V_e=0$, the nonzero weights are uniform on their support. In this case $\log B_\epsilon=mS+O_{e,t,\epsilon}(1)$. For a support of size 1, use the first line of (11.12). Otherwise, replace $s$ by the support size in the proof of the second line.

At a single cut, compressing the string of independent colors is a classical fixed-length coding problem. The third-order term is known in this setting. See the [earlier results cited in Theorem 1 of Chen, Effros, and Kostina](https://arxiv.org/pdf/1902.03366#page=3) and the [second-order asymptotic analysis of Datta and Leditzky](https://arxiv.org/abs/1403.2543). Here we must also show that after truncation at the central cut, the ranks at all other cuts simultaneously satisfy the bound to the precision of (11.13).

**Proof.** Sample a Schmidt label at the central cut with probabilities given by the eigenvalues in (11.5). First draw $r=R_m$, then draw $h=m-r$ independent colors. Write $T_h=\sum_{j=1}^h Y_j$, $z=\Phi^{-1}(1-\epsilon)$, and $x_0=mS+\sqrt{mV_e}\,z$. For any fixed $a\ge0$,
$$
 \Pr\{r\le m/2,\ T_{m-r}+ar\le x\}
   =\Phi\!\left(\frac{x-mS}{\sqrt{mV_e}}\right)+O_{a,e,t}(m^{-1/2})
 \tag{11.14}
$$
uniformly in real $x$. Indeed, for $r\le m/2$ we can apply the [Berry–Esseen theorem](https://www.math.uci.edu/~rvershyn/papers/berry-esseen.pdf) because the finite color support ensures a finite third absolute central moment. Replacing the mean and standard deviation of the resulting normal distribution by $mS,\sqrt{mV_e}$ changes its distribution function by at most $C(r/\sqrt m+r/m)$ uniformly. This follows from boundedness of the normal density and of $|x|\Phi'(x)$. Average using (11.10). The remaining tail is negligible.

Take $a=0$. There are fixed constants $C_-,c>0$ such that $\Pr(T_{m-r}\le x_0-C_-)\le1-\epsilon-c/\sqrt m$. Indeed, since $\Phi'(z)>0$, a sufficiently large constant shift dominates the error in (11.14). Each remaining Schmidt weight is at most $e^{-x_0+C_-}$. Hence attaining the required squared overlap takes at least $c\,e^{x_0-C_-}/\sqrt m$ directions.

For the upper bound, fix $a>\log s$ and retain only terms in the central Schmidt decomposition satisfying
$$
 r\le m/2,\qquad T_{m-r}\le x_0+C_+-ar .
$$
By (11.14), for a sufficiently large fixed $C_+$, the retained squared coefficients sum to at least $1-\epsilon$. For every $h\ge m/2$, the number of color strings of length $h$ with self-information at most $x$ is bounded by $Ce^x/\sqrt m$. To see this, partition $(-\infty,x]$ into unit intervals. By Berry–Esseen, the probability of the $j$th interval $(x-j-1,x-j]$ is at most $C/\sqrt m$, and each string in it has probability at least $e^{-x+j}$. Summing over $j\ge0$ gives the bound.

Now consider an arbitrary cut $k$. Given $R_m=r$, its height can take only the nonnegative values in $b_k-r-1,\ldots,b_k$. Order the colors of crossing arcs from outermost to innermost. The arcs crossing both $k$ and the central cut form a prefix of the central string. Any other arc crossing $k$ must close with a down step in the left half if $k<m$, or open with an up step in the right half if $k>m$. There are at most $r+1$ such arcs, since the numbers of down steps in the left half and up steps in the right half are at most $r/2,(r+1)/2$, respectively. Thus for a given central string, the number of label strings at cut $k$ is at most $(r+2)^2s^{r+1}$, including the choices of height and number of extra arcs.

Once the label string at cut $k$ is fixed, the side containing the center alone determines whether a term survives the central truncation. The internal shapes and colors on the other side remain unrestricted and can still be combined into one vector. The rank at the cut is therefore at most the number of label strings counted above. Summing over all possible central strings gives
$$
 \operatorname{rank}\rho_k
 \le\frac{C e^{x_0+C_+}}{\sqrt m}\sum_{r\ge0}(r+2)^2s^{r+1}e^{-ar}
 \le C'\frac{e^{x_0}}{\sqrt m}.
$$
The same truncated state satisfies these bounds at all cuts simultaneously. Successive Schmidt decompositions, together with the lower bound, give (11.13). ∎

### 11.7 The common gap and the choice of pairing term

**Fixed area bias.** Fix $t>1$. The lowest positive energy of (11.1) is the same for all $e$. For sufficiently large $N$, it equals exactly the lowest positive energy of the single-color deformed Motzkin chain of the same length. Specifically,
$$
 \Delta_N=\bigl(K_N^{(1)}+o(1)\bigr)t^{-N^2/4-N-1/2},
 \qquad \operatorname{mult}(\Delta_N)=2s, \tag{11.15}
$$
where $K_N^{(1)}$ denotes [Eq. (4.5)](#sec-4) evaluated at $s=1$. More generally let $K_N^{(s)}$ denote that expression at $s$ colors. The single-color comparison here determines a gap, whereas the unitary equivalence of Theorem 11.1 compares entire spectra at fixed local dimension $2s+1$.

Indeed, (11.2) acts on the ordinary peak and $00$ exactly as the single-color term in (4.1). All marked peaks cost one unit of energy. Thus the empty skeleton gives the balanced single-color block, and the skeletons of length one give $s$ copies of the single-color one-step block for each orientation. By [Section 4.7](#sec-4) the positive spectrum of the balanced block and all but the first eigenvalue in each one-step block lie above $c_t\rho_{N-1}$, with $\rho_l=t^{-l^2/4-l-1/2}$.

For a longer skeleton containing a mark, retain the right endpoint of an innermost mark and the two ordinary intervals flanking that endpoint. Freeze the other letters and the full arc label as in Section 4.7. The retained operator is a single-color down-step problem of length at most $N-1$, with unit penalty when the interval inside the mark is empty. For a skeleton without marks use the first unmatched down-step and the left boundary penalty, or reflect the construction. In either case (4.19) gives the same lower bound $c_t\rho_{N-1}$. Since $\rho_N/\rho_{N-1}\to0$, the $2s$ one-step blocks determine (11.15).

**Critical point.** At $t=1$ the projector chain (11.1) falls under the [gap bound above the full kernel](#sec-9) with $W=P_{ud}-[e]$. Hence $cN^{-15/2}\le\Delta_N\le C/(N^3\log N)$. Combining (11.6) with the [cut-height asymptotics for uniform shapes](#sec-10) gives
$$
 S_m=\frac{2\sqrt N}{\sqrt{3\pi}}S(e)+\tfrac12\log N+O_s(1).
$$
At criticality the product and maximally entangled pairs thus give logarithmic and square-root growth, respectively, at the same spectrum.

**Separate pairing terms for each color.** Write $P_{\rm diag}=\sum_a[u^a d^a]$. Replace the second line of (11.1) by
$$
 \frac{[e_c-\sqrt s\,t\,00]+P_{\rm diag}-[e_c]}{1+t^2}
       +P_{ud}-P_{\rm diag} \tag{11.16}
$$
With $c_a=1/\sqrt s$, this gives exactly the [colored deformed chain of Zhang et al.](https://arxiv.org/pdf/1606.07795#page=6) in (4.1). Rotations of the same-color subspace extended by the identity on its complement still give simultaneous conjugation of the bond terms. In this version the shape amplitude is $s^{p(w)/2}t^{A(w)}$, where $p(w)$ is the number of matched pairs. Relative to the highest path, the extra probability factor is $s^{p(w)-m}\le1$, so the proofs of (11.9)–(11.13) remain valid. The common gap is given by (11.15) with $K_N^{(1)}$ replaced by the corresponding $K_N^{(s)}$. The bond terms of this original model generally fail to be projectors. The normalization in (11.1) ensures that every bond remains an orthogonal projector throughout the rotation.

### 11.8 Relation to earlier constructions

[Salberger and Korepin](https://arxiv.org/pdf/1605.03842#page=15) indexed color states by matched arcs (§3.1). [Cotler, Penington, and Ranard](https://arxiv.org/pdf/1702.06142) studied when spectral data determine locality. [Zhang and Klich](https://arxiv.org/pdf/2210.03038#page=9) used nonuniform pair states and a decomposition like (11.6) in two dimensions. Here (11.3) holds on the full Hilbert space. Adding or removing an adjacent arc preserves all exterior matches, including arcs enclosing the bond. The same exterior unitary therefore acts on both sides, giving bondwise equivalence without regrouping sites. See the [comparison with dualities, folding and history states](../../supplementary/Isospectral-spin-chains/文献核对.md).

Independent [bond tests](../../supplementary/Isospectral-spin-chains/checks/README.md) in the original tensor basis check (11.3) with complex color unitaries and resolve spectra by color charge.

<a name="sec-12"></a>

## 12. Conclusions

At fixed $t>1$, the lowest excitations of the open Fredkin and Motzkin chains involve two like-oriented unmatched steps and one unmatched step, respectively. The cost of moving a peak or a flat step past these defects determines the parity dependence of the gap. In the Motzkin sector with zero magnetization in each color, $s\ge2$, and unit boundary penalties, a marked arc gives the lowest excitation. Its energy is asymptotic to twice the gap at length $N-1$. For two colors its half-chain entropy differs from the ground-state value by $o(1)$.

The local pairing constraint affects both the path distribution and the kernel. At $t=1$ with a uniform equal-color pair, $\gamma=0$, $\eta\in\{0,1\}$ and $s\ge2$, the projected vacuum has half-chain entropy of order $\sqrt N$, whereas a Haar-typical pure ground state has extensive entropy. Taking $W=P_{ud}-[e]$ gives a unique ground state. Rotating the pair and its complementary projector together preserves the spectrum and the cut-height distribution but changes the entanglement per crossing arc. At fixed $t>1$, even charge-preserving rotations can change the leading entropy and the exponential growth rate of the bond dimension at fixed fidelity.

At criticality nested arcs give an open-chain gap bound $O(1/(N^3\log N))$, hence $z\ge3$ if the gap is $N^{-z+o(1)}$. For one pair projector at fixed color number and penalties, $z\le15/2$. The exact exponent, the critical sector ordering and the crossover to fixed $t>1$ remain open. The ring bound covers two excess down-steps at specified momenta and leaves zero magnetization open.
