# Introduction

This wiki documents the project work for the course *Advanced Methods of Bioinformatics* ([course home page](https://www.bioinf.uni-leipzig.de/teaching/currentClasses/class233.html)), summer semester 2017.

The goal of the project is a toolbox for computing **minimum cycle bases** ([[MCB]]) of undirected graphs. Two algorithms are implemented:

- the [[Horton]] algorithm, a direct instance of the [[MCB-greedy method]]: it builds a polynomial-size candidate set of cycles and runs the greedy algorithm on it;
- the [[dePina]] algorithm, which avoids an explicit candidate set and independence test by maintaining auxiliary *witness* vectors.

All linear algebra is done over a prime field $`\mathbb{F}_p`$ (for $`p = 2`$ this is the usual undirected cycle space) or over $`\mathbb{Z}`$/$`\mathbb{Q}`$. For $`p \neq 2`$ and for $`\mathbb{Z}`$, cycles are represented as *oriented* edge vectors with entries in $`\{-1, 0, 1\}`$ (after fixing an arbitrary orientation of every edge).

# Structure

- [[Gauss]] — Gaussian elimination over $`\mathbb{F}_p`$ (and remarks on $`\mathbb{Z}`$), used for linear independence tests.
- [[MCB]] — definition and structural properties of minimum cycle bases.
- [[MCB-greedy method]] — the generic greedy scheme.
- [[Horton]] — Horton's candidate set and algorithm.
- [[dePina]] — de Pina's algorithm with witness vectors.
- [[isometric]], [[edge-short cycle]] — cycle properties shared by all MCB cycles.
- [[cycle family]], [[prototype cycles]] — Vismara's cycle families, used to describe *all* relevant cycles compactly.

---

# MCB

A **cycle basis** of a graph $`G = (V, E)`$ is a basis of its cycle space. For a connected graph the cycle space has dimension

```math
N = |E| - |V| + 1
```

(in general $`|E| - |V| + c`$, where $`c`$ is the number of connected components).

Given a weight function $`w: E \to \mathbb{R}_{>0}`$ (default: $`w \equiv 1`$, i.e. length = number of edges), the weight of a cycle is $`w(C) = \sum_{e \in C} w(e)`$ and the weight of a basis is the sum of the weights of its cycles. A **minimum cycle basis (MCB)** is a cycle basis of minimum weight. An MCB is in general not unique.

Properties (for positive edge weights):

- All MCBs have the same *length histogram*, i.e. the same multiset of cycle weights (a consequence of the matroid structure, see [[MCB-greedy method]]).
- Every cycle in an MCB is **elementary** (simple): no vertex is visited twice.
- Every cycle in an MCB is [[isometric]]: for any two vertices $`x, y`$ on $`C`$, one of the two paths between them along $`C`$ is a shortest path in $`G`$.
- Every cycle in an MCB is [[edge-short|edge-short cycle]].
- In **unweighted** graphs, every cycle in an MCB is **chordless**: there is no edge of $`G`$ between two vertices of $`C`$ that is not itself an edge of $`C`$ (the subgraph induced by $`V(C)`$ is exactly $`C`$). This follows from isometry. It does *not* hold for general weights (e.g. a unit-weight square with a heavy diagonal: the square is in the MCB although it has a chord).

# MCB-greedy method

## Introduction

An MCB-greedy method derives an MCB from a **candidate set** of cycles that is known to contain an MCB.

It maintains a partial cycle basis $`B`$ (a linearly independent set that can be extended to an MCB). The candidates are processed in order of increasing weight; each candidate is added to $`B`$ if it is linearly independent of $`B`$ (over the chosen field, see [[Gauss]]), and discarded otherwise.

## Remarks

The cycles of $`G`$ with linear independence form a (linear) matroid, so the greedy algorithm yields an optimal basis. Because of this and its simplicity, the method is very popular for MCB computation.

The problem with the naive version is the size of the candidate set: the number of cycles of a graph can grow exponentially in $`|V|`$ and $`|E|`$. This toolkit therefore focuses on algorithms that produce **polynomial-size** candidate sets still guaranteed to contain an MCB.

Implemented algorithms: [[Horton]] (greedy on Horton's candidate set) and [[dePina]] (not strictly a greedy over a fixed candidate set, but closely related).

## Algorithm

```
Input:  candidate set C of cycles of G = (V, E), containing an MCB
Output: an MCB of G

1  sort C by weight ascending: C_1, ..., C_k
2  B ← ∅
3  for i = 1 to k:
4      if B ∪ {C_i} is linearly independent:
5          B ← B ∪ {C_i}
6      if |B| = N: stop            // basis complete
7  return B
```

Line 6 is an optional early exit; $`N = |E| - |V| + 1`$ for connected graphs.

# Horton

Horton's algorithm (Horton, 1987) is the greedy algorithm (weight = cycle length) applied to a specific polynomial candidate set, the **Horton set**.

## Candidate set

Fix, for every pair of vertices $`u, t`$, one shortest path $`P(u, t)`$ — e.g. by computing a shortest-path tree rooted at every $`u`$ with BFS (unweighted) or [Dijkstra's algorithm](https://en.wikipedia.org/wiki/Dijkstra%27s_algorithm) (weighted). The choice must be consistent: always use the same fixed path for a pair.

Then for every vertex $`v \in V`$ and every edge $`e = (x, y) \in E`$:

- if $`P(v, x) \cap P(v, y) = \{v\}`$ (the two paths share only $`v`$) and $`e`$ lies on neither path, add the cycle
  ```math
  C(v, e) = P(v, x) + (x, y) + P(y, v)
  ```
  to the candidate set.

The Horton set has at most $`|V| \cdot |E|`$ elements; in practice many candidates coincide and duplicates can be removed.

**Why it works:** every MCB cycle $`C`$ is [[isometric]]. So for any vertex $`v`$ on $`C`$, the edge $`(x, y)`$ of $`C`$ "opposite" $`v`$ splits $`C`$ into two paths from $`v`$ that are shortest paths in $`G`$. Horton showed that the Horton set contains an MCB.

## Greedy step

The candidates are sorted by length and processed with the [[MCB-greedy method]]. Linear independence is tested with [[Gauss]] (`extendBase`). Grouping candidates by length is an optional speed-up: within a group the order is irrelevant, and the echelon form of all strictly shorter cycles is reused.

## Complexity

- All-pairs shortest paths: $`O(|V| |E|)`$ with BFS (unweighted), $`O(|V| (|E| + |V| \log |V|))`$ with Dijkstra.
- Candidates: $`O(|V| |E|)`$, each of length $`O(|V|)`$.
- Independence tests dominate: Gaussian elimination on up to $`|V||E|`$ vectors of length $`|E|`$.

# dePina

## Background

De Pina's algorithm (de Pina, 1995) originally worked with auxiliary edge sets. Written as the rows of an upper triangular scheme, each auxiliary set was updated depending on whether it shared an even or odd number of edges with the most recently chosen cycle. The cycle chosen in step $`k`$ was a shortest cycle sharing an odd number of edges with the $`k`$-th auxiliary set. By construction the chosen cycles are linearly independent and form an MCB.

Kavitha, Mehlhorn, Michail and Paluch (2004) gave a simpler algebraic formulation: fix a spanning tree $`T`$; a cycle is uniquely determined by its entries on the $`N`$ non-tree edges, so cycles and auxiliary sets can be treated as vectors in $`\mathbb{F}_2^N`$ (or $`\mathbb{F}_p^N`$). "Sharing an odd number of edges" becomes "having non-zero inner product". The auxiliary vectors are called **witnesses**: $`S_k`$ witnesses that $`C_k`$ is independent of $`C_1, \dots, C_{k-1}`$.

## Motivation

The motivation in this toolkit is performance. The classical approach builds a polynomial candidate set (the [[Horton]] set, or the [[prototype cycles]] of all [[cycle families|cycle family]]) and tests every candidate for independence.

De Pina instead extends a partial MCB $`M = \{C_1, \dots, C_{k-1}\}`$ (with $`k - 1 < N`$) directly. A cycle $`C`$ that is merely *different* from all cycles in $`M`$ is not enough — it must be linearly independent of $`M`$. A sufficient criterion:

- Choose a witness $`S`$ with $`\langle C_i, S \rangle = 0`$ for all $`C_i \in M`$ (so $`S \perp M`$).
- Any cycle $`C`$ with $`\langle C, S \rangle \neq 0`$ cannot be a linear combination of $`M`$ (such a combination would be orthogonal to $`S`$), hence $`C`$ is independent of $`M`$.

The next basis cycle is a **shortest cycle non-orthogonal to $`S`$**. This replaces the explicit independence test by an inner product with the witness.

The approach needs an inner product (i.e. a linear matroid over a field such as $`\mathbb{F}_p`$ or $`\mathbb{Q}`$); it does not apply to arbitrary matroids.

## Algorithm

```
Input:  connected graph G = (V, E), spanning tree T,
        non-tree edges e_1, ..., e_N  with  N = |E| - |V| + 1
Output: an MCB {C_1, ..., C_N}

for i = 1 to N:
    S_i ← e_i                          // unit vector in F_p^N
for k = 1 to N:
    C_k ← a shortest cycle with ⟨C_k, S_k⟩ ≠ 0
    for i = k+1 to N:
        if ⟨C_k, S_i⟩ ≠ 0:
            S_i ← S_i − (⟨C_k, S_i⟩ / ⟨C_k, S_k⟩) · S_k
return {C_1, ..., C_N}
```

Over $`\mathbb{F}_2`$ the scaling factor is always $`1`$ and the update is $`S_i \leftarrow S_i + S_k`$.

**Invariant:** after iteration $`k`$, $`\langle C_i, S_j \rangle = 0`$ for all $`1 \le i \le k < j \le N`$.

## Orthogonality

In the original $`\mathbb{F}_2`$ version, $`C`$ and $`S`$ are non-orthogonal iff they share an odd number of (non-tree) edges.

For $`\mathbb{F}_p`$ the update is the Gram–Schmidt-like step above: the multiple of $`S_k`$ is chosen so that the new $`S_i`$ satisfies $`\langle C_k, S_i \rangle = 0`$:

```math
\langle C_k, S_i - \lambda S_k \rangle = \langle C_k, S_i \rangle - \lambda \langle C_k, S_k \rangle = 0 \iff \lambda = \frac{\langle C_k, S_i \rangle}{\langle C_k, S_k \rangle}.
```

The division is well-defined because $`\langle C_k, S_k \rangle \neq 0`$ by the choice of $`C_k`$. Orthogonality to the earlier cycles $`C_1, \dots, C_{k-1}`$ is preserved, because both $`S_i`$ and $`S_k`$ are already orthogonal to them. This establishes the invariant.

Over $`\mathbb{Z}`$ there is no division; use the fraction-free update
```math
S_i \leftarrow \langle C_k, S_k \rangle \cdot S_i - \langle C_k, S_i \rangle \cdot S_k
```
(optionally divided by the gcd of its entries to limit coefficient growth), or compute over $`\mathbb{Q}`$.

## Correctness

**Linear independence.** Suppose $`\sum_{j} a_j C_j = 0`$ with not all $`a_j = 0`$, and let $`k`$ be the largest index with $`a_k \neq 0`$. Taking the inner product with $`S_k`$ and using the invariant ($`\langle C_j, S_k \rangle = 0`$ for $`j < k`$) gives $`a_k \langle C_k, S_k \rangle = 0`$, a contradiction since $`\langle C_k, S_k \rangle \neq 0`$. So $`C_1, \dots, C_N`$ are linearly independent, and since $`N`$ is the dimension of the cycle space, they form a basis.

**Minimality.** Among all MCBs choose one, $`B`$, that contains $`C_1, \dots, C_i`$ with $`i`$ maximal, and suppose $`i < N`$, i.e. $`C_{i+1} \notin B`$. Write $`C_{i+1} = \sum_{D \in B} \lambda_D D`$. Since $`\langle C_{i+1}, S_{i+1} \rangle \neq 0`$, some $`D`$ with $`\lambda_D \neq 0`$ satisfies $`\langle D, S_{i+1} \rangle \neq 0`$. This $`D`$ is none of $`C_1, \dots, C_i`$ (they are orthogonal to $`S_{i+1}`$). Because $`C_{i+1}`$ is a shortest cycle non-orthogonal to $`S_{i+1}`$, $`w(C_{i+1}) \le w(D)`$. Replacing $`D`$ by $`C_{i+1}`$ gives a basis (exchange lemma, as $`\lambda_D \neq 0`$) of weight $`\le w(B)`$, hence another MCB, which contains $`C_1, \dots, C_{i+1}`$. This contradicts the maximality of $`i`$.

## Open problems

1. **Finding the shortest non-orthogonal cycle is not implemented efficiently.** Options:
   - select the shortest cycle of the [[Horton]] set with $`\langle C, S_k \rangle \neq 0`$ (simple, candidate set computed once);
   - over $`\mathbb{F}_2`$: build the *signed graph* (two copies $`V^+`$, $`V^-`$ of $`V`$; edges in $`S_k`$ cross between the copies, all other edges stay within a copy) and take the shortest $`v^+ \to v^-`$ path over all $`v`$; this needs $`|V|`$ shortest-path computations per iteration.
2. **Witness initialisation runs over all edges.** Only the $`N`$ non-tree edges are needed: cycles are determined by their non-tree coordinates, so witnesses live in $`\mathbb{F}_p^N`$ rather than $`\mathbb{F}_p^{|E|}`$.

---

# Gauss

All arithmetic is in $`\mathbb{F}_p`$, $`p`$ prime, unless stated otherwise. **The following is pseudocode** (Haskell-like).

**Terminology:** "chevron form" = **row echelon form** (*Stufenform*); "upper chevron form" = **reduced row echelon form**.

For a non-zero vector $`u \in \mathbb{F}_p^n`$ define its **pivot** as the index of its first non-zero entry:
```math
\mathrm{piv}(u) = \min\{\, i \in [1:n] : u_i \neq 0 \,\}.
```

## Ordering of vectors

A list of vectors is in row echelon form iff its pivots are strictly increasing. The basis is therefore kept **sorted by pivot position**:

```math
u \prec v \;:\Longleftrightarrow\; \mathrm{piv}(u) < \mathrm{piv}(v).
```

In echelon form all pivots are distinct, so this is a total order on the basis. (Note: plain lexicographic order on the entries does *not* sort by pivot — e.g. $`(0,1) <_{\text{lex}} (1,0)`$ but $`\mathrm{piv}(0,1) > \mathrm{piv}(1,0)`$.)

## Extending the basis

The basis is stored as a list of vectors in row echelon form. To test a new vector $`u`$ for linear independence, it is **reduced** against the basis:

- for each basis vector $`b`$ in order of increasing pivot, eliminate the entry of $`u`$ at $`\mathrm{piv}(b)`$ by subtracting a multiple of $`b`$;
- if the result is the zero vector, $`u`$ is linearly dependent and is discarded;
- otherwise the reduced vector has a pivot different from all basis pivots and is inserted at the correct position.

Processing in order of increasing pivot is correct because subtracting $`b`$ only changes entries at positions $`\ge \mathrm{piv}(b)`$, so entries already eliminated stay zero.

```haskell
pivot :: Vector -> Int
pivot u = minimum [ i | i <- [1..n], u!i /= 0 ]

-- eliminate the entry of u at the pivot of b
reduceBy :: Vector -> Vector -> Vector
reduceBy u b = u - (u!i * inv (b!i)) * b
  where i = pivot b            -- no-op if u!i == 0

-- returns the extended basis (unchanged if u is dependent)
extendBase :: Vector -> [Vector] -> [Vector]
extendBase u bs
  | isZero r  = bs
  | otherwise = insertBy (comparing pivot) r bs
  where r = foldl reduceBy u bs
```

## Reduced row echelon form

1. **Normalize** every vector so that its pivot entry is $`1`$:
   ```math
   \mathrm{normalize}(u) = u_{\mathrm{piv}(u)}^{-1} \cdot u.
   ```
2. **Back-substitute:** for each vector $`r`$, clear the entry at $`\mathrm{piv}(r)`$ in every *earlier* vector $`b`$ (i.e. $`\mathrm{piv}(b) < \mathrm{piv}(r)`$) by $`b \leftarrow b - b_{\mathrm{piv}(r)} \cdot r`$. This does not touch the pivot entry of $`b`$, since $`r`$ is zero before its pivot.

```haskell
reducedEchelon :: [Vector] -> [Vector]      -- input sorted by pivot
reducedEchelon = foldr step [] . map normalize
  where
    -- the rows below b are already in reduced form
    step b rest = foldl clear b rest : rest
    clear b r   = b - (b ! pivot r) * r

normalize :: Vector -> Vector
normalize u = inv (u ! pivot u) * u
```

## Vector operations

All operations are elementwise in $`\mathbb{F}_p`$:

```math
k \cdot u = (k u_1 \text{ mod } p, \dots, k u_n \text{ mod } p), \qquad u + v = (u_1 \oplus v_1, \dots, u_n \oplus v_n),
```

where $`a \oplus b = (a + b) \text{ mod } p`$. Subtraction is $`u - v = u + (p-1)\cdot v`$.

The multiplicative inverse of $`a \neq 0`$ is computed with the extended Euclidean algorithm, or as $`a^{-1} = a^{p-2} \text{ mod } p`$ (Fermat's little theorem).

## Remark: elimination over $`\mathbb{Z}`$

$`\mathbb{Z}`$ is not a field, so `inv` does not exist. Either compute over $`\mathbb{Q}`$, or use fraction-free elimination: replace `reduceBy` by
```math
u \leftarrow b_i \cdot u - u_i \cdot b, \qquad i = \mathrm{piv}(b),
```
optionally dividing $`u`$ by the gcd of its entries to keep coefficients small (cf. the Bareiss algorithm).

---

# isometric

A cycle $`C`$ is **isometric** if

```math
\forall x, y \in V(C):\; d_G(x, y) = d_C(x, y),
```

i.e. for every pair of vertices on $`C`$, at least one of the two paths between them along $`C`$ is a shortest path in $`G`$. Here $`d_C`$ is the distance measured along the cycle.

Every cycle of an [[MCB]] is isometric (for positive edge weights).

# edge-short cycle

A cycle is **edge-short** if every edge can be completed to the cycle by two shortest paths. Precisely, for every edge $`e = (p, q)`$ of $`C`$ (unweighted case):

- **$`|C|`$ odd:** there is a vertex $`x \in V(C)`$ (the vertex opposite $`e`$) such that
  ```math
  C = P(x, p) + (p, q) + P(q, x),
  ```
  where $`P(x, p)`$, $`P(x, q)`$ are shortest paths in $`G`$, i.e. $`|P(x, p)| = d_G(x, p)`$ and $`|P(x, q)| = d_G(x, q)`$.
- **$`|C|`$ even:** there is an edge $`f = (u, v) \in E(C)`$ (the edge opposite $`e`$) such that
  ```math
  C = P(p, u) + (u, v) + P(v, q) + (q, p),
  ```
  with $`P(p, u)`$, $`P(q, v)`$ shortest paths in $`G`$.

**Remark:** every [[isometric]] cycle is edge-short — take the vertex or edge opposite $`e`$ on $`C`$; the two arcs of $`C`$ to it are shortest paths by isometry. In particular every [[MCB]] cycle is edge-short.

---

# cycle family

Fix a total order $`\pi`$ on $`V`$. For a vertex $`r`$ let $`G_r`$ be the subgraph induced by $`\{t : \pi(t) \le \pi(r)\}`$, and let

```math
V_r = \{\, t : \pi(t) < \pi(r),\; d_{G_r}(r, t) = d_G(r, t) \,\},
```

the vertices reachable from $`r`$ by a shortest path (of $`G`$) that uses only vertices lower than $`r`$.

Every cycle $`C`$ has a designated **top** vertex $`r`$, its highest vertex under $`\pi`$, and is described relative to $`r`$:

- **odd type** $`(r, p, q)`$: an edge $`(p, q)`$ opposite $`r`$, and $`C = P(r, p) + (p, q) + P(q, r)`$;
- **even type** $`(r, p, y, q)`$: a vertex $`y`$ opposite $`r`$ with neighbours $`p, q`$ on $`C`$, and $`C = P(r, p) + (p, y) + (y, q) + P(q, r)`$;

where all $`P(r, \cdot)`$ are shortest paths in $`G`$ through $`V_r`$. (In weighted graphs the names "odd"/"even" refer only to these two shapes, not to the number of edges.) All vertices of such a cycle other than $`r`$ lie in $`V_r`$.

A **cycle family** $`\mathcal{F}(C)`$ is the set of all cycles of the same type with the same $`r, p, q`$ (and $`y`$), obtained by replacing the paths $`P(r, p)`$, $`P(r, q)`$ by *any* other shortest paths from $`r`$ within $`V_r`$. All cycles of a family have the same length. Each family is represented by one [[prototype cycle|prototype cycles]].

## Counting the cycles of a family

Let $`D_r = (V_r \cup \{r\}, U_r)`$ be the directed graph whose arcs are the edges of $`G`$ lying on shortest paths from $`r`$ within $`V_r`$, oriented towards $`r`$. Every directed path from $`x \in V_r`$ to $`r`$ in $`D_r`$ is a shortest path in $`G`$.

Let $`\Psi_r(x)`$ be the number of shortest paths from $`x`$ to $`r`$ in $`D_r`$. It is computed by dynamic programming in order of increasing $`d(r, \cdot)`$:

```math
\Psi_r(r) = 1, \qquad \Psi_r(y) = \sum_{z \,:\, (y, z) \in U_r} \Psi_r(z).
```

(Do not enumerate the paths by DFS to count them — their number can be exponential.) Then

```math
|\mathcal{F}(C)| = \Psi_r(p) \cdot \Psi_r(q)
```

for a family with prototype $`(r, p, q)`$ or $`(r, p, y, q)`$, and the total number of cycles over a set of families is the sum of these products. The values can become very large; use arbitrary-precision integers.

# prototype cycles

Prototype cycles are representatives of [[cycle families|cycle family]]: each family has exactly one prototype, obtained by fixing one shortest path $`P(r, t)`$ for every $`t \in V_r`$ (Vismara, 1997).

## Algorithm

```
for each r in V, in ascending order of π:
    compute d_G(r, ·) and d_{G_r}(r, ·)            // BFS / Dijkstra
    V_r ← { t : π(t) < π(r), d_{G_r}(r, t) = d_G(r, t) }
    fix one shortest path P(r, t) for every t ∈ V_r
    for each y ∈ V_r:
        S_y ← ∅                                    // predecessors of y in D_r
        for each neighbour z of y with z ∈ V_r ∪ {r}:
            if d(r, z) + w(z, y) = d(r, y):
                S_y ← S_y ∪ {z}
            else if d(r, y) + w(y, z) ≠ d(r, z)
                    and π(z) < π(y)
                    and P(r, y) ∩ P(r, z) = {r}:
                output odd prototype  P(r, y) + (y, z) + P(z, r)
        for each pair p ≠ q in S_y with P(r, p) ∩ P(r, q) = {r}:
            output even prototype  P(r, p) + (p, y) + (y, q) + P(q, r)
```

Notes:

- The odd case requires that neither $`z`$ is a predecessor of $`y`$ nor $`y`$ of $`z`$, i.e. $`(y, z)`$ is not on a shortest path from $`r`$; the condition $`\pi(z) < \pi(y)`$ reports each such edge only once.
- The condition "paths meet only in $`r`$" guarantees that the result is an elementary cycle.
- This polynomial algorithm produces exactly one prototype per cycle family. To restrict to **relevant** families (those whose cycles lie in some [[MCB]]), each prototype is additionally tested for linear independence from the strictly shorter prototypes (using [[Gauss]]). The union of all MCBs is the union of the relevant families.
