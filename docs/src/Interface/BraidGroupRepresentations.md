# [Braid group representations](@id braid-group-representations)

The braid group $B_n$ on $n\geq1$ strands is the group with generators
$\sigma_1,\ldots,\sigma_{n-1}$ and relations

```math
\sigma_i\sigma_{i+1}\sigma_i=\sigma_{i+1}\sigma_i\sigma_{i+1},\qquad
\sigma_i\sigma_j=\sigma_j\sigma_i\quad(|i-j|>1),
```

see [EGNO; Example 8.2.4](@cite). Let $\mathcal C$ be a braided $k$-linear
monoidal category, and let $X,T$ be objects. The braiding gives a
homomorphism from $B_n$ to the automorphisms of $X^{\otimes n}$, and hence an
action of $B_n$ on $\operatorname{Hom}_{\mathcal C}(T,X^{\otimes n})$ by
postcomposition. TensorCategories.jl constructs its matrices from the
braiding and the associator. The construction requires a finite computable Hom
basis and coordinates for composites in that basis. It applies to concrete and
skeletal models, without a semisimplicity or unitarity assumption.

## Tensor powers and the action

To specify the action in a nonstrict category, we fix the left-associated
tensor powers

```math
P_0=\mathbb 1,\qquad P_1=X,\qquad
P_n=P_{n-1}\otimes X\quad(n\geq2).
```

These parentheses are part of the construction; they do not depend on the
bracketing chosen by `tensor_power`. The braiding $c$ is that of
[EGNO; Definition 8.1.1](@cite), see the
[braiding convention](@ref braided-categories). For two strands the generator
is $\gamma_1=c_{X,X}$. For three strands the two endomorphisms of
$P_3=(X\otimes X)\otimes X$ are

```math
\gamma_1=c_{X,X}\otimes\operatorname{id}_X,\qquad
\gamma_2=a_{X,X,X}^{-1}\circ
(\operatorname{id}_X\otimes c_{X,X})\circ a_{X,X,X}.
```

Here $a$ has the direction fixed under
[associators](@ref monoidal-categories). For $n$ strands, the first
$n-2$ generators are those on $P_{n-1}$, tensored with
$\operatorname{id}_X$. The last generator is

```math
\gamma_{n-1}=a_{P_{n-2},X,X}^{-1}\circ
(\operatorname{id}_{P_{n-2}}\otimes c_{X,X})\circ
a_{P_{n-2},X,X}.
```

The $\gamma_i$ satisfy the relations of $B_n$, with the product in $B_n$
corresponding to composition: $\sigma_i\mapsto\gamma_i$ is a homomorphism from
$B_n$ to the automorphism group of $P_n$. For strict categories this is
[EGNO; Remark 8.2.5](@cite), a consequence of the hexagon axioms and the
naturality of $c$. On $V=\operatorname{Hom}_{\mathcal C}(T,P_n)$, the
generator $\sigma_i$ acts by $f\mapsto\gamma_i\circ f$.

The function `braid_group_representation(X,T,n)` stores this Hom space, its
ordered basis, and the generator matrices. If its basis is
$(b_1,\ldots,b_d)$, the matrix $R_i$ is determined by

```math
\gamma_i\circ b_j=\sum_{\ell=1}^d(R_i)_{j\ell}b_\ell.
```

Thus coordinates are row vectors and the action is $v\mapsto vR_i$.
The size $d$ is the dimension of the Hom space over $k$. In a split
semisimple category with simple $T$, this equals the multiplicity of $T$ in
$P_n$. Over a nonsplitting field, the Hom dimension includes the contribution
from $\operatorname{End}(T)$ and need not equal that multiplicity.

## An exact example

Consider the [Ising category](@ref ising-data) over
$K=\mathbb Q(\zeta_{16})$, with $\sqrt2=\zeta_{16}^2+\zeta_{16}^{-2}$ as the second
argument. Its noninvertible simple object $X$ satisfies
$X\otimes X=\mathbb 1\oplus\chi$ and $X^{\otimes3}=X\oplus X$.
Consequently, $\operatorname{Hom}(X,X^{\otimes3})$ has dimension two.

```@example braid_representations
using TensorCategories, Oscar
K, z = cyclotomic_field(16)
C = ising_category(K, z^2 + z^-2)
X = C[3]
rho = braid_group_representation(X, X, 3; check=true)
A, B = matrices(rho)
@assert A*B*A == B*A*B
@assert length(basis(rho)) == int_dim(hom_space(rho)) == dim(rho)
(number_of_strands(rho), dim(rho), size(A), size(B))
```

The result records three strands and two matrices of size $2\times2$.
`braid_generators(rho)` returns the corresponding categorical endomorphisms
of $P_3$; `braid_generators(X,3)` constructs those endomorphisms directly.
The Hom basis is the one supplied by the category model. Unitarity of its
coordinate matrices requires an appropriate Hermitian form and is a separate
question from constructing the representation.

To construct several target spaces for the same tensor power, pass a vector
of targets. The categorical generators are constructed once, and the returned
representations follow the target order. For skeletal categories, when Julia
runs with several threads, the generators and the targets are computed in
parallel. With `show_progress=true`, both methods display a progress meter:

```@example braid_representations
all_rho = braid_group_representation(X, simples(C), 3)
@assert dim.(all_rho) == [0, 0, 2]
dim.(all_rho)
```

A braid word is a list of nonzero integers: $i>0$ stands for $\sigma_i$ and
$-i$ for $\sigma_i^{-1}$. The word `[i_1,...,i_k]` denotes the braid
$\beta=\sigma_{i_1}\cdots\sigma_{i_k}$. The product in $B_n$ corresponds to
composition in $\mathcal C$, so $\beta$ acts on $P_n$ by
$\gamma_\beta=\gamma_{i_1}\circ\cdots\circ\gamma_{i_k}$ and on $V$ by
$f\mapsto\gamma_\beta\circ f$. The matrix `rho(word)` is the matrix of this
map in the convention above. As for all morphisms, the matrix of a composite
is the product in the reverse order:

```math
\texttt{rho([i_1,...,i_k])}=R_{i_k}\cdots R_{i_1},
```

with $R_{-i}=R_i^{-1}$. For example, `[1,-2]` is the braid
$\sigma_1\sigma_2^{-1}$, and its matrix is $B^{-1}A$:

```@example braid_representations
W = rho([1, -2])
@assert W == inv(B)*A
@assert rho(Int[]) == identity_matrix(K, dim(rho))
@assert det(W) == 1
show(stdout, MIME"text/plain"(), (tr(W), det(W))); println() # hide
```

The determinant is one because the Artin generators are conjugate and hence
have the same determinant. The empty word evaluates to the identity. For
$n=0$ and $n=1$ there are no Artin generators; the underlying spaces are
$\operatorname{Hom}(T,\mathbb 1)$ and $\operatorname{Hom}(T,X)$,
respectively.

| Operation | Meaning |
|:---|:---|
| `hom_space(rho)` | $\operatorname{Hom}(T,P_n)$ |
| `basis(rho)` | the ordered basis of morphisms in which the matrices are written |
| `dim(rho)` | its dimension over the coefficient field, as an integer |
| `base_ring(rho)` | the coefficient field |
| `number_of_strands(rho)` | $n$ |
| `matrices(rho)` | the row matrices of the Artin generators |
| `rho[i]` | the matrix of the $i$th Artin generator |
| `braid_generators(rho)` | the categorical generator endomorphisms of $P_n$ |
| `rho(word)` | the matrix of the braid $\sigma_{i_1}\cdots\sigma_{i_k}$ |
| `branching(rho, lower)` | `rho` restricted to $B_{n-1}$, in a basis adapted to the decomposition below |

## Restriction to $B_{n-1}$

Let $\mathcal C$ be split semisimple, and let $B_{n-1}\subseteq B_n$ be the
subgroup generated by $\sigma_1,\ldots,\sigma_{n-2}$. Then $P_{n-1}$ is the
direct sum of the simple objects $S$ with multiplicity spaces
$\operatorname{Hom}(S,P_{n-1})$. Since $P_n=P_{n-1}\otimes X$, this gives the
decomposition

```math
\operatorname{Hom}(T,P_n)\cong\bigoplus_S
\operatorname{Hom}(S,P_{n-1})\otimes\operatorname{Hom}(T,S\otimes X),
\qquad b\otimes e\mapsto(b\otimes\operatorname{id}_X)\circ e,
```

where $S$ runs through the simple objects. For $i\leq n-2$ the generator
$\gamma_i$ on $P_n$ is $\gamma'_i\otimes\operatorname{id}_X$, where
$\gamma'_i$ is the generator on $P_{n-1}$. Hence

```math
\gamma_i\circ(b\otimes\operatorname{id}_X)\circ e
=((\gamma'_i\circ b)\otimes\operatorname{id}_X)\circ e .
```

So $B_{n-1}$ preserves each summand $\operatorname{Hom}(S,P_{n-1})\otimes e$
and acts on it as on $\operatorname{Hom}(S,P_{n-1})$. In particular, the
restriction of the representation to $B_{n-1}$ is the direct sum of the
representations on $\operatorname{Hom}(S,P_{n-1})$, each with multiplicity
$\dim\operatorname{Hom}(T,S\otimes X)$. The last generator $\sigma_{n-1}$ in
general does not preserve these summands.

The function `branching(rho, lower)` takes the representations `lower` on
$\operatorname{Hom}(S,P_{n-1})$ for all simple objects $S$. It returns `rho`
written in the basis of the morphisms $(b\otimes\operatorname{id}_X)\circ e$,
together with the row and column ranges of the summands. In the
[$\mathrm{SU}(3)_3$ subcategory](@ref su3-subcategory), with simple objects
$\mathbb 1,8,10,\overline{10}$, the object $X=8$ satisfies
$X\otimes X=\mathbb 1\oplus2X\oplus10\oplus\overline{10}$. So
$\operatorname{Hom}(X,P_4)$ contains the summand $\operatorname{Hom}(X,P_3)$
twice:

```@example braid_branching
using TensorCategories, Oscar
C = TensorCategories.su_3_3_subcategory()
X = C[2]
lower = braid_group_representation(X, simples(C), 3)
rho = braid_group_representation(X, X, 4)
br = branching(rho, lower)
A = matrices(br.representation)
@assert all(A[k][b.range, b.range] == matrices(lower[b.source])[k]
            for b in br.blocks for k in 1:2)
[(b.source, b.index, b.range) for b in br.blocks]
```

Each entry gives the position of the representation of $S$ in `lower`, the
index of the basis vector $e$ of $\operatorname{Hom}(X,S\otimes X)$, and the
rows and columns of the summand. Here `lower` follows the order of
`simples(C)`.

## Intertwiners and commutants

Suppose that $A=(A_1,\ldots,A_r)$ and $B=(B_1,\ldots,B_r)$ are matrix
tuples over the same field, with respective matrix sizes $m\times m$ and
$n\times n$. A matrix $H$ intertwines their row actions when

```math
A_iH-HB_i=0\qquad(1\leq i\leq r).
```

These are linear equations in the $mn$ entries of $H$.
`intertwiner_equations(A,B)` returns their coefficient matrix, and
`intertwiner_basis(A,B)` returns a basis of the solution space as matrices of
size $m\times n$. In particular, `commutant_basis(A)` computes the matrices
commuting with every $A_i$. These functions also accept braid representation
objects.
The unknown entries are ordered row by row,
$(H_{11},\ldots,H_{1n},H_{21},\ldots,H_{mn})$, and the coefficient matrix
multiplies their column vector. With a supplied candidate basis, it instead
multiplies the column vector of coefficients in that basis.

For the two-dimensional Ising representation, the commutant consists of the
scalar matrices:

```@example braid_representations
commutant = commutant_basis(rho)
@assert length(commutant) == 1
@assert all(A*H == H*A && B*H == H*B for H in commutant)
length(commutant)
```

Larger computations can first impose part of the intertwining conditions.
If matrices $H_1,\ldots,H_s$ form a basis of the remaining candidates, pass them as
`basis` to solve the new equations with
$H=\sum_{j=1}^sc_jH_j$. There are then $s$ unknown coefficients instead of
$mn$ unknown entries.
For example, a matrix commuting with
$D=\operatorname{diag}(1,-1)$ is diagonal; imposing commutation with the flip
matrix leaves only scalar matrices:

```@example staged_commutant
using TensorCategories, Oscar
D = matrix(QQ, [1 0; 0 -1])
S = matrix(QQ, [0 1; 1 0])
diagonal_basis = commutant_basis([D])
equations = intertwiner_equations([S], [S]; basis=diagonal_basis)
joint_basis = commutant_basis([S]; basis=diagonal_basis)
@assert length(diagonal_basis) == 2
@assert length(joint_basis) == 1
@assert all(D*H == H*D && S*H == H*S for H in joint_basis)
(size(equations), length(joint_basis))
```

The coefficient matrix has size $4\times2$. This restriction is useful when a
known decomposition or a diagonal generator greatly reduces the candidate
space. The returned matrices form a basis of a linear solution space;
interpreting a scalar commutant as an irreducibility test requires additional
hypotheses, such as complete reducibility over an algebraically closed field.

## Adjoint matrices

For an invertible matrix $A$ of size $d\times d$, conjugation acts linearly on
$\operatorname{Mat}_d(k)$ by $Z\mapsto AZA^{-1}$. For a list of such
matrices, the function `adjoint_matrices` constructs the row matrices $C(A)$
of these actions, with respect to the matrix units $E_{ij}$ in row-major
order. With the option `space=:sl`, it constructs instead the matrices of the
action on the subspace
$\mathfrak{sl}_d(k)=\{Z\in\operatorname{Mat}_d(k):\operatorname{tr}(Z)=0\}$,
with respect to the basis consisting first of the off-diagonal matrix units
$E_{ij}$, in increasing order of $(i,j)$, followed by $E_{ii}-E_{dd}$ for
$1\leq i<d$. For $d\geq1$, these matrices have size
$(d^2-1)\times(d^2-1)$. For $d=0$ the traceless space is zero-dimensional. In the row convention, $C(AB)=C(B)C(A)$: applying
conjugation by $A$ and then by $B$ is conjugation by $BA$. If $k$ has positive
characteristic dividing $d$, the identity matrix belongs to
$\mathfrak{sl}_d(k)$; the traceless action then has a fixed vector.

For a braid group representation `rho` on $V$, the braid $\beta$ acts on
$\operatorname{End}(V)$ by
$\varphi\mapsto\rho(\beta)\circ\varphi\circ\rho(\beta)^{-1}$. If $Z$ is the row
matrix of $\varphi$ and $R_\beta$ that of $\rho(\beta)$, the row matrix of the
image is $R_\beta^{-1}ZR_\beta$. So $\sigma_i$ acts by $C(R_i^{-1})$, and
`adjoint_matrices(rho)` returns these matrices. They are the matrices of the
action of $B_n$ on $\operatorname{End}(V)$, or on $\mathfrak{sl}(V)$ with
`space=:sl`, in the convention of this page. For the Ising
representation above, $d=2$:

```@example braid_representations
adjoint = adjoint_matrices(rho; space=:sl)
@assert length(adjoint) == 2
@assert all(size(M) == (3, 3) for M in adjoint)
@assert adjoint == adjoint_matrices([inv(A), inv(B)]; space=:sl)
size(first(adjoint))
```

The same intertwiner and commutant functions apply to the resulting matrix
tuples. With $r$ generators and a candidate basis of size $s$, the
intertwiner coefficient matrix has $rmn$ rows and $s$ columns. In particular,
adjoint commutant equations can be much larger than the original braid
matrices; using a restricted candidate basis can substantially reduce their
size.

## Numerical coefficient fields

The construction also works over supported numerical coefficient fields.
It keeps the working precision of the category's base field. The optional
`check=true` tests the Artin relations using the numerical comparison at that
precision; success means that the equations hold at the chosen working
precision. See [numerical computations](@ref numerical-computations) for the
interpretation of ball-valued checks.
For complex ball coefficients, the intertwiner and commutant functions also
solve their linear systems at the working precision. Their basis sizes depend
on numerical rank decisions. Repeat a calculation at higher precision when
using those dimensions as mathematical evidence.

For example, the flip braiding on two-dimensional complex vector spaces
gives an eight-dimensional action on
$\operatorname{Hom}(\mathbb 1,X^{\otimes3})$:

```@example numerical_braid_representations
using TensorCategories, Oscar
L = AcbField(128)
V = vector_spaces(L)
Y = VectorSpaceObject(V, 2)
rho = braid_group_representation(Y, one(V), 3; check=true)
@assert precision(base_ring(rho)) == 128
(dim(rho), precision(base_ring(rho)))
```

## Functions

```@docs
BraidGroupRepresentation
braid_group_representation
braid_generators
hom_space
number_of_strands
adjoint_matrices
intertwiner_equations
intertwiner_basis
commutant_basis
branching
```
