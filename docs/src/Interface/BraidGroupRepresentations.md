# [Braid group representations](@id braid-group-representations)

Let $\mathcal C$ be a braided $k$-linear monoidal category, and let $X,T$
be objects. The braiding gives an action of the braid group $B_n$ on
$\operatorname{Hom}_{\mathcal C}(T,X^{\otimes n})$ by postcomposition.
TensorCategories.jl constructs its matrices from the categorical braiding and
associator. The construction requires a finite computable Hom basis and
coordinates for composites in that basis. It applies to concrete and skeletal
models, without a semisimplicity or unitarity assumption.

## Tensor powers and the action

To specify the action in a nonstrict category, we fix the left-associated
tensor powers

```math
P_0=\mathbb 1,\qquad P_1=X,\qquad
P_n=P_{n-1}\otimes X\quad(n\geq2).
```

These parentheses are part of the construction. They are specified directly,
independently of the bracketing chosen by `tensor_power`.
For two strands the braid generator is $c_{X,X}$, in the
[braiding convention](@ref braided-categories). For three strands the two
endomorphisms of $P_3=(X\otimes X)\otimes X$ are

```math
\gamma_1=c_{X,X}\otimes\operatorname{id}_X,\qquad
\gamma_2=a_{X,X,X}^{-1}\circ
(\operatorname{id}_X\otimes c_{X,X})\circ a_{X,X,X}.
```

Here $a$ has the direction fixed under
[associators](@ref monoidal-categories). For additional strands, the first
$n-2$ generators are obtained by tensoring the previous generators with
$\operatorname{id}_X$. The last generator is

```math
\gamma_{n-1}=a_{P_{n-2},X,X}^{-1}\circ
(\operatorname{id}_{P_{n-2}}\otimes c_{X,X})\circ
a_{P_{n-2},X,X}.
```

The hexagon axioms imply the Artin relations

```math
\gamma_i\gamma_{i+1}\gamma_i
=\gamma_{i+1}\gamma_i\gamma_{i+1},\qquad
\gamma_i\gamma_j=\gamma_j\gamma_i\quad(|i-j|>1).
```

The braiding has the convention of [EGNO; Definition 8.1.1](@cite). On
$V=\operatorname{Hom}_{\mathcal C}(T,P_n)$, each generator acts by
$f\mapsto\gamma_i\circ f$.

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
$K=\mathbb Q(\zeta_{16})$. Its noninvertible simple object $X$ satisfies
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
representations follow the target order:

```@example braid_representations
all_rho = braid_group_representation(X, simples(C), 3)
@assert dim.(all_rho) == [0, 0, 2]
dim.(all_rho)
```

A signed integer $i$ in a word denotes the generator with index $|i|$, with
negative sign denoting its inverse. Words are multiplied in their listed order
using row matrices. Since $\gamma_{i_1}\circ\gamma_{i_2}$ has the row matrix
$R_{i_2}R_{i_1}$, the matrix `rho([i_1,...,i_k])` is the row matrix of the
action of $\sigma_{i_k}\cdots\sigma_{i_1}$, the reversed word. Equivalently,
$v\mapsto v\,\rho([i_1,\ldots,i_k])$ is the right action of
$\sigma_{i_1}\cdots\sigma_{i_k}$. Traces and characteristic polynomials of a
word and its reverse can differ. For example, `[1,-2]` evaluates to $AB^{-1}$,
the row matrix of the action of $\sigma_2^{-1}\sigma_1$:

```@example braid_representations
W = rho([1, -2])
@assert W == A*inv(B)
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
| `basis(rho)` | its ordered basis of morphisms |
| `dim(rho)` | its dimension over the coefficient field, as an integer |
| `base_ring(rho)` | the coefficient field |
| `number_of_strands(rho)` | $n$ |
| `matrices(rho)`, `gens(rho)` | the row matrices of the Artin generators |
| `rho[i]` | the matrix of the $i$th Artin generator |
| `braid_generators(rho)` | the categorical generator endomorphisms of $P_n$ |
| `rho(word)` | the matrix of a signed word, in listed order |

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
$\mathfrak{sl}_d(k)=\{Z\in\operatorname{Mat}_d(k):\operatorname{tr}(Z)=0\}$
by $Z\mapsto AZA^{-1}$. The function `adjoint_matrices` constructs the row
matrices of these actions. Its default basis consists first of the
off-diagonal matrix units $E_{ij}$, in increasing order of $(i,j)$, followed
by $E_{ii}-E_{dd}$ for $1\leq i<d$.
For $d\geq1$, the resulting matrices have size
$(d^2-1)\times(d^2-1)$. For $d=0$ the traceless space is zero-dimensional.
For the Ising matrices above, $d=2$:

```@example braid_representations
adjoint = adjoint_matrices(rho)
@assert length(adjoint) == 2
@assert all(size(M) == (3, 3) for M in adjoint)
size(first(adjoint))
```

Writing $C(A)$ for this row matrix, the convention gives
$C(AB)=C(B)C(A)$: applying conjugation by $A$ and then by $B$ is
conjugation by $BA$. The Artin relations are unchanged by reversal, so the
resulting generator matrices again satisfy them. If $k$ has positive
characteristic dividing $d$, the identity matrix belongs to $\mathfrak{sl}_d(k)$; the
traceless action then has a fixed vector.

The option `traceless=false` instead uses the full matrix space, of dimension
$d^2$. The same intertwiner and commutant functions apply to the resulting
matrix tuples. With $r$ generators and a candidate basis of size $s$, the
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
```
