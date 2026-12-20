# Matrix actions use row coordinates, as do categorical morphism matrices.

function _matrix_action_field(M::MatElem)
    K = base_ring(M)
    K isa Field || throw(ArgumentError("the matrices must be defined over a field"))
    return K
end

function _matrix_action_check_square(A, K, d, name)
    for a in A
        a isa MatElem || throw(ArgumentError("$name must contain matrices"))
        base_ring(a) == K || throw(ArgumentError("all matrices must have the same base field"))
        size(a) == (d, d) || throw(DimensionMismatch("all matrices in $name must have size ($d, $d)"))
    end
end

@doc raw"""
    adjoint_matrices(A::AbstractVector{<:MatElem}; space=:End)

Return the row-coordinate matrices of the conjugation actions
``Z \mapsto aZa^{-1}``, for ``a`` in `A`. The matrices in `A` must be
invertible, square, of the same size, and defined over the same field.

The keyword `space` selects the space of ``d\times d`` matrices on which
conjugation acts. For `space=:End`, the default, it is the full matrix space, with the
matrix units ``E_{ij}`` in row-major order as basis. For `space=:sl`, it is
the space of traceless matrices, with first the off-diagonal ``E_{ij}`` in
row-major order, then ``E_{ii}-E_{dd}`` for ``1 \leq i < d`` as basis. Thus a row vector of
coefficients is multiplied on the right by the returned action matrix.
The traceless space has dimension zero when ``d`` is zero or one.

The construction works in every characteristic and retains the input base
field and its precision. If the characteristic divides ``d``, the identity
matrix belongs to the traceless space; this subspace need not be an
irreducible representation. For ball fields, the result is computed at the
working precision of the input field.

These are row-coordinate matrices for ``Z\mapsto aZa^{-1}``, so
``C(ab)=C(b)C(a)``. If the ``a`` are the row matrices of a representation on
``V``, an endomorphism ``\varphi`` of ``V`` with row matrix ``Z`` is mapped by
conjugation ``\varphi\mapsto g\circ\varphi\circ g^{-1}`` to ``a^{-1}Za``.
So the conjugation action on ``\operatorname{End}(V)`` has the matrices
``C(a^{-1})``; the method for a [`BraidGroupRepresentation`](@ref) returns these.
"""
function adjoint_matrices(A::AbstractVector{<:MatElem}; space::Symbol=:End)
    space in (:sl, :End) || throw(ArgumentError("space must be :sl or :End"))
    traceless = space === :sl
    isempty(A) && return MatElem[]
    K = _matrix_action_field(first(A))
    d = size(first(A), 1)
    _matrix_action_check_square(A, K, d, "A")
    indices = traceless ? [(i, j) for i in 1:d for j in 1:d if i != j] :
                          [(i, j) for i in 1:d for j in 1:d]
    traceless && append!(indices, [(i, i) for i in 1:d-1])
    q = length(indices)
    result = MatElem[]
    for a in A
        ainv = d == 0 ? identity_matrix(K, 0) : inv(a)
        M = zero_matrix(K, q, q)
        for (s, (i, j)) in enumerate(indices), (t, (u, v)) in enumerate(indices)
            # A diagonal basis vector denotes E_ii - E_dd in the traceless case.
            M[s, t] = a[u, i] * ainv[j, v]
            if traceless && i == j
                M[s, t] -= a[u, d] * ainv[d, v]
            end
        end
        push!(result, M)
    end
    return result
end

function _matrix_intertwiner_data(A, B, supplied_basis)
    length(A) == length(B) || throw(DimensionMismatch("the matrix families must have the same length"))
    if isempty(A)
        supplied_basis === nothing && throw(ArgumentError(
            "empty matrix families require a nonempty basis to determine the field and matrix size"))
        isempty(supplied_basis) && throw(ArgumentError(
            "empty matrix families and an empty basis do not determine a field or matrix size"))
        H = first(supplied_basis)
        H isa MatElem || throw(ArgumentError("basis must contain matrices"))
        K = _matrix_action_field(H)
        m, n = size(H)
    else
        K = _matrix_action_field(first(A))
        m, n = size(first(A), 1), size(first(B), 1)
    end
    _matrix_action_check_square(A, K, m, "A")
    _matrix_action_check_square(B, K, n, "B")
    if supplied_basis !== nothing
        for H in supplied_basis
            H isa MatElem || throw(ArgumentError("basis must contain matrices"))
            base_ring(H) == K || throw(ArgumentError("basis matrices must have the same base field as the operators"))
            size(H) == (m, n) || throw(DimensionMismatch("basis matrices must have size ($m, $n)"))
        end
    end
    return K, m, n
end

function _matrix_intertwiner_unit_equations(A, B, K, m, n, positions)
    M = zero_matrix(K, length(A) * m * n, length(positions))
    for (k, (a, b)) in enumerate(zip(A, B)), (c, (i, j)) in enumerate(positions)
        offset = (k - 1) * m * n
        # A E_ij has only column j; E_ij B has only row i.
        for u in 1:m
            M[offset + (u - 1) * n + j, c] += a[u, i]
        end
        for v in 1:n
            M[offset + (i - 1) * n + v, c] -= b[j, v]
        end
    end
    return M
end

function _matrix_intertwiner_basis_equations(A, B, K, m, n, supplied_basis)
    M = zero_matrix(K, length(A) * m * n, length(supplied_basis))
    for (k, (a, b)) in enumerate(zip(A, B)), (c, H) in enumerate(supplied_basis)
        image = a * H - H * b
        offset = (k - 1) * m * n
        for i in 1:m, j in 1:n
            M[offset + (i - 1) * n + j, c] = image[i, j]
        end
    end
    return M
end

@doc raw"""
    intertwiner_equations(A, B; basis=nothing)
    intertwiner_equations(ρ::BraidGroupRepresentation,τ::BraidGroupRepresentation;basis=nothing)

Return the coefficient matrix for the simultaneous equations
``A_i H-H B_i=0``. The two matrix families must have the same length; the
matrices in `A` have size ``m \times m``, those in `B` size ``n \times n``,
all over the same field. The unknown ``H`` has size ``m \times n``.

By default, the columns correspond to the entries of ``H`` in row-major
order, or equivalently to the standard matrix units. With `basis`, the
columns instead correspond to the supplied matrices, which must have size
``m \times n`` over the same field. This permits restricting ``H`` to a
known subspace. Rows are ordered first by generator, then by matrix entry
in row-major order. Thus a column vector ``v`` is a solution precisely when
the returned matrix times ``v`` is zero.

An empty supplied basis gives a matrix with zero columns. Empty operator
families require a nonempty supplied basis to determine the field and
matrix size. No diagonal reduction changes this function's column order.
For braid representations, the strand counts and base fields must agree;
the stored Hom dimensions also determine the zero-row system for zero or one
strand.
"""
function intertwiner_equations(A::AbstractVector{<:MatElem}, B::AbstractVector{<:MatElem};
                              basis=nothing)
    K, m, n = _matrix_intertwiner_data(A, B, basis)
    if basis === nothing
        positions = [(i, j) for i in 1:m for j in 1:n]
        return _matrix_intertwiner_unit_equations(A, B, K, m, n, positions)
    end
    return _matrix_intertwiner_basis_equations(A, B, K, m, n, basis)
end

function _matrix_intertwiner_positions(A, B, K, m, n)
    positions = [(i, j) for i in 1:m for j in 1:n]
    remaining = Int[]
    # Exact equality is appropriate only for exact coefficient fields.
    if Oscar.is_exact_type(K)
        for (k, (a, b)) in enumerate(zip(A, B))
            if all(iszero(a[i, j]) for i in 1:m for j in 1:m if i != j) &&
               all(iszero(b[i, j]) for i in 1:n for j in 1:n if i != j)
                filter!(p -> a[p[1], p[1]] == b[p[2], p[2]], positions)
            else
                push!(remaining, k)
            end
        end
    else
        append!(remaining, eachindex(A))
    end
    return positions, remaining
end

@doc raw"""
    intertwiner_basis(A, B; basis=nothing)
    intertwiner_basis(ρ::BraidGroupRepresentation,τ::BraidGroupRepresentation;basis=nothing)

Return a basis of the matrices ``H`` satisfying ``A_i H=H B_i`` for every
pair of operators. The input conventions are those of
[`intertwiner_equations`](@ref). With `basis`, restrict ``H`` to the span of
the supplied linearly independent matrices.

The calculation uses OSCAR's matrix kernel. Over exact fields, if a pair
of operators is diagonal, the default unknowns are first restricted to
matrix units whose two diagonal eigenvalues agree. This reduction does
not change [`intertwiner_equations`](@ref) or the solution space.

For `AcbField` coefficients, use the package's numerical kernel at the
field's working precision. The returned matrices satisfy the intertwiner
equations to that precision; their number is a numerical rank decision,
not an exact certificate. No conversion to exact coefficients or increase
in precision is performed.
"""
function intertwiner_basis(A::AbstractVector{<:MatElem}, B::AbstractVector{<:MatElem};
                           basis=nothing)
    K, m, n = _matrix_intertwiner_data(A, B, basis)
    positions = nothing
    if basis === nothing
        positions, remaining = _matrix_intertwiner_positions(A, B, K, m, n)
        M = _matrix_intertwiner_unit_equations(A[remaining], B[remaining], K, m, n, positions)
    else
        M = _matrix_intertwiner_basis_equations(A, B, K, m, n, basis)
    end
    q = size(M, 2)
    q == 0 && return MatElem[]
    N = size(M, 1) == 0 ? identity_matrix(K, q) : kernel(M; side=:right)
    result = MatElem[]
    for c in 1:size(N, 2)
        H = zero_matrix(K, m, n)
        if basis === nothing
            for (i, (u, v)) in enumerate(positions)
                H[u, v] = N[i, c]
            end
        else
            for (i, E) in enumerate(basis)
                H += N[i, c] * E
            end
        end
        push!(result, H)
    end
    return result
end

@doc raw"""
    commutant_basis(A; basis=nothing)
    commutant_basis(ρ::BraidGroupRepresentation;basis=nothing)

Return a basis of the simultaneous commutant of `A`, namely the matrices
``H`` satisfying ``aH=Ha`` for all ``a`` in `A`. With `basis`, restrict the
commutant to the span of the supplied linearly independent matrices.
See [`intertwiner_basis`](@ref) for field and numerical conventions.
"""
commutant_basis(A::AbstractVector{<:MatElem}; basis=nothing) =
    intertwiner_basis(A, A; basis=basis)

@doc raw"""
    adjoint_matrices(ρ::BraidGroupRepresentation; space=:End)

Return the matrices of the Artin generators for the action of ``B_n`` on
``\operatorname{End}(V)``, or on ``\mathfrak{sl}(V)`` for `space=:sl`,
where ``V`` is the space of `ρ`. The braid ``\beta`` acts by conjugation,
``\varphi\mapsto\rho(\beta)\circ\varphi\circ\rho(\beta)^{-1}``. In the row
coordinates of `ρ` this is ``Z\mapsto A_\beta^{-1}ZA_\beta``, so the result is
`adjoint_matrices(inv.(matrices(ρ)); space)`. The bases of the matrix
spaces are those of the method for matrices.
"""
adjoint_matrices(ρ::BraidGroupRepresentation;space::Symbol=:End) =
    adjoint_matrices(MatElem[inv(a) for a in matrices(ρ)];space)

function _braid_intertwiner_data(ρ,τ,supplied_basis)
    number_of_strands(ρ) == number_of_strands(τ) || throw(ArgumentError(
        "the representations must have the same number of strands"))
    K = base_ring(ρ)
    K == base_ring(τ) || throw(ArgumentError(
        "the representations must have the same base field"))
    m,n = dim(ρ),dim(τ)
    if supplied_basis !== nothing
        for H in supplied_basis
            H isa MatElem && base_ring(H) == K || throw(ArgumentError(
                "basis matrices must have the representation's base field"))
            size(H) == (m,n) || throw(DimensionMismatch(
                "basis matrices must have size ($m, $n)"))
        end
    end
    K,m,n
end

function intertwiner_equations(ρ::BraidGroupRepresentation,τ::BraidGroupRepresentation;
                              basis=nothing)
    K,m,n = _braid_intertwiner_data(ρ,τ,basis)
    isempty(matrices(ρ)) && return zero_matrix(K,0,basis === nothing ? m*n : length(basis))
    intertwiner_equations(matrices(ρ),matrices(τ);basis)
end

function intertwiner_basis(ρ::BraidGroupRepresentation,τ::BraidGroupRepresentation;
                           basis=nothing)
    K,m,n = _braid_intertwiner_data(ρ,τ,basis)
    if isempty(matrices(ρ))
        basis !== nothing && return collect(basis)
        result = MatElem[]
        for i in 1:m,j in 1:n
            H = zero_matrix(K,m,n)
            H[i,j] = 1
            push!(result,H)
        end
        return result
    end
    intertwiner_basis(matrices(ρ),matrices(τ);basis)
end

commutant_basis(ρ::BraidGroupRepresentation;basis=nothing) =
    intertwiner_basis(ρ,ρ;basis)
