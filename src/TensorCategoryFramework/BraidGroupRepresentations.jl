@doc raw"""
    BraidGroupRepresentation

The action of the braid group ``B_n`` on a finite-dimensional space
``\operatorname{Hom}(T,P_n)`` by postcomposition, where ``P_0=\mathbf 1``,
``P_1=X`` and ``P_n=P_{n-1}\otimes X``. Construct it with
[`braid_group_representation`](@ref).

Use [`hom_space`](@ref) for the represented space, `basis(ρ)` for the ordered
basis of morphisms in which the matrices are written, `matrices(ρ)` for the
matrices of the Artin generators, and [`braid_generators`](@ref) for their
categorical endomorphisms of ``P_n``. As for morphisms, coordinates are row
vectors: the generator ``\sigma_i`` acts by ``v\mapsto vA_i``.

The call `ρ([i₁,…,iₖ])` returns the matrix of the braid
``\sigma_{i_1}\cdots\sigma_{i_k}``, where `-i` denotes ``\sigma_i^{-1}``. Since
the matrix of ``f\circ g`` is the matrix of ``g`` times the matrix of ``f``,
this is ``A_{i_k}\cdots A_{i_1}``.
"""
struct BraidGroupRepresentation{H<:AbstractHomSpace,M<:MatElem}
    X::Object
    n::Int
    space::H
    basis::Vector
    generator_morphisms::Vector{Morphism}
    generator_matrices::Vector{M}
end

function _braid_strand_count(n::Integer)
    0 <= n <= typemax(Int) || throw(ArgumentError(
        "the number of strands must be nonnegative and fit in Int"))
    Int(n)
end

# The left-bracketed power P_n and the Artin generators on it. Generator i < k-1
# on P_k is generator i on P_{k-1} tensored with id_X; the last one braids the
# last two factors after moving the parentheses.
function _braid_tensor_action(X::Object,n::Int;progress=nothing)
    C = parent(X)
    is_braided(C) || throw(ArgumentError("the category must supply a braiding"))
    n == 0 && return one(C),Morphism[]
    n == 1 && return X,Morphism[]

    powers = Object[X,X ⊗ X]
    crossing = braiding(X,X)
    generators = Morphism[crossing]
    identity_X = id(X)
    threaded = _allows_threads(X)
    p = progress === nothing ? nothing : _progress_meter(n-2,progress)
    for k in 3:n
        prefix = powers[k-2]
        push!(powers,powers[end] ⊗ X)
        previous = generators
        generators = Vector{Morphism}(undef,k-1)
        # The k-1 generators on P_k are independent of each other.
        _threaded_foreach(1:k-1;threaded) do i
            generators[i] = i < k-1 ? previous[i] ⊗ identity_X :
                compose(associator(prefix,X,X),id(prefix) ⊗ crossing,
                        inv_associator(prefix,X,X))
        end
        p === nothing || ProgressMeter.next!(p)
    end
    powers[end],generators
end

@doc raw"""
    braid_generators(X::Object,n::Integer)
    braid_generators(ρ::BraidGroupRepresentation)

Return the categorical Artin generators ``\gamma_1,\ldots,\gamma_{n-1}`` on the
left-bracketed tensor power ``P_n`` of `X`. The generator ``\gamma_i`` braids
the factors ``i`` and ``i+1`` by ``c_{X,X}``, with the required associators
inserted. All returned morphisms are endomorphisms of ``P_n``. For ``n\le1``
the list is empty. The category must supply a braiding.

This bracketing is part of the definition; the general `tensor_power` may
choose a different one. The method for a representation returns its stored
generators.
"""
function braid_generators(X::Object,n::Integer)
    _,generators = _braid_tensor_action(X,_braid_strand_count(n))
    generators
end

braid_generators(ρ::BraidGroupRepresentation) = ρ.generator_morphisms

@doc raw"""
    hom_space(ρ::BraidGroupRepresentation)

Return the represented space ``\operatorname{Hom}(T,P_n)``. Its domain is `T`
and its codomain is the left-bracketed tensor power ``P_n``. The matrices of
`ρ` are written in `basis(ρ)`. This is the basis of the Hom space, except for
representations returned by [`branching`](@ref).
"""
hom_space(ρ::BraidGroupRepresentation) = ρ.space

@doc raw"""
    number_of_strands(ρ::BraidGroupRepresentation)

Return the number ``n`` of strands. For ``n\le1`` there are no Artin
generators.
"""
number_of_strands(ρ::BraidGroupRepresentation) = ρ.n

base_ring(ρ::BraidGroupRepresentation) = base_ring(hom_space(ρ))
basis(ρ::BraidGroupRepresentation) = ρ.basis
dim(ρ::BraidGroupRepresentation) = int_dim(hom_space(ρ))
matrices(ρ::BraidGroupRepresentation) = ρ.generator_matrices
function getindex(ρ::BraidGroupRepresentation,i::Integer)
    1 <= i <= length(matrices(ρ)) || throw(ArgumentError(
        "the Artin-generator index must lie between 1 and n-1"))
    matrices(ρ)[Int(i)]
end

function _braid_matrix_equal(A::MatElem,B::MatElem)
    size(A) == size(B) || return false
    K = base_ring(A)
    if K isa AcbField
        return all(_acb_approximately_equal(A[i,j],B[i,j])
                   for i in 1:number_of_rows(A),j in 1:number_of_columns(A))
    elseif K isa Union{ArbField,ComplexField}
        return overlaps(A,B)
    end
    A == B
end

function _check_braid_relations(A)
    for i in 1:length(A)-1
        _braid_matrix_equal(A[i]*A[i+1]*A[i],A[i+1]*A[i]*A[i+1]) ||
            throw(ArgumentError("the constructed matrices fail an adjacent Artin braid relation"))
    end
    for i in 1:length(A),j in i+2:length(A)
        _braid_matrix_equal(A[i]*A[j],A[j]*A[i]) ||
            throw(ArgumentError("the constructed matrices fail a distant Artin braid relation"))
    end
    nothing
end

@doc raw"""
    braid_group_representation(X::Object,T::Object,n::Integer;check=false,show_progress=false)

Construct the action of ``B_n`` on ``\operatorname{Hom}(T,P_n)`` by
postcomposition, ``\sigma_i\cdot f=\gamma_i\circ f``, where ``P_0=\mathbf1``,
``P_1=X``, ``P_n=P_{n-1}\otimes X``, and ``\gamma_i`` are the
[`braid_generators`](@ref). The objects `X,T` must lie in the same braided
linear monoidal category with finite computable Hom bases. Simplicity,
semisimplicity, splitting, unitarity and characteristic zero are not
required.

The coordinate row ``v`` of a morphism becomes ``vA_i`` under ``\sigma_i``,
where `Aᵢ = matrices(ρ)[i]`. For three strands,
``\gamma_1=c_{X,X}\otimes\operatorname{id}_X`` and
``\gamma_2=a^{-1}_{X,X,X}\circ(\operatorname{id}_X\otimes c_{X,X})\circ a_{X,X,X}``.

The field and its precision are kept. With `check=true`, the adjacent and
distant Artin relations are also tested; for ball coefficients this is a test
at the working precision. With `show_progress=true`, a progress meter is shown
while the generators are constructed.

For ``n\le1`` there are no generator matrices. For a non-split simple `T`,
`dim(ρ)` is the dimension over the base field, not the multiplicity of `T`.
"""
function braid_group_representation(X::Object,T::Object,n::Integer;check::Bool=false,
                                    show_progress::Bool=false)
    parent(X) == parent(T) || throw(ArgumentError(
        "X and T must belong to the same category"))
    is_linear(parent(X)) || throw(ArgumentError("the category must be linear"))
    strands = _braid_strand_count(n)
    power,generators = _braid_tensor_action(X,strands;
        progress = _progress_description(show_progress,"Braid generators"))
    _braid_hom_representation(X,T,strands,power,generators;check)
end

function _braid_hom_representation(X,T,n,power,generators;check)
    H = Hom(T,power)
    K = base_ring(H)
    M = typeof(zero_matrix(K,int_dim(H),int_dim(H)))
    A = M[matrix(_hom_linear_map(H,H,h -> g ∘ h)) for g in generators]
    check && _check_braid_relations(A)
    BraidGroupRepresentation(X,n,H,collect(basis(H)),generators,A)
end

@doc raw"""
    braid_group_representation(X::Object,targets::AbstractVector{<:Object},n::Integer;check=false,show_progress=false)

Construct the actions on ``\operatorname{Hom}(T,P_n)`` for all `targets`, in
the given order. The tensor power and its generators are constructed once and
shared. All targets must lie in the category of `X`. If the category allows
it, the targets are handled in several threads.
"""
function braid_group_representation(X::Object,targets::AbstractVector{<:Object},
                                    n::Integer;check::Bool=false,
                                    show_progress::Bool=false)
    all(T -> parent(T) == parent(X),targets) || throw(ArgumentError(
        "X and all targets must belong to the same category"))
    is_linear(parent(X)) || throw(ArgumentError("the category must be linear"))
    strands = _braid_strand_count(n)
    power,generators = _braid_tensor_action(X,strands;
        progress = _progress_description(show_progress,"Braid generators"))
    result = Vector{BraidGroupRepresentation}(undef,length(targets))
    _threaded_foreach(eachindex(targets);
                      threaded = _allows_threads(X) && _allows_threads(targets),
                      progress = _progress_description(show_progress,"Braid matrices")) do j
        result[j] = _braid_hom_representation(X,targets[j],strands,power,generators;check)
    end
    isempty(result) ? result : identity.(result)
end

function (ρ::BraidGroupRepresentation)(word::AbstractVector{<:Integer})
    A = matrices(ρ)
    result = identity_matrix(base_ring(ρ),dim(ρ))
    # The matrix of σ_{i₁}⋯σ_{iₖ} is A_{iₖ}⋯A_{i₁}.
    for i in word
        -length(A) <= i <= length(A) && i != 0 || throw(ArgumentError(
            "a braid word entry must be a nonzero signed Artin-generator index"))
        generator = A[Int(abs(i))]
        result = (i > 0 ? generator : inv(generator)) * result
    end
    result
end

# The rows of the result are the coordinates of the morphisms fs in basis(ρ).
function _braid_coordinates(ρ::BraidGroupRepresentation,fs)
    H = hom_space(ρ)
    K = base_ring(ρ)
    d = dim(ρ)
    coordinates(gs) = begin
        M = zero_matrix(K,length(gs),d)
        for (j,g) in enumerate(gs)
            c = express_in_basis(g,H)
            for l in 1:d
                M[j,l] = c[l]
            end
        end
        M
    end
    P = coordinates(fs)
    basis(ρ) == basis(H) && return P
    P*inv(coordinates(basis(ρ)))
end

@doc raw"""
    branching(ρ::BraidGroupRepresentation,lower::AbstractVector{<:BraidGroupRepresentation})

Restrict the action of ``B_n`` on ``V=\operatorname{Hom}(T,P_n)`` to the
subgroup ``B_{n-1}`` generated by ``\sigma_1,\ldots,\sigma_{n-2}``. Here
`lower` contains the representations on ``\operatorname{Hom}(S,P_{n-1})`` for
the simple objects ``S`` of a split semisimple category, for example
`braid_group_representation(X,simples(C),n-1)`.

Since ``P_n=P_{n-1}\otimes X`` and the category is split semisimple, the
morphisms ``(b\otimes\operatorname{id}_X)\circ e``, with ``b`` in
`basis(lower[s])` and ``e`` in the basis of
``\operatorname{Hom}(T,S\otimes X)``, form a basis of ``V``. This is the
decomposition
```math
V\cong\bigoplus_S\operatorname{Hom}(S,P_{n-1})\otimes\operatorname{Hom}(T,S\otimes X).
```
For ``i\le n-2`` we have ``\gamma_i=\gamma'_i\otimes\operatorname{id}_X``, so
``\sigma_i`` maps ``(b\otimes\operatorname{id}_X)\circ e`` to
``((\gamma'_i\circ b)\otimes\operatorname{id}_X)\circ e``. Hence each summand
``\operatorname{Hom}(S,P_{n-1})\otimes e`` is invariant under ``B_{n-1}``, and
``B_{n-1}`` acts on it by the matrices of `lower[s]`.

Return a named tuple `(representation, blocks)`. The representation is `ρ`
written in this basis, ordered by `s`, then by ``e``, then by ``b``. Each
entry of `blocks` is a named tuple `(source, index, range)`: the rows and
columns in `range` belong to the summand for `lower[source]` and the
`index`-th basis vector of ``\operatorname{Hom}(T,S\otimes X)``. The matrices of
``\sigma_1,\ldots,\sigma_{n-2}`` are block diagonal, with these diagonal
blocks equal to the matrices of `lower[source]`. The last generator need not
preserve the blocks.

An error is thrown if these morphisms do not form a basis of ``V``, for
example if `lower` misses a simple object. Over `AcbField` this test is a
numerical rank decision at the working precision.
"""
function branching(ρ::BraidGroupRepresentation,lower::AbstractVector{<:BraidGroupRepresentation})
    n = number_of_strands(ρ)
    n >= 2 || throw(ArgumentError("branching needs at least two strands"))
    H = hom_space(ρ)
    T = domain(H)
    X = ρ.X
    is_split_semisimple(parent(T)) || throw(ArgumentError(
        "branching requires a split semisimple category"))
    K = base_ring(ρ)
    for λ in lower
        number_of_strands(λ) == n-1 && λ.X == X || throw(ArgumentError(
            "the lower representations must be on n-1 strands of the same object"))
        base_ring(λ) == K || throw(ArgumentError(
            "the lower representations must have the same base field"))
        codomain(hom_space(λ)) ⊗ X == codomain(H) || throw(ArgumentError(
            "the lower representations must act on P_{n-1}"))
        int_dim(End(domain(hom_space(λ)))) == 1 || throw(ArgumentError(
            "the lower representations must belong to split simple objects"))
    end
    idX = id(X)
    tree = Morphism[]
    blocks = NamedTuple{(:source,:index,:range),Tuple{Int,Int,UnitRange{Int}}}[]
    for (s,λ) in enumerate(lower)
        dim(λ) == 0 && continue
        S = domain(hom_space(λ))
        for (e,f) in enumerate(basis(Hom(T,S ⊗ X)))
            start = length(tree)+1
            append!(tree,[(b ⊗ idX) ∘ f for b in basis(λ)])
            push!(blocks,(source=s,index=e,range=start:length(tree)))
        end
    end
    d = dim(ρ)
    message = "the lower representations do not give a basis of the Hom space"
    length(tree) == d || throw(ArgumentError(message))
    P = _braid_coordinates(ρ,tree)
    rank(P) == d || throw(ArgumentError(message))
    Pinv = inv(P)
    # Row coordinates: v = wP, so the matrix of σ_i in the new basis is P A_i P⁻¹.
    A = [P*a*Pinv for a in matrices(ρ)]
    representation = BraidGroupRepresentation(X,n,H,tree,braid_generators(ρ),A)
    (representation=representation,blocks=blocks)
end

function show(io::IO,ρ::BraidGroupRepresentation)
    print(io,"Braid group representation on ",ρ.n," strands of dimension ",dim(ρ),
          " over ",base_ring(ρ))
end
