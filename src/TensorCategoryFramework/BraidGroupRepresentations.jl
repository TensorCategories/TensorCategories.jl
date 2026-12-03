@doc raw"""
    BraidGroupRepresentation

The braid action on a finite-dimensional space
``\operatorname{Hom}(T,P_n)``, where ``P_0=\mathbf 1``, ``P_1=X`` and
``P_n=P_{n-1}\otimes X``. Construct it with
[`braid_group_representation`](@ref).

Use [`hom_space`](@ref) for the represented space, `matrices(ρ)` for the
Artin-generator matrices, and [`braid_generators`](@ref) for their categorical
endomorphisms. Matrices act on row coordinates in `basis(hom_space(ρ))`.
The call `ρ([i₁,…,iₖ])` multiplies the indicated signed generators in the
listed order; `-i` denotes the inverse of generator `i`. Since the braid group
acts from the left by postcomposition, the result is the row matrix of the
action of ``\sigma_{i_k}\cdots\sigma_{i_1}``, the reversed word. Equivalently,
``v`` times this matrix is the right action of ``\sigma_{i_1}\cdots\sigma_{i_k}``
on ``v``.
"""
struct BraidGroupRepresentation{H<:AbstractHomSpace,M<:MatElem}
    X::Object
    n::Int
    space::H
    generator_morphisms::Vector{Morphism}
    generator_matrices::Vector{M}
end

function _braid_strand_count(n::Integer)
    0 <= n <= typemax(Int) || throw(ArgumentError(
        "the number of strands must be nonnegative and fit in Int"))
    Int(n)
end

# Extending an operator by ⊗id_X retains the previous parenthesization.
function _braid_tensor_action(X::Object,n::Int)
    C = parent(X)
    is_braided(C) || throw(ArgumentError("the category must supply a braiding"))
    n == 0 && return one(C),Morphism[]
    n == 1 && return X,Morphism[]

    powers = Object[X,X ⊗ X]
    crossing = braiding(X,X)
    generators = Morphism[crossing]
    identity_X = id(X)
    for k in 3:n
        prefix = powers[k-2]
        push!(powers,powers[end] ⊗ X)
        generators = Morphism[g ⊗ identity_X for g in generators]
        reassociate = associator(prefix,X,X)
        push!(generators,compose(reassociate,id(prefix) ⊗ crossing,
                                 inv_associator(prefix,X,X)))
    end
    powers[end],generators
end

@doc raw"""
    braid_generators(X::Object,n::Integer)
    braid_generators(ρ::BraidGroupRepresentation)

Return the categorical Artin generators on the left-associated tensor power
``P_n`` of `X`. Generator ``i`` braids factors ``i,i+1``, with the required
associators inserted. All returned morphisms have domain and codomain ``P_n``.
The zero- and one-strand lists are empty. The category must supply a braiding.

This parenthesization is explicit: the general `tensor_power` operation can
choose a different one. The overload for a braid representation returns its
stored generator morphisms.
"""
function braid_generators(X::Object,n::Integer)
    _,generators = _braid_tensor_action(X,_braid_strand_count(n))
    generators
end

braid_generators(ρ::BraidGroupRepresentation) = ρ.generator_morphisms

@doc raw"""
    hom_space(ρ::BraidGroupRepresentation)

Return the actual represented space ``\operatorname{Hom}(T,P_n)``, including
the basis used by `matrices(ρ)`. Its domain is `T` and its codomain is the
left-associated tensor power ``P_n``.
"""
hom_space(ρ::BraidGroupRepresentation) = ρ.space

@doc raw"""
    number_of_strands(ρ::BraidGroupRepresentation)

Return the number of strands, including zero or one when there are no
Artin generators.
"""
number_of_strands(ρ::BraidGroupRepresentation) = ρ.n

base_ring(ρ::BraidGroupRepresentation) = base_ring(hom_space(ρ))
basis(ρ::BraidGroupRepresentation) = basis(hom_space(ρ))
dim(ρ::BraidGroupRepresentation) = int_dim(hom_space(ρ))
matrices(ρ::BraidGroupRepresentation) = ρ.generator_matrices
gens(ρ::BraidGroupRepresentation) = matrices(ρ)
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
    braid_group_representation(X::Object,T::Object,n::Integer;check=false)

Construct the braid action on ``\operatorname{Hom}(T,P_n)`` by
postcomposition, where ``P_0=\mathbf1``, ``P_1=X`` and
``P_n=P_{n-1}\otimes X``. Objects `X,T` must have the same braided linear
monoidal parent, with a finite computable Hom basis. No simplicity,
semisimplicity, splitting, unitarity or characteristic-zero hypothesis is
required.

The row ``v`` of coordinates of a morphism becomes ``vA_i`` under generator
``i``, where `Aᵢ = matrices(ρ)[i]`. For three strands the generators are the
postcomposition actions of ``c_{X,X}\otimes\operatorname{id}_X`` and
``a^{-1}_{X,X,X}(\operatorname{id}_X\otimes c_{X,X})a_{X,X,X}``.

The field and its numerical precision are preserved. With `check=true`, also
test the adjacent and distant Artin relations. For ball coefficients this
checks the relations at the working precision; it is not an exact
certification of the supplied category.

The zero- and one-strand representations have no generator matrices but
retain their Hom space and dimension. A zero-dimensional Hom space has
``0\times0`` generator matrices. For a non-split simple `T`, `dim(ρ)` is the
dimension over the base field, not its multiplicity as a direct summand.
"""
function braid_group_representation(X::Object,T::Object,n::Integer;check::Bool=false)
    parent(X) == parent(T) || throw(ArgumentError(
        "X and T must belong to the same category"))
    is_linear(parent(X)) || throw(ArgumentError("the category must be linear"))
    power,generators = _braid_tensor_action(X,_braid_strand_count(n))
    _braid_hom_representation(X,T,Int(n),power,generators;check)
end

function _braid_hom_representation(X,T,n,power,generators;check)
    H = Hom(T,power)
    K = base_ring(H)
    M = typeof(zero_matrix(K,int_dim(H),int_dim(H)))
    A = M[matrix(_hom_linear_map(H,H,h -> g ∘ h)) for g in generators]
    check && _check_braid_relations(A)
    BraidGroupRepresentation(X,n,H,generators,A)
end

@doc raw"""
    braid_group_representation(X::Object,targets::AbstractVector{<:Object},n::Integer;check=false)

Construct the actions on ``\operatorname{Hom}(T,P_n)`` for all supplied
`targets`, in their given order. The tensor power and categorical braid
operators are constructed once and shared. Each representation retains its
own Hom basis. All targets must belong to the parent of `X`.
"""
function braid_group_representation(X::Object,targets::AbstractVector{<:Object},
                                    n::Integer;check::Bool=false)
    all(T -> parent(T) == parent(X),targets) || throw(ArgumentError(
        "X and all targets must belong to the same category"))
    is_linear(parent(X)) || throw(ArgumentError("the category must be linear"))
    strands = _braid_strand_count(n)
    power,generators = _braid_tensor_action(X,strands)
    [_braid_hom_representation(X,T,strands,power,generators;check) for T in targets]
end

function (ρ::BraidGroupRepresentation)(word::AbstractVector{<:Integer})
    A = matrices(ρ)
    result = identity_matrix(base_ring(ρ),dim(ρ))
    for i in word
        -length(A) <= i <= length(A) && i != 0 || throw(ArgumentError(
            "a braid word entry must be a nonzero signed Artin-generator index"))
        generator = A[Int(abs(i))]
        result = result * (i > 0 ? generator : inv(generator))
    end
    result
end

function show(io::IO,ρ::BraidGroupRepresentation)
    print(io,"Braid group representation on ",ρ.n," strands of dimension ",dim(ρ),
          " over ",base_ring(ρ))
end
