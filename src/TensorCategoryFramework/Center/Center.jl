#=----------------------------------------------------------
    The Center of a Fusion Category

    Here all structures nesseccary to define the Drinfeld 
    center of a fusion category are provided. We use the 
    definitions as in 
    
    https://math.mit.edu/~etingof/egnobookfinal.pdf

    and we provide the theoretical background in 

    https://arxiv.org/abs/2406.13438
----------------------------------------------------------=#

#=----------------------------------------------------------
    Structures
----------------------------------------------------------=#

@attributes mutable struct CenterCategory <: Category
    base_ring::Ring
    category::Category
    simples::Vector{O} where O <: Object
    inductions::Dict{<:Object,<:Object}
    induction_gens::Vector{Object}

    function CenterCategory(F::Ring, C::Category)
        Z = new()
        Z.base_ring = F
        Z.category = C
        return Z
    end

    function CenterCategory()
        new()
    end
end

@attributes mutable struct CenterObject <: Object
    parent::CenterCategory
    object::Object
    γ::Vector{M} where M <: Morphism

    function CenterObject(parent::CenterCategory, object::Object,
        γ::Vector{<: Morphism})
        new(parent, object, γ)
    end
end

struct CenterMorphism <: Morphism
    domain::CenterObject
    codomain::CenterObject
    m::Morphism
end

function ==(C::CenterCategory, D::CenterCategory)
    if !isdefined(C, :simples) || !isdefined(D, :simples)
        if !isdefined(C, :simples) ⊻ !isdefined(D, :simples)
            return false
        else
            return base_ring(C) == base_ring(D) && C.category == D.category
        end
    elseif length(C.simples) != length(D.simples)
        return false
    end
    return base_ring(C) == base_ring(D) && C.category == D.category && *([isequal_without_parent(s,t) for (s,t) ∈ zip(C.simples, D.simples)]...)
end

@doc raw""" 

    is_equal_without_parent(X::CenterObject, Y::CenterObject)

Check equality but skipping the formal check for identical parent.
"""
function isequal_without_parent(X::CenterObject, Y::CenterObject)
    return object(X) == object(Y) && half_braiding(X) == half_braiding(Y)
end

#=----------------------------------------------------------
    Framework checks 
----------------------------------------------------------=#
# The dimension of the underlying category decides semisimplicity of the
# center and the algorithm for Hom spaces, so it is needed for every Hom
# space. Like the other data of the center it is computed once.
_category_dim(C::CenterCategory) =
    get_attribute!(() -> dim(category(C)), C, :category_dim)

is_semisimple(C::CenterCategory) = _category_dim(C) != 0 && is_semisimple(category(C))
is_weak_multifusion(C::CenterCategory) =
    is_semisimple(C) && is_weak_multifusion(category(C))
is_multifusion(C::CenterCategory) =
    is_weak_multifusion(C) && all(S -> int_dim(End(S)) == 1,simples(C))
is_modular(C::CenterCategory) = is_fusion(C) && is_spherical(C)
is_braided(C::CenterCategory) = true
is_rigid(C::CenterCategory) = is_rigid(category(C))
is_ring(C::CenterCategory) = is_ring(category(C))
is_multiring(C::CenterCategory) = is_multiring(category(C))
is_tensor(C::CenterCategory) = is_tensor(category(C))
is_multitensor(C::CenterCategory) = is_multitensor(category(C))

is_weak_fusion(C::CenterCategory) =
    is_weak_multifusion(C) && int_dim(End(one(C))) == 1

function is_fusion(C::CenterCategory) 
    get_attribute!(C, :is_fusion) do 
        is_multifusion(C) || return false
        _category_dim(C) == 0 && return false 
        if base_ring(C) isa Union{ArbField,AcbField} 
            overlaps(dim(C), sum(squared_norm(object(x)) for x ∈ simples(C)))
        else
            dim(C) == sum(squared_norm(object(x)) for x ∈ simples(C))
        end
    end
end
is_abelian(C::CenterCategory) = true
is_linear(C::CenterCategory) = true
is_monoidal(C::CenterCategory) = true
# The component j_(X,γ) is the underlying j_X. Thus a chosen pivotal, and in
# particular spherical, structure is inherited from C by Z(C); compare EGNO,
# Corollary 8.20.14 for the resulting modular structure in the spherical case.
is_pivotal(C::CenterCategory; check::Bool=false) =
    is_pivotal(category(C);check)
is_spherical(C::CenterCategory; check::Bool=false) =
    is_spherical(category(C);check)

function is_simple(X::CenterObject)
    C = parent(X)
    is_semisimple(C) && return invoke(is_simple,Tuple{Object},X)
    # A central subobject is in particular a subobject after forgetting the
    # half-braiding, so a simple underlying object implies a simple center one.
    is_simple(object(X)) && return true
    if isdefined(C,:simples)
        return any(S -> is_isomorphic(X,S)[1],C.simples)
    end
    # Do not trigger ambient simple enumeration for a local query.
    invoke(is_simple,Tuple{Object},X)
end

is_monomorphism(f::CenterMorphism) = is_monomorphism(morphism(f))
is_epimorphism(f::CenterMorphism) = is_epimorphism(morphism(f))

# Norms 
squared_norm(X::CenterObject) = squared_norm(object(X))
dim(C::CenterCategory) = _category_dim(C)^2

complex_embedding_of_base_ring(C::CenterCategory) = complex_embedding_of_base_ring(category(C))

@doc raw""" 

    induction_generators(C::CenterCategory)

Returns a (not necessarily minimal) set ``S`` of simples in ``C`` such
that every simple of ``Z(C)`` is a subquotient of an image of some ``s ∈ C``.
"""
function induction_generators(C::CenterCategory) 
    if isdefined(C, :induction_gens)
        return C.induction_gens
    end

    # if not defined compute a set of representatives
    # for the conjugation by invertibles.
    simpls = simples(category(C))
    invertibls = invertibles(category(C))

    ind_gens = object_type(category(C))[]

    indices = collect(eachindex(simpls))
    while !isempty(indices)
        i = popfirst!(indices)
        x = simpls[i]
        push!(ind_gens, x)
        indices = [s for s ∈ indices if all([!is_isomorphic(simpls[s], i ⊗ x ⊗ dual(i))[1] for i ∈ invertibls])]
    end
    C.induction_gens = ind_gens
end


#-------------------------------------------------------------------------------
#   Center Constructor
#-------------------------------------------------------------------------------
"""
    center(C::Category)

Construct the Drinfeld-center parent of ``C``. Simple objects are computed
lazily by `simples`. A central object has half-braidings from ``X ⊗ Y`` to
``Y ⊗ X``. The generic enumeration uses split fusion input with the
required pivotal/duality operations and nonzero global dimension; its output
need not be split over the input field.
"""
function center(C::Category; equivalence = false)
    #@assert is_semisimple(C) "Semisimplicity required"
    return CenterCategory(base_ring(C),C)
end

"""
    center_embedding(C::Category; reverse=false, parent_category=center(C))

Return the canonical functor from a braided category `C` to its Drinfeld
center. With the package's half-braiding convention, an object `X` receives
the components `braiding(X,Y)`. If `reverse=true`, use
`inv(braiding(Y,X))` instead.
"""
function center_embedding(C::Category; reverse::Bool=false,
                          parent_category::CenterCategory=center(C))
    is_braided(C) || throw(ArgumentError("a braided category is required"))
    category(parent_category) === C || throw(ArgumentError(
        "the target must be a center of the supplied category"))
    S = simples(C)
    object_map = X -> CenterObject(parent_category, X,
        reverse ? [inv(braiding(Y, X)) for Y in S] :
                  [braiding(X, Y) for Y in S])
    morphism_map = f -> morphism(object_map(domain(f)), object_map(codomain(f)), f)
    functor(C, parent_category, object_map, morphism_map)
end

function morphism(dom::CenterObject, cod::CenterObject, m::Morphism)
    return CenterMorphism(dom,cod,m)
end

"""
    half_braiding(Z::CenterObject)

Return  a vector with half braiding morphisms ```Z⊗S → S⊗Z``` for all simple
objects ```S```.
"""
half_braiding(Z::CenterObject) = Z.γ


"""
    object(X::CenterObject)

Return the image under the forgetful functor.
"""
object(X::CenterObject) = X.object

# A center object is computed with morphisms of the underlying category.
_allows_threads(X::CenterObject) = _allows_threads(object(X))

@doc raw""" 

    morphism(f::CenterMorphism)

Return the image under the forgetful functor.
"""
morphism(f::CenterMorphism) = f.m



"""
    add_simple!(C::CenterCategory, S::CenterObject)
    add_simple!(C::CenterCategory, S::Vector{CenterObject})

Add the simple object ```S``` to the vector of simple objects.
"""
function add_simple!(C::CenterCategory, S::CenterObject)
    @assert dim(End(S)) == 1 "Not simple"
    if isdefined(C, :simples)
        C.simples = filter(e -> e != zero(C), unique_simples([simples(C); S]))
    else
        C.simples = filter(e -> e != zero(C), unique_simples([S]))
    end
end


function add_simple!(C::CenterCategory, S::Vector{CenterObject})
    @assert prod(dim(End(s)) for s ∈ S) == 1 "Not simple"
    if isdefined(C, :simples)
        C.simples = unique_simples([simples(C); S])
    else
        C.simples = unique_simples(S)
    end
end

"""
    spherical(X::CenterObject)

Return the spherical structure ```X → X∗∗``` of ```X```.
"""
spherical(X::CenterObject) = morphism(X,dual(dual(X)), spherical(X.object))

"""
    pivotal(X::CenterObject)

Return the pivotal structure ```X → X∗∗``` of ```X```.
"""
pivotal(X::CenterObject) = morphism(X,dual(dual(X)), pivotal(X.object))


#=-------------------------------------------------
    MISC 
-------------------------------------------------=#

(F::Field)(f::CenterMorphism) = F(f.m)
(F::QQBarField)(f::CenterMorphism) = F(f.m)
(F::AcbField)(f::CenterMorphism) = F(f.m)


==(f::CenterMorphism, g::CenterMorphism) = domain(f) == domain(g) && codomain(f) == codomain(g) && f.m == g.m

==(X::CenterObject, Y::CenterObject) = object(X) == object(Y) && half_braiding(X) == half_braiding(Y) 

#-------------------------------------------------------------------------------
#   Direct Sum & Tensor Product
#-------------------------------------------------------------------------------

"""
    direct_sum(X::CenterObject, Y::CenterObject)

Return the direct sum object of ```X``` and ```Y```.
"""
function direct_sum(X::CenterObject, Y::CenterObject)
    S = simples(parent(X.object))
    Z,(ix,iy),(px,py) = direct_sum(X.object, Y.object)

    # The half-braiding on the direct sum is given by the block matrix with blocks given by the half-braidings of X and Y
    γZ = [((id(S[i])⊗ix) ∘ (X.γ[i]) ∘ (px⊗id(S[i]))) + ((id(S[i])⊗iy) ∘ (Y.γ[i]) ∘ (py⊗id(S[i]))) for i ∈ 1:length(S)]

    CZ = CenterObject(parent(X), Z, γZ)
    ix,iy = CenterMorphism(X,CZ,ix), CenterMorphism(Y,CZ, iy)
    px,py = CenterMorphism(CZ,X,px), CenterMorphism(CZ,Y,py)
    return CZ,[ix,iy],[px,py]
end



"""
    direct_sum(f::CenterMorphism, g::CenterMorphism)

Return the direct sum of ```f``` and ```g```.
"""
function direct_sum(f::CenterMorphism, g::CenterMorphism)
    dom = domain(f) ⊕ domain(g)
    cod = codomain(f) ⊕ codomain(g)
    m = f.m ⊕ g.m
    return morphism(dom,cod, m)
end

"""
    tensor_product(X::CenterObject, Y::CenterObject)

Return the tensor product of ```X``` and ```Y```.
"""
function tensor_product(X::CenterObject, Y::CenterObject)
    Z = X.object ⊗ Y.object
    γ = Morphism[]
    simple_objects = simples(parent(X.object))

    x,y = X.object, Y.object

    # The haf-braidings are given by a natural formula
    for (S, yX, yY) ∈ zip(simple_objects, half_braiding(X), half_braiding(Y))

        half_braiding_with_S = associator(S,x,y) ∘ 
                                (yX⊗id(y)) ∘
                                inv_associator(x,S,y) ∘ 
                                (id(x)⊗yY) ∘ 
                                associator(x,y,S)
                                
        push!(γ, half_braiding_with_S)
    end
    return CenterObject(parent(X), Z, γ)
end


"""
    tensor_product(f::CenterMorphism,g::CenterMorphism)

Return the tensor product of ```f``` and ```g```.
"""
function tensor_product(f::CenterMorphism,g::CenterMorphism)
    dom = domain(f)⊗domain(g)
    cod = codomain(f)⊗codomain(g)
    return morphism(dom,cod,f.m⊗g.m)
end

"""
    zero(C::CenterCategory)

Return the zero object of ```C```.
"""
function zero(C::CenterCategory)
    Z = zero(C.category)
    CenterObject(C,Z,[zero_morphism(Z,Z) for _ ∈ simples(C.category)])
end

"""
    one(C::CenterCategory)

Return the one object of ```C```.
"""
function one(C::CenterCategory)
    Z = one(C.category)
    CenterObject(C,Z,[id(s) for s ∈ simples(C.category)])
end


"""
    braiding(X::CenterObject, Y::CenterObject)

Return the braiding isomorphism ```γ_X(Y): X⊗Y → Y⊗X```.
"""
function braiding(X::CenterObject, Y::CenterObject)
    # dom = X.object⊗Y.object
    # cod = Y.object⊗X.object
    # braid = zero_morphism(dom, cod)
    # for (s,ys) ∈ zip(simples(parent(X).category), X.γ)
    #     proj = basis(Hom(Y.object,s))
    #     if length(proj) == 0 continue end
    #     incl = basis(Hom(s,Y.object))
    #     braid = braid + sum([(i⊗id(X.object))∘ys∘(id(X.object)⊗p) for i ∈ incl, p ∈ proj][:])
    # end
    braid = half_braiding(X,object(Y))
    return morphism(X⊗Y,Y⊗X,braid)
end

# The morphisms of a center Z(B) are morphisms of B that commute with the
# half-braidings. The forgetful functor Z(B) → B is faithful and linear, and
# it maps compositions, tensor products, the associator and the braiding of
# Z(B) to those of B and to the half-braidings (Mathlib: `Center.ext`,
# `Center.comp_f`, `Center.tensor_f`, `Center.associator_hom_f`; Lean:
# `TensorCategory.Center.braiding_hom_f`, `TensorCategory.Center.smul_f`).
# Equations between such composites are therefore checked, and coordinates in
# bases computed, on the underlying morphisms in B. This avoids computing the
# half-braidings of tensor products (see `_underlying` in Skeletonization.jl).
_underlying(X::CenterObject) = object(X)
_underlying(f::CenterMorphism) = morphism(f)
_underlying_category(C::CenterCategory) = category(C)
_underlying_braiding(X::CenterObject, Y::CenterObject) = half_braiding(X, object(Y))

@doc raw""" 

    half_braiding(X::CenterObject, Y::Object)

Return the half braiding isomorphism ```γ_X(Y): X⊗Y → Y⊗X```.
"""
function half_braiding(X::CenterObject, Y::Object)
    simpls = simples(parent(Y))

    if is_simple(Y) 
        if !(Y ∈ simpls)
            k = findfirst(e -> is_isomorphic(e, Y)[1], simpls)
            iso = is_isomorphic(Y,simpls[k])[2]
            return (inv(iso)⊗id(X.object)) ∘ X.γ[k] ∘ (id(X.object)⊗iso)
        else
            k = findfirst(e -> e == Y, simpls)
            return X.γ[k]
        end
    end
    dom = X.object⊗Y
    cod = Y⊗X.object
    braid = zero_morphism(dom, cod)
   
  
    _,iso, incl, proj = direct_sum_decomposition(Y)

    for (p,i) ∈ zip(proj, incl)
        k = findfirst(e -> is_isomorphic(e, domain(i))[1], simpls)
        incliso = is_isomorphic(simpls[k], domain(i))[2]

        i = i ∘ incliso
        p = inv(incliso) ∘ p 

        braid = braid + (i⊗id(X.object))∘X.γ[k]∘(id(X.object)⊗p)
    end

    return braid
end


#-------------------------------------------------------------------------------
#   Functionality
#-------------------------------------------------------------------------------

"""
    dim(X::CenterObject)

Return the categorical dimension of ```X```.
"""
dim(X::CenterObject) = dim(X.object)

"""
    fpdim(X::CenterObject)

Return the Frobenius-Perron dimension of ```X```.
"""
fpdim(X::CenterObject) = fpdim(object(X))

"""
    simples(C::CenterCategory; sort = true, show_progress = false)

Return a vector containing the simple objects of ```C```. With
`show_progress = true`, a progress meter over the induction generators and the
number of simple objects found so far are shown on standard error.
"""
function simples(C::CenterCategory; sort = true, show_progress = false)
    if isdefined(C, :simples) 
        return C.simples 
    end
    if is_modular(category(C))
        C.simples = center_simples_by_braiding(category(C), C)
        return C.simples
    end
    simples_by_induction!(C, show_progress)
    if sort 
        sort_simples_by_dimension!(C)
    end
    return C.simples
end


function decompose(X::CenterObject)
    C = parent(X)
    K = base_ring(X)

    if K == QQBarField() || typeof(K) == CalciumField
        return decompose_over_qqbar(X)
    end

    if isdefined(C, :simples) && is_semisimple(C)
        return decompose_by_simples(X,simples(C))
    elseif is_finite(K)
        return _decompose_finite_center(X)
    else
        try
            return decompose_by_endomorphism_ring(X)
        catch
            @assert is_semisimple(C)
            error("cannot decompose")
            indecs = indecomposable_subobjects(X)
            return [(x, div(int_dim(Hom(x,X)), int_dim(End(x)))) for x ∈ indecs]
        end
    end
end

function decompose(X::CenterObject, S::Vector{CenterObject})
    decompose_by_simples(X,S)
end

function simple_subobjects(X::CenterObject, E = End(X))
    if is_semisimple(parent(X))
       return simple_subobjects_semisimple(X,E)
    end 

    r = endomorphism_ring(X,E)
    m = regular_module(r)
    m.action_of_gens = representation_matrix.(gens(r))
    fi = [sum(collect(s)[1,:] .* basis(E)) for s in minimal_submodules(m)]
    [x for (x,_) ∈ image.(fi)]
end

# function indecomposable_subobjects(X::CenterObject)

#     !is_split_semisimple(category(parent(X))) && return _indecomposable_subobjects(X)


#     B = basis(End(object(X)))

#     if length(B) == 1
#         return [X]
#     end

#     S = simples(parent(object(X)))

#     if length(B) ≤ length(S)^2
#         return _indecomposable_subobjects(X)
#     end

#     eig_spaces = []


#     while length(eig_spaces) ≤ 1 && length(B) > 0
#         f = popat!(B, rand(eachindex(B)))
#         proj_f = central_projection(X,X,f,S)
#         eig_spaces = collect(values(eigenvalues(proj_f)))
#     end

#     if length(eig_spaces) ≤ 1 
#         is_simple(X) && return [X]
#         return [x for (x,k) ∈ decompose(X)]
#     end

#     return unique_simples(vcat([indecomposable_subobjects(Y) for Y ∈ eig_spaces]...))
# end

# function indecomposable_subobjects_of_induction(X::Object, IX::CenterObject = induction(X))
#     @assert object(IX) == X
#     B = basis(Hom(X, object(IX)))

#     while length(B) > 0
#         f = popat!(B, rand(eachindex(B)))
#         f = induction_adjunction(f,IX,IX)
        
#         eig = collect(values(eigenspaces(f)))

#         length(B) ≥ 2 && break
#     end
# end


"""
    associator(X::CenterObject, Y::CenterObject, Z::CenterObject)

Return the associator isomorphism ```(X⊗Y)⊗Z → X⊗(Y⊗Z)```.
"""
function associator(X::CenterObject, Y::CenterObject, Z::CenterObject)
    dom = (X⊗Y)⊗Z
    cod = X⊗(Y⊗Z)
    return morphism(dom,cod, associator(X.object, Y.object, Z.object))
end

matrices(f::CenterMorphism) = matrices(f.m)
matrix(f::CenterMorphism) = matrix(f.m)
_has_matrix_coordinates(f::CenterMorphism) = _has_matrix_coordinates(f.m)
_coordinate_entries(f::CenterMorphism) = _coordinate_entries(f.m)

"""
    compose(f::CenterMorphism, g::CenterMorphism)

Return the composition ```g∘f```.
"""
compose(f::CenterMorphism, g::CenterMorphism) = morphism(domain(f), codomain(g), g.m ∘ f.m) 

"""
    dual(X::CenterObject)

Return the (left) dual object of ```X```.
"""
function dual(X::CenterObject)
    a = associator
    inv_a = inv_associator
    e = ev(X.object)
    c = coev(X.object)
    γ = Morphism[]
    dX = dual(X.object)
    for (Xi,yXi) ∈ zip(simples(parent(X).category), X.γ)
        f = (e ⊗ id(Xi ⊗ dX)) ∘ 
            inv_a(dX, X.object, Xi ⊗ dX) ∘ 
            (id(dX) ⊗ a(X.object, Xi, dX)) ∘ 
            (id(dX) ⊗ (inv(yXi) ⊗ id(dX))) ∘ 
            (id(dX) ⊗ inv_a(Xi, X.object, dX)) ∘ 
            (id(dX) ⊗ (id(Xi) ⊗ c))
        γ = [γ; f]
    end
    return CenterObject(parent(X),dX,γ)
end

"""
    ev(X::CenterObject)

Return the evaluation morphism ``` X⊗X → 1```.
"""
function ev(X::CenterObject)
    morphism(dual(X)⊗X,one(parent(X)),ev(X.object))
end

"""
    coev(X::CenterObject)

Return the coevaluation morphism ```1 → X⊗X∗```.
"""
function coev(X::CenterObject)
    morphism(one(parent(X)),X⊗dual(X),coev(X.object))
end

"""
    id(X::CenterObject)

Return the identity on ```X```.
"""
id(X::CenterObject) = morphism(X,X,id(X.object))

"""
    tr(f:::CenterMorphism)

Return the categorical trace of ```f```.
"""
function tr(f::CenterMorphism)
    C = parent(domain(f))
    return CenterMorphism(one(C),one(C),tr(f.m))
end

"""
    inv(f::CenterMorphism)

Return the inverse of ```f```if possible.
"""
function inv(f::CenterMorphism)
    return morphism(codomain(f),domain(f), inv(f.m))
end


# An isomorphism X → Y in the center, for X ≅ Y. The central projection of an
# isomorphism of the underlying objects need not be invertible. The
# isomorphisms form a nonempty Zariski-open subset of Hom(X,Y), so over a field
# of characteristic zero a linear combination of a basis with random integer
# coefficients from a large enough range is invertible with high probability
# (Schwartz–Zippel lemma); the range is doubled after each failure. A central
# map is invertible precisely when its underlying map is invertible.
function _central_isomorphism(X::CenterObject, Y::CenterObject)
    X == Y && return id(X)
    _, iso = is_isomorphic(object(X), object(Y))
    f = central_projection(X, Y, [iso])[1]
    is_invertible(morphism(f)) && return f

    H = basis(Hom(X, Y))
    for f in H
        is_invertible(morphism(f)) && return f
    end
    F = base_ring(X)
    characteristic(F) == 0 || throw(ArgumentError(
        "no central isomorphism found among the basis of Hom(X,Y); random combinations are implemented only in characteristic zero"))
    N = 8
    while true
        f = sum(F(rand(-N:N)) * h for h in H)
        is_invertible(morphism(f)) && return f
        N *= 2
    end
end

"""
    is_isomorphic(X::CenterObject, Y::CenterObject)

Check if ```X≃Y```. Return ```(true, m)``` where ```m```is an isomorphism if true,
else return ```(false,nothing)```.
"""
function is_isomorphic(X::CenterObject, Y::CenterObject)
    if is_finite(base_ring(X))
        return _is_isomorphic_finite_center(X,Y)
    end

    if ! is_isomorphic(object(X),object(Y))[1]
        return false, nothing
    end
    # if is_simple(X) && is_simple(Y)
    #     H = hom_by_linear_equations(X,Y)
    #     if int_dim(H) > 0
    #         return true, basis(H)[1]
    #     else
    #         return false, nothing
    #     end
    # end

    EX = endomorphism_ring(X) 
    EY = endomorphism_ring(Y) 

    if dim(EX) != dim(EY) 
        return false, nothing 
    end

    S = simples(parent(X))

    if !is_semisimple(parent(X))  
        if !is_semisimple(EX) == is_semisimple(EY)
            return false, nothing 
        elseif !is_semisimple(EX) 
            if sum(is_invertible.(basis(Hom(object(X), object(Y))))) > 0 
                return true, nothing
            end
        end
    end

    if [dim(Hom(X,s)) for s ∈ S] == [dim(Hom(Y,s)) for s ∈ S]
        is_semisimple(parent(X)) || return true, nothing
        return true, _central_isomorphism(X, Y)
    else
        return false, nothing
    end
end

function is_isomorphic_simples(X::CenterObject, Y::CenterObject)
    !is_isomorphic(object(X), object(Y))[1] && return (false, nothing)

    H = hom_by_adjunction(X,Y)
    int_dim(H) > 0 ? (true , H[1]) : (false, nothing)
end

function +(f::CenterMorphism, g::CenterMorphism)
    return morphism(domain(f), codomain(f), g.m +f.m)
end

function *(x, f::CenterMorphism)
    return morphism(domain(f),codomain(f),x*f.m)
end
#-------------------------------------------------------------------------------
#   Functionality: Image, (Co)Kernels
#-------------------------------------------------------------------------------

"""
    kernel(f::CenterMoprhism)

Return a tuple ```(K,k)``` where ```K```is the kernel object and ```k```is the inclusion.
"""
function kernel(f::CenterMorphism)
    ker, incl = kernel(f.m)

    C = parent(f)

    if is_unitary(category(C))
        incl = orthonormalization(incl)
    end
    
    pull_back_half_braiding(domain(f), incl)
end

function pull_back_half_braiding(X::CenterObject, incl::Morphism)
    dom = domain(incl)
    C = parent(incl)

    if dom == zero(C)
        return zero(C), zero_morphism(zero(C), codomain(incl))
    end

    if is_unitary(C) && dagger(incl) ∘ incl == id(domain(incl))
        inv_incl = dagger(incl)
    else
        inv_incl = left_inverse(incl)
    end

    braiding = [(id(s)⊗inv_incl)∘γ∘(incl⊗id(s)) for (s,γ) ∈ zip(simples(C), X.γ)]

    Z = CenterObject(parent(X), dom, braiding)
    return Z, morphism(Z,X, incl)
end

"""
    cokernel(f::CenterMorphism)

Return a tuple ```(C,c)``` where ```C```is the cokernel object and ```c```is the projection.
"""
function cokernel(f::CenterMorphism)
    coker, proj = cokernel(f.m)
    #f_inv = right_inverse(proj)

    if is_unitary(category(parent(f)))
        proj = dagger(orthonormalization(dagger(proj)))
        inv_proj = dagger(proj)
    else
        inv_proj = right_inverse(proj)
    end

    if coker == zero(parent(f.m))
        return zero(parent(f)), zero_morphism(codomain(f), zero(parent(f)))
    end

    
    braiding = [(id(s)⊗proj)∘γ∘(inv_proj⊗id(s)) for (s,γ) ∈ zip(simples(parent(domain(f.m))), codomain(f).γ)]

    Z = CenterObject(parent(domain(f)), coker, braiding)
    return Z, morphism(codomain(f),Z, proj)
end

function image(f::CenterMorphism)
    I, incl = image(f.m)

    if is_unitary(category(parent(f)))
        incl = orthonormalization(incl)
        inv_incl = dagger(incl)
    else
        inv_incl = left_inverse(incl)
    end

    if I == zero(parent(f.m))
        return zero(parent(f)), zero_morphism(zero(parent(f)), codomain(f))
    end

    braiding = [(id(s)⊗inv_incl)∘γ∘(incl⊗id(s)) for (s,γ) ∈ zip(simples(parent(I)), codomain(f).γ)]

    Z = CenterObject(parent(domain(f)), I, braiding)
    return Z, morphism(Z,codomain(f), incl)
end


# function left_inverse(f::CenterMorphism)
#     X = domain(f)
#     Y = codomain(f)
#     l_inv = central_projection(Y,X,left_inverse(morphism(f)))
#     return morphism(Y,X,l_inv)
# end

function quotient(Y::CenterObject, X::Object)
    # TODO: Compute quotient
    @assert parent(X) == parent(Y).Category
end

#-------------------------------------------------------------------------------
#   Hom Spaces
#-------------------------------------------------------------------------------

struct CenterHomSpace <: AbstractHomSpace
    X::CenterObject
    Y::CenterObject
    basis::Vector{CenterMorphism}
    parent::VectorSpaces
end


function Hom(X::CenterObject, Y::CenterObject) 

    alg_closed = (base_ring(X) == QQBarField() || base_ring(X) isa Union{CalciumField, AcbField})

    if int_dim(Hom(object(X),object(Y))) == 0
        return HomSpace(X,Y,CenterMorphism[])
    end

    # if is_finite(base_ring(X)) 
    #     return hom_by_linear_equations(X,Y)
    # end

    if alg_closed && has_attribute(X, :is_simple) && 
        get_attribute(X, :is_simple) &&
        has_attribute(Y, :is_simple) &&
        get_attribute(Y, :is_simple) &&
        return hom_by_linear_equations(X,Y)
    end

    if is_zero(_category_dim(parent(X))) #|| typeof(base_ring(X)) <: Union{AcbField, ArbField}
        return hom_by_linear_equations(X,Y)
    else 
        return hom_by_adjunction(X,Y)
    end
end

@doc raw""" 

    central_projection(X::CenterObject, Y::CenterObject, f::Morphism)

Compute the image under the projection ```Hom(F(X),F(Y)) → Hom(X,Y)```.

For a pivotal fusion category ``\mathcal C`` with ``\dim(\mathcal C) \neq 0`` the projection is
```math
f \mapsto \frac{1}{\dim(\mathcal C)} \sum_i \dim(X_i^*)\,
(\mathrm{ev}_{X_i^*} \otimes \mathrm{id}_Y) \circ (a_{X_i} \otimes \gamma_Y(X_i^*))
\circ ((\mathrm{id}_{X_i} \otimes f) \otimes \mathrm{id}_{X_i^*})
\circ (\gamma_X(X_i) \otimes \mathrm{id}_{X_i^*}) \circ (\mathrm{id}_X \otimes \mathrm{coev}_{X_i}),
```
with associators omitted, where ``a`` is the pivotal structure. The weights are the right
dimensions ``\dim(X_i^*)``, not the dimensions ``\dim(X_i)`` of [maurer2024computing; Lemma 4.5](@cite); the
two agree if ``\mathcal C`` is spherical. The Lean declaration `TensorCategory.Center.average`
formalizes this operator and proves that it is a projection onto the morphisms of the center, see
the [Lean manual](https://ulthiel.github.io/lean-formalizations/TensorCategory/Center/#Semisimplicity).
"""
function central_projection(dom::CenterObject, cod::CenterObject, f::Vector{<:Morphism}, simpls = simples(category(parent(dom))))

    if length(f) == 0 
        return CenterMorphism[]
    end

    X = domain(f[1])
    Y = codomain(f[1])
    C = parent(X)
    D = dim(C)
    proj = [zero_morphism(X, Y) for _ ∈ f]
    a = associator
    inv_a = inv_associator

    for (Xi, yX) ∈ zip(simpls, dom.γ)
        dXi = dual(Xi)

        yY = half_braiding(cod, dXi)
        
        ϕ_before = (yX⊗id(dXi))∘inv_a(X,Xi,dXi)∘(id(X)⊗coev(Xi))

        ϕ_after = (ev(dXi)⊗id(Y))∘inv_a(dual(dXi),dXi,Y)∘(spherical(Xi)⊗yY)∘a(Xi,Y,dXi)

        proj = [p + right_dim(Xi)*(ϕ_after ∘ ((id(Xi)⊗g)⊗id(dXi)) ∘ ϕ_before) for (p,g) ∈ zip(proj,f)]
    end
    return [morphism(dom, cod, inv(D*base_ring(dom)(1))*p) for p ∈ proj]
end

"""
    zero_morphism(X::CenterObject, Y::CenterObject)

Return the zero morphism ```0:X → Y```.
"""
zero_morphism(X::CenterObject, Y::CenterObject) = morphism(X,Y,zero_morphism(X.object,Y.object))


function multiplicity_spaces(C::CenterCategory; show_progress::Bool=false)
    get_attribute!(C, :multiplicity_spaces) do 
        # The multiplication table tells which Hom spaces are zero. When it
        # would itself be computed from the same linear equations, we solve
        # them for all triples instead and keep the nonzero spaces.
        use_table = has_attribute(C, :multiplication_table) ||
                    !_multiplication_table_by_linear_equations_applies(C)
        m = use_table ? multiplication_table(C) : nothing
        S = simples(C)
        indexed_simples = pairs(S)
        n = length(S)

        homs = Array{HomSpace,3}(undef,n,n,n)
        unitary = is_unitary(C)

        # The blocks for different pairs (i,j) are independent.
        _threaded_foreach(Iterators.product(eachindex(S), eachindex(S));
                          threaded = _allows_threads(S),
                          progress = _progress_description(show_progress,
                                                           "Multiplicity spaces")) do (i,j)
            ST = S[i] ⊗ S[j]
            for (k,V) ∈ indexed_simples
                m !== nothing && m[i,j,k] == 0 && continue
                H = hom_by_linear_equations(ST,V)
                isempty(basis(H)) && continue
                homs[i,j,k] = unitary ? HomSpace(ST, V, orthonormal_basis(H)) : H
            end
        end
        mults = Dict(Tuple(k) => homs[k] for k ∈ keys(homs) if isassigned(homs,k))

        # if is_unitary(C)
        #     Dict(k => HomSpace(domain(h), codomain(h), orthonormal_basis(h)) for (k,h) in mults)
        # else
        #     mults 
        # end
    end
end

function multiplicity_spaces(C::CenterCategory,S::Vector{<:Object};
                             show_progress::Bool=false)
    canonical = simples(C)
    if length(S) == length(canonical) &&
       all(isequal_without_parent(s,t) for (s,t) in zip(S,canonical))
        # Reuse the specialized cached center computation when the explicit
        # representatives agree with the canonical ordered simples.
        return multiplicity_spaces(C; show_progress)
    end
    n = length(S)
    spaces = Array{HomSpace,3}(undef,n,n,n)
    unitary = is_unitary(C)
    # The blocks for different pairs (i,j) are independent.
    _threaded_foreach(Iterators.product(1:n, 1:n);
                      threaded = _allows_threads(S),
                      progress = _progress_description(show_progress,
                                                       "Multiplicity spaces")) do (i,j)
        XY = S[i] ⊗ S[j]
        for (k,Z) in pairs(S)
            H = hom_by_linear_equations(XY,Z)
            isempty(basis(H)) && continue
            spaces[i,j,k] = unitary ? HomSpace(XY,Z,orthonormal_basis(H)) : H
        end
    end
    Dict{NTuple{3,Int},HomSpace}(Tuple(k) => spaces[k]
                                 for k ∈ CartesianIndices(spaces) if isassigned(spaces,k))
end

#-------------------------------------------------------------------------------
#   Pretty Printing
#-------------------------------------------------------------------------------

function show(io::IO, X::CenterObject)
    print(io, "Central object: $(X.object)")
end

function show(io::IO, C::CenterCategory)
    print(io, "Drinfeld center of $(C.category)")
end

function show(io::IO, f::CenterMorphism)
    print(io, "Morphism in $(parent(domain(f)))")
end


#=------------------------------------------------
    Center by Induction
------------------------------------------------=#
function add_induction!(C::CenterCategory, X::Object, IX::CenterObject)
    if isdefined(C, :inductions)
        if !(X ∈ keys(C.inductions))
            push!(C.inductions, X => IX)
        end
    else
        C.inductions = Dict(X => IX)
    end
end


function simples_by_induction!(C::CenterCategory, show_progress::Bool = false)
    # Compute the simples of the center utilizing the induction functor.

    S = CenterObject[]

    d = dim(C.category)^2
    C.induction_gens = induction_generators(C)
    simpls = simples(C.category)
    K = base_ring(C)
    
    used_gens = []
    remove_gens = []

    # For each simple in the induction generating set we compute all subobjects
    # and collect non-isomorphic ones.
    gens = induction_generators(C)
    progress = _progress_meter(length(gens), "Simples"; enabled = show_progress)
    for (step, s) ∈ enumerate(gens)
        _progress_update!(progress, step - 1;
                          showvalues = [("simple objects found", length(S))])

        Is = induction_restriction(s, simpls)
        S_in_Z = []

        if _category_dim(C) != 0 && !is_unitary(category(C))
            #Test which simples in S are included
            multiplicities = K == QQBarField() || typeof(K) <: Union{CalciumField,AcbField,ComplexField} ? [int_dim(Hom(object(t),s)) for t ∈ S] : [div(int_dim(Hom(object(t),s)), int_dim(End(t))) for t ∈ S]

            S_in_Z = [(t, k) for (t,k) ∈ zip(S, multiplicities) if k != 0]

            if !isempty(S_in_Z) && sum([fpdim(t)*k for (t,k) ∈ S_in_Z]) == fpdim(Is)
                push!(remove_gens, s)
                continue
            end

            if typeof(K) <: Union{CalciumField,AcbField,ComplexField} && !isempty(S_in_Z) && overlaps(sum([fpdim(t)*k for (t,k) ∈ S_in_Z]), fpdim(Is))
                push!(remove_gens, s)
                continue
            end
        end

        Z = induction(s, simpls, parent_category = C)

        if ! isempty(S_in_Z) && !is_unitary(category(C))
            #factor out all already known simples

            incl_basis = vcat([basis(induction_right_adjunction(Hom(object(t),s), t, Z)) for (t,_) ∈ S_in_Z]...)

            incl = horizontal_direct_sum(incl_basis)

            Q, proj = cokernel(incl)
            
            H = induction_right_adjunction(Hom(object(Q), s), Q, Z)
   
            H = HomSpace(Q,Q, [proj ∘ f for f ∈ basis(H)])

            Z = Q
            # for (t,k) ∈ S_in_Z
            #     incl = horizontal_direct_sum(basis(Hom(t,Z))...)
            #     @show Z = cokernel(incl)[1]
            # end
            # H = End(Z)
        else
            H = end_of_induction(s, Z)
        end

        new_simples = simple_subobjects(Z,H)

        # Every simple such that Hom(s, Zᵢ) ≠ 0 for an already dealt with s is not new
        filter!(Zi -> sum(Int[int_dim(Hom(s,object(Zi))) for s ∈ used_gens]) == 0, new_simples)
        
        S = [S; new_simples]
        used_gens = [used_gens; s]
        #center_dim += sum(dim.(new_simples).^2)
        # if d == center_dim
        #     break
        # end
    end
    ProgressMeter.finish!(progress;
                          showvalues = [("simple objects found", length(S))])
    filter!(e -> e ∉ remove_gens, C.induction_gens)

    C.simples = S
end

@doc raw""" 

    sort_simples_by_dimension!(C::Category)

For a mutable category type sort the simple objects by Frobenius-Perron dimension. 
"""
function sort_simples_by_dimension!(C::Category)  
    !hasfield(typeof(C), :simples) && error("$(typeof(C)) does not support sorting simples.")

    one_ind = if base_ring(C) isa Union{ArbField,AcbField,ComplexField}
        findfirst(s -> int_dim(Hom(one(C),s)) > 0,C.simples)
    else
        findfirst(==(one(C)),C.simples)
    end

    C.simples[[1,one_ind]] = C.simples[[one_ind, 1]]
    fp_dims = [fpdim(s) for s ∈ simples(C)]

    σ = sortperm(fp_dims, by = abs)

    # correct multiplication table and S-matrix if they exist
    if has_attribute(C, :multiplication_table) 
        set_attribute!(C, :multiplication_table, get_attribute(C, :multiplication_table)[σ,σ,σ])
    end
    if has_attribute(C, :smatrix)
        set_attribute!(C,:smatrix, get_attribute(C, :smatrix)[σ,σ])
    end

    C.simples = C.simples[σ]
end

# function split(X::CenterObject, E = End(X), 
#     C = _extension_of_scalars(parent(X), QQBarField(), 
#             extension_of_scalars(category(parent(X)), QQBarField())), 
#             e = complex_embeddings(base_ring(X))[1])
#     #Assume X simple
#     # int_dim(E) ≤ 1 && return [X]

#     # g = gens(E)
#     # f = g[findmax(degree ∘ minpoly, g)[2]]

#     # L = splitting_field(minpoly(f))
#     # collect(values(eigenvalues(f ⊗ L)))
#     if base_ring(X) == QQ 
#         to_qqbar = QQBarField()
#     else
#         to_qqbar = x -> guess(QQBarField(), e(x,512), maximum([1,degree(x)]))
#     end
#     # C = _extension_of_scalars(parent(X), QQBarField(), extension_of_scalars(category(parent(X)), QQBarField(), embedding = to_qqbar))

#     ext_X = extension_of_scalars(X, QQBarField(), C, embedding = to_qqbar)
#     ext_E = HomSpace(ext_X,ext_X, [morphism(ext_X,ext_X, extension_of_scalars(morphism(f), QQBarField(), category(C), embedding = to_qqbar)) for f ∈ basis(E)])

#     simple_subobjects(ext_X, ext_E)
# end

@doc raw""" 

    split(C::CenterCategory; absolute = true, show_progress = false)

Extend the scalars of the center category C such that it is split semisimple after karoubian closure.
If the flag `absolute` is set `false` the extension field is chosen to be a relative numberfield that includes the original field as is.
The splitting field is not minimal in general and usually chosen to be a cyclotomic extension of the base field.
Over a finite field, split the simple objects over one finite extension. This
does not make a nonsemisimple center semisimple; use `split(objects)` to split
a finite family without enumerating all ambient simples.
Over a number field, `show_progress = true` shows a progress meter over the
simple objects that are extended and decomposed.
"""
# The degree of a maximal subfield of the division algebra End(X) spanned by
# the HomSpace e: z·m for an algebra of dimension z·m² with center of
# dimension z.
function _maximal_subfield_degree(e)
    d = int_dim(e)
    d == 1 && return 1
    z = dim(center(endomorphism_ring(domain(e), e))[1])
    m = isqrt(d ÷ z)
    @assert z * m^2 == d "End(X) is not a division algebra"
    return z * m
end

function split(C::CenterCategory; absolute = true, show_progress::Bool = false)
    if is_finite(base_ring(C))
        result = split(simples(C))
        result.category.simples = unique_simples(
            [X for dec in result.decompositions for (X,_) in dec])
        return result.category,result.embedding
    end
    Ends = End.(simples(C))
    K = base_ring(C)

    if all([int_dim(e) == 1 for e ∈ Ends])
        if K == QQ
            K,a = rationals_as_number_field()
            return C, hom(K,K,a)
        else
            return C, hom(K,K, gen(K))
        end
    end

    n = []

    # find smallest cyclotomic extension such that Z(C) splits
    # If that does not exists compute minimal extension field such that 
    # it splits.

    show_progress && println(stderr, "Computing a splitting field")
    generators = PolyRingElem[]
    for e ∈ Ends
        if int_dim(e) > 1
            # End(X) is a division algebra of dimension z·m² over the base
            # field, with center of dimension z and Schur index m. A field
            # generated by an element whose minimal polynomial has degree z·m
            # is a maximal subfield, and a maximal subfield splits End(X).
            # In the commutative case m = 1 and the degree is int_dim(e).
            target = _maximal_subfield_degree(e)
            i = findfirst(f -> degree(minpoly(f)) == target, basis(e))
            f = if i === nothing 
                r = endomorphism_ring(domain(e),e)
                r_gens = gens(r)
                 _,i = findmax(degree.(minpoly.(r_gens)))
                 if degree(minpoly(r_gens[i])) == target
                    minpoly(r_gens[i])
                 else
                    # Elements of maximal degree form a dense open subset,
                    # so random integer combinations of a basis find one.
                    B = basis(r)
                    g() = minpoly(sum(rand(-5:5) * b for b ∈ B))
                    f = g()
                    while degree(f) < target
                        f = g()
                    end 
                    f 
                end
            else
                minpoly(e[i])
            end

            push!(generators, f) 
        end
    end
    L_rel = splitting_field([change_base_ring(base_ring(C), f) for f in generators])

    if base_ring(C) == QQ || is_abelian(base_ring(C))
        L2, iso1 = absolute_simple_field(L_rel)
        L3, iso2 = simplify(L2)

        if is_abelian(L3)
            L = cyclotomic_splitting_field(generators)
            L2 = codomain(L.mp[2])
            # for m ∈ degree(L_rel.pol):degree(L3)^2 
            #     global L = cyclotomic_extension(base_ring(C), m)
            #     if !isempty(roots(L.Kr,L_rel.pol))
            #         global L2 = codomain(L.mp[2])
            #         @show L2.pol
            #         break
            #     end
            # end
        else 
            emb = e -> preimage(iso2, preimage(iso1, (L_rel(e))))
            CL = extension_of_scalars(C,L3, embedding = emb, show_progress = show_progress)
            if base_ring(C) == QQ
                return CL, hom(rationals_as_number_field()[1], L3, one(L3))
            else
                return CL, hom(base_ring(C), L3, emb(gen(base_ring(C))))
            end
        end
    else 
        L = cyclotomic_splitting_field(generators)
        L2 = codomain(L.mp[2])
        # for m ∈ degree(L_rel.pol):absolute_degree(L_rel)^2 
        #     global L = cyclotomic_extension(base_ring(C), m)
        #     @show m
        #     if !isempty(roots(L.Kr,L_rel.pol))
        #         global L2 = codomain(L.mp[2])
        #         break
        #     end
        # end
    end

    if base_ring(C) == QQ
        return extension_of_scalars(C,L2, embedding = e -> L2(e), show_progress = show_progress),
               hom(rationals_as_number_field()[1], L2, L2(1))
    else
        return extension_of_scalars(C,L2, embedding = L.mp[2], show_progress = show_progress), L.mp[2]
    end
end

@doc raw""" 

    cyclotomic_splitting_field(polys::Vector{<:PolyRingElem})

Compute a common splitting field that which is a cyclotomic extension of the base field.
"""
function cyclotomic_splitting_field(polys::Vector{<:PolyRingElem})
    K = base_ring(polys[1])
    m = []
    for f ∈ polys
        # We look for the smallest n such that f has a root in K(ζₙ). If an
        # irreducible factor g of f has a root in K(ζₙ), then deg g divides
        # [K(ζₙ):K], which divides φ(n). For n ≡ 2 mod 4 we have
        # K(ζₙ) = K(ζ_{n/2}), so n is not the smallest. Skipping these n
        # avoids constructing K(ζₙ) and does not change the result.
        factor_degrees = unique([degree(g) for (g,_) ∈ factor(f)])
        for n ∈ 1:degree(f)^4
            n % 4 == 2 && continue
            φn = Oscar.euler_phi(n)
            any(d -> φn % d == 0, factor_degrees) || continue
            L = cyclotomic_extension(K,n)
            if !isempty(roots(L.Kr,f))
                push!(m,n)
                break
            end
        end
    end
    if length(m) != length(polys)
        error("Could not find cyclotomic splitting field")
    end
    n = lcm(m...)
    return cyclotomic_extension(K,n)
end

cyclotomic_extension(K::QQField, n::Int) = cyclotomic_extension(rationals_as_number_field()[1], n)

function split_algebraic(C::CenterCategory, e = complex_embeddings(base_ring(C))[1])
    ends = End.(simples(C))

    non_split = filter(e -> int_dim(e) > 1, ends)

    length(non_split) == 0 && return C 

    # minpolys = [minpoly.(basis(e)) for e ∈ non_split]

    # K = base_ring(C) 
    # _,x = K[:x]
    # minpolys = [B[findfirst(f -> degree(f) == length(B), B)](x) for B ∈ minpolys]

    # L = simplify(absolute_simple_field(splitting_field(minpolys))[1])[1]

    # incl = K == QQ ? L : is_subfield(K,L)[2]
    if base_ring(C) == QQ 
        to_qqbar = QQBarField()
    else
        to_qqbar = x -> guess(QQBarField(), e(x,512), maximum([degree(x),1]))
    end
    CL = _extension_of_scalars(C, QQBarField(), extension_of_scalars(category(C), QQBarField(), embedding = to_qqbar))

    simpls = vcat([split(s, E, CL, e) for (s,E) ∈ zip(simples(C), ends)]...)

    CL.simples = simpls

    return CL
end


#=----------------------------------------------------------
    Hom Spaces 2.0 
----------------------------------------------------------=#


@doc raw""" 

    hom_by_adjunction(X::CenterObject, Y::CenterObject)

Compute the Hom space ``Hom(X,Y)`` using the induction adjunction.
"""
function hom_by_adjunction(X::CenterObject, Y::CenterObject)
    # We use the adjunctions 
    #   Hom(Xᵢ,F(Y)) ≃ Hom(I(Xᵢ),Y) and Hom(F(X),Xᵢ) ≃ Hom(X,I(Xᵢ))
    # to compute the Hom space ``Hom(X,Y)`` by computing the compositions
    # between the two spaces and using linear algebra to find a basis.
    
    Z = parent(X)
    C = category(Z)
    S = induction_generators(Z)

    X_Homs = [Hom(object(X),s) for s ∈ S]
    Y_Homs = [Hom(s,object(Y)) for s ∈ S]

    candidates = [int_dim(H)*int_dim(H2) > 0 for (H,H2) ∈ zip(X_Homs,Y_Homs)]

    !any(candidates) && return HomSpace(X,Y, CenterMorphism[]) 

    
    # X_Homs = X_Homs[candidates]
    # Y_Homs = Y_Homs[candidates]
    

    indices = findall(candidates)
    # Induction and structural-map construction populate shared caches. Finish
    # that work serially before composing independent skeletal matrix maps.
    adjunctions = map(indices) do i
        Is = induction(S[i],parent_category=Z)
        (induction_right_adjunction(X_Homs[i],X,Is),
         induction_adjunction(Y_Homs[i],Y,Is))
    end
    parts = Vector{Vector{CenterMorphism}}(undef,length(indices))
    function compose_batch(k)
        B,B2 = adjunctions[k]
        parts[k] = CenterMorphism[h ∘ b for b in B for h in B2]
    end
    # Other backends may enter GAP even during parent/equality operations and
    # cannot in general be called concurrently from Julia threads.
    _threaded_foreach(compose_batch, eachindex(indices);
                      threaded = _allows_threads(X) && _allows_threads(Y))
    mors = reduce(vcat,parts)

    mats = matrix.(mors)

    #Filter out zero matrices
    if typeof(base_ring(C)) <: Union{ArbField, ComplexField, AcbField}
        ind = findall(m -> overlaps(m, zero(parent(m))), mats)
        mats = [m for (i,m) in pairs(mats) if i ∉ ind]
        mors = [m for (i,m) in pairs(mors) if i ∉ ind]

        ind = findall(f -> !is_central(f), mors)
        mats = [m for (i,m) in pairs(mats) if i ∉ ind]
        mors = [m for (i,m) in pairs(mors) if i ∉ ind]
        if length(mats) == 0
            return HomSpace(X,Y, CenterMorphism[])
        end
    end

    M = transpose(matrix(base_ring(C), hcat([collect(m)[:] for m in mats]...)))

    if typeof(base_ring(C)) <: Union{ArbField, ComplexField, AcbField}
        M2 = collect(transpose(M))
        m = minimum([Int(floor(minimum([a for a in Oscar.accuracy_bits.(M) if a > 0], init = precision(base_ring(C))))), Int(floor(precision(base_ring(C))))])

        # Determine linear dependencies until there is none left
        n = size(M2,2)
        base = [1]
        for i ∈ eachindex(mors[2:end])
            c = complex_lindep(M2[:,[base;i]],m)
            if sum(!iszero, c) ≤ 1
                base = [base; i]
            end
        end
        return HomSpace(X,Y, mors[base])
    end

    Mrref = hnf(M)
    
    base = CenterMorphism[]
    mats_morphisms = morphism.(mats)

    for k ∈ 1:rank(Mrref)
        # Preserve the rectangular shape and column-major coordinate order.
        row_matrix = matrix(base_ring(C),
            reshape(collect(Mrref[k,:])[:], size(mats[1])))
        coeffs = express_in_basis(morphism(row_matrix), mats_morphisms)
        f = sum([m*bi for (m,bi) ∈ zip(coeffs, mors)])
        push!(base, f)
    end
    
    return HomSpace(X,Y, base)
end


function hom_by_linear_equations(X::CenterObject, Y::CenterObject, ind = 1:rank(category(parent(X))))
    #@assert parent(X) == parent(Y)

    if object(X) isa SkeletalObject && object(Y) isa SkeletalObject
        return _hom_by_linear_equations_skeletal(X, Y, ind)
    end
    return _hom_by_linear_equations_generic(X, Y, ind)
end

function _hom_by_linear_equations_generic(X::CenterObject, Y::CenterObject, ind)
    H = Hom(object(X), object(Y))
    B = basis(H)
    F = base_ring(X)
    n = length(basis(H))

    if n == 0 
        return HomSpace(X,Y, CenterMorphism[])
    end 

    blocks = MatElem[]

    S = simples(parent(object(X)))

    for (s,γₛ,λₛ) ∈ zip(S[ind],half_braiding(X)[ind], half_braiding(Y)[ind])
        Hs = Hom(object(X)⊗s, s⊗object(Y))
        if length(Hs) == 0
            continue
        end
        block = zero_matrix(F,length(Hs),n)
        for (j,f) in enumerate(B)
            block[:,j] = express_in_basis(
                (id(s)⊗f)∘γₛ - λₛ∘(f⊗id(s)),Hs)
        end
        push!(blocks,block)
    end

    M = isempty(blocks) ? zero_matrix(F,0,n) : reduce(vcat,blocks)
    # If Basering is numeric field, we need to be careful 
    # if typeof(F) <: Union{ArbField, ComplexField, AcbField}
    #     basically_zero = findall(a -> overlaps(a, F(0)), M)
    #     for i ∈ basically_zero
    #         M[i] = F(0)
    #     end
    # end

    N = nullspace(M)[2]

    _,cols = size(N)

    basis_coeffs = [collect(N[:,i]) for i ∈ 1:cols]

    center_basis = [CenterMorphism(X,Y,sum(b .* B)) for b ∈ basis_coeffs]

    return HomSpace(X,Y,center_basis)
end

# The same linear system as in `hom_by_linear_equations`, for a center over a
# skeletal category, without forming the morphisms (id_s ⊗ f) ∘ γ_s and
# λ_s ∘ (f ⊗ id_s) for every basis element f. The basis of Hom(X,Y) consists of
# the matrix units E = E^l_pq. For them, the components (id_s ⊗ E)_k and
# (E ⊗ id_s)_k are 0/1 matrices (see `_ones_of_tensor_with_unit`), so
#
#   ((id_s ⊗ E) ∘ γ_s)_k = (γ_s)_k (id_s ⊗ E)_k   has column t equal to column i
#                                                 of (γ_s)_k for each one (i,t),
#   (λ_s ∘ (E ⊗ id_s))_k = (E ⊗ id_s)_k (λ_s)_k   has row i equal to row t
#                                                 of (λ_s)_k for each one (i,t),
#
# and all other entries are zero. The matrix M, hence the basis, is the same as
# in the generic method.
function _hom_by_linear_equations_skeletal(X::CenterObject, Y::CenterObject, ind)
    x, y = object(X).components, object(Y).components
    C = parent(object(X))
    F = base_ring(X)
    r = C.rank
    N = C.tensor_product
    n = sum(x .* y)
    n == 0 && return HomSpace(X, Y, CenterMorphism[])

    # Sizes of the components of X ⊗ s and s ⊗ Y for s = X_a.
    xs(a) = [sum(x[j]*N[j,a,k] for j ∈ 1:r) for k ∈ 1:r]
    sy(a) = [sum(y[j]*N[a,j,k] for j ∈ 1:r) for k ∈ 1:r]

    # One block of rows of M for each simple s = X_a with
    # Hom(X ⊗ s, s ⊗ Y) ≠ 0, holding the coordinates in this Hom space.
    S = [a for a ∈ ind if sum(xs(a) .* sy(a)) > 0]
    first_row = cumsum([0; [sum(xs(a) .* sy(a)) for a ∈ S]])
    M = zero_matrix(F, first_row[end], n)

    for (b, a) ∈ enumerate(S)
        Γ, Λ = half_braiding(X)[a].m, half_braiding(Y)[a].m
        u, v = xs(a), sy(a)
        # Row of M of the entry (i,j) of the component k, in the order of
        # `express_in_basis`.
        offset = first_row[b] .+ cumsum([0; u .* v])
        row(k, i, j) = offset[k] + (i-1)*v[k] + j

        col = 0
        for l ∈ 1:r, p ∈ 1:x[l], q ∈ 1:y[l]
            col += 1
            for k ∈ 1:r
                for (i,t) ∈ _ones_of_tensor_with_unit(N, x, y, a, l, p, q, k, :left)
                    for ρ ∈ 1:u[k]
                        M[row(k,ρ,t), col] += Γ[k][ρ,i]
                    end
                end
                for (i,t) ∈ _ones_of_tensor_with_unit(N, x, y, a, l, p, q, k, :right)
                    for κ ∈ 1:v[k]
                        M[row(k,i,κ), col] -= Λ[k][t,κ]
                    end
                end
            end
        end
    end

    K = nullspace(M)[2]
    center_basis = [CenterMorphism(X, Y, _morphism_from_coordinates(object(X), object(Y), K[:,i]))
                    for i ∈ 1:number_of_columns(K)]
    return HomSpace(X, Y, center_basis)
end

# The positions (i,t) of the ones of the component k of id_s ⊗ E (side :left)
# or E ⊗ id_s (side :right), where s = X_a and E = E^l_pq is a matrix unit of
# Hom(X,Y) with blocks of size x_j × y_j. By the definition of `tensor_product`,
# the component k of f ⊗ g is block diagonal with one block f_i ⊗ g_j ⊗ I_c,
# c = N_ij^k, for each pair (i,j) in lexicographic order. Here only the pairs
# (a,j), respectively (j,a), give nonempty blocks, of size x_j c × y_j c, and
# E_pq ⊗ I_c has its ones at ((p-1)c + g, (q-1)c + g) for g = 1,…,c.
function _ones_of_tensor_with_unit(N, x, y, a, l, p, q, k, side::Symbol)
    c(j) = side === :left ? N[a,j,k] : N[j,a,k]
    row0 = sum(x[j]*c(j) for j ∈ 1:l-1; init = 0)
    col0 = sum(y[j]*c(j) for j ∈ 1:l-1; init = 0)
    return ((row0 + (p-1)*c(l) + g, col0 + (q-1)*c(l) + g) for g ∈ 1:c(l))
end

function hom_by_projection(X::CenterObject, Y::CenterObject)
    b = basis(Hom(X.object, Y.object))

    projs = central_projection(X,Y,b)

    proj_exprs = [express_in_basis(morphism(p),b) for p ∈ projs]

    M = zero(matrix_space(base_ring(X), length(b),length(b)))
    for i ∈ 1:length(proj_exprs)
        M[i,:] = proj_exprs[i]
    end

    r, M = rref(M)
    H_basis = CenterMorphism[]
    for i ∈ 1:r
        f = morphism(X,Y,sum([m*bi for (m,bi) ∈ zip(M[i,:], b)]))
        H_basis = [H_basis; f]
    end
    return HomSpace(X,Y,H_basis)
end


#=----------------------------------------------------------
    Modular Stuff 
----------------------------------------------------------=#    

function smatrix(C::CenterCategory)
    get_attribute!(C, :smatrix) do
        simpls = simples(C)
        n = length(simpls)
        K = base_ring(C)
        S = [zero_morphism(category(C)) for _ ∈ 1:n, _ ∈ 1:n]
        _threaded_foreach(1:n; threaded = _allows_threads(simpls)) do i
            for j ∈ i:n
                S[i,j] = S[j,i] = tr(half_braiding(simpls[i], object(simpls[j])) ∘ half_braiding(simpls[j], object(simpls[i])))
            end
        end

        try
            return matrix(K, n, n, [K(s) for s ∈ S])
        catch
            return S
        end
    end
end

inner_product(f::CenterMorphism, g::CenterMorphism) = inner_product(morphism(f),morphism(g))
#=----------------------------------------------------------
    extension_of_scalars 
----------------------------------------------------------=#    


function extension_of_scalars(C::CenterCategory, L::Field; embedding = nothing,
                              show_progress::Bool = false)
    K = base_ring(C)
    if embedding === nothing 
        if K isa FinField && L isa FinField
            embedding = _scalar_extension_embedding(K,L)
        elseif typeof(K) == typeof(L)
            embedding = is_subfield(base_ring(C), L)[2]
        else
            embedding = L 
        end
    end
    CL = _extension_of_scalars(C,L, extension_of_scalars(category(C), L, embedding = embedding))

    S = simples(C)
    Ends = End.(S)

    new_simples = CenterObject[]

    progress = _progress_meter(length(S), "Splitting simples"; enabled = show_progress)
    for i ∈ eachindex(S)
        if int_dim(Ends[i]) == 1
            # All simples with End(s) == k can be just written over
            push!(new_simples, extension_of_scalars(S[i], L, CL, embedding = embedding))
        else
            s_L = extension_of_scalars(S[i], L, CL, embedding = embedding)
            h = HomSpace(s_L, s_L, [morphism(s_L,s_L, extension_of_scalars(morphism(f), L, category(CL), embedding = embedding)) for f ∈ Ends[i]])
            # Split all other simples by decomposing the extension
            append!(new_simples, simple_subobjects(extension_of_scalars(S[i], L, CL, embedding = embedding), h))
        end
        _progress_next!(progress)
    end

    CL.simples = new_simples
    # if isdefined(C, :inductions)
    #     CL.inductions = Dict(extension_of_scalars(x, L, category(CL), embedding = embedding) =>
    #                     extension_of_scalars(Ix, L, CL, embedding = embedding) for (x,Ix) ∈ C.inductions)
    # end

    if isdefined(C, :induction_gens)
        CL.induction_gens = [extension_of_scalars(is, L, category(CL),  embedding = embedding) for is ∈ C.induction_gens]
    end
    # Simple objects can split and change order after base change. Fusion and
    # multiplicity-space caches indexed by the old simples must be recomputed.

    sort_simples_by_dimension!(CL)
    return CL
end

function _extension_of_scalars(C::CenterCategory, L::Field; embedding)
    CenterCategory(L, extension_of_scalars(category(C),L, embedding = embedding))
end

function _extension_of_scalars(C::CenterCategory, L::Field, cL::Category)
    CenterCategory(L,cL)
end

function extension_of_scalars(X::CenterObject, L::Field;
                              embedding=_scalar_extension_embedding(base_ring(X),L))
    extension_of_scalars(X,L,_extension_of_scalars(parent(X),L,embedding = embedding), embedding = embedding)
end

function extension_of_scalars(X::CenterObject, L::Field, CL::CenterCategory;
                              embedding=_scalar_extension_embedding(base_ring(X),L))
    CenterObject(CL, extension_of_scalars(object(X), L, category(CL), embedding = embedding), [extension_of_scalars(f, L, category(CL),  embedding = embedding) for f ∈ half_braiding(X)])
end

function extension_of_scalars(f::CenterMorphism, L::Field;
                              embedding=_scalar_extension_embedding(base_ring(f),L))
    extension_of_scalars(f, L, _extension_of_scalars(parent(f), L, embedding = embedding), embedding = embedding)
end

function extension_of_scalars(f::CenterMorphism, L::Field, CL::CenterCategory;
                              embedding=_scalar_extension_embedding(base_ring(f),L))
    dom = extension_of_scalars(domain(f), L, CL,  embedding = embedding)
    cod = extension_of_scalars(codomain(f), L, CL,  embedding = embedding)
    m = extension_of_scalars(morphism(f), L, category(CL),  embedding = embedding)
    CenterMorphism(dom, cod, m)
end



function karoubian_envelope(C::CenterCategory)
    KC = CenterCategory(base_ring(C), category(C))
    simpls = unique_simples(vcat([simple_subobjects(s) for s ∈ simples(C)]...))
    KC.simples = [CenterObject(KC, object(s), half_braiding(s)) for s ∈ simpls]
    return KC
end


#=----------------------------------------------------------
    Center for non-degenerate braided fusion categories
    by C ⊠ C^rev ≃ 𝒵(C) 
----------------------------------------------------------=#

function center_simples_by_braiding(C::Category, Z::CenterCategory = center(C))
    S = simples(C)

    S_braided = [CenterObject(Z, s, [braiding(s,t) for t ∈ S]) for s ∈ S]
    S_rev_braided = [CenterObject(Z, s, [inv(braiding(t,s)) for t ∈ S]) for s ∈ S]

    [t⊗s for s ∈ S_braided, t ∈ S_rev_braided][:]
end

#=----------------------------------------------------------
    Dagger structure
----------------------------------------------------------=#

function dagger(f::CenterMorphism)
    morphism(codomain(f), domain(f), dagger(morphism(f)))
end

function is_unitary(C::CenterCategory)
    is_unitary(category(C))
end

is_unitary_numeric(C::CenterCategory) = is_unitary_numeric(category(C))

#=----------------------------------------------------------
    Drinfeld Morphism 
----------------------------------------------------------=#

function drinfeld_morphism(X::CenterObject) 
    morphism(X,dual(dual(X)), _drinfeld_morphism(X))
end

function _drinfeld_morphism(X::CenterObject)
    x = object(X)
    u = (ev(x)⊗id(dual(dual(x)))) ∘ 
        (half_braiding(X,dual(x))⊗id(dual(dual(x)))) ∘ 
        inv_associator(x, dual(x), dual(dual(x))) ∘ 
        (id(x)⊗coev(dual(x)))
end

function twist(X::CenterObject)
    u = _drinfeld_morphism(X)
    # EGNO §8.10: theta_X = u_X^-1 j_X is an endomorphism, including on
    # direct sums with different simple twist eigenvalues.
    morphism(X,X,inv(u) ∘ spherical(object(X)))
end


#=----------------------------------------------------------
    Skeletalization 
----------------------------------------------------------=#

# The Verlinde formula [EGNO, Corollary 8.14.4] needs a spherical structure. It
# gives dim(C) N_ij^k as an element of the base field, so in characteristic
# p > 0 it determines N_ij^k only modulo p. In both cases we count Hom spaces
# instead. In a split semisimple category the multiplicity of the simple S_k
# in S_i ⊗ S_j is dim Hom(S_k, S_i ⊗ S_j) = dim Hom(S_i ⊗ S_j, S_k) (Lean:
# `TensorCategory.finrank_hom_comm`). Solving the linear equations for
# Hom(S_i ⊗ S_j, S_k) is much faster than computing Hom(S_k, S_i ⊗ S_j)
# through the induction adjunction.
function _multiplication_table_by_linear_equations(C::CenterCategory)
    # These are the same linear equations that give the multiplicity spaces.
    n = length(simples(C))
    m = zeros(Int,n,n,n)
    for ((i,j,k),H) ∈ multiplicity_spaces(C)
        m[i,j,k] = int_dim(H)
    end
    return m
end

_multiplication_table_by_linear_equations_applies(C::CenterCategory) =
    is_split_semisimple(C) &&
    (!is_spherical(C) || characteristic(base_ring(C)) > 0) &&
    !(base_ring(C) isa Union{ArbField,AcbField,ComplexField})

function multiplication_table(C::CenterCategory)
    get_attribute!(C, :multiplication_table) do

        if _multiplication_table_by_linear_equations_applies(C)
            return _multiplication_table_by_linear_equations(C)
        end
        if characteristic(base_ring(C)) > 0 || !is_split_semisimple(C) || !is_spherical(C)
            return multiplication_table(simples(C))
        end

        S = simples(C) 
        dims = dim.(S)
        d = dim(C)



        S_matrix = smatrix(C)

        n = length(S) 

        multiplicities = Array{Int,3}(undef,n,n,n)

        #duals = [findfirst(e -> is_isomorphic(e,dual(s))[1], S) for s ∈ S]

        duals = if typeof(base_ring(C)) <: Union{ArbField, ComplexField, AcbField} 
            S2 = S_matrix^2
            [findfirst(x -> !overlaps(zero(base_ring(C)), x), S2[:,i]) for i ∈ 1:size(S2,2)]
        else
            [findfirst(!=(0), e) for e ∈ eachrow(S_matrix^2)]
        end

        for i ∈ 1:n, j ∈ 1:n, k ∈ 1:n 
            verlinde_formula = sum([*(S_matrix[l,[i,j,duals[k]]]...)//dims[l] for l ∈ 1:n])

            if typeof(base_ring(C)) <: Union{PadicField, QadicField}
                multiplicities[i,j,k] = Int(lift(coordinates(verlinde_formula//d)[1]))
            elseif typeof(base_ring(C)) <: Union{ArbField, ComplexField, AcbField}
                multiplicities[i,j,k] = Int(round(real(BigComplex(verlinde_formula//d))))
            else
                multiplicities[i,j,k] = Int(QQ(verlinde_formula//d))
            end
        end
        return multiplicities
    end
end

# function multiplicity_spaces(C::CenterCategory, S = simples(C))
#     get_attribute!(C, :multiplicity_spaces) do
#         n = length(S)
#         d = dim(C)

#         if ! is_split_semisimple(C) 
#             Sij = S[i]⊗S[j]
#             return [Hom(Sij, S[k]) for i ∈ 1:n, j ∈ 1:n, k ∈ 1:n]
#         end

#         multiplicities = multiplication_table(C)

#         spaces = [HomSpace(S[i],S[j], [zero_morphism(S[i],S[j]) for _ ∈ 1:multiplicities[i,j,k]]) for i ∈ 1:n, j ∈ 1:n, k ∈ 1:n]

#         return spaces
#     end
# end


# Over a numerical field, the F-symbols of a unitary center are computed in
# bases that are taken to be orthogonal for the dagger structure.
function skeletal_associator(C::CenterCategory,S=simples(C);kwargs...)
    @assert is_semisimple(C)
    numeric = base_ring(C) isa Union{AcbField,ArbField,ComplexField}
    orthogonal = numeric && is_unitary(C)
    if numeric && !orthogonal
        @warn("Computing F-symbols is buggy for non unitary numeric categories. Check Results afterwards")
    end
    invoke(skeletal_associator, Tuple{Category,Any}, C, S; orthogonal, kwargs...)
end


function simples_names(C::CenterCategory)
    S = simples(C) 
    n = length(S)
    names = ["" for i ∈ S]
    
    not_taken = [i for i ∈ 1:n]
    while ! isempty(not_taken)
        i = popfirst!(not_taken) 
        s = object(S[i])
        
        iso = findall(e -> is_isomorphic(object(S[i]), object(e))[1], S)

        if length(iso) == 1 
            names[i] = "($(s), γ)"
            continue
        end

        l = 1
        for j ∈ iso
            names[j] = "($s, γ$l)"
            l += 1
        end
    end

    return names
end
