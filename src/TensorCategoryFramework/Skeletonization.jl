# Whether morphisms between these objects may be computed in several Julia
# threads at the same time. This is true for skeletal categories given by
# F-symbols and for constructions on top of them, whose arithmetic is done in
# Julia and FLINT. It is false by default, since other backends, such as GAP,
# cannot be called concurrently.
_allows_threads(X::Object) = false
_allows_threads(S::AbstractVector) = all(_allows_threads, S)

# Call `f` on every element of `v`. If `threaded` is true and Julia runs with
# several threads, the calls are distributed over the threads; they must then
# be independent of each other and write to different places. The elements are
# handed out one at a time: each thread takes the next element from a channel
# when it is done with the previous one. Their costs differ widely and the
# expensive ones tend to be adjacent, so splitting `v` into one contiguous block
# per thread would leave most threads idle. (This is the schedule `:greedy` of
# `Threads.@threads`, which needs Julia 1.11.) An exception thrown in one of the
# calls is rethrown as it is, not wrapped in a TaskFailedException.
#
# If `progress` is a string, a progress meter with this description counts the
# finished calls, with or without threads.
function _threaded_foreach(f, v; threaded::Bool=true,
                           progress::Union{Nothing,AbstractString}=nothing)
    if progress !== nothing
        p = _progress_meter(length(v), progress)
        return _threaded_foreach(x -> (f(x); _progress_next!(p)), v; threaded)
    end
    if !threaded || Threads.nthreads() == 1
        foreach(f, v)
        return nothing
    end
    items = vec(collect(v))
    queue = Channel{eltype(items)}(length(items))
    foreach(x -> put!(queue, x), items)
    close(queue)
    try
        @sync for _ ∈ 1:min(Threads.nthreads(), length(items))
            Threads.@spawn foreach(f, queue)
        end
    catch e
        while true
            if e isa CompositeException && !isempty(e.exceptions)
                e = first(e.exceptions)
            elseif e isa TaskFailedException
                e = e.task.exception
            else
                throw(e)
            end
        end
    end
    return nothing
end

# A progress meter on standard error over `n` steps, used by the keyword
# `show_progress`. It is drawn at once, so that a long first step is visible,
# and then redrawn at most twice per second.
function _progress_meter(n::Integer, desc::AbstractString; enabled::Bool=true)
    p = ProgressMeter.Progress(n; desc = rpad(desc, 22), dt = 0.5, enabled)
    enabled && n > 0 && ProgressMeter.update!(p, 0; force = true)
    p
end

# Advance the meter `p` by one step, or set it to `counter`. By default,
# ProgressMeter reads the clock only every k-th step, with k extrapolated from
# the speed of the previous steps. Our loops often begin with many cheap steps,
# such as all triples containing the unit, after which k is so large that the
# meter is not redrawn for most of the loop. With `ignore_predictor = true` the
# clock is read at every step.
_progress_next!(p::ProgressMeter.Progress) =
    ProgressMeter.next!(p; ignore_predictor = true)
_progress_update!(p::ProgressMeter.Progress, counter::Integer; kwargs...) =
    ProgressMeter.update!(p, counter; ignore_predictor = true, kwargs...)

# The description for `_threaded_foreach`: `desc` if the progress is shown,
# `nothing` otherwise.
_progress_description(show_progress::Bool, desc::AbstractString) =
    show_progress ? desc : nothing


function _require_split_semisimple_coordinates(C::Category, operation::String,
                                                S=nothing)
    is_multiring(C) || throw(ArgumentError(
        "$operation requires a semisimple monoidal category"))
    if S === nothing
        is_split_semisimple(C) || throw(ArgumentError(
            "$operation requires split simple endomorphism rings"))
    else
        is_semisimple(C) || throw(ArgumentError(
            "$operation requires a semisimple source category"))
        all(X -> parent(X) === C, S) || throw(ArgumentError(
            "the supplied simple objects must belong to the source category"))
        all(X -> int_dim(End(X)) == 1, S) || throw(ArgumentError(
            "$operation requires split simple endomorphism rings"))
    end
end

function _check_skeletal_structure(C::SkeletalCategory, spherical::Bool)
    pentagon_axiom(C) || throw(ArgumentError(
        "the transported associator does not satisfy the pentagon equation"))
    if is_braided(C)
        hexagon_axiom(C) || throw(ArgumentError(
            "the transported braiding does not satisfy the hexagon equations"))
    end
    is_pivotal(C;check=true) || throw(ArgumentError(
        "the transported pivotal structure is not monoidal"))
    if spherical
        is_spherical(C;check=true) || throw(ArgumentError(
            "the transported pivotal structure is not spherical"))
    end
    C
end

function _require_resolved_nonzero_dimension(d, i::Int, source::String)
    if !Oscar.is_exact_type(typeof(d)) && applicable(Oscar.contains_zero,d)
        Oscar.contains_zero(d) && throw(ArgumentError(
            "$source dimension of simple $i contains zero at the working precision; " *
            "increase the precision before skeletonization"))
    elseif iszero(d)
        throw(ArgumentError(
            "$source dimension of simple $i is zero; this contradicts the " *
            "split semisimple pivotal hypotheses of skeletonization"))
    end
    d
end

function _skeletal_pivotal_coefficients(C::Category, S::Vector{<:Object},
                                         skel_C::SkeletalCategory)
    source_dims = try
        dim.(S)
    catch e
        e isa InterruptException && rethrow()
        throw(ArgumentError(
            "skeletonization could not evaluate the source pivotal structure: " *
            sprint(showerror,e)))
    end
    skeletal_dims = dim.(simples(skel_C))
    for i in eachindex(S)
        _require_resolved_nonzero_dimension(source_dims[i],i,"source pivotal")
        _require_resolved_nonzero_dimension(skeletal_dims[i],i,"reference skeletal")
    end
    source_dims ./ skeletal_dims
end

function skeletonize(C::Category, names::Vector{String} = simples_names(C);
                     check::Bool=false, inversion::Symbol=:gauss_jordan,
                     show_progress::Bool=false)
    skeletal_category(C, names;check,inversion,show_progress)
end

function skeletal_category(C::Category, names::Vector{String} = simples_names(C);
                        check::Bool=false, inversion::Symbol=:gauss_jordan,
                        show_progress::Bool=false)
    F = skeletal_category(C, simples(C), names;check,inversion,show_progress)
    set_name!(F, "Skeletonization of $C")
    return F
end

function skeletal_category(C::Category, S::Vector{<:Object},
                        names::Vector{String} = simples_names(parent(S[1]));
                        check::Bool=false, inversion::Symbol=:gauss_jordan,
                        show_progress::Bool=false)
    _check_inversion(inversion)
    if C isa SkeletalCategory
        check && _check_skeletal_structure(C,is_spherical(C))
        return C
    end
    is_ring(C) || throw(ArgumentError(
        "skeletonization as a skeletal category requires a simple unit"))
    _require_split_semisimple_coordinates(C,"skeletonization",S)
    
    #S = simples(C)
    n = length(S)
    F = base_ring(C)
    source_is_spherical = try
        is_spherical(C)
    catch e
        e isa InterruptException && rethrow()
        false
    end


    # prods = [X ⊗ Y for X ∈ S, Y ∈ S]
    # homs = [basis(Hom(prods[i,j],Z)) for i ∈ 1:length(S), j ∈ 1:length(S), Z ∈ S]
    # for i ∈ 1:n, j ∈ 1:n
    #     mult[i,j,:] = [length(homs[i,j,k]) for k ∈ 1:n]
    # end

    # Define SkeletalCategory
    skel_C = skeletal_category(F,names)

    # Choose one system of multiplicity-space bases for the associator and
    # braiding. Recomputing a Hom basis between the two changes their common
    # gauge and can destroy the hexagon equations.
    S = copy(S)
    one_indices = findall(s -> int_dim(Hom(s,one(C))) > 0,S)
    S[one_indices] = simple_subobjects(one(C))
    homs = multiplicity_spaces(C,S;show_progress)
    ass = six_j_symbols(C,S;homs,inversion,show_progress)
    # The witnesses for `certify(C, skel_C)`.
    set_attribute!(skel_C, :skeleton_witness, (source = C, objects = S,
        projections = Dict(k => basis(v) for (k,v) in homs)))

    # Recover multiplication table 
    one_index = findfirst(s -> int_dim(Hom(one(C),s)) > 0, S)
    set_one!(skel_C, [i == one_index for i ∈ 1:n])

    mult = [size(ass[i,j,one_index,k], 1) for i ∈ 1:n, j ∈ 1:n, k ∈ 1:n]

    set_tensor_product!(skel_C, mult)

    set_associator!(skel_C, ass)

    # The trace of an isomorphism from a split simple to its double dual is
    # nonzero in a semisimple tensor category (EGNO, Proposition 4.8.4).
    # Hence traces give faithful coordinates on these one-dimensional Hom
    # spaces, including in positive characteristic.  The reference traces
    # below use the skeletal duality determined by the same `homs` bases as
    # the F- and R-symbols.
    sp = _skeletal_pivotal_coefficients(C,S,skel_C)
    if source_is_spherical
        set_spherical!(skel_C,sp)
    else
        set_pivotal!(skel_C,sp)
    end

    if is_braided(C)
        set_braiding!(skel_C,skeletal_braiding(C,S;homs,inversion,show_progress))
    end
    
    try 
        skel_C.embedding = complex_embedding_of_base_ring(C)
    catch
    end

    check && _check_skeletal_structure(skel_C,source_is_spherical)

    return skel_C
end

function _fusion_subcategory_product_matrices(products, number_of_generators::Int,
                                               number_of_simples::Int)
    products === nothing && return nothing
    raw = products isa AbstractMatrix ? Any[products] : collect(products)
    length(raw) == number_of_generators || throw(ArgumentError(
        "products must contain one matrix for each generator"))
    matrices = Matrix{Int}[]
    for A in raw
        size(A) == (number_of_simples, number_of_simples) || throw(ArgumentError(
            "each product matrix must have one row and column for every supplied simple"))
        M = zeros(Int,number_of_simples,number_of_simples)
        for i in 1:number_of_simples, j in 1:number_of_simples
            m = try
                Int(A[i,j])
            catch
                throw(ArgumentError("product multiplicities must be integers"))
            end
            m >= 0 && A[i,j] == m || throw(ArgumentError(
                "product multiplicities must be nonnegative integers"))
            M[i,j] = m
        end
        push!(matrices,M)
    end
    matrices
end

@doc raw"""
    fusion_subcategory(generators::Vector{<:Object}; simples, products=nothing,
                       names=["X1", ...], skeletal=false, check=true, rng=nothing)
    fusion_subcategory(generator::Object; kwargs...)

Construct the fusion subcategory generated by the supplied split simple
objects `generators` inside a semisimple tensor category. The keyword `simples`
gives the proposed complete list of simple objects of that subcategory.

If `products` is supplied, it is one nonnegative integer matrix for every
generator. Entry `(k,j)` is the proposed multiplicity of `simples[k]` in
`generators[a] ⊗ simples[j]`. For one generator, a single matrix may be passed
directly. Otherwise these multiplicities are computed from Hom spaces.

With `check=true`, the function verifies that the proposed objects are
pairwise distinct split simples, contain the tensor unit and the generators,
are closed under duality, and are all reached from the unit by the generator
products. Every proposed generator product is checked by constructing an
explicit direct-sum isomorphism with [`decomposition_isomorphism`](@ref).
The current isomorphism search requires a finite coefficient field.
With `check=false`, these potentially expensive Hom-space and decomposition
checks are omitted; the tensor unit and generators must then occur literally
in `simples`.

The result is a concrete `FusionSubcategory` whose operations are inherited
from the ambient category. Set `skeletal=true` to transport its associator,
braiding when present, and pivotal structure to a `SkeletalCategory`. In either
case, the simple ordering is the ordering of `simples`.
"""
function fusion_subcategory(generators::Vector{<:Object};
                            simples::Vector{<:Object}, products=nothing,
                            names::Vector{String}=["X$i" for i in eachindex(simples)],
                            skeletal::Bool=false, check::Bool=true, rng=nothing)
    isempty(generators) && throw(ArgumentError("at least one generator is required"))
    isempty(simples) && throw(ArgumentError("at least one simple object is required"))
    length(names) == length(simples) || throw(ArgumentError(
        "names and simples must have the same length"))
    C = parent(first(simples))
    all(X -> parent(X) === C, [generators;simples]) || throw(ArgumentError(
        "generators and simple objects must have the same parent category"))
    is_semisimple(C) && is_tensor(C) || throw(ArgumentError(
        "fusion_subcategory requires a semisimple tensor category"))

    n = length(simples)
    unit_matches = if check
        all(X -> int_dim(End(X)) == 1,simples) || throw(ArgumentError(
            "the supplied objects must be split simple"))
        for i in 1:n, j in i+1:n
            int_dim(Hom(simples[i],simples[j])) == 0 &&
            int_dim(Hom(simples[j],simples[i])) == 0 || throw(ArgumentError(
                "the supplied simple objects must be pairwise nonisomorphic"))
        end
        matches = findall(X -> int_dim(Hom(X,one(C))) != 0,simples)
        length(matches) == 1 || throw(ArgumentError(
            "the supplied simple objects must contain the tensor unit exactly once"))
        for G in generators
            generator_matches = findall(X -> int_dim(Hom(G,X)) != 0,simples)
            length(generator_matches) == 1 && int_dim(End(G)) == 1 ||
                throw(ArgumentError(
                    "each generator must be one of the supplied split simple objects"))
        end
        for X in simples
            count(Y -> int_dim(Hom(dual(X),Y)) != 0,simples) == 1 ||
                throw(ArgumentError(
                    "the supplied simple objects must be closed under duality"))
        end
        matches
    else
        matches = findall(==(one(C)),simples)
        length(matches) == 1 || throw(ArgumentError(
            "with check=false, simples must contain the tensor unit literally once"))
        for G in generators
            count(==(G),simples) == 1 || throw(ArgumentError(
                "with check=false, every generator must occur literally once in simples"))
        end
        matches
    end

    matrices = _fusion_subcategory_product_matrices(products,length(generators),n)
    if matrices === nothing
        matrices = [[int_dim(Hom(S,G⊗X)) for S in simples, X in simples]
                    for G in generators]
    end

    if check
        for (G,M) in zip(generators,matrices), j in 1:n
            decomposition = [(simples[k],M[k,j]) for k in 1:n if M[k,j] != 0]
            decomposition_isomorphism(G⊗simples[j],decomposition;rng)
        end
    end

    reached = Set(unit_matches)
    while true
        new_reached = Set(k for M in matrices for j in reached for k in 1:n if M[k,j] != 0)
        old_length = length(reached)
        union!(reached,new_reached)
        length(reached) == old_length && break
    end
    length(reached) == n || throw(ArgumentError(
        "the supplied generators do not reach every proposed simple object"))

    D = FusionSubcategory(C,Object[simples...],names)
    skeletal || return D
    F = skeletal_category(D,TensorCategories.simples(D),names;check)
    set_name!(F,"Fusion subcategory generated by " * join(string.(generators),", "))
    F
end

fusion_subcategory(generator::Object; kwargs...) =
    fusion_subcategory(Object[generator];kwargs...)

# A skeletal morphism is determined by the entries of its diagonal blocks, and
# these are linear coordinates on its Hom space. They are listed as one vector
# over the base field. The off-diagonal entries of the full block-diagonal
# matrix are zero for every morphism with the same domain and codomain, so
# they are omitted. Other morphism types may need a different notion of
# coordinates (for example modulo negligible morphisms in a
# semisimplification), so they are handled by `express_in_basis`.
_has_matrix_coordinates(f::Morphism) = false
_has_matrix_coordinates(f::SkeletalMorphism) = true
_coordinate_entries(f::SkeletalMorphism) =
    reduce(vcat,[vec(collect(m)) for m ∈ f.m];init=elem_type(base_ring(f))[])

# Columns `J` of the `m × L` matrix `A` of rank `m` such that `A[:,J]` is
# invertible. A single row needs no elimination: any nonzero entry is an
# invertible `1 × 1` minor. Otherwise the pivots are found modulo a prime if
# possible (see `_modular_pivots`) and by row reduction over the base field if
# not.
function _pivot_columns(A::MatElem)
    m, L = size(A)
    if m == 1
        c = findfirst(j -> !is_zero(A[1,j]), 1:L)
        c === nothing && throw(ArgumentError("basis morphisms are linearly dependent"))
        return [c]
    end
    pivots = _modular_pivots(A)
    pivots === nothing || return pivots
    r,R = rref(A)
    r == m || throw(ArgumentError("basis morphisms are linearly dependent"))
    pivots = Int[]
    c = 1
    for i ∈ 1:m
        while is_zero(R[i,c])
            c += 1
        end
        push!(pivots,c)
        c += 1
    end
    return pivots
end

# Inverse of an invertible square matrix, used for the coordinates of
# morphisms in a basis. Over a number field, `inversion = :gauss_jordan`
# eliminates with division, and `inversion = :fraction_free` calls `inv`,
# which there uses fraction-free elimination. Both are exact. On the matrices
# arising from the examples of this package, Gauss-Jordan elimination was
# much faster; on dense matrices with denominators over fields of larger
# degree, fraction-free elimination can be faster. Over other fields `inv` is
# used in either case.
function _check_inversion(inversion::Symbol)
    inversion ∈ (:gauss_jordan, :fraction_free) || throw(ArgumentError(
        "inversion must be :gauss_jordan or :fraction_free"))
end

_inverse(A::MatElem, inversion::Symbol=:gauss_jordan) = inv(A)

function _inverse(A::MatElem{Oscar.AbsSimpleNumFieldElem},
                  inversion::Symbol=:gauss_jordan)
    inversion === :fraction_free && return inv(A)
    m = size(A,1)
    M = hcat(A, identity_matrix(base_ring(A), m))
    for c ∈ 1:m
        r = findfirst(i -> !is_zero(M[i,c]), c:m)
        r === nothing && throw(ArgumentError("matrix is not invertible"))
        r += c - 1
        r != c && Oscar.swap_rows!(M, r, c)
        t = inv(M[c,c])
        for j ∈ c:2m
            M[c,j] *= t
        end
        for i ∈ 1:m
            i == c && continue
            f = M[i,c]
            is_zero(f) && continue
            for j ∈ c:2m
                M[i,j] -= f*M[c,j]
            end
        end
    end
    return M[:,m+1:2m]
end

# Pivot columns of a matrix over a number field via reduction modulo a prime.
#
# Let K = Q(α), where α is a root of the defining polynomial f of K, and let
# p be a prime such that the coefficients of f are p-integral, the leading
# coefficient of f is a unit modulo p, and f has a root r modulo p. Then the
# elements of K whose coordinates in the power basis are p-integral form a
# ring Z_(p)[α] ≅ Z_(p)[x]/(f), and α ↦ r defines a ring homomorphism from it
# onto F_p. If all entries of the m×L matrix A lie in Z_(p)[α] and the
# reduction of A has rank m, then the columns of a pivot set of the reduction
# give an m×m submatrix of A whose determinant reduces to a nonzero element of
# F_p, so it is nonzero. Hence these columns form an invertible submatrix of
# A. Otherwise `nothing` is returned and the caller determines the pivots
# over K. The choice of p affects only the running time.
_modular_pivots(A::MatElem) = nothing

function _modular_pivots(A::MatElem{Oscar.AbsSimpleNumFieldElem})
    K = base_ring(A)
    red = _residue_map(K)
    red === nothing && return nothing
    p, r = red
    Fp = Oscar.Nemo.Native.GF(p)
    m, L = size(A)
    d = degree(K)
    # An entry a is written as (n_0 + n_1 α + … + n_{d-1} α^{d-1})/D with
    # integers n_k and D. If p does not divide D, then a lies in Z_(p)[α] and
    # reduces to (n̄_0 + n̄_1 r + … + n̄_{d-1} r^{d-1})/D̄.
    entries = [(i,j) for i ∈ 1:m for j ∈ 1:L if !is_zero(A[i,j])]
    # The numerators are collected in one integer matrix and reduced modulo p
    # by FLINT at once; of each denominator only its residue modulo p is kept.
    numerators = zero_matrix(ZZ, length(entries), d)
    denominators = zeros(UInt, length(entries))
    D = ZZ()
    for (t,(i,j)) ∈ enumerate(entries)
        Oscar.Nemo.elem_to_mat_row!(numerators, t, D, A[i,j])
        denominators[t] = mod(D, UInt(p))
        denominators[t] == 0 && return nothing
    end
    powers = matrix(Fp, d, 1, [Fp(r)^k for k ∈ 0:d-1])
    values = Oscar.map_entries(Fp, numerators) * powers
    Abar = zero_matrix(Fp, m, L)
    for (t,(i,j)) ∈ enumerate(entries)
        Abar[i,j] = values[t,1] * inv(Fp(denominators[t]))
    end
    rk, R = rref(Abar)
    rk == m || return nothing
    pivots = Int[]
    c = 1
    for i ∈ 1:m
        while is_zero(R[i,c])
            c += 1
        end
        push!(pivots,c)
        c += 1
    end
    return pivots
end

# A prime p and a root r of the defining polynomial of K modulo p as required
# by `_modular_pivots`, or `nothing` if none is found among the primes tried.
# Large primes make it unlikely that the reduction loses rank. The result is
# stored in K.
const _residue_map_lock = ReentrantLock()

function _residue_map(K::AbsSimpleNumField)
    lock(_residue_map_lock) do
        get_attribute!(() -> _find_residue_map(K), K, :_tensor_categories_residue_map)
    end
end

# Store the data used by `_composite_coordinates` over the field F before the
# coordinates are computed in several threads, so that the threads only read
# the attributes of F.
_prepare_basis_coordinates(F) = nothing
_prepare_basis_coordinates(F::AbsSimpleNumField) = (_residue_map(F); nothing)

function _find_residue_map(K::AbsSimpleNumField)
    f = defining_polynomial(K)
    # g has integer coefficients and the same roots as f. For p not dividing
    # D, f is p-integral, and its leading coefficient is a unit modulo p if
    # and only if p does not divide the leading coefficient of g.
    D = lcm([denominator(c) for c ∈ coefficients(f)])
    g = Oscar.map_coefficients(c -> numerator(D*c), f)
    p = ZZ(2)^30
    for _ ∈ 1:1000
        p = next_prime(p + 1)
        (Oscar.is_divisible_by(D, p) || Oscar.is_divisible_by(leading_coefficient(g), p)) && continue
        Fp = Oscar.Nemo.Native.GF(Int(p))
        rts = roots(Oscar.map_coefficients(Fp, g))
        isempty(rts) && continue
        return (Int(p), lift(ZZ, first(rts)))
    end
    return nothing
end

# Return a function that sends morphisms a : U → V and f : V → W to the
# coefficient vector of f ∘ a with respect to the linearly independent
# morphisms `B`, which must span a space containing f ∘ a. For morphisms with
# matrix coordinates, the linear system is set up once: on a set of pivot
# coordinates the basis vectors form an invertible matrix, whose inverse gives
# the coefficients. Only the pivot coordinates of f ∘ a are computed, each as
# a row of a component of a times a column of the same component of f
# (compositions of skeletal morphisms multiply their components, the first
# morphism on the left); f ∘ a itself is not formed. The callers compute
# coordinates of f ∘ a in a basis of the Hom space that contains it, so that
# the span is not checked.
function _composite_coordinates(B::Vector{<:Morphism}, F::Field;
                                inversion::Symbol=:gauss_jordan)
    if isempty(B) || !all(_has_matrix_coordinates,B)
        return (a, f) -> express_in_basis(f ∘ a, B)
    end
    rows = [_coordinate_entries(b) for b ∈ B]
    m = length(B)
    L = length(rows[1])
    Bt = matrix(F,m,L,reduce(vcat,permutedims.(rows)))
    pivots = _pivot_columns(Bt)
    M = _inverse(Bt[:,pivots],inversion)
    # The coordinate at position p is the entry (r,c) of the component k,
    # in the order of `_coordinate_entries`: components in order, the entries
    # of each in column-major order.
    positions = Tuple{Int,Int,Int}[]
    for (k,b) ∈ enumerate(matrices(B[1])), c ∈ 1:number_of_columns(b), r ∈ 1:number_of_rows(b)
        push!(positions, (k,r,c))
    end
    return function (a, f)
        A, G = matrices(a), matrices(f)
        t = zero(F)
        v = map(pivots) do p
            k, r, c = positions[p]
            s = zero(F)
            for u ∈ 1:number_of_columns(A[k])
                s = Oscar.addmul!(s, A[k][r,u], G[k][u,c], t)
            end
            s
        end
        x = matrix(F,1,m,v) * M
        [x[1,i] for i ∈ 1:m]
    end
end

function six_j_symbols(C::Category,S=simples(C);homs=nothing,
                       inversion::Symbol=:gauss_jordan,show_progress::Bool=false)
    _require_split_semisimple_coordinates(C,"F-symbol computation",S)
    _check_inversion(inversion)

    N = length(S)
    C_morphism_type = morphism_type(C)
    F = base_ring(C) 

    ass = Array{MatElem}(undef,N,N,N,N)

    one_indices = findall(s -> int_dim(Hom(s,one(C))) > 0 , S)
    if homs === nothing
        # Normalize unit representatives before choosing the corresponding
        # multiplicity-space bases.
        S[one_indices] = simple_subobjects(one(C))
        homs = multiplicity_spaces(C,S;show_progress)
    end

    prods = [domain(homs[(i,j,findfirst(k -> haskey(homs, (i,j,k)), 1:N))]) for i ∈ 1:N, j in 1:N]

    homs = Dict(k => (basis(v)) for (k,v) in homs)
    # Zero Hom spaces have no entry yet.
    for i in 1:N, j in 1:N, k in 1:N
        get!(homs, (i,j,k), C_morphism_type[])
    end

    #associators = [associator(X,Y,Z) for X ∈ S, Y ∈ S, Z ∈ S]



    _prepare_basis_coordinates(F)
    # The blocks for different triples (i,j,k) are independent.
    _threaded_foreach(((i,j,k) for i ∈ 1:N, j ∈ 1:N, k ∈ 1:N);
                      threaded = _allows_threads(S),
                      progress = _progress_description(show_progress, "F-symbols")) do (i,j,k)
        if !isempty([i,j,k] ∩ one_indices) 
            for l ∈ 1:N
                n = sum([length(homs[i,j,v]) * length(homs[v,k,l]) for v ∈ 1:N])
                ass[i,j,k,l] = identity_matrix(F,n)
            end
            return
        end
        #@show i,j,k
        a = associator((S[[i,j,k]])...)

        # The morphisms g ⊗ id_Z and id_X ⊗ g do not depend on l.
        XY_Z = [[g ⊗ id(S[k]) for g ∈ homs[i,j,n]] for n ∈ 1:N]
        X_YZ = [[id(S[i]) ⊗ g for g ∈ homs[j,k,n]] for n ∈ 1:N]

        for  l ∈ 1:N
            # Basis f ∘ (g ⊗ id_Z) of Hom((X⊗Y)⊗Z,W), with g : X⊗Y → V and
            # f : V⊗Z → W for V = S[n], ordered by n, then g, then f.
            B_XY_Z_W = C_morphism_type[]
            for n ∈ 1:N, g ∈ XY_Z[n], f ∈ homs[n,k,l]
                push!(B_XY_Z_W, f ∘ g)
            end

            # Basis f ∘ (id_X ⊗ g) of Hom(X⊗(Y⊗Z),W), ordered in the same way.
            B_X_YZ_W = C_morphism_type[]
            for n ∈ 1:N, g ∈ X_YZ[n], f ∈ homs[i,n,l]
                push!(B_X_YZ_W, f ∘ g)
            end

            associator_XYZ_W = if F isa Union{AcbField,ArbField,ComplexField}
                hcat([express_in_basis(f ∘ a, B_XY_Z_W) for f ∈ B_X_YZ_W]...)
            else
                coordinates = _composite_coordinates(B_XY_Z_W,F;inversion)
                hcat([coordinates(a, f) for f ∈ B_X_YZ_W]...)
            end
        
            ass[i,j,k,l] = matrix(F, length(B_XY_Z_W), length(B_X_YZ_W),  associator_XYZ_W)
        end
    end

    return ass           
end

function six_j_symbols_of_construction(C::Category,S=simples(C),mult=nothing;
        log=nothing,homs=nothing,inversion::Symbol=:gauss_jordan,
        show_progress::Bool=false)
    _require_split_semisimple_coordinates(C,"F-symbol computation",S)
    _check_inversion(inversion)
    numeric = base_ring(C) isa Union{AcbField,ArbField,ComplexField}
    # Computed here and not in the threaded loop below, which only reads.
    numeric_unitary = numeric && is_unitary(C)
    if numeric && !numeric_unitary
        @warn("Computing F-symbols is buggy for non unitary numeric categories. Check Results afterwards")
    end

    if length(S) == 1 
        ass = Array{MatElem}(undef,1,1,1,1)
        ass[1,1,1,1] = identity_matrix(base_ring(C),1)
        return ass 
    end

    if log !== nothing 
        path = if isabspath(log) 
            log 
        else
            joinpath(@__DIR__, "$log")
        end
        mkdir(path)
    end 

    N = length(S)
    C_morphism_type = morphism_type(category(C))
    F = base_ring(C) 

   # mult = multiplication_table(C)

    ass = Array{MatElem}(undef,N,N,N,N)

    one_indices = findall(s -> int_dim(Hom(s,one(C))) > 0 , S)
    if homs === nothing
        S[one_indices] = simple_subobjects(one(C))
        homs = multiplicity_spaces(C,S;show_progress)
    end

    # prods = [X ⊗ Y for X ∈ S, Y ∈ S]

    # if mult !== nothing 
    #     global homs = [mult[i,j,k] > 0 ? morphism.(basis(Hom(prods[i,j],S[k]))) : C_morphism_type[] for i ∈ 1:N, j ∈ 1:N, k ∈ 1:N]
    # else
    #     global homs = [morphism.(basis(Hom(prods[i,j],S[k]))) for i ∈ 1:N, j ∈ 1:N, k ∈ 1:N]
    # end  
    
    homs = Dict(k => morphism.(basis(v)) for (k,v) in homs)
    # Zero Hom spaces have no entry yet.
    for i in 1:N, j in 1:N, k in 1:N
        get!(homs, (i,j,k), C_morphism_type[])
    end
    #associators = [associator(object.((X,Y,Z))...) for X ∈ S, Y ∈ S, Z ∈ S]



    _prepare_basis_coordinates(F)
    # The blocks for different triples (i,j,k) are independent.
    _threaded_foreach(((i,j,k) for i ∈ 1:N, j ∈ 1:N, k ∈ 1:N);
                      threaded = _allows_threads(S),
                      progress = _progress_description(show_progress, "F-symbols")) do (i,j,k)
        a = associator(object.(S[[i,j,k]])...)

        # The morphisms g ⊗ id_Z and id_X ⊗ g do not depend on l, so
        # build them once for all l. Unit triples get identity matrices
        # below and need none of them.
        XY_Z = [C_morphism_type[] for _ ∈ 1:N]
        X_YZ = [C_morphism_type[] for _ ∈ 1:N]
        if isempty([i,j,k] ∩ one_indices)
            id_Z = id(object(S[k]))
            id_X = id(object(S[i]))
            XY_Z = [[g ⊗ id_Z for g ∈ homs[i,j,n]] for n ∈ 1:N]
            X_YZ = [[id_X ⊗ g for g ∈ homs[j,k,n]] for n ∈ 1:N]
        end

        for l ∈ 1:N
            if log !== nothing && isfile(joinpath(@__DIR__, "$log/$(i)_$(j)_$(k)_$(l)"))
                _m =  load(joinpath(@__DIR__, "$log/$(i)_$(j)_$(k)_$(l)"))
                ass[i,j,k,l] = matrix(F, size(_m,1),size(_m,2), collect(_m)) 
                continue 
            end

            #set trivial associators
            if !isempty([i,j,k] ∩ one_indices) 
                n = sum([length(homs[i,j,v]) * length(homs[v,k,l]) for v ∈ 1:N])
                ass[i,j,k,l] = identity_matrix(F,n)

                if log !== nothing 
                    if typeof(base_ring(C)) <: Union{ArbField,AcbField}
                        Oscar.Serialization.serialize(joinpath(path,"$(i)_$(j)_$(k)_$(l)"), ComplexF64.(collect(ass[i,j,k,l])))
                    else
                        save( joinpath(@__DIR__, "$log/$(i)_$(j)_$(k)_$(l)"),ass[i,j,k,l])
                    end
                end
                continue
            end

            # Basis f ∘ (g ⊗ id_Z) of Hom((X⊗Y)⊗Z,W), with g : X⊗Y → V and
            # f : V⊗Z → W for V = S[n], ordered by n, then g, then f.
            B_XY_Z_W = C_morphism_type[]
            for n ∈ 1:N, g ∈ XY_Z[n], f ∈ homs[n,k,l]
                push!(B_XY_Z_W, f ∘ g)
            end

            # Basis f ∘ (id_X ⊗ g) of Hom(X⊗(Y⊗Z),W), ordered in the same way.
            B_X_YZ_W = C_morphism_type[]
            for n ∈ 1:N, g ∈ X_YZ[n], f ∈ homs[i,n,l]
                push!(B_X_YZ_W, f ∘ g)
            end
            

            # Express the asociator in the corresponding basis
            #a = associators[i,j,k]

            # if length(B_X_YZ_W) > 1
            #     @show i,j,k,l
            #     return B_XY_Z_W, B_X_YZ_W, a
            # end

            # Use a different method for the numeric case
            associator_XYZ_W = if numeric_unitary
                # Assumes orthogonal bases
                correction = [inv(F(f ∘ dagger(f))) for f ∈ B_XY_Z_W]
                [c * F(f ∘ a ∘ dagger(g)) for (g,c) in zip(B_XY_Z_W, correction), f in B_X_YZ_W]
            elseif F isa Union{AcbField,ArbField,ComplexField}
                hcat([express_in_basis(f ∘ a, B_XY_Z_W) for f ∈ B_X_YZ_W]...)
            else
                coordinates = _composite_coordinates(B_XY_Z_W,F;inversion)
                hcat([coordinates(a, f) for f ∈ B_X_YZ_W]...)
            end
            
            ass[i,j,k,l] = matrix(F, length(B_XY_Z_W), length(B_X_YZ_W),  associator_XYZ_W) 

            if log !== nothing 
                if typeof(base_ring(C)) <: Union{ArbField,AcbField}
                    Oscar.Serialization.serialize(joinpath(path,"$(i)_$(j)_$(k)_$(l)"), ComplexF64.(collect(ass[i,j,k,l])))
                else
                    save( joinpath(@__DIR__, "$log/$(i)_$(j)_$(k)_$(l)"),ass[i,j,k,l])
                end
            end
        end
    end

    return ass           
end


function skeletal_spherical(C::Category, Homs)
end

# The braiding X ⊗ Y → Y ⊗ X, where XY and YX are the tensor products X ⊗ Y
# and Y ⊗ X if they are already known, and `nothing` otherwise.
_braiding_with_products(X::Object, Y::Object, XY, YX) = braiding(X,Y)

function skeletal_braiding(C::Category,S=simples(C);homs=nothing,
                           inversion::Symbol=:gauss_jordan,
                           show_progress::Bool=false)
    is_braided(C) || throw(ArgumentError(
        "R-symbol computation requires a braided category"))
    _check_inversion(inversion)
    _require_split_semisimple_coordinates(C,"R-symbol computation",S)
    homs === nothing && (homs = multiplicity_spaces(C,S;show_progress))
    
    N = length(S)
    C_morphism_type = morphism_type(C)
    F = base_ring(C) 
    braid = Array{MatElem}(undef,N,N,N)

    # The tensor products S_i ⊗ S_j are the domains of the multiplicity spaces.
    products = Dict((k[1],k[2]) => domain(v) for (k,v) in homs)

    homs = Dict(k => (basis(v)) for (k,v) in homs)
    # Zero Hom spaces have no entry yet.
    for i in 1:N, j in 1:N, k in 1:N
        get!(homs, (i,j,k), C_morphism_type[])
    end

    _prepare_basis_coordinates(F)
    # The blocks for different pairs (i,j) are independent.
    _threaded_foreach(((i,j) for i ∈ 1:N, j ∈ 1:N);
                      threaded = _allows_threads(S),
                      progress = _progress_description(show_progress, "R-symbols")) do (i,j)
        X,Y = S[[i,j]]
        b = _braiding_with_products(X, Y, get(products,(i,j),nothing),
                                    get(products,(j,i),nothing))
        for l ∈ 1:N
            W = S[l]
            # Basis for Hom(X⊗Y,W)
            B_XY_W = (homs[i,j,l])

            # Basis for Hom(Y⊗X,W)
            B_YX_W = (homs[j,i,l])

            braid_XY_W = if typeof(base_ring(C)) <: Union{ArbField,AcbField} 
                correction = [inv(F(f ∘ dagger(f))) for f ∈ B_XY_W]
                [c * F(f ∘ b ∘ dagger(g)) for (g,c) in zip(B_XY_W, correction), f in B_YX_W]
            elseif F isa ComplexField
                hcat([express_in_basis(f ∘ b, B_XY_W) for f ∈ B_YX_W]...)
            else
                coordinates = _composite_coordinates(B_XY_W,F;inversion)
                hcat([coordinates(b, f) for f ∈ B_YX_W]...)
            end

            braid[i,j,l] = matrix(F, length(B_XY_W), length(B_YX_W), braid_XY_W)
        end
    end
   return braid
end

function skeletal_braiding_of_construction(C::Category, S = simples(C), mult = nothing)
    is_braided(C) || throw(ArgumentError(
        "R-symbol computation requires a braided category"))
    _require_split_semisimple_coordinates(C,"R-symbol computation",S)
    
    N = length(S)
    C_morphism_type = morphism_type(C)
    F = base_ring(C) 
    braid = Array{MatElem}(undef,N,N,N)

    homs = multiplicity_spaces(C) 
    homs = Dict(k => (basis(v)) for (k,v) in homs)
    # Zero Hom spaces have no entry yet.
    for i in 1:N, j in 1:N, k in 1:N
        get!(homs, (i,j,k), C_morphism_type[])
    end

    for (i,j,l) ∈ Base.product(1:N,1:N,1:N)
        X,Y,W = S[[i,j,l]]
        # Basis for Hom(X⊗Y,W)
        B_XY_W = morphism.(basis(homs[i,j,l]))

        # Basis for Hom(Y⊗X,W)
        B_YX_W = morphism.(basis(homs[j,i,l]))

        braid_XY_W = hcat([express_in_basis(f ∘ morphism(braiding(X,Y)), B_XY_W) for f ∈ B_YX_W]...)
        braid[i,j,l] = matrix(F, length(B_XY_W), length(B_YX_W), braid_XY_W)
    end
    return braid
end

#=----------------------------------------------------------
    Gauge Transform  
----------------------------------------------------------=#

# function unitary_gauge(C::SkeletalCategory)
#     @assert multiplicity(C) == 1
#     N = rank(C) 
#     K = base_ring(C)
    
#     if  ! is_normal(K) 
#         K,emb = normal_closure(K)
#         C = extension_of_scalars(C,K,embedding = emb)
#     end

#     conjg = complex_conjugation(K)

    

#     D = skeletal_category(R, multiplication_table(C))
#     D.one = C.one 
#     D.ass = [change_base_ring(R,m) for m in C.ass]
    
#     trafo = Dict((i,j,k) => popfirst!(g) * Hom(D[]))
# end

function gauge_transform(C::SkeletalCategory, bases::Dict)

    S = simples(C)
    F = base_ring(C)
    N = length(S)

    old_bases = [basis(Hom(x⊗y,z)) for x ∈ S, y ∈ S, z ∈ S]
    new_bases = [(i,j,k) ∈ keys(bases) ? bases[(i,j,k)] : old_bases[i,j,k] for i ∈ 1:N, j ∈ 1:N, k ∈ 1:N]

    new_ass = Array{MatElem,4}(undef,N,N,N,N)

    N = length(S)
    C_morphism_type = morphism_type(C)

    for (i,j,k,l) ∈ Base.product(1:N, 1:N, 1:N, 1:N)

        # Build a basis for Hom((X⊗Y)⊗Z,W)
        B_XY_Z_W = C_morphism_type[]
        for n ∈ 1:N
            V = S[n]

            H_XY_V = new_bases[i,j,n]

            H_VZ_W = new_bases[n,k,l]

            B = [f ∘ (g ⊗ id(S[k])) for f ∈ H_VZ_W, g ∈ H_XY_V][:]
            if length(B) == 0 continue end
            B_XY_Z_W = [B_XY_Z_W; B]
        end


        # Build a basis for Hom(X⊗(Y⊗Z),W)
        B_X_YZ_W = C_morphism_type[]
        for n ∈ 1:N
            V = S[n]

            H_YZ_V = new_bases[j,k,n]

            H_XV_W = new_bases[i,n,l]
                    
            B = [f ∘ (id(S[i]) ⊗ g) for f ∈ H_XV_W, g ∈ H_YZ_V][:]
            if length(B) == 0 continue end
            B_X_YZ_W = [B_X_YZ_W; B]
        end


        a = associator(S[[i,j,k]]...)
        m = hcat([express_in_basis(f ∘ a, B_XY_Z_W) for f ∈ B_X_YZ_W]...)
        new_ass[i,j,k,l] =  matrix(F, length(B_X_YZ_W), length(B_XY_Z_W), m)
    end

    new_C = deepcopy(C)
    new_C.ass = new_ass 
    new_C.base_ring = F
    return new_C 
end


function with_gauge_freedom(C::SkeletalCategory)
    K = base_ring(C)
    
    one_index = C.one 
    N = length(simples(C)) 

    non_trivial_indices = findall(!=(0), multiplication_table(C))

    R,g = polynomial_ring(K, sum(multiplication_table(C)))
    L = fraction_field(R)
    D = skeletal_category(L, multiplication_table(C))
    D.one = C.one 
    D.ass = [change_base_ring(L,m) for m in C.ass]

    # Bases for Hom spaces Hom(ij,k)
    homs = [(i,j,k) => [popfirst!(g) * f for f ∈ basis(Hom(D[i]⊗D[j], D[k]))] for (i,j,k) ∈ Tuple.(non_trivial_indices)]

    return gauge_transform(D, Dict(homs))
end

function _subst_gauge!(C::SkeletalCategory, x::Vector{<:FracFieldElem})
    N = length(simples(C))
    L = base_ring(C)

    for i ∈ 1:N, j ∈ 1:N, k ∈ 1:N, l ∈ 1:N
        C.ass[i,j,k,l] = matrix(L, size(C.ass[i,j,k,l])..., [numerator(a)(x...)//denominator(a)(x...) for a in C.ass[i,j,k,l]])
    end
end

function _subst_gauge!(C::SkeletalCategory, ind::Tuple{Int,Int,Int}, x::Vector{<:FracFieldElem})
    N = length(simples(C))
    L = base_ring(C)

    for l ∈ 1:N
        i,j,k = ind
        C.ass[i,j,k,l] = matrix(L, size(C.ass[i,j,k,l])..., [numerator(a)(x...)//denominator(a)(x...) for a in C.ass[i,j,k,l]])
    end
end

function _subst_gauge!(C::SkeletalCategory, ind::Vector{Int}, x::Vector{<:FracFieldElem})
    N = length(simples(C))
    L = base_ring(C)

    for i ∈ ind, j ∈ ind, k ∈ ind, l ∈ 1:N
        C.ass[i,j,k,l] = matrix(L, size(C.ass[i,j,k,l])..., [numerator(a)(x...)//denominator(a)(x...) for a in C.ass[i,j,k,l]])
    end
end


#=----------------------------------------------------------
    Export Skeletal categories as dicts 
----------------------------------------------------------=#

"""
    save_F_symbols(C::SkeletalCategory, file; convention=:column_major_packing)

Write exact F-symbols as a Julia dictionary of field-coefficient vectors, with
comments identifying the field and convention. The keyword is forwarded to
[`F_symbols`](@ref). `include(file)` returns coefficient vectors, not field
elements; use `save_fusion_category` for a self-contained, loadable category.
"""
function save_F_symbols(C::SkeletalCategory, file::String; convention::Symbol=:column_major_packing)
    _save_exact_symbol_dictionary(F_symbols(C; convention),file,convention)
end

"""
    save_R_symbols(C::SkeletalCategory, file; convention=:column_major_packing)

Write exact R-symbol coefficient vectors as for [`save_F_symbols`](@ref),
forwarding `convention` to [`R_symbols`](@ref).
"""
function save_R_symbols(C::SkeletalCategory, file::String; convention::Symbol=:column_major_packing)
    _save_exact_symbol_dictionary(R_symbols(C; convention),file,convention)
end

function _save_exact_symbol_dictionary(D, file, convention)
    K = parent(first(values(D)))
    open(file,"w") do io
        if K == QQ
            write(io,"# Field: QQ; coefficients are singleton rational vectors\n")
        else
            pol = polynomial(QQ,collect(coefficients(K.pol)))
            write(io,"# Field with defining polynomial $pol\n# Relative to the basis 1,...,x^$(degree(pol)-1)\n")
        end
        write(io,"# symbol_format_version=1 symbol_convention=$convention\nDict(\n")
        # Coefficient vectors must not be annotated with the field-element type.
        entries = sort!(collect(D);by=first)
        write(io,join(["\t$k => $(K == QQ ? [v] : collect(coefficients(v)))" for (k,v) in entries],",\n"))
        write(io,"\n)\n")
    end
    nothing
end

function save_P_symbols(C::SkeletalCategory, file::String)  

    P = P_symbols(C)
    S,T = typeof(P).parameters
    pol = polynomial(QQ,collect(coefficients(base_ring(C).pol)))

    open(file, "w") do io
        write(io, "# Field with defining polynomial $pol \n# relative to the basis 1,...,x^$(degree(pol)-1)\n\n ")
        write(io,"Dict{$S,$T}(")

        write(io, join(["\t$k => $(coefficients(v))" for (k,v) in P], ",\n"))

        write(io, "\n)")
    end
    nothing
end
