#=----------------------------------------------------------
    Functors for 6j-Categories building on fusion ring
    morphisms 
----------------------------------------------------------=#

struct SkeletalFunctor <: AbstractMonoidalFunctor 
    domain::SkeletalCategory
    codomain::SkeletalCategory 
    images::Vector{SkeletalObject}
end

function (F::SkeletalFunctor)(X::SkeletalObject)
    n = rank(parent(X))
    direct_sum([F.images[i]^X.components[i] for i ∈ 1:n]...)[1]
end

function ==(F::SkeletalFunctor, G::SkeletalFunctor)
    domain(F) == domain(G) && 
    codomain(F) == codomain(G) &&
    F.images == G.images 
end

function functor(C::SkeletalCategory,D::SkeletalCategory,images::Vector{SkeletalObject})
    SkeletalFunctor(C,D,images)
end

function (F::SkeletalFunctor)(f::SkeletalMorphism)

    dom = domain(f)
    cod = codomain(f)

    C = domain(F)
    D = codomain(F)
    
    if dom == zero(C) 
        return zero_morphism(zero(C),F(cod))
    end
    if cod == zero(D) 
        return zero_morphism(F(dom),zero(D))
    end

    dom_dec = vcat([typeof(dom)[C[i] for _ ∈ 1:c] for (i,c) ∈ zip(1:rank(C), dom.components)]...)
    cod_dec = vcat([typeof(cod)[C[i] for _ ∈ 1:c] for (i,c) ∈ zip(1:rank(C), cod.components)]...)



    _, incl, _ = direct_sum(dom_dec)
    _, _, proj = direct_sum(cod_dec)

    Fdom, _, Fproj = direct_sum(F.(dom_dec))
    Fcod, Fincl, _ = direct_sum(F.(cod_dec))

    K = base_ring(C)

    f_components = [Fi ∘ (K(p ∘ f ∘ i) * id(F(domain(i)))) ∘ Fp for (i,Fp) ∈ zip(incl, Fproj), (Fi, p) ∈  zip(Fincl,proj) if domain(i) == codomain(p)][:]

    return sum(f_components[:])
end

indecomposables(F::SkeletalFunctor) = simples(domain(F))


function compose(F::SkeletalFunctor, G::SkeletalFunctor)
    images = G.(F.images)

    SkeletalFunctor(domain(F), codomain(G), images)
end

#=----------------------------------------------------------
    pretty print 
----------------------------------------------------------=#


function show(io::IO, F::SkeletalFunctor)
    print(io, """Semisimple Monoidal Functor with 
    domain: $(domain(F))
    codomain: $(codomain(F))""")
end