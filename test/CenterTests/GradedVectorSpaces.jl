#=----------------------------------------------------------
    Test center for graded Vector spaces
----------------------------------------------------------=#

V = graded_vector_spaces(QQ, symmetric_group(2))
V2 = graded_vector_spaces(QQ, symmetric_group(3))
Z = center(V)
Z2 = center(V2)

# For Vec_G, simple center objects are indexed over a splitting field by a
# conjugacy class C and an irreducible representation of a centralizer C_G(g).
# See P. Etingof, S. Gelaki, D. Nikshych, and V. Ostrik, Tensor Categories,
# AMS (2015), Example 8.5.4.  Over QQ this gives 4 simples for S₂.  For S₃,
# the rational irreducibles of S₃, C₂, and C₃ contribute 3+2+2=7.
@testset "Compute Center" begin
    
    @test length(simples(Z)) == 4
    @test length(simples(Z2)) == 7
    @test is_weak_fusion(Z) && is_fusion(Z) && is_modular(Z)
    # The rational two-dimensional C3-representation in Z(Vec_S3) has
    # endomorphism field Q(zeta_3).  Hence the center is weak fusion but not
    # split fusion; see EGNO, Example 8.5.4, and Mäurer--Thiel,
    # arXiv:2406.13438v2, Section 2.1.
    @test is_weak_fusion(Z2) && !is_fusion(Z2) && !is_modular(Z2)

    # Hom_Z(1,1⊕1) has dimension two, represented by 1×2 matrices. The
    # adjunction basis reduction must preserve those endpoints (EGNO §9.2).
    X = one(Z)
    Y = X ⊕ X
    H = Hom(X,Y)
    @test int_dim(H) == 2
    @test all(domain(f) == X && codomain(f) == Y && size(matrix(f)) == (1,2)
              for f in basis(H))
    # The half-braiding condition is linear in the underlying map. Building
    # its coefficient matrix directly must give the same two-dimensional Hom.
    Hlinear = TensorCategories.hom_by_linear_equations(X,Y)
    @test int_dim(Hlinear) == 2
    @test all(domain(f) == X && codomain(f) == Y for f in basis(Hlinear))

end

# Under the package convention, modular means braided spherical fusion with a
# nonsingular S-matrix.  EGNO, Corollary 8.20.14 proves modularity of the center
# for a spherical fusion category; fusion alone does not supply the spherical
# structure.  Changing the rank-one pivotal component to 2 violates pivotal
# monoidality while leaving the underlying fusion category unchanged.
@testset "Center modularity requires spherical structure" begin
    C = skeletal_category(QQ,ones(Int,1,1,1),["1"])
    set_one!(C,[1])
    set_pivotal!(C,QQ.([1]))
    ZC = center(C)
    @test length(simples(ZC)) == 1
    @test is_fusion(ZC) && is_spherical(ZC;check=true) && is_modular(ZC)

    set_pivotal!(C,QQ.([2]))
    @test is_fusion(C) && !is_spherical(C;check=true)
    @test is_fusion(ZC) && !is_spherical(ZC;check=true) && !is_modular(ZC)
end

# Splitting the C₃ centralizer representations separates its two-dimensional
# rational irreducible into the two nontrivial linear characters, raising the
# S₃ center rank from 7 to 8.  In the resulting split category every simple
# retains a valid half-braiding and has one-dimensional endomorphism algebra.
@testset "split Center" begin
    Z3,_ = split(Z2)
    @test length(simples(Z3)) == 8 
    
    @test all(is_central.(simples(Z3)))
    @test all([int_dim(End(s)) == 1 for s in simples(Z3)])
end

# A change of basis in each multiplicity space transports F-, R-, and pivotal
# data. They must use the same ordered simples and bases for the coherence
# equations to refer to one braided pivotal category; see EGNO (2015),
# Sections 2.4, 4.7, 4.9, and 8.1. Reversing the simple order below is a
# regression for the former center cache mismatch that produced invalid
# 2/3 and 3/2 pivotal components in two AnyonWiki center records.
@testset "Shared center multiplicity-space bases" begin
    S = simples(Z)
    H = TensorCategories.multiplicity_spaces(Z)
    @test TensorCategories.multiplicity_spaces(Z,S) === H

    W = skeletonize(Z)
    @test pentagon_axiom(W) && hexagon_axiom(W)
    @test is_pivotal(W;check=true) && is_spherical(W;check=true)

    R = reverse(S)
    HR = TensorCategories.multiplicity_spaces(Z,R)
    @test all(int_dim(get(HR,(i,j,k),
                          HomSpace(R[i]⊗R[j],R[k],CenterMorphism[]))) ==
              int_dim(Hom(R[i]⊗R[j],R[k]))
              for i in eachindex(R),j in eachindex(R),k in eachindex(R))

    WR = skeletal_category(Z,R,reverse(simples_names(Z)))
    @test dim.(simples(WR)) == dim.(R)
    @test pentagon_axiom(WR) && hexagon_axiom(WR)
    @test is_pivotal(WR;check=true) && is_spherical(WR;check=true)
end

# Regression tests for #104. In Z(Vec_{S_2}) two simple objects a ≠ b have the
# same underlying object, so an isomorphism a ⊕ b → b ⊕ a of underlying objects
# can have zero central projection.
@testset "Center morphisms between distinct objects" begin
    S = simples(Z)
    i, j = first((i, j) for i in eachindex(S), j in eachindex(S)
                 if i < j && object(S[i]) == object(S[j]))
    a, b = S[i], S[j]
    is_central(f) = all(half_braiding(codomain(f), s) ∘ (morphism(f) ⊗ id(s)) ==
                        (id(s) ⊗ morphism(f)) ∘ half_braiding(domain(f), s) for s in simples(V))

    t, f = is_isomorphic(a ⊕ b, b ⊕ a)
    @test t && is_invertible(morphism(f)) && is_central(f)
    @test !is_isomorphic(a ⊕ a, b ⊕ b)[1]

    # The image of a non-endomorphism is a subobject of its codomain.
    _, incl, _ = direct_sum(a, b)
    _, k = image(incl[1])
    @test codomain(k) == a ⊕ b && is_central(k)

    # The adjunctions for a single morphism agree with those for its span.
    for Y in S, s in simples(V)
        H = Hom(s, object(Y))
        int_dim(H) > 0 || continue
        @test morphism(induction_adjunction(H[1], Y)) == morphism(induction_adjunction(H, Y)[1])
        H = Hom(object(Y), s)
        @test morphism(induction_right_adjunction(H[1], Y)) == morphism(induction_right_adjunction(H, Y)[1])
    end
end
