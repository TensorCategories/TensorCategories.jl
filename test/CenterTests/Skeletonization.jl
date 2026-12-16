#=----------------------------------------------------------
    Skeletons of centers. For each kind of input the split
    center Zs is transported to a skeletal category D by
    skeletal_category, and D is checked against Zs: the
    fusion rules agree, the pentagon and hexagon equations
    and the pivotal structure hold, and certify(Zs, D)
    certifies that D is a skeleton of Zs. The inputs cover
    a modular category, positive characteristic with a
    field extension, a non-spherical pivotal structure, a
    fusion multiplicity 2, numerical coefficients, a twisted
    group, a quaternion endomorphism algebra, and the inputs
    that skeletal_category must reject.
----------------------------------------------------------=#

function _check_center_skeleton(Zs, D; spherical = true)
    @test multiplication_table(D) == multiplication_table(Zs)
    @test pentagon_axiom(D)
    @test hexagon_axiom(D)
    @test is_pivotal(D; check = true)
    @test is_spherical(D; check = true) == spherical
end

@testset "Skeleton of a center: modular input" begin
    # anyonwiki(3,1,0,1,1,1,1) is modular, so its center is split over the
    # base field and its simples are found through the braiding.
    Zs = split(center(anyonwiki(3,1,0,1,1,1,1)))[1]
    D = skeletal_category(Zs)
    @test rank(D) == 9
    _check_center_skeleton(Zs, D)
    @test is_certified(certify(Zs, D))
end

@testset "Skeleton of a center: positive characteristic" begin
    # Z(Vec_{ℤ/3}) over GF(5): the half-braidings need a primitive third root
    # of unity, which lies in GF(25) but not in GF(5). Three simples have
    # endomorphism ring GF(25) before splitting.
    Z = center(graded_vector_spaces(GF(5), cyclic_group(3)))
    @test sort(int_dim.(End.(simples(Z)))) == [1, 1, 1, 2, 2, 2]
    c = certify(Z)
    @test is_certified(c) && !is_split(c)
    Zs = split(Z)[1]
    @test characteristic(base_ring(Zs)) == 5 && degree(base_ring(Zs)) == 2
    D = skeletal_category(Zs)
    @test rank(D) == 9
    _check_center_skeleton(Zs, D)
    c = certify(D)
    @test is_certified(c) && c.pivotal && c.braiding
    @test is_certified(certify(Zs, D))
    # A changed F-symbol away from the unit is rejected.
    o = findfirst(==(1), D.one)
    i = findfirst(I -> o ∉ Tuple(I)[1:3] && !iszero(D.ass[I]), CartesianIndices(D.ass))
    old = D.ass[i]
    D.ass[i] = 2 * old
    @test !certify(D).pentagon
    @test certify(Zs, D).F == false
    D.ass[i] = old
    # So is a changed R-symbol away from the unit.
    j = findfirst(I -> o ∉ Tuple(I)[1:2] && !isempty(D.braiding[I]), CartesianIndices(D.braiding))
    oldR = D.braiding[j]
    D.braiding[j] = 2 * oldR
    @test certify(Zs, D).R == false
    D.braiding[j] = oldR
    @test is_certified(certify(Zs, D))
end

@testset "Skeleton of a center: non-spherical pivotal structure" begin
    # Vec_{ℤ/3} with dimensions 1, ζ, ζ²: the center inherits a pivotal
    # structure that is not spherical, so skeletal_category sets it with
    # set_pivotal! instead of set_spherical!.
    Zs = split(center(anyonwiki(3,1,2,1,1,1,2)))[1]
    D = skeletal_category(Zs)
    _check_center_skeleton(Zs, D; spherical = false)
    @test is_certified(certify(Zs, D))
end

@testset "Skeleton of a center: non-abelian group" begin
    # Z(Vec_{S₃}) over Q(ζ₃) is the representation category of the Drinfeld
    # double of S₃, with 8 simple objects.
    K, _ = cyclotomic_field(3)
    Zs = split(center(graded_vector_spaces(K, symmetric_group(3))))[1]
    D = skeletal_category(Zs)
    @test rank(D) == 8
    _check_center_skeleton(Zs, D)
    @test is_certified(certify(Zs, D))
end

@testset "Skeleton of a center: fusion multiplicity 2" begin
    # Z(Rep(A₄)) over Q(ζ₃) has 14 simple objects and a fusion multiplicity 2.
    # certify(Zs, D) takes several minutes here, so D is certified as skeletal
    # data and compared with Zs through its fusion rules. The pivotal check
    # uses ev and coev of sums with repeated summands.
    K, _ = cyclotomic_field(3)
    Zs = split(center(skeletonize(representation_category(K, alternating_group(4)))))[1]
    D = skeletal_category(Zs)
    @test rank(D) == 14 && multiplicity(D) == 2
    @test multiplication_table(D) == multiplication_table(Zs)
    @test pentagon_axiom(D) && hexagon_axiom(D)
    c = certify(D)
    @test is_certified(c) && c.pivotal
    @test is_pivotal(D; check = true)
end

@testset "Skeleton of a center: numerical coefficients" begin
    # The center of the numerical Ising category is unitary, so the F-symbols
    # are computed with orthonormal multiplicity bases.
    Z = center(ising_category(AcbField(128)))
    @test is_unitary(Z)
    D = skeletal_category(Z)
    @test rank(D) == 9
    _check_center_skeleton(Z, D)
    # The half-braidings of 1 ⊗ X are recomputed balls, which certify
    # compares with those of X up to overlap.
    @test is_certified(certify(Z, D))
end

@testset "Skeleton of a center: rejected inputs" begin
    # Z(Vec_{S₃}) over QQ is not split: some simples have endomorphism rings
    # of dimension greater than one.
    @test_throws ArgumentError skeletal_category(center(graded_vector_spaces(QQ, symmetric_group(3))))
    # The unit of a product of two fusion categories is not simple.
    V = graded_vector_spaces(QQ, cyclic_group(2))
    @test_throws ArgumentError skeletal_category(product_category(V, V))
    # Rep(ℤ/2) over GF(2) is not semisimple.
    @test_throws ArgumentError skeletonize(representation_category(GF(2), cyclic_group(2)))
end

@testset "Skeleton of a center: twisted graded vector spaces" begin
    # Vec_{ℤ/2}^ω for the nontrivial 3-cocycle ω has the double semion
    # category as its center, with 4 simples over Q(i) and twists 1, 1, i, -i.
    # The symmetric braiding of Vec_{ℤ/2} is not a braiding for ω.
    H = cyclic_group(2)
    V = graded_vector_spaces(QQ, H, cyclic_group_3cocycle(H, QQ, QQ(-1)))
    @test !is_braided(V)
    @test is_braided(graded_vector_spaces(QQ, H))
    Zs = split(center(V))[1]
    D = skeletal_category(Zs)
    θ = twists(D)
    @test rank(D) == 4
    @test count(isone, θ) == 2 && all(t -> t^2 == -1, filter(!isone, θ))
    _check_center_skeleton(Zs, D)
    @test is_certified(certify(Zs, D))
end

@testset "Splitting a center with quaternion endomorphisms" begin
    # Z(Vec_{Q₈}) over QQ: two simples have a quaternion division algebra as
    # endomorphism ring, and three have a quadratic field. A quadratic
    # maximal subfield splits all of them, and over it the center has the 22
    # simples of the Drinfeld double of Q₈.
    Z = center(graded_vector_spaces(QQ, quaternion_group(8)))
    @test sort(int_dim.(End.(simples(Z))))[end-1:end] == [4, 4]
    Zs = split(Z)[1]
    @test degree(base_ring(Zs)) == 2
    @test length(simples(Zs)) == 22
    @test is_certified(certify(Zs))
end

@testset "Duality of sums in a skeletal category" begin
    # In Vec_{ℤ/3} the duals of the summands of g ⊕ g ⊕ g² appear in the other
    # order, which ev and coev must respect.
    C = skeletonize(graded_vector_spaces(cyclotomic_field(3)[1], cyclic_group(3)))
    S = simples(C)
    for X ∈ (S[2] ⊕ S[2] ⊕ S[3], S[2] ⊕ S[3] ⊕ S[3], S[1] ⊕ S[2] ⊕ S[2] ⊕ S[3])
        dX = dual(X)
        @test (id(X) ⊗ ev(X)) ∘ associator(X, dX, X) ∘ (coev(X) ⊗ id(X)) == id(X)
        @test (ev(X) ⊗ id(dX)) ∘ inv_associator(dX, X, dX) ∘ (id(dX) ⊗ coev(X)) == id(dX)
    end
end

@testset "Skeleton of a semisimplification: Ver_p" begin
    # Ver_5 is the semisimplification of Rep(ℤ/5) over GF(5), a symmetric
    # fusion category with simples L_1, …, L_4 of dimensions 1, 2, 3, 4
    # [EGNO, Exercise 8.18.9]. Its skeleton is certified against it.
    Q = symmetric_verlinde_category(GF(5); skeletal = false)
    @test Q isa Semisimplification
    D = skeletonize(Q)
    @test rank(D) == 4
    @test dim.(simples(D)) == base_ring(D).(1:4)
    @test pentagon_axiom(D) && hexagon_axiom(D)
    @test is_pivotal(D; check = true) && is_spherical(D; check = true)
    @test all(braiding(Y, X) ∘ braiding(X, Y) == id(X ⊗ Y) for X ∈ simples(D), Y ∈ simples(D))
    @test is_certified(certify(D))
    @test is_certified(certify(Q, D))
    # P-symbols of the wrong sign are rejected.
    p = D.pivotal
    D.pivotal = -p
    @test certify(Q, D).pivotal == false
    @test !is_pivotal(D; check = true)
    D.pivotal = p
end

@testset "Modular center in positive characteristic" begin
    # Z(Vec_{ℤ/3}) over GF(25) is modular, since dim Vec_{ℤ/3} = 3 ≠ 0 in
    # GF(25), and S² = dim(Z) E [EGNO, Proposition 8.14.2] with the
    # permutation matrix E of the duality.
    Zs = split(center(graded_vector_spaces(GF(5), cyclic_group(3))))[1]
    D = skeletal_category(Zs)
    @test is_modular(D)
    S = smatrix(D)
    F = base_ring(D)
    duals = [findfirst(==(1), dual(X).components) for X ∈ simples(D)]
    E = matrix(F, [Int(duals[i] == j) for i ∈ 1:rank(D), j ∈ 1:rank(D)])
    @test S^2 == sum(dim(X)^2 for X ∈ simples(D)) * E
end

@testset "Centers in characteristic 2" begin
    # Z(Vec_{ℤ/3}) over GF(2) splits over GF(4), where 1 = -1.
    Zs = split(center(graded_vector_spaces(GF(2), cyclic_group(3))))[1]
    @test characteristic(base_ring(Zs)) == 2 && degree(base_ring(Zs)) == 2
    D = skeletal_category(Zs)
    @test rank(D) == 9
    _check_center_skeleton(Zs, D)
    @test is_certified(certify(Zs, D))
    # Z(Vec_{ℤ/7}) over GF(2) needs a primitive seventh root of unity, which
    # generates GF(8).
    Zs = split(center(graded_vector_spaces(GF(2), cyclic_group(7))))[1]
    @test degree(base_ring(Zs)) == 3 && length(simples(Zs)) == 49
end

@testset "Centers when p divides the group order" begin
    # Z(Vec_G) ≃ Rep(D(G)) is not semisimple if p divides |G|. Its simples are
    # indexed by a conjugacy class and a simple module of the centralizer:
    # for G = ℤ/2 over GF(2) one for each class, for G = S₃ over GF(3) two for
    # the identity and for the transpositions and one for the 3-cycles.
    Z = center(graded_vector_spaces(GF(2), cyclic_group(2)))
    @test !is_semisimple(Z) && length(simples(Z)) == 2
    @test_throws ArgumentError skeletal_category(Z)
    Z = center(graded_vector_spaces(GF(3), symmetric_group(3)))
    @test !is_semisimple(Z) && length(simples(Z)) == 5
end

@testset "Splitting a center over a non-abelian field" begin
    # The center of the Haagerup category ℋ₃ splits over a field of degree 48
    # that is not abelian over QQ, so split takes the branch without a
    # cyclotomic field. It returns the split center and the embedding of the
    # base field, as in the other branches.
    H = haagerup_H3()
    K = base_ring(H)
    Z = center(H)
    @test sort(int_dim.(End.(simples(Z)))) == [1, 1, 1, 1, 2, 6]
    Zs, e = split(Z)
    L = base_ring(Zs)
    @test degree(L) == 48 && !is_abelian(L)
    @test domain(e) == K && codomain(e) == L
    @test iszero(defining_polynomial(K)(e(gen(K))))
    @test length(simples(Zs)) == 12
    c = certify(Zs)
    @test is_certified(c) && is_split(c)
end
