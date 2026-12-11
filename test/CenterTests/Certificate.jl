#=----------------------------------------------------------
    The certificate for the simple objects of a center
    (Lean: TensorCategory.Induction.certificate_of_families).
    Correct lists of simple objects must be certified, and
    each kind of wrong list must fail at the hypothesis that
    it violates.
----------------------------------------------------------=#

_identity_dims(c) = c.hom_dims == [Int(a == b) for a ∈ axes(c.hom_dims,1), b ∈ axes(c.hom_dims,2)]

@testset "Center certificate: correct lists" begin
    # This braided Ising category is modular, so simples(center(C)) are
    # computed by center_simples_by_braiding; the certificate checks that
    # output. Z(C) ≃ C ⊠ C^rev gives ∑_a ∑_i [Z_a : X_i]² = 10.
    C = anyonwiki(3,1,0,1,1,1,1)
    @test is_modular(C)
    c = certify(center(C); check_input = true)
    @test is_certified(c) && is_split(c) && c.exact && c.input_coherent === true
    @test c.count == (10, 10)

    # Non-spherical pivotal structure (dimensions 1, ζ, ζ² on Vec_{ℤ/3}).
    Zn = split(center(anyonwiki(3,1,2,1,1,1,2)))[1]
    @test is_certified(certify(Zn))
    # The progress meter does not change the result.
    c = redirect_stderr(devnull) do
        certify(Zn; show_progress = true)
    end
    @test is_certified(c)

    # A fusion multiplicity 2.
    @test is_certified(certify(split(center(TensorCategories.su_3_3_subcategory()))[1]))

    # Positive characteristic: Vec_{S₃} over GF(7), where the center is split
    # with 8 simple objects (EGNO, Example 8.5.4).
    c = certify(center(graded_vector_spaces(GF(7), symmetric_group(3))))
    @test is_certified(c) && length(c.hexagon) == 8

    # Over a ball field the equations hold to the working precision.
    c = certify(center(ising_category(AcbField(128))))
    @test is_certified(c) && !c.exact
end

@testset "Center certificate: centers that are not split" begin
    # The center of Vec_{S₃} over QQ has 7 simple objects, one of them with a
    # quadratic field as endomorphism algebra; over a splitting field it has 8.
    c = certify(center(graded_vector_spaces(QQ, symmetric_group(3))))
    @test is_certified(c) && !is_split(c)
    @test sort([c.hom_dims[a,a] for a ∈ 1:7]) == [1, 1, 1, 1, 1, 1, 2]

    # The center of Vec_{Q₈} over QQ has 19 simple objects, two of them with
    # the rational quaternions as endomorphism algebra (Schur index 2). Over an
    # algebraically closed field it has 22 = 14 + 2 + 3·2 simple objects.
    Z = center(graded_vector_spaces(QQ, quaternion_group(8)))
    S = simples(Z)
    c = certify(Z, S)
    @test is_certified(c) && !is_split(c)
    d = [c.hom_dims[a,a] for a ∈ eachindex(S)]
    @test sort(d) == [fill(1, 14); 2; 2; 2; 4; 4]

    # The sum of a simple object with itself satisfies the counting condition
    # with weights, but its endomorphism algebra is not a division algebra.
    q = findfirst(==(4), d)
    c = certify(Z, [S[1:q-1]; S[q] ⊕ S[q]; S[q+1:end]])
    @test !is_certified(c) && c.count[1] == c.count[2] && !c.division[q]
end

@testset "Center certificate: wrong lists" begin
    Z = split(center(anyonwiki(3,1,0,2,2,0,1)))[1]
    S = simples(Z)
    @test is_certified(certify(Z))

    # A missing simple object violates only the counting condition.
    c = certify(Z, S[2:end])
    @test !is_certified(c) && _identity_dims(c) && c.count[1] < c.count[2]

    # A repeated simple object violates Hom(Z_a, Z_b) = 0.
    c = certify(Z, [S; S[3]])
    @test !is_certified(c) && c.hom_dims[3, end] == 1 && c.count[1] > c.count[2]

    # A direct sum of non-isomorphic simple objects has a two-dimensional
    # endomorphism algebra, which is not a division algebra.
    c = certify(Z, [S[1:end-1]; S[end] ⊕ S[1]])
    @test !is_certified(c) && c.hom_dims[end, end] == 2 && !c.division[end]

    # A perturbed half-braiding violates the hexagon.
    X = S[2]
    γ = copy(half_braiding(X))
    k = findlast(g -> !iszero(matrix(g)), γ)
    γ[k] = 2 * γ[k]
    c = certify(Z, [S[1]; CenterObject(parent(X), object(X), γ); S[3:end]])
    @test !is_certified(c) && c.hexagon == [i != 2 for i ∈ eachindex(S)]
end
