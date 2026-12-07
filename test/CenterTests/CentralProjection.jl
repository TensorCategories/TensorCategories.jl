#=----------------------------------------------------------
    The projection Hom(F(X),F(Y)) → Hom(X,Y) onto the
    morphisms of the center has to be weighted with the right
    dimensions dim(X_i^*). The left dimensions dim(X_i) only
    work for spherical categories.

    Counterexample for the left dimensions: Vec_{ℤ/3} with the
    pivotal structure with dimensions 1, ζ, ζ² (ζ a primitive
    third root of unity). Then ∑ dim(X_i)² = 1 + ζ² + ζ⁴ = 0,
    while dim(C) = 3, so the left-weighted projection maps the
    identity of a central object to 0.
----------------------------------------------------------=#

@testset "Central projection for non-spherical pivotal categories" begin
    C = anyonwiki(3,1,2,1,1,1,2)
    SC = simples(C)

    @test !is_spherical(C)
    @test left_dim.(SC) != right_dim.(SC)
    @test right_dim.(SC) == [left_dim(dual(s)) for s ∈ SC]
    # With the left dimensions as weights the identity would be sent to 0.
    @test sum(left_dim(s)^2 for s ∈ SC) == 0
    @test dim(C) == 3

    Z = center(C)
    S = simples(Z)

    # The projection fixes the identity of every simple central object.
    for Y ∈ S
        E = TensorCategories.central_projection(Y, Y, [id(object(Y))])[1]
        @test morphism(E) == id(object(Y))
    end

    # It is idempotent on Hom(F(X), F(Y)).
    X, Y = S[2] ⊗ S[9], S[2] ⊗ S[9]
    B = basis(Hom(object(X), object(Y)))
    P = TensorCategories.central_projection(X, Y, B)
    PP = TensorCategories.central_projection(X, Y, morphism.(P))
    @test morphism.(PP) == morphism.(P)

    # is_isomorphic returns an isomorphism of center objects.
    D, _, _ = direct_sum(vcat([[s for _ ∈ 1:d] for (s,d) ∈ decompose(X, S)]...)...)
    b, f = is_isomorphic(X, D)
    @test b
    @test is_invertible(morphism(f))
end
