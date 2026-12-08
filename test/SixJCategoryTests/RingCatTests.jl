#=------------------------------------------------
    ising_category Category
------------------------------------------------=#

I = ising_category()
a,b,c = simples(I)

# In the order (1, ψ, σ), the Ising rules are ψ²=1, ψσ=σ, and
# σ²=1+ψ.  Expanding bilinearly gives the component vectors [2,1,2]
# for X and [6,5,8] for X⊗Y, so these are independent fusion-ring checks of
# the skeletal object arithmetic.
@testset "Ising: Objects" begin
    X = a^2 ⊕ b ⊕ c^2
    Y = a ⊕ c^2
    @test X == SixJObject(I, [2,1,2])
    @test X⊗Y == SixJObject(I, [6,5,8])
end

# A SixJCategory associator must satisfy the pentagon identity; see
# P. Etingof, S. Gelaki, D. Nikshych, and V. Ostrik, Tensor Categories,
# AMS (2015), Definition 2.2.8.  The first assertion is exhaustive on simples;
# the following two exercise additive objects and multiplicities, whose
# associators are assembled blockwise from the same data.
@testset "Associator" begin
    @test pentagon_axiom(I)
    @test pentagon_axiom(c,c,c^2,c)
    @test pentagon_axiom(c^2,a⊕b,c⊕b,c)
end

# The associator of additive objects is natural in all three arguments (EGNO,
# Definition 2.1.1). For morphisms with arbitrary entries this tests how the
# associators of the simple summands are placed in the matrices, here with
# the fusion multiplicity N_{8,8}^8 = 2 of SU(3)_3/Z_3.
@testset "Associator of additive objects" begin
    U = TensorCategories.su_3_3_subcategory()
    K = base_ring(U)
    u, e, t, tb = simples(U)
    test_morphism(X, Y, s) = morphism(X, Y,
        [matrix(K, X.components[k], Y.components[k],
                [K(mod(s + 3a + 5b + 7k, 5) - 2) for a ∈ 1:X.components[k] for b ∈ 1:Y.components[k]])
         for k ∈ 1:4])

    X, Y, Z = e^2 ⊕ t, e ⊕ tb, e ⊕ u
    X2, Y2, Z2 = e ⊕ t^2, e^2, e ⊕ tb
    f, g, h = test_morphism(X,X2,1), test_morphism(Y,Y2,2), test_morphism(Z,Z2,3)
    @test associator(X2,Y2,Z2) ∘ ((f⊗g)⊗h) == (f⊗(g⊗h)) ∘ associator(X,Y,Z)
    @test inv_associator(X2,Y2,Z2) ∘ (f⊗(g⊗h)) == ((f⊗g)⊗h) ∘ inv_associator(X,Y,Z)
    @test associator(X,Y,Z) ∘ inv_associator(X,Y,Z) == id(X⊗(Y⊗Z))
    @test pentagon_axiom(e^2, e ⊕ t, e, tb ⊕ e)
end

#=------------------------------------------------
    I2 
------------------------------------------------=#

B = I2(5)

# The I2 constructor supplies another exact associator fixture.  As above, the
# full simple-object check and one large additive-object check must both obey
# the pentagon identity; neither assertion tests a classification of I2 data.
@testset "I2" begin
    @test pentagon_axiom(B)
    @test pentagon_axiom(B[2]⊕B[3], B[3]⊕B[4]⊕B[7], B[2]⊕B[1]⊕B[2], B[6]^2)
end
