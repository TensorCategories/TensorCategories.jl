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
    @test X == SkeletalObject(I, [2,1,2])
    @test X⊗Y == SkeletalObject(I, [6,5,8])
end

# A SkeletalCategory associator must satisfy the pentagon identity; see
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

# Skeletonization expresses morphisms in bases of Hom spaces. The pivot
# columns of the linear system are found modulo a prime p; a nonzero minor
# modulo p is nonzero over K. Without a suitable reduction the pivots come
# from rref over K.
@testset "Pivot columns modulo a prime" begin
    K, z = cyclotomic_field(12)
    A = matrix(K, 3, 5, [1, z, z^2, 0, QQ(1,3),
                         z, 1, 0, z^3, 2,
                         0, 0, 1, 1, z^5])
    pivots = TensorCategories._modular_pivots(A)
    @test length(pivots) == 3 && !is_zero(det(A[:, pivots]))
    @test TensorCategories._modular_pivots(matrix(K, 2, 3, [1, z, z^2, 2, 2z, 2z^2])) === nothing
    p, = TensorCategories._residue_map(K)
    @test TensorCategories._modular_pivots(matrix(K, 1, 2, [QQ(1,p), 1])) === nothing

    # A defining polynomial that is neither monic nor integral.
    _, x = polynomial_ring(QQ, :x)
    L, a = number_field(QQ(2,5)*x^2 + QQ(1,3), :a)
    B = matrix(L, 2, 3, [a, 1, 0, a^2, QQ(1,7), a])
    pivots = TensorCategories._modular_pivots(B)
    @test length(pivots) == 2 && !is_zero(det(B[:, pivots]))

    # Inverse by Gauss-Jordan elimination; the first column needs a row swap.
    C = matrix(K, 3, 3, [0, 1, z, z^2, 2, 0, 1, QQ(1,5), z^3])
    @test TensorCategories._inverse(C) * C == identity_matrix(K, 3)
    @test TensorCategories._inverse(C, :fraction_free) == TensorCategories._inverse(C)
    @test_throws ArgumentError TensorCategories._inverse(matrix(K, 2, 2, [1, z, 2, 2z]))

    # A single row needs no elimination; a zero row is rejected.
    @test TensorCategories._pivot_columns(matrix(K, 1, 3, [0, z, 1])) == [2]
    @test_throws ArgumentError TensorCategories._pivot_columns(zero_matrix(K, 1, 3))
    @test_throws ArgumentError TensorCategories._pivot_columns(matrix(K, 2, 3, [1, z, z^2, 2, 2z, 2z^2]))

    # Coordinates of compositions f ∘ a in a basis of a Hom space of SU(3)_3,
    # where the fusion multiplicity N_88^8 = 2 gives a Hom space of dimension
    # > 1, computed from a and f without forming f ∘ a.
    U = TensorCategories.su_3_3_subcategory()
    u, e, t, tb = simples(U)
    H = Hom(e ⊗ e, e ⊕ u ⊕ e)
    b = basis(H)
    c = [base_ring(U)(k - 2) for k ∈ eachindex(b)]
    f = sum(c[k] * b[k] for k ∈ eachindex(b))
    coordinates = TensorCategories._composite_coordinates(b, base_ring(U))
    @test coordinates(id(e ⊗ e), f) == c
    E = basis(End(e ⊗ e))
    a = sum(base_ring(U)(k + 1) * E[k] for k ∈ eachindex(E))
    @test coordinates(a, f) == express_in_basis(f ∘ a, b)
end

# Loops over independent blocks run in several threads for categories given
# by F-symbols and for centers over them, and in one thread otherwise. Every
# element is processed once, and an exception from a block is rethrown as it
# is. With one thread (as in CI) the same calls take the serial path.
@testset "Threaded loops" begin
    TC = TensorCategories
    @test TC._allows_threads(a) && TC._allows_threads(simples(I))
    @test TC._allows_threads(simples(center(I))[1])
    V = graded_vector_spaces(QQ, symmetric_group(2))
    @test !TC._allows_threads(simples(V)[1])

    for threaded ∈ (true, false)
        hits = zeros(Int, 3, 4)
        TC._threaded_foreach(((i,j) for i ∈ 1:3, j ∈ 1:4); threaded) do (i,j)
            hits[i,j] += 1
        end
        @test all(==(1), hits)
        @test_throws ArgumentError TC._threaded_foreach(1:8; threaded) do i
            i == 5 && throw(ArgumentError("block $i"))
        end
        # A progress meter only counts the calls.
        hits = zeros(Int, 8)
        redirect_stderr(devnull) do
            TC._threaded_foreach(1:8; threaded, progress = "Test") do i
                hits[i] += 1
            end
        end
        @test all(==(1), hits)
    end

    # The keyword show_progress only adds output on standard error. The center
    # of this category is already split, so split(Z) returns Z and the F- and
    # R-symbols do not depend on choices made while splitting.
    C = anyonwiki(3,1,0,1,1,1,1)
    F = skeletal_category(split(center(C))[1])
    G = redirect_stderr(devnull) do
        Z = center(C)
        simples(Z; show_progress = true)
        skeletal_category(split(Z; show_progress = true)[1]; show_progress = true)
    end
    @test F.ass == G.ass && F.braiding == G.braiding
end

# By the universal property of the direct sum, the morphism ⊕ᵢ Xᵢ → Y with
# components fᵢ : Xᵢ → Y restricts to fₖ on the summand Xₖ, and dually the
# morphism Y → ⊕ᵢ Xᵢ with components gᵢ projects to gₖ. Here Y = σ ⊗ σ ≅ 1 ⊕ ψ,
# and the summands X = (1, ψ, 1) include a repeated one.
@testset "Horizontal and vertical direct sums" begin
    Y = c ⊗ c
    X = [a, b, a]
    f = [basis(Hom(a, Y))[1], basis(Hom(b, Y))[1], 2 * basis(Hom(a, Y))[1]]
    g = [basis(Hom(Y, a))[1], basis(Hom(Y, b))[1], 3 * basis(Hom(Y, a))[1]]
    _, incl, proj = direct_sum(X...)
    h = horizontal_direct_sum(f)
    v = vertical_direct_sum(g)
    @test all(h ∘ incl[k] == f[k] for k ∈ 1:3)
    @test all(proj[k] ∘ v == g[k] for k ∈ 1:3)
    @test horizontal_direct_sum(f[1], f[2]) ∘ direct_sum(a, b)[2][2] == f[2]
    @test direct_sum(Y, Y)[3][1] ∘ vertical_direct_sum(f[1], f[3]) == f[1]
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
