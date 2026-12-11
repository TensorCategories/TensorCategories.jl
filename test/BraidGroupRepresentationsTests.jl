module BraidGroupRepresentationsTests

using Test, TensorCategories, Oscar
const TC = TensorCategories

# The symmetric braiding of ordinary vector spaces permutes tensor factors.
# This gives an oracle independent of the associator and F/R implementations.
function adjacent_bit_swap(i)
    M = zero_matrix(QQ,16,16)
    for k in 0:15
        bits = [(k >> (4-j)) & 1 for j in 1:4]
        bits[i],bits[i+1] = bits[i+1],bits[i]
        l = 1 + sum(bits[j]*2^(4-j) for j in 1:4)
        M[k+1,l] = 1
    end
    M
end

# The matrix of a word must be that of postcomposition with the composite
# γ_{i₁}∘⋯∘γ_{iₖ} of the generators.
function check_words(X,T,n)
    rho = braid_group_representation(X,T,n)
    gamma = braid_generators(rho)
    H = hom_space(rho)
    for word in ([1,2],[2,1],[1,-2],[1,2,3],[3,-1,2,2],[-3,-2,1,3])
        u = id(codomain(H))
        for i in word
            u = u ∘ (i > 0 ? gamma[i] : inv(gamma[-i]))
        end
        @test rho(word) == matrix(TC._hom_linear_map(H,H,h -> u ∘ h))
    end
    A = matrices(rho)
    @test rho([1,-2]) == inv(A[2])*A[1]
    @test rho([1,2]) * rho([3]) == rho([3,1,2])
end

# The lean part, run on every push. The thorough tests are in
# BraidGroupRepresentationsFullTests.jl, which only the full suite runs.
@testset "Braid group representations" begin
    @testset "Tensor-factor permutations" begin
        X = VectorSpaceObject(QQ,2)
        T = one(parent(X))
        rho = braid_group_representation(X,T,4;check=true)
        expected = [adjacent_bit_swap(i) for i in 1:3]
        @test rho isa BraidGroupRepresentation
        @test number_of_strands(rho) == 4
        @test base_ring(rho) === QQ
        @test dim(rho) == 16
        @test length(basis(rho)) == 16
        @test basis(rho) == basis(hom_space(rho))
        @test domain(hom_space(rho)) == T
        @test codomain(hom_space(rho)) == ((X ⊗ X) ⊗ X) ⊗ X
        @test matrices(rho) == expected
        @test [rho[i] for i in 1:3] == expected
        @test matrix.(braid_generators(rho)) == expected
        @test matrix.(braid_generators(X,4)) == expected
        @test rho([1,2,1]) == rho([2,1,2])
        @test rho([2,3,2]) == rho([3,2,3])
        @test rho([1,3]) == rho([3,1])
        # The word [1,2,3] is the braid σ₁σ₂σ₃; its row matrix is A₃A₂A₁.
        @test rho([1,2,3]) == expected[3]*expected[2]*expected[1]
        @test rho([1,2]) != rho([2,1])
        @test rho([1,-2,3,-3,2,-1]) == identity_matrix(QQ,16)
        @test rho(Int[]) == identity_matrix(QQ,16)
    end

    # Rowell--Stong--Wang, arXiv:0712.1377v4, Section 5.3.4: the
    # Ising F(sigma,sigma,sigma;sigma) matrix is the normalized Hadamard
    # matrix. The constructor permits conjugate braidings; the ratio of the
    # two sigma-sigma eigenvalues is a primitive fourth root in either case.
    @testset "Exact Ising matrices" begin
        K,_ = cyclotomic_field(16)
        C = ising_category(K)
        X = C[3]
        rho = braid_group_representation(X,X,3;check=true)
        i = TC.root_of_unity(K,4)
        s = sqrt(K(2))
        alpha = sqrt(inv(s)*(1+i))
        D = matrix(K,[alpha 0;0 alpha*inv(i)])
        F = inv(s)*matrix(K,[1 1;1 -1])
        @test dim(rho) == 2
        @test rho[1] == D
        @test rho[2] == F*D*F
        @test (rho[1][2,2]/rho[1][1,1])^2 == -one(K)
        @test rho([1,2,1]) == rho([2,1,2])
        @test rho([1,-1]) == identity_matrix(K,2)

        four = braid_group_representation(X,one(C),4;check=true)
        @test dim(four) == 2
        @test four[1] == D
        @test four[2] == F*D*F
        @test four[3] == D
        @test four([1,3]) == four([3,1])

        # T need not be simple: postcomposition acts on the complete Hom.
        both = braid_group_representation(X,C[1] ⊕ C[2],2;check=true)
        @test dim(both) == 2
        @test both[1] == D
    end

    @testset "Shared tensor actions for several targets" begin
        K,_ = cyclotomic_field(16)
        C = ising_category(K)
        X = C[3]
        targets = simples(C)
        representations = braid_group_representation(X,targets,3;check=true)
        @test length(representations) == 3
        # sigma^3=2*sigma: only the sigma multiplicity space is nonzero.
        @test dim.(representations) == [0,0,2]
        @test domain.(hom_space.(representations)) == targets
        shared_generators = braid_generators(first(representations))
        @test all(braid_generators(rho) === shared_generators
                  for rho in representations)
        for (T,rho) in zip(targets,representations)
            individual = braid_group_representation(X,T,3;check=true)
            @test matrices(rho) == matrices(individual)
        end
        @test isempty(braid_group_representation(X,Object[],3))
        other = ising_category(K)
        @test_throws ArgumentError braid_group_representation(
            X,Object[C[1],other[3]],3)
    end

    @testset "Matrix-action wrappers retain representation dimensions" begin
        K,_ = cyclotomic_field(16)
        C = ising_category(K)
        X = C[3]
        rho = braid_group_representation(X,X,3;check=true)
        # The exact two-dimensional Ising action is irreducible: the first
        # generator has distinct eigenvalues, and the second mixes its two
        # eigenspaces. Its ordinary commutant therefore consists of scalars.
        commutant = commutant_basis(rho)
        @test length(commutant) == 1
        @test only(commutant) == only(commutant)[1,1]*identity_matrix(K,2)
        a,b = rho[1][1,1],rho[1][2,2]
        adjoint = adjoint_matrices(rho)
        @test length(adjoint) == 2
        @test all(size(M) == (3,3) for M in adjoint)
        # σ₁ acts on End(V) by Z ↦ A₁⁻¹ZA₁ in row coordinates. On
        # E12,E21,E11-E22 this conjugation by diag(a,b)⁻¹ has these weights.
        @test adjoint[1] == matrix(K,[b/a 0 0;0 a/b 0;0 0 1])
        full_adjoint = adjoint_matrices(rho;traceless=false)
        @test full_adjoint[1] == matrix(K,
            [1 0 0 0;0 b/a 0 0;0 0 a/b 0;0 0 0 1])
        # The matrices form the conjugation representation: for every braid β,
        # the row-major coordinates of Z, times the matrix of β, are those of
        # ρ(β)⁻¹ Z ρ(β), and the matrix of β is formed like ρ(word).
        Z = matrix(K,[1 2;3 5])
        coordinates(M) = matrix(K,1,4,[M[1,1],M[1,2],M[2,1],M[2,2]])
        for word in ([1],[2],[1,-2],[2,1,1],[-1,2,-2,1])
            M = identity_matrix(K,4)
            for i in word
                M = (i > 0 ? full_adjoint[i] : inv(full_adjoint[-i])) * M
            end
            @test coordinates(Z)*M == coordinates(inv(rho(word))*Z*rho(word))
        end

        zero_space = braid_group_representation(X,one(C),3;check=true)
        @test isempty(intertwiner_basis(rho,zero_space))
        @test isempty(intertwiner_basis(zero_space,rho))
        @test isempty(commutant_basis(zero_space))
        @test size(intertwiner_equations(rho,zero_space)) == (0,0)
        @test size(intertwiner_equations(zero_space,rho)) == (0,0)
        four = braid_group_representation(X,one(C),4;check=true)
        @test_throws ArgumentError intertwiner_equations(rho,four)
        @test_throws ArgumentError intertwiner_basis(rho,four)

        # B1 has no generators, so every endomorphism of this two-dimensional
        # Hom space commutes with the action. The field and dimensions must
        # still be available even though the matrix family is empty.
        V = VectorSpaceObject(QQ,2)
        trivial = braid_group_representation(V,one(parent(V)),1;check=true)
        @test dim(trivial) == 2
        @test isempty(adjoint_matrices(trivial))
        @test size(intertwiner_equations(trivial,trivial)) == (0,4)
        @test base_ring(intertwiner_equations(trivial,trivial)) === QQ
        units = [matrix(QQ,[Int(a == i && b == j) for a in 1:2,b in 1:2])
                 for i in 1:2 for j in 1:2]
        @test commutant_basis(trivial) == units
        @test intertwiner_basis(trivial,trivial) == units
        zero_trivial = braid_group_representation(V,zero(parent(V)),1)
        @test dim(zero_trivial) == 0
        @test isempty(commutant_basis(zero_trivial))
        @test isempty(intertwiner_basis(trivial,zero_trivial))
        @test isempty(intertwiner_basis(zero_trivial,trivial))
        @test size(intertwiner_equations(trivial,zero_trivial)) == (0,0)
        zero_strands = braid_group_representation(V,one(parent(V)),0)
        @test size(intertwiner_equations(zero_strands,zero_strands)) == (0,1)
        @test commutant_basis(zero_strands) == [identity_matrix(QQ,1)]
    end

    @testset "Trivial groups, zero spaces and invalid inputs" begin
        K,_ = cyclotomic_field(16)
        C = ising_category(K)
        X = C[3]
        for (n,T,d) in ((0,one(C),1),(0,X,0),(1,X,1),(1,one(C),0))
            rho = braid_group_representation(X,T,n;check=true)
            @test number_of_strands(rho) == n
            @test dim(rho) == d
            @test isempty(matrices(rho))
            @test isempty(braid_generators(rho))
            @test rho(Int[]) == identity_matrix(K,d)
            @test_throws ArgumentError rho([1])
        end
        empty = braid_group_representation(X,one(C),3;check=true)
        @test dim(empty) == 0
        @test length(matrices(empty)) == 2
        @test all(size(M) == (0,0) for M in matrices(empty))
        @test empty([1,-2,1]) == identity_matrix(K,0)
        @test isempty(braid_generators(X,0))
        @test isempty(braid_generators(X,1))

        rho = braid_group_representation(X,X,3)
        for word in ([0],[3],[-3],[typemin(Int)])
            @test_throws ArgumentError rho(word)
        end
        @test_throws ArgumentError rho[0]
        @test_throws ArgumentError rho[3]
        @test_throws ArgumentError braid_group_representation(X,X,-1)
        @test_throws ArgumentError braid_generators(X,-1)
        @test_throws MethodError braid_group_representation(X,X,3.0)
        @test_throws MethodError braid_generators(X,3.0)
        other = ising_category(K)
        @test_throws ArgumentError braid_group_representation(X,other[3],3)
        U = fibonacci_category()
        @test !is_braided(U)
        @test_throws ArgumentError braid_group_representation(U[2],U[2],3)
        @test_throws ArgumentError braid_generators(U[2],3)

        # Keeping Ising's Hadamard associator but replacing the two crossing
        # eigenvalues by 1 and 2 violates the Artin relation on its 2D space.
        invalid = ising_category(K)
        invalid.braiding[3,3,1][1,1] = K(1)
        invalid.braiding[3,3,2][1,1] = K(2)
        Y = invalid[3]
        unchecked = braid_group_representation(Y,Y,3;check=false)
        A,B = matrices(unchecked)
        @test A*B*A != B*A*B
        @test_throws ArgumentError braid_group_representation(Y,Y,3;check=true)
    end

    # A word denotes the braid σ_{i₁}⋯σ_{iₖ}, which acts on X^{⊗n} by the
    # composite γ_{i₁}∘⋯∘γ_{iₖ}. The symmetric braiding factors through S₄,
    # where σ₁σ₂ ≠ σ₂σ₁, so this distinguishes a word from its reverse.
    @testset "Words are braids" begin
        V = VectorSpaceObject(QQ,2)
        check_words(V,one(parent(V)),4)
    end
end

end # module
