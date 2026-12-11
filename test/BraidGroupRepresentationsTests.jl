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

matrix_overlaps(A,B) = size(A) == size(B) &&
    all(overlaps(A[i,j],B[i,j]) for i in 1:nrows(A),j in 1:ncols(A))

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

    # Ardonne--Slingerland, arXiv:1004.5456v2, Appendix B, supplies this
    # rank-four braided example with N(8,8;8)=2. Its fusion rule gives
    # 8^3=2*1+7*8+2*10+2*10bar independently of the braid construction.
    @testset "Fusion multiplicities and row coordinates" begin
        C = TC.su_3_3_subcategory()
        X = C[2]
        K = base_ring(C)
        i = TC.root_of_unity(K,4)
        R = matrix(K,[i 0;0 -i])
        two = braid_group_representation(X,X,2;check=true)
        @test dim(two) == 2
        @test two[1] == R
        @test dim(braid_group_representation(X,X,3;check=true)) == 7

        # A nonsymmetric binary-basis change distinguishes row matrices
        # from their transposes; diagonal and Ising fixtures cannot do so.
        E = basis(Hom(X ⊗ X,X))
        P = matrix(K,[1 1;0 1])
        newE = [sum(P[a,b]*E[a] for a in 1:2) for b in 1:2]
        D = TC.gauge_transform(C,Dict((2,2,2) => newE))
        expected = inv(P)*R*P
        D.braiding[2,2,2] = expected
        @test expected != transpose(expected)
        Y = D[2]
        rho = braid_group_representation(Y,Y,2;check=true)
        @test rho[1] == expected
        B = basis(rho)
        beta = only(braid_generators(rho))
        for a in 1:2
            image = sum((expected[a,b]*B[b] for b in 1:2);
                        init=zero_morphism(Y,Y ⊗ Y))
            @test beta ∘ B[a] == image
        end
        three = braid_group_representation(Y,Y,3;check=true)
        @test dim(three) == 7
        @test three([1,2,1]) == three([2,1,2])

        # 8^4 = 7*1 + 20*8 + 7*10 + 7*10bar. This also exercises
        # the inverse associator with the nonsimple prefix 8 tensor 8.
        four = braid_group_representation(Y,Y,4;check=true)
        @test dim(four) == 20
        @test four([1,2,1]) == four([2,1,2])
        @test four([2,3,2]) == four([3,2,3])
        @test four([1,3]) == four([3,1])
        # The adjoint object of SU(3)_3 has twist -1. The balancing
        # identity makes the full twist on Hom(8,8^4) act by (-1)^(-3).
        @test four(repeat([1,2,3],4)) == -identity_matrix(K,20)
    end

    # These are compatibility checks for ball enclosures, not exact
    # certifications. The coefficient field determines the precision.
    @testset "Numerical Ising matrices" begin
        for p in (64,128)
            K = AcbField(p)
            C = ising_category(K)
            X = C[3]
            rho = braid_group_representation(X,X,3;check=true)
            @test base_ring(rho) === K
            @test precision(base_ring(rho)) == p
            @test dim(rho) == 2
            s = sqrt(K(2))
            i = TC.root_of_unity(K,4)
            alpha = sqrt(inv(s)*(1+i))
            D = matrix(K,[alpha 0;0 alpha*inv(i)])
            F = inv(s)*matrix(K,[1 1;1 -1])
            @test matrix_overlaps(rho[1],D)
            @test matrix_overlaps(rho[2],F*D*F)
            @test overlaps((rho[1][2,2]/rho[1][1,1])^2,K(-1))
            @test matrix_overlaps(rho([1,2,1]),rho([2,1,2]))
            @test matrix_overlaps(rho([1,-1]),identity_matrix(K,2))
            four = braid_group_representation(X,one(C),4;check=true)
            @test matrix_overlaps(four([1,3]),four([3,1]))
        end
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
        # On E12,E21,E11-E22, conjugation by diag(a,b) has these weights.
        @test adjoint[1] == matrix(K,[a/b 0 0;0 b/a 0;0 0 1])
        full_adjoint = adjoint_matrices(rho;traceless=false)
        @test full_adjoint[1] == matrix(K,
            [1 0 0 0;0 a/b 0 0;0 0 b/a 0;0 0 0 1])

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

    @testset "Nonsplit rational representations" begin
        C = representation_category(QQ,cyclic_group(3))
        A = matrix(QQ,[0 1;-1 -1])
        T = Representation(C,gens(base_group(C)),[A];check=true)
        # x^2+x+1 is irreducible over QQ, so T is simple with a
        # two-dimensional endomorphism field. Over Q(zeta_3), its two
        # characters show that T^2=2*1+T: the multiplicity of T is one,
        # whereas Hom(T,T^2) has dimension two over QQ.
        @test int_dim(End(T)) == 2
        one_strand = braid_group_representation(T,T,1;check=true)
        two_strands = braid_group_representation(T,T,2;check=true)
        @test dim(one_strand) == 2
        @test dim(two_strands) == 2
        @test two_strands[1] == identity_matrix(QQ,2)

        # The two invariant lines come from Sym^2(T) and wedge^2(T),
        # where flip has eigenvalues +1 and -1, respectively.
        invariant = braid_group_representation(T,one(C),2;check=true)
        @test dim(invariant) == 2
        @test tr(invariant[1]) == QQ(0)
        @test det(invariant[1]) == QQ(-1)
        @test invariant([1,1]) == identity_matrix(QQ,2)
    end

    @testset "Nonsemisimple representations in characteristic two" begin
        F = GF(2)
        C = representation_category(F,cyclic_group(2))
        J = Representation(C,gens(base_group(C)),
                           [matrix(F,[1 1;0 1])];check=true)
        @test !is_semisimple(C)
        # In row tensor coordinates, (J tensor J)-invariants have basis
        # e12+e21,e22. Flip fixes both, even though J is not semisimple.
        two = braid_group_representation(J,one(C),2;check=true)
        @test dim(two) == 2
        @test two[1] == identity_matrix(F,2)
        # J is the regular C2-module, so its tensor cube has four invariant
        # vectors. In a regular permutation basis these correspond to binary
        # strings modulo simultaneous complementation: one constant orbit
        # and three orbits distinguished by the exceptional position.
        three = braid_group_representation(J,one(C),3;check=true)
        @test dim(three) == 4
        @test three([1,2,1]) == three([2,1,2])
        for i in 1:2
            @test three([i,i]) == identity_matrix(F,4)
            @test rank(three[i]-identity_matrix(F,4)) == 1
        end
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
    # composite γ_{i₁}∘⋯∘γ_{iₖ}. Its matrix must be that of postcomposition
    # with this morphism. The symmetric braiding factors through S₄, where
    # σ₁σ₂ ≠ σ₂σ₁, so this distinguishes a word from its reverse.
    @testset "Words are braids" begin
        V = VectorSpaceObject(QQ,2)
        Y = TC.su_3_3_subcategory()[2]
        for (X,T,n) in ((V,one(parent(V)),4),(Y,Y,4))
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
    end

    # Bonderson, Non-Abelian anyons and interferometry (PhD thesis, 2007),
    # p. 82: in a unitary gauge, F^{τττ}_τ = [φ⁻¹ φ^{-1/2}; φ^{-1/2} -φ⁻¹],
    # R^{ττ}_1 = e^{-4πi/5} and R^{ττ}_τ = e^{3πi/5}. The package's F-symbols
    # are in another gauge and over Q(ζ₂₀). Traces of braid words do not depend
    # on the gauge, so we compare them under an embedding that maps F_{11} to
    # φ⁻¹ and the R-symbols to Bonderson's.
    @testset "Fibonacci matrices" begin
        K,z = cyclotomic_field(20)
        C = fibonacci_category(K,1)
        B = Array{MatElem,3}(undef,2,2,2)
        for i in 1:2,j in 1:2,k in 1:2
            B[i,j,k] = identity_matrix(K,multiplication_table(C)[i,j,k])
        end
        B[2,2,1] = matrix(K,1,1,[z^16])
        B[2,2,2] = matrix(K,1,1,[z^18])
        set_braiding!(C,B)
        @test hexagon_axiom(simples(C))
        X = C[2]
        rho = braid_group_representation(X,X,3;check=true)
        @test dim(rho) == 2
        L = AcbField(128)
        φ = (1+sqrt(L(5)))/2
        F = matrix(L,[inv(φ) inv(sqrt(φ)); inv(sqrt(φ)) -inv(φ)])
        R = diagonal_matrix(L,[exp(-4*L(pi)*onei(L)/5),exp(3*L(pi)*onei(L)/5)])
        # Bonderson's matrices act on columns; σ₂ acts by F R F⁻¹ = F R F.
        model = [R,F*R*F]
        lit(word) = prod((i > 0 ? model[i] : inv(model[-i])) for i in word)
        # The entry F_{11} of the package's F^{τττ}_τ, see fibonacci_category.
        _,x = K["x"]
        F11 = -roots(x^2-x-1)[1]
        embeddings = [σ for σ in complex_embeddings(K)
                      if overlaps(L(σ(F11,128)),inv(φ)) &&
                         overlaps(L(σ(z^16,128)),R[1,1]) &&
                         overlaps(L(σ(z^18,128)),R[2,2])]
        @test !isempty(embeddings)
        σ = first(embeddings)
        for word in ([1,-2],[1,2],[1,1,-2],[1,-2,1,-2,-2],[2,2,2,1])
            @test overlaps(L(σ(tr(rho(word)),128)),tr(lit(word)))
        end
        @test rho(fill(1,10)) == identity_matrix(K,2)
    end

    # Balancing (EGNO, Definition 8.10.1): θ_{X⊗Y} = (θ_X⊗θ_Y)∘c_{Y,X}∘c_{X,Y}.
    # Hence the full twist (σ₁⋯σ_{n-1})ⁿ acts on Hom(T,X^{⊗n}) by θ_T θ_X^{-n}.
    @testset "Full twist" begin
        C = TC.su_3_3_subcategory()
        X = C[2]
        θ = twists(C)
        for n in 2:4
            for (t,rho) in enumerate(braid_group_representation(X,simples(C),n))
                d = dim(rho)
                @test rho(repeat(collect(1:n-1),n)) ==
                      θ[t]*inv(θ[2])^n*identity_matrix(base_ring(C),d)
            end
        end
    end

    @testset "Branching" begin
        C = TC.su_3_3_subcategory()
        X = C[2]
        S = simples(C)
        lower = braid_group_representation(X,S,3)
        upper = braid_group_representation(X,S,4)
        for (t,rho) in enumerate(upper)
            br = branching(rho,lower)
            tau = br.representation
            @test dim(tau) == dim(rho)
            @test length(basis(tau)) == dim(rho)
            @test hom_space(tau) === hom_space(rho)
            # dim Hom(T,P₄) = Σ_S dim Hom(S,P₃) N_{S,X}^T.
            N = multiplication_table(C)
            @test sum(length(b.range) for b in br.blocks; init=0) ==
                  sum(dim(lower[s])*N[s,2,t] for s in eachindex(S))
            # The blocks are consecutive and cover all rows.
            @test vcat(Int[],[collect(b.range) for b in br.blocks]...) == 1:dim(rho)
            for k in 1:2, b in br.blocks, c in br.blocks
                block = matrices(tau)[k][b.range,c.range]
                if b == c
                    @test block == matrices(lower[b.source])[k]
                else
                    @test iszero(block)
                end
            end
            A = matrices(tau)
            @test A[1]*A[2]*A[1] == A[2]*A[1]*A[2]
            @test A[2]*A[3]*A[2] == A[3]*A[2]*A[3]
            @test A[1]*A[3] == A[3]*A[1]
            # The representation is the same, written in another basis.
            H = hom_space(rho)
            for (j,f) in enumerate(basis(tau))
                image = braid_generators(rho)[3] ∘ f
                @test sum(A[3][j,l]*basis(tau)[l] for l in 1:dim(tau)) == image
            end
            @test tr(tau([1,-3,2])) == tr(rho([1,-3,2]))
        end
        @test_throws ArgumentError branching(upper[2],lower[1:3])
        @test_throws ArgumentError branching(upper[2],upper)

        # Branching a branched representation uses its own basis.
        br = branching(upper[2],lower)
        again = branching(br.representation,lower)
        @test matrices(again.representation) == matrices(br.representation)

        # Over complex balls the basis test is a numerical rank decision.
        L = AcbField(128)
        I = ising_category(L)
        Z = I[3]
        br = branching(braid_group_representation(Z,one(I),4),
                       braid_group_representation(Z,simples(I),3))
        @test [b.source for b in br.blocks] == [3]
        @test matrix_overlaps(matrices(br.representation)[1],
                              matrices(braid_group_representation(Z,Z,3))[1])
    end

    @testset "Progress display" begin
        C = TC.su_3_3_subcategory()
        X = C[2]
        quiet = braid_group_representation(X,simples(C),4)
        shown = redirect_stderr(devnull) do
            braid_group_representation(X,simples(C),4;show_progress=true)
        end
        @test matrices.(shown) == matrices.(quiet)
        single = redirect_stderr(devnull) do
            braid_group_representation(X,X,4;show_progress=true)
        end
        @test matrices(single) == matrices(quiet[2])
    end
end

end # module
