@testset "Conjugation matrices" begin
    # A nonsymmetric operator detects the direction and coordinate convention.
    a = matrix(QQ, [1 2; 0 1])
    E = [matrix(QQ, [1 0; 0 0]), matrix(QQ, [0 1; 0 0]),
         matrix(QQ, [0 0; 1 0]), matrix(QQ, [0 0; 0 1])]
    full = only(adjoint_matrices([a]; space=:End))
    for i in 1:4
        image = sum(full[i, j] * E[j] for j in 1:4)
        @test image == a * E[i] * inv(a)
    end
    T = [E[2], E[3], E[1] - E[4]]
    restricted = only(adjoint_matrices([a]; space=:sl))
    @test size(restricted) == (3, 3)
    for i in 1:3
        image = sum(restricted[i, j] * T[j] for j in 1:3)
        @test image == a * T[i] * inv(a)
        @test iszero(tr(image))
    end
    b = matrix(QQ, [2 0; 0 3])
    # Row-coordinate actions compose in reverse order for a Z a^-1.
    ab = only(adjoint_matrices([a * b]; space=:sl))
    @test ab == only(adjoint_matrices([b]; space=:sl)) * restricted
    @test size(only(adjoint_matrices([identity_matrix(QQ, 1)]; space=:sl))) == (0, 0)
    @test size(only(adjoint_matrices([identity_matrix(QQ, 0)]; space=:sl))) == (0, 0)
    @test size(only(adjoint_matrices([identity_matrix(QQ, 1)]))) == (1, 1)
    @test isempty(adjoint_matrices(MatElem[]))

    # In characteristic two, E_11-E_22 is the identity, still a valid basis.
    F = GF(2)
    u = matrix(F, [1 1; 0 1])
    U = only(adjoint_matrices([u]; space=:sl))
    @test U[3, 1] == 0 && U[3, 2] == 0 && U[3, 3] == 1
    @test base_ring(U) == F
    @test_throws DimensionMismatch adjoint_matrices([zero_matrix(QQ, 2, 3)])
    @test_throws ArgumentError adjoint_matrices(MatElem[a, identity_matrix(F, 2)])
    @test_throws ArgumentError adjoint_matrices([identity_matrix(ZZ, 2)])
    @test only(adjoint_matrices([a])) == full
    @test_throws ArgumentError adjoint_matrices([a]; space=:gl)
end

@testset "Matrix intertwiners and commutants" begin
    D = diagonal_matrix(QQ, [1, 2])
    S = matrix(QQ, [0 1; 1 0])
    E11 = matrix(QQ, [1 0; 0 0])
    E22 = matrix(QQ, [0 0; 0 1])
    I2 = identity_matrix(QQ, 2)
    M = intertwiner_equations([D], [D])
    @test size(M) == (4, 4)
    @test M == diagonal_matrix(QQ, [0, -1, 1, 0])
    @test length(commutant_basis([D])) == 2
    C = commutant_basis([D, S])
    @test length(C) == 1
    @test !iszero(C[1][1, 1]) && C[1] == C[1][1, 1] * I2
    @test isempty(intertwiner_basis([matrix(QQ, [1;;])], [matrix(QQ, [2;;])]))

    # Row-coordinate maps from diag(1,2) to the character 2 use its second line.
    B = matrix(QQ, [2;;])
    rectangular = intertwiner_basis([D], [B])
    @test length(rectangular) == 1
    H = only(rectangular)
    @test size(H) == (2, 1)
    @test H[1, 1] == 0 && !iszero(H[2, 1])
    @test D * H == H * B

    # A known diagonal commutant is reduced further by the swap operator.
    restricted = intertwiner_equations([D, S], [D, S]; basis=[E11, E22])
    @test size(restricted) == (8, 2)
    @test restricted * matrix(QQ, 2, 1, [1, 1]) == zero_matrix(QQ, 8, 1)
    staged = commutant_basis([S]; basis=commutant_basis([D]))
    @test length(staged) == 1 && staged[1] == staged[1][1, 1] * I2
    @test isempty(commutant_basis([D]; basis=MatElem[]))
    @test size(intertwiner_equations([D], [D]; basis=MatElem[])) == (4, 0)

    empty = MatElem[]
    @test size(intertwiner_equations(empty, empty; basis=[E11, E22])) == (0, 2)
    @test commutant_basis(empty; basis=[E11, E22]) == [E11, E22]
    @test isempty(intertwiner_basis([zero_matrix(QQ, 0, 0)], [D]))
    @test size(intertwiner_equations([zero_matrix(QQ, 0, 0)], [D])) == (0, 0)
    @test_throws ArgumentError intertwiner_equations(empty, empty)
    @test_throws ArgumentError intertwiner_basis(empty, empty; basis=empty)
    @test_throws DimensionMismatch intertwiner_equations([D], empty)
    @test_throws DimensionMismatch intertwiner_equations([D], [D]; basis=[B])
    @test_throws ArgumentError intertwiner_basis([D], [identity_matrix(GF(3), 2)])

    # The standard representation of the transposition and a diagonal matrix
    # has scalar commutant over finite fields as well (here 1 and 2 differ).
    F = GF(5)
    @test length(commutant_basis([matrix(F, [1 0; 0 2]), matrix(F, [0 1; 1 0])])) == 1
end

@testset "Matrix actions over ball fields" begin
    for bits in (64, 128)
        K = AcbField(bits)
        a = matrix(K, [1 2; 0 1])
        U = only(adjoint_matrices([a]; space=:sl))
        @test base_ring(U) === K
        E = [matrix(K, [0 1; 0 0]), matrix(K, [0 0; 1 0]),
             matrix(K, [1 0; 0 -1])]
        for i in 1:3
            @test overlaps(sum(U[i, j] * E[j] for j in 1:3), a * E[i] * inv(a))
        end
        D = matrix(K, [1 0; 0 2])
        S = matrix(K, [0 1; 1 0])
        C = commutant_basis([D, S])
        @test length(C) == 1
        @test base_ring(only(C)) === K
        @test overlaps(only(C), only(C)[1, 1] * identity_matrix(K, 2))
        @test all(overlaps(g * H - H * g, zero_matrix(K, 2, 2)) for g in (D, S) for H in C)
        H = only(intertwiner_basis([D], [matrix(K, [2;;])]))
        @test overlaps(H[1, 1], K(0)) && !overlaps(H[2, 1], K(0))
        @test overlaps(D * H - H * matrix(K, [2;;]), zero_matrix(K, 2, 1))
    end
end
