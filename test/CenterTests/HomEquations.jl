#=----------------------------------------------------------
    Hom spaces in the center of a skeletal category are
    computed from the matrices of the half-braidings,
    without forming (id_s ⊗ f) ∘ γ_s - λ_s ∘ (f ⊗ id_s)
    for each basis element f. This must give the same
    linear system, hence the same basis, as the generic
    method. SU(3)_3 has a fusion multiplicity 2; over
    AcbField the balls must agree in midpoint and radius.
----------------------------------------------------------=#

function _same_center_hom_bases(Z)
    TC = TensorCategories
    S = simples(Z)
    m = multiplication_table(Z)
    ind = 1:rank(category(Z))
    same(H, G) = length(basis(H)) == length(basis(G)) &&
        all(isequal(a, b) for (f, g) ∈ zip(basis(H), basis(G))
                          for (A, B) ∈ zip(morphism(f).m, morphism(g).m)
                          for (a, b) ∈ zip(A, B))
    for i ∈ eachindex(S), j ∈ eachindex(S)
        same(TC._hom_by_linear_equations_skeletal(S[i], S[j], ind),
             TC._hom_by_linear_equations_generic(S[i], S[j], ind)) || return false
        ST = S[i] ⊗ S[j]
        for k ∈ eachindex(S)
            m[i,j,k] == 0 && continue
            same(TC._hom_by_linear_equations_skeletal(ST, S[k], ind),
                 TC._hom_by_linear_equations_generic(ST, S[k], ind)) || return false
        end
    end
    return true
end

@testset "Center Hom spaces of skeletal categories" begin
    for C ∈ (anyonwiki(3,1,0,1,1,1,1), anyonwiki(3,1,2,1,1,1,2),
             TensorCategories.su_3_3_subcategory())
        Z = split(center(C))[1]
        @test _same_center_hom_bases(Z)
    end
    @test _same_center_hom_bases(center(ising_category(AcbField(128))))

    # Coordinates in the basis of Hom(X,Y) of a skeletal category.
    I = ising_category()
    X = simples(I)[3] ⊕ simples(I)[1] ⊕ simples(I)[3]
    H = Hom(X, X ⊗ simples(I)[2])
    f = sum(i * h for (i, h) ∈ enumerate(basis(H)))
    v = express_in_basis(f, H)
    @test TensorCategories._morphism_from_coordinates(domain(f), codomain(f), v) == f
end

#=----------------------------------------------------------
    Without a spherical structure the multiplication table
    of the center is read off from the multiplicity spaces,
    i.e. from the linear equations for Hom(S_i ⊗ S_j, S_k).
    For a spherical center the Verlinde formula gives the
    table independently; both must agree. The simples are
    taken in reverse order, so that all triples are solved
    without using the cached table.
----------------------------------------------------------=#

@testset "Multiplication table from linear equations" begin
    TC = TensorCategories
    Z = split(center(anyonwiki(3,1,0,1,1,1,1)))[1]
    @test !TC._multiplication_table_by_linear_equations_applies(Z)
    m = multiplication_table(Z)
    S = simples(Z)
    σ = reverse(eachindex(S))
    homs = TC.multiplicity_spaces(Z, S[σ])
    dims = [haskey(homs, (i,j,k)) ? int_dim(homs[(i,j,k)]) : 0
            for i ∈ eachindex(S), j ∈ eachindex(S), k ∈ eachindex(S)]
    @test dims == m[σ, σ, σ]
end

#=----------------------------------------------------------
    In characteristic p > 0 the Verlinde formula gives the
    multiplicities only modulo p, so the multiplication
    table of the center is read off from the multiplicity
    spaces. The group G = C_7 ⋊ C_3 has odd order, so the
    center of Vec_G over GF(64) is fusion with the fusion
    rules of characteristic 0. It is split, since GF(64)
    contains the 21st roots of unity. It has multiplicities
    2 and 3. Its subcategory Rep(G) contains two simple
    objects X, X* of dimension 3, and χ_X² = χ_X + 2χ_X*.
----------------------------------------------------------=#

@testset "Multiplication table in positive characteristic" begin
    G = small_group(21,1)
    Z = center(skeletal_category(graded_vector_spaces(GF(2,6), G)))
    @test is_split_semisimple(Z) && is_spherical(Z)
    N = multiplication_table(Z)
    @test maximum(N) == 3
    S = simples(Z)
    # Every simple object of Vec_G has Frobenius-Perron dimension 1.
    d = [sum(object(s).components) for s ∈ S]
    @test all(sum(N[i,j,k]*d[k] for k ∈ eachindex(S)) == d[i]*d[j]
              for i ∈ eachindex(S), j ∈ eachindex(S))
    e = findfirst(==(one(G)), elements(G))
    x, y = [i for i ∈ eachindex(S) if d[i] == 3 && object(S[i]).components[e] == 3]
    @test (N[x,x,x], N[x,x,y]) == (N[y,y,y], N[y,y,x]) == (1,2)
end
