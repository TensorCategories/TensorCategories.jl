@testset "Certificates for skeletal data" begin
    F = fibonacci_category()
    c = certify(F)
    @test is_certified(c) && c.exact && c.spherical == true && c.braiding === nothing

    # A changed F-symbol violates the pentagon equation.
    old = F.ass[2,2,2,2]
    F.ass[2,2,2,2] = 2 * old
    @test !certify(F).pentagon
    F.ass[2,2,2,2] = old

    # Changing the sign of all P-symbols violates the pivotal equation at the unit.
    p = copy(F.pivotal)
    F.pivotal = -p
    @test certify(F).pivotal == false
    F.pivotal = p

    # A skeletal category is a skeleton of itself.
    @test is_certified(certify(F, F))

    # Rep(Z/3) over Q(ζ₃): braided, with non-self-dual simple objects.
    K, _ = cyclotomic_field(3)
    C = representation_category(K, cyclic_group(3))
    D = skeletonize(C)
    s = certify(C, D)
    @test is_certified(s) && s.R == true && s.pivotal == true
    @test is_certified(certify(D)) && certify(D).braiding == true

    # A changed F-symbol, a changed P-symbol: D is no longer the skeleton of C.
    n = rank(D)
    blk = first((a,b,c,d) for a in 1:n, b in 1:n, c in 1:n, d in 1:n if !isempty(D.ass[a,b,c,d]))
    old = D.ass[blk...]
    D.ass[blk...] = 2 * old
    @test certify(C, D).F == false
    D.ass[blk...] = old
    p = copy(D.pivotal)
    D.pivotal = -p
    @test certify(C, D).pivotal == false
    D.pivotal = p
    @test is_certified(certify(C, D))

    # Representatives that miss a simple object of C.
    w = get_attribute(D, :skeleton_witness)
    S = copy(w.objects)
    S[2] = S[1]
    @test certify(C, D; objects = S, projections = w.projections).complete == false

    o = findfirst(==(1), D.one)
    blk = first((a,b,c) for a in 1:n, b in 1:n, c in 1:n
                if o ∉ (a,b) && D.tensor_product[a,b,c] > 0)
    D.braiding[blk...] = 2 * D.braiding[blk...]
    @test certify(C, D).R == false
    @test certify(D).braiding == false

    # Rep(A₄) over Q(ζ₃): the multiplicity of 3 in 3 ⊗ 3 is 2.
    A = representation_category(K, alternating_group(4))
    E = skeletonize(A)
    @test maximum(E.tensor_product) == 2
    @test is_certified(certify(A, E)) && is_certified(certify(E))

    # Exchanging the two multiplicity paths on one side of a 2 × 2 F-block.
    m = rank(E)
    swapped(M) = M[[2; 1; 3:end], :]
    blk = first((a,b,c,d) for a in 1:m, b in 1:m, c in 1:m, d in 1:m
                if size(E.ass[a,b,c,d], 1) > 1 && swapped(E.ass[a,b,c,d]) != E.ass[a,b,c,d])
    old = E.ass[blk...]
    E.ass[blk...] = swapped(old)
    @test certify(A, E).F == false
    @test certify(E).pentagon == false
    E.ass[blk...] = old

    # Exchanging the two multiplicity paths on one side of a 2 × 2 R-block.
    rb = first((a,b,c) for a in 1:m, b in 1:m, c in 1:m
               if size(E.braiding[a,b,c], 1) > 1 && swapped(E.braiding[a,b,c]) != E.braiding[a,b,c])
    old = E.braiding[rb...]
    E.braiding[rb...] = swapped(old)
    @test certify(A, E).R == false
    @test certify(E).braiding == false
    E.braiding[rb...] = old
    @test is_certified(certify(A, E))

    # The progress meters do not change the results, also when a check fails.
    redirect_stderr(devnull) do
        @test is_certified(certify(A, E; show_progress = true))
        @test is_certified(certify(E; show_progress = true))
        E.braiding[rb...] = swapped(old)
        @test certify(A, E; show_progress = true).R == false
        @test certify(E; show_progress = true).braiding == false
        E.braiding[rb...] = old
    end
end
