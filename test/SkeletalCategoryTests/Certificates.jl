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
end
