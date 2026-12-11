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

    o = findfirst(==(1), D.one)
    n = rank(D)
    blk = first((a,b,c) for a in 1:n, b in 1:n, c in 1:n
                if o ∉ (a,b) && D.tensor_product[a,b,c] > 0)
    D.braiding[blk...] = 2 * D.braiding[blk...]
    @test certify(C, D).R == false
    @test certify(D).braiding == false
end
