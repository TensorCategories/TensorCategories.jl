# This file contains the code listings from the paper
# "Braiding universality in the Haagerup center" by Ulrich Thiel.
#
# Run with: julia paper_code_listings.jl
# The transcript of a run is in paper_code_listings.txt.

# Section 3: Application to the Haagerup center
using TensorCategories, Oscar
H = anyonwiki(6,1,2,8,1,0,1)
degree(base_ring(H))
C = haagerup_H3_center();
K = base_ring(C);
degree(K)

# Section 3.1: Matrices of the braid group representations
T = simples(C); X = T[9];
N = multiplication_table(C)[:,9,:]
ρ3 = braid_group_representation(X, T, 3);
println(dim.(ρ3))
A, B = matrices(ρ3[9]);
is_diagonal(A), is_diagonal(B), A*B*A == B*A*B

# Section 3.2: Reduction modulo a prime
F = GF(1000039); r = F(12152);
f = defining_polynomial(K);
iszero(evaluate(f, r))
red = hom(K, F, r);
reduce_matrices(ρ) = [map_entries(red, M) for M in matrices(ρ)];
G3 = reduce_matrices.(ρ3);

# Section 3.3: The conditions of the theorem

# Condition (1')
W(j) = ρ3[j]([1,-2]);
p9 = minpoly(tr(W(9)))
p9(QQ(17)) * p9(QQ(18)) < 0
p7 = minpoly(tr(W(7)^2))
p7(QQ(-10)) * p7(QQ(-9)) < 0
Ad(j; space) =
    [map_entries(red, M) for M in adjoint_matrices(ρ3[j]; space)];
multiplicity(j, i) =
    length(intertwiner_basis(Ad(j; space=:sl), Ad(i; space=:End)));
println([multiplicity(7, i) for i in 1:12])
println([multiplicity(9, i) for i in 1:12])

# Condition (2')
ρ4 = braid_group_representation(X, T, 4);
β = [branching(ρ, ρ3) for ρ in ρ4];
G4 = [reduce_matrices(b.representation) for b in β];
# for each summand V_X(T_i,3) of V_X(T_j,4) with i in {7, 9}:
# i and the rank of the diagonal block of σ₃ for this summand
ranks(j) = [(B.source, rank(G4[j][3][B.range, B.range]))
            for B in β[j].blocks if B.source in (7, 9)];
for j in 1:12; println(j, ": ", ranks(j)); end

# Condition (3')
println(dim.(ρ4))
println([length(commutant_basis(G)) for G in G4])
length(intertwiner_basis(G4[3], G4[4]))
