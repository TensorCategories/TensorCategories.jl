# Workload for building a sysimage of TensorCategories.jl with PackageCompiler.
#
# PackageCompiler runs this file and compiles every method it calls into the
# sysimage. It therefore calls the principal operations once on small
# examples; the size of the examples does not matter. See the Developing page
# of the manual. Run it directly with
#
#     julia --project=<environment> sysimage/warmup.jl
#
# Many loops, for example in the computation of Drinfeld centers, run in
# several threads only if Julia has more than one thread. PackageCompiler runs
# this file with the number of threads given by the environment variable
# JULIA_NUM_THREADS. Set it to 2 or more when building the sysimage, so that the
# threaded code is compiled as well.

using TensorCategories, Oscar

Threads.nthreads() == 1 &&
    @warn "Julia runs with one thread; the threaded code is not compiled"

# Skeletal fusion categories over number fields: objects, morphisms, Hom
# spaces, associators, duals and decompositions.
K, s = quadratic_field(2)
C = ising_category(K, s)
u, chi, X = simples(C)
@assert X ⊗ X == u ⊕ chi
@assert compose(id(X), id(X)) == id(X)
Y, i, p = direct_sum(u, chi)
@assert i[1] ∘ p[1] + i[2] ∘ p[2] == id(Y)
@assert int_dim(Hom(Y ⊗ X, X ⊗ Y)) == 4
@assert associator(X, X, X) != id((X ⊗ X) ⊗ X)
@assert (id(X) ⊗ ev(X)) ∘ associator(X, dual(X), X) ∘ (coev(X) ⊗ id(X)) == id(X)
decompose(Y ⊗ X ⊗ X)
dim(X)
fpdim(X)
split_grothendieck_ring(C)

# Building a category from fusion rules and F-symbols, and checking it.
N = zeros(Int, 3, 3, 3)
N[1, 1, 1] = N[1, 2, 2] = N[2, 1, 2] = 1
N[1, 3, 3] = N[3, 1, 3] = N[2, 3, 3] = N[3, 2, 3] = 1
N[2, 2, 1] = N[3, 3, 1] = N[3, 3, 2] = 1
D = six_j_category(K, N, ["1", "chi", "X"])
set_one!(D, 1; check = true)
set_associator!(D, 2, 3, 2, 3, matrix(K, 1, 1, [-1]))
set_associator!(D, 3, 2, 3, 2, matrix(K, 1, 1, [-1]))
set_associator!(D, 3, 3, 3, 3, inv(s) * matrix(K, [1 1; 1 -1]))
@assert pentagon_axiom(D)
@assert is_pivotal(D; check = true) && is_spherical(D; check = true)

# Braided and modular data of a category from the AnyonWiki database.
F = fibonacci_category()
haagerup_H3()
t = F[2]
@assert int_dim(Hom(t ⊗ t, t)) == 1
A = anyonwiki(3, 1, 0, 1, 1, 1, 1)
@assert pentagon_axiom(A)
@assert hexagon_axiom(A)
@assert is_modular(A)
braiding(A[2], A[3])
twist(A[2])
F_symbols(A)
R_symbols(A)
smatrix(A)
tmatrix(A)

# Numerical categories over Acb fields.
An = numeric(A, 128)
@assert base_ring(An) isa AcbField
@assert pentagon_axiom(An)
@assert hexagon_axiom(An)
@assert is_unitary(An)
e = first(complex_embeddings(K))
numeric_F_symbols(C, e; precision = 128)

# Drinfeld centers of categories given by F-symbols, with all steps of a large
# computation such as the center of a Haagerup category: the simple objects by
# induction, a splitting field, the skeleton with its F- and R-symbols, the
# certificates, and saving and loading. The center of the Ising category over
# Q(√2) is not split, so `split` has to extend the scalars. The keyword
# `show_progress` compiles the progress meters as well.
Z = center(C)
S = simples(Z; show_progress = true)
@assert length(S) == 5
T = only([T for T in S if int_dim(End(T)) == 2])
@assert is_central(T)
half_braiding(T, X)
@assert is_certified(certify(Z; show_progress = true))
Zs, _ = split(Z; show_progress = true)
@assert length(simples(Zs)) == 9
@assert is_split_semisimple(Zs)
@assert is_certified(certify(Zs; show_progress = true))
Ds = skeletal_category(Zs; show_progress = true)
@assert pentagon_axiom(Ds)
@assert hexagon_axiom(Ds)
@assert is_certified(certify(Zs, Ds; show_progress = true))
@assert is_certified(certify(Ds; show_progress = true))
@assert is_modular(Ds)
multiplication_table(Ds)
F_symbols(Ds)
R_symbols(Ds)
P_symbols(Ds)
smatrix(Ds)
tmatrix(Ds)
mktempdir() do dir
    save_fusion_category(Ds, dir, "center")
    load_fusion_category(joinpath(dir, "center"))
end

# The same with the scalars extended by hand.
L, z = cyclotomic_field(16)
CL = extension_of_scalars(C, L; embedding = hom(K, L, z^2 + z^-2))
ZL = center(CL)
SL = simples(ZL)
@assert length(SL) == 9
@assert is_split_semisimple(ZL)
induction(CL[3]; parent_category = ZL)
E = six_j_category(ZL)
@assert pentagon_axiom(E)
@assert hexagon_axiom(E)
V = graded_vector_spaces(QQ, cyclic_group(2))
@assert length(simples(center(V))) == 4

# Concrete categories: graded vector spaces and group representations.
@assert length(simples(skeletonize(V))) == 2
G = cyclic_group(3)
R = representation_category(QQ, G)
M = matrix(QQ, [0 1; -1 -1])
W = Representation(R, gens(G), [M]; check = true)
@assert is_simple(W)
f = morphism(W, W, M; check = true)
@assert matrix(f ∘ f) == M^2
int_dim(W ⊗ W)
int_dim.(simples(representation_category(symmetric_group(3))))
R2 = representation_category(GF(2), G)
@assert !is_split_semisimple(R2)
splitting_field(R2)
int_dim.(indecomposables(representation_category(GF(5), cyclic_group(5))))

println("Finished")
