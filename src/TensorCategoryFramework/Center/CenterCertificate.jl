#=----------------------------------------------------------
    A certificate for the simple objects of a center.

    The conditions are those of the Lean theorem
    TensorCategory.Induction.certificate_of_families in
    https://github.com/ulthiel/lean-formalizations
    (Ulthiel/TensorCategory/CenterCertificate.lean). Each field of
    CenterCertificate records one hypothesis of that theorem.
----------------------------------------------------------=#

"""
    CenterCertificate

The result of [`certify`](@ref). Each field records one hypothesis of the
Lean theorem `TensorCategory.Induction.certificate_of_families`; the name of
the hypothesis is given in brackets.

- `exact`: `false` if the base field is a ball field (`ArbField`, `AcbField`)
  or `ComplexField`. Then equations were tested only to the working precision.
- `input_split`: every simple object of ``\\mathcal C`` has one-dimensional
  endomorphism space, i.e. ``\\mathcal C`` is split (`IsFusion`).
- `unit_index`: the index ``i_0`` of the simple object isomorphic to
  ``\\mathbf 1``, or `nothing` (`e : X i₀ ≅ 𝟙_ C`).
- `dim`, `dim_nonzero`: ``\\dim(\\mathcal C)=\\sum_i\\dim(X_i)\\dim(X_i^*)``
  and whether it is nonzero (`hD`).
- `input_coherent`: the result of `pentagon_axiom(C)` and
  `is_pivotal(C; check = true)` if `check_input = true` was passed, otherwise
  `nothing`.
- `hexagon`: for each candidate ``Z_a``, whether its half-braiding satisfies the
  hexagon on bases of the spaces ``\\mathrm{Hom}(X_l, X_i\\otimes X_j)``
  (`hhex`).
- `unit`: for each candidate, whether its half-braiding at ``X_{i_0}`` is given
  by the unit constraints (`hunit`).
- `hom_dims`: the matrix of the dimensions of the spaces of morphisms
  ``Z_a\\to Z_b`` commuting with the half-braidings at the simple objects. The
  diagonal entry ``d_a=\\dim E_a`` must be nonzero (`hEnd`), the other entries
  must be zero (`hHom`).
- `division`: for each candidate, whether the algebra ``E_a`` of these
  endomorphisms is a division algebra (`hDiv`).
- `count`: the two sides of
  ``\\sum_a\\sum_i[Z_a:X_i]^2/d_a=\\sum_i[F(I(X_i)):X_i]`` (`hcount`).

Use [`is_certified`](@ref) for the conclusion and `is_split(c)` to read off
whether the center is split.
"""
struct CenterCertificate
    exact::Bool
    input_split::Bool
    unit_index::Union{Int,Nothing}
    dim::Any
    dim_nonzero::Bool
    input_coherent::Union{Bool,Nothing}
    hexagon::Vector{Bool}
    unit::Vector{Bool}
    hom_dims::Matrix{Int}
    division::Vector{Bool}
    count::Tuple{Rational{Int},Int}
end

"""
    is_certified(c::CenterCertificate)

Return `true` if all hypotheses recorded in `c` hold. Then the candidates
passed to [`certify`](@ref) are simple, pairwise non-isomorphic, and every
simple object of the center is isomorphic to one of them. If `c.exact` is
`false`, the equations were tested only to the working precision.
"""
function is_certified(c::CenterCertificate)
    m = length(c.hexagon)
    c.input_split && c.unit_index !== nothing && c.dim_nonzero &&
        c.input_coherent !== false && all(c.hexagon) && all(c.unit) &&
        all(c.hom_dims[a,a] > 0 for a ∈ 1:m) &&
        all(c.hom_dims[a,b] == 0 for a ∈ 1:m, b ∈ 1:m if a != b) &&
        all(c.division) && c.count[1] == c.count[2]
end

"""
    is_split(c::CenterCertificate)

Return `true` if `c` is certified and every candidate has one-dimensional
endomorphism algebra. Since the candidates represent all simple objects, this
holds if and only if the center is split over its base field.
"""
Oscar.is_split(c::CenterCertificate) =
    is_certified(c) && all(c.hom_dims[a,a] == 1 for a ∈ axes(c.hom_dims, 1))

function Base.show(io::IO, ::MIME"text/plain", c::CenterCertificate)
    mark(b) = b ? "✓" : "✗"
    m = length(c.hexagon)
    d = [c.hom_dims[a,a] for a ∈ 1:m]
    status = !is_certified(c) ? "not certified" :
        Oscar.is_split(c) ? "certified, split" :
        "certified, not split (dim End = $(join(sort(unique(d)), ", ")))"
    println(io, "Center certificate for $m candidates: ", status,
            c.exact ? "" : " (to working precision)")
    println(io, "  input split fusion ", mark(c.input_split),
            ", unit object ", mark(c.unit_index !== nothing),
            ", dim(C) ≠ 0 ", mark(c.dim_nonzero),
            c.input_coherent === nothing ? "" :
                ", pentagon and pivotal " * mark(c.input_coherent))
    bad_hex = findall(!, c.hexagon)
    bad_unit = findall(!, c.unit)
    println(io, "  hexagon ", mark(isempty(bad_hex)),
            isempty(bad_hex) ? "" : " fails for $(bad_hex)",
            ", unit ", mark(isempty(bad_unit)),
            isempty(bad_unit) ? "" : " fails for $(bad_unit)")
    bad_end = [a for a ∈ 1:m if d[a] == 0 || !c.division[a]]
    bad_hom = [(a,b) for a ∈ 1:m, b ∈ 1:m if a != b && c.hom_dims[a,b] != 0]
    println(io, "  End division algebra ", mark(isempty(bad_end)),
            isempty(bad_end) ? "" : " fails for $(bad_end)",
            ", Hom = 0 ", mark(isempty(bad_hom)),
            isempty(bad_hom) ? "" : " fails for $(bad_hom)")
    lhs = denominator(c.count[1]) == 1 ? numerator(c.count[1]) : c.count[1]
    print(io, "  count ", mark(c.count[1] == c.count[2]), " ",
          lhs, c.count[1] == c.count[2] ? " = " : " ≠ ", c.count[2])
end

Base.show(io::IO, c::CenterCertificate) =
    print(io, "CenterCertificate(", is_certified(c) ? "certified" : "not certified", ")")

_is_numeric_field(K) = K isa Union{ArbField, AcbField, ComplexField}

_certificate_equal(f::Morphism, g::Morphism, exact::Bool) =
    exact ? f == g : overlaps(matrix(f), matrix(g))

# Objects are compared by ==, except that over a ball field the half-braidings
# of center objects are compared by overlapping balls: a half-braiding that is
# recomputed, as the one of 1 ⊗ X, has other radii than the original one.
_certificate_equal(X::Object, Y::Object, exact::Bool) = X == Y
_certificate_equal(X::CenterObject, Y::CenterObject, exact::Bool) =
    exact ? X == Y : object(X) == object(Y) &&
        all(_certificate_equal(f, g, false) for (f, g) ∈ zip(half_braiding(X), half_braiding(Y)))

# Whether the algebra spanned by the endomorphisms `E` of the center object `X`
# is a division algebra. A one-dimensional algebra is the base field. Otherwise
# the algebra must be simple; a simple commutative algebra is a field, and a
# simple algebra with center Z of dimension d over Z is a division algebra if
# and only if its Schur index over Z is √d. Over a finite field every division
# algebra is commutative (Wedderburn). Over ball fields and other fields only
# the one-dimensional case is recognized.
function _is_division_algebra(X::CenterObject, E::AbstractVector)
    d = length(E)
    d == 0 && return false
    d == 1 && return true
    K = base_ring(X)
    K isa Union{QQField, NumField, FinField} || return false
    A = endomorphism_ring_by_basis(X, E)
    is_simple(A) || return false
    dz = dim(center(A)[1])
    dz == d && return true
    K isa FinField && return false
    return schur_index_over_center(A)^2 == div(d, dz)
end

@doc raw"""
    certify(Z::CenterCategory, S = simples(Z); check_input = false, show_progress = false) -> CenterCertificate

Check that the objects `S` of the center ``\mathcal Z(\mathcal C)`` are
representatives of the isomorphism classes of simple objects, by the
certificate proved in Lean as `TensorCategory.Induction.certificate_of_families`
(see the [Lean manual](https://ulthiel.github.io/lean-formalizations/TensorCategory/Center/#A-certificate-for-the-simple-objects)).

Let ``X_i`` be the simple objects of ``\mathcal C`` and ``Z_a`` the objects in
`S`, with half-braidings ``\gamma_{a,i}\colon Z_a\otimes X_i\to X_i\otimes Z_a``.
Let ``E_a`` be the algebra of morphisms ``Z_a\to Z_a`` commuting with the
``\gamma_{a,i}``, and ``d_a=\dim E_a``. The theorem assumes that
``\mathcal C`` is a pivotal fusion category, in particular split, with
``\dim(\mathcal C)\neq0``; the center need not be split. If

1. each ``\gamma_a`` satisfies the hexagon on bases of
   ``\mathrm{Hom}(X_l,X_i\otimes X_j)``, and ``\gamma_{a,i_0}`` is given by the
   unit constraints for ``X_{i_0}\cong\mathbf 1``;
2. ``E_a`` is a division algebra;
3. for ``a\neq b`` the only morphism ``Z_a\to Z_b`` commuting with the
   half-braidings is zero;
4. ``\sum_a\sum_i[Z_a:X_i]^2/d_a=\sum_i[F(I(X_i)):X_i]``, where
   ``[A:X_i]=\dim\mathrm{Hom}(X_i,A)`` and
   ``[F(I(X_i)):X_i]=\sum_j[(X_j\otimes X_i)\otimes X_j^*:X_i]`` is computed
   from the fusion rules,

then the ``\gamma_a`` extend uniquely to half-braidings, and the ``Z_a`` are
simple, pairwise non-isomorphic, and every simple object of
``\mathcal Z(\mathcal C)`` is isomorphic to one of them. The center is then
split if and only if all ``d_a=1``; `is_split(c)` tests this.

`certify` checks that ``\mathcal C`` is split and ``\dim(\mathcal C)\neq0``,
and conditions 1–4. For condition 2, ``E_a`` is the base field if ``d_a=1``.
Otherwise ``E_a`` must be simple, and it is a division algebra if it is
commutative or, over a number field, if its Schur index over its center ``Z``
is ``\sqrt{\dim_Z E_a}``; over a finite field every division algebra is
commutative. With `check_input = true` `certify` also checks the pentagon and
the pivotal structure of ``\mathcal C``, which can be expensive.
`show_progress = true` shows a progress meter for the hexagons, the
multiplicities, the endomorphisms and the Hom spaces. These loops run in
several threads if Julia is started with more than one thread and
``\mathcal C`` is a `SkeletalCategory`, as in the rest of the center (see
[Threads](@ref center-threads)). The result is a [`CenterCertificate`](@ref);
[`is_certified`](@ref) gives the conclusion.

The checker trusts the implementation of Hom spaces, their bases and
dimensions, of the fusion rules, and the algorithms of Hecke for simple
algebras and Schur indices. Over ball fields (`ArbField`, `AcbField`) the
equations and dimensions are computed to the working precision only, as
everywhere in the package, and only split centers can be certified; the field
`exact` of the result records this.

# Examples
```julia
C = anyonwiki(3,1,0,1,1,1,1)   # Ising with braiding, modular
c = certify(center(C))
is_certified(c)
```
"""
function certify(Z::CenterCategory, S::Vector{<:CenterObject} = simples(Z);
                 check_input::Bool = false, show_progress::Bool = false)
    C = category(Z)
    K = base_ring(Z)
    exact = !_is_numeric_field(K)
    SC = simples(C)
    n = length(SC)
    m = length(S)

    # C is split, with a simple object isomorphic to the unit.
    input_split = all(s -> int_dim(End(s)) == 1, SC)
    i0 = findfirst(s -> s == one(C), SC)
    if i0 === nothing
        i0 = findfirst(s -> is_isomorphic(s, one(C))[1], SC)
    end

    # dim(C) = ∑ dim(X_i) dim(X_i^*), with dim the left dimension (hD).
    d = sum(left_dim(s) * left_dim(dual(s)) for s ∈ SC)
    dim_nonzero = exact ? !iszero(d) : !Oscar.contains_zero(d)

    if check_input
        show_progress && println(stderr, "Checking pentagon and pivotal structure")
        input_coherent = pentagon_axiom(C) && is_pivotal(C; check = true)
    else
        input_coherent = nothing
    end

    # The candidates are independent of each other.
    threaded = _allows_threads(S)

    # Hexagon and unit condition for each candidate (hhex, hunit).
    hexagon = falses(m)
    _threaded_foreach(1:m; threaded,
                      progress = _progress_description(show_progress, "Hexagons")) do a
        hexagon[a] = is_half_braiding(object(S[a]), half_braiding(S[a]))
    end
    unit = falses(m)
    if i0 !== nothing
        U = SC[i0]
        e = U == one(C) ? id(U) : is_isomorphic(U, one(C))[2]
        for (a, X) ∈ enumerate(S)
            Y = object(X)
            # With strict unit constraints, Z ◁ e ≫ ρ ≫ λ⁻¹ ≫ e⁻¹ ▷ Z.
            expected = (inv(e) ⊗ id(Y)) ∘ (id(Y) ⊗ e)
            unit[a] = _certificate_equal(half_braiding(X)[i0], expected, exact)
        end
    end

    # Multiplicities [Z_a : X_i].
    mults = zeros(Int, m, n)
    _threaded_foreach(1:m; threaded,
                      progress = _progress_description(show_progress, "Multiplicities")) do a
        for (i, s) ∈ enumerate(SC)
            mults[a,i] = int_dim(Hom(s, object(S[a])))
        end
    end

    # The algebras E_a of endomorphisms commuting with the half-braidings
    # (hEnd), and the spaces of such morphisms Z_a → Z_b for a ≠ b (hHom). If
    # Hom_C(Z_a, Z_b) = 0, there is nothing to compute.
    hom_dims = zeros(Int, m, m)
    ends = Vector{Vector}(undef, m)
    _threaded_foreach(1:m; threaded,
                      progress = _progress_description(show_progress, "Endomorphisms")) do a
        ends[a] = basis(hom_by_linear_equations(S[a], S[a]))
        hom_dims[a,a] = length(ends[a])
    end
    pairs = [(a, b) for a ∈ 1:m, b ∈ 1:m if a != b && sum(mults[a,:] .* mults[b,:]) > 0]
    _threaded_foreach(pairs; threaded,
                      progress = _progress_description(show_progress, "Hom spaces")) do (a, b)
        hom_dims[a,b] = int_dim(hom_by_linear_equations(S[a], S[b]))
    end

    # Whether each E_a is a division algebra (hDiv). This calls Hecke and is
    # not threaded.
    division = [hom_dims[a,a] == 1 for a ∈ 1:m]
    large = [a for a ∈ 1:m if hom_dims[a,a] > 1]
    progress = _progress_meter(length(large), "Division algebras";
                               enabled = show_progress && !isempty(large))
    for a ∈ large
        division[a] = exact && _is_division_algebra(S[a], ends[a])
        ProgressMeter.next!(progress)
    end

    # The counting condition (hcount). N[i,j,k] = [X_i ⊗ X_j : X_k], and
    # [F(I(X_i)) : X_i] = ∑_j ∑_k N[j,i,k] N[k,j*,i].
    N = multiplication_table(C)
    lhs = sum(mults[a,i]^2 // hom_dims[a,a] for a ∈ 1:m, i ∈ 1:n
              if hom_dims[a,a] > 0; init = 0//1)
    rhs = 0
    if i0 !== nothing
        dual_index = [findfirst(k -> N[j,k,i0] != 0, 1:n) for j ∈ 1:n]
        if all(!isnothing, dual_index)
            rhs = sum(N[j,i,k] * N[k,dual_index[j],i]
                      for i ∈ 1:n, j ∈ 1:n, k ∈ 1:n; init = 0)
        end
    end

    return CenterCertificate(exact, input_split, i0, d, dim_nonzero,
                             input_coherent, collect(hexagon), collect(unit), hom_dims,
                             division, (lhs, rhs))
end
