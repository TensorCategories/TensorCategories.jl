#=----------------------------------------------------------
    Certificates for skeletal data.

    The conditions are those of the Lean formalization of skeletal data in
    https://github.com/ulthiel/lean-formalizations
    (Ulthiel/TensorCategory/Skeletal*.lean); the manual page is
    https://ulthiel.github.io/lean-formalizations/TensorCategory/Skeletal/.
    Each field of the certificates records one hypothesis there.
----------------------------------------------------------=#

const _SKELETAL_MANUAL = "https://ulthiel.github.io/lean-formalizations/TensorCategory/Skeletal/"

_scalar_equal(x, y, exact::Bool) = exact ? x == y : overlaps(x, y)
_scalar_nonzero(x, exact::Bool) = exact ? !iszero(x) : !Oscar.contains_zero(x)

# The progress meters of `certify` count the iterations of the outer loop of a
# check. `_progress_done` marks the meter of a failed check as stopped and
# returns the result of the check.
function _progress_done(p, ok)
    ok === false && ProgressMeter.cancel(p, "Stopped at a failure")
    ok
end

# Run the check `f(x)` for every `x` in `v`, in several threads if `threaded`
# is true (see `_threaded_foreach`). `f` returns `nothing` if the check passes
# for `x`, and a failure message otherwise. Return the message of the first
# failing element in the order of `v`, or `nothing`, so that the result does
# not depend on the number of threads. Elements after a failure found so far
# are skipped; every element before it is still checked. The meter `p` counts
# the elements that passed.
function _first_failure(f, v, p; threaded::Bool)
    items = vec(collect(v))
    stop = Threads.Atomic{Int}(length(items) + 1)
    messages = Vector{Union{Nothing,String}}(nothing, length(items))
    _threaded_foreach(eachindex(items); threaded) do i
        i < stop[] || return
        m = f(items[i])
        if m === nothing
            _progress_next!(p)
        else
            messages[i] = m
            Threads.atomic_min!(stop, i)
        end
    end
    i = findfirst(!isnothing, messages)
    i === nothing ? nothing : messages[i]
end

# Run `_first_failure` with a progress meter: return `true` if all checks
# pass, and otherwise record the failure with `fail` and return `false`.
function _check_all(f, v, desc, fail; threaded::Bool, show_progress::Bool)
    p = _progress_meter(length(v), desc; enabled = show_progress)
    m = _first_failure(f, v, p; threaded)
    _progress_done(p, m === nothing || fail(m))
end

# Position of the left path (e, μ, ν) and of the right path (f, ρ, σ) in the
# block C.ass[a,b,c,d]: intermediate labels in the order of simples(C), then
# lexicographically, the last index varying fastest.
struct _SkeletalPaths
    N::Array{Int,3}
    left::Array{Int,5}   # left[a,b,c,d,e]: number of left paths before e
    right::Array{Int,5}  # right[a,b,c,d,f]: number of right paths before f
end

function _SkeletalPaths(N::Array{Int,3})
    n = size(N, 1)
    left = zeros(Int, n, n, n, n, n)
    right = zeros(Int, n, n, n, n, n)
    for a in 1:n, b in 1:n, c in 1:n, d in 1:n
        l = r = 0
        for e in 1:n
            left[a,b,c,d,e] = l
            right[a,b,c,d,e] = r
            l += N[a,b,e] * N[e,c,d]
            r += N[b,c,e] * N[a,e,d]
        end
    end
    _SkeletalPaths(N, left, right)
end

_lpath(P::_SkeletalPaths, a, b, c, d, e, μ, ν) = P.left[a,b,c,d,e] + (μ-1) * P.N[e,c,d] + ν
_rpath(P::_SkeletalPaths, a, b, c, d, f, ρ, σ) = P.right[a,b,c,d,f] + (ρ-1) * P.N[a,f,d] + σ

_nleft(N, a, b, c, d) = sum(N[a,b,e] * N[e,c,d] for e in axes(N, 1))
_nright(N, a, b, c, d) = sum(N[b,c,f] * N[a,f,d] for f in axes(N, 1))

#=----------------------------------------------------------
    certify(C) for skeletal data
----------------------------------------------------------=#

@doc raw"""
    SkeletalCertificate

The result of [`certify(C::SkeletalCategory)`](@ref certify). Each field records
one hypothesis of the Lean formalization of skeletal data (see the
[Lean manual](https://ulthiel.github.io/lean-formalizations/TensorCategory/Skeletal/));
the Lean name of the hypothesis is given in brackets. Write ``N_{ab}^c`` for
`C.tensor_product[a,b,c]`, ``F`` for the blocks `C.ass[a,b,c,d]` and ``R`` for
the blocks `C.braiding[a,b,c]`.

- `exact`: `false` if the base field is a ball field (`ArbField`, `AcbField`)
  or `ComplexField`. Then equations were tested only to the working precision,
  and a nonzero test means that the ball does not contain zero.
- `shape`: every block `C.ass[a,b,c,d]` has as many rows as left paths and as
  many columns as right paths, and every block `C.braiding[a,b,c]` has size
  ``N_{ab}^c\times N_{ba}^c`` (the types of `SkeletalData.F` and
  `SkeletalData.RSymbols`).
- `unit`: the unit label, or `nothing` if `C.one` is not a single simple object
  (`SkeletalData.unit`).
- `unit_normalized`: ``N_{1b}^c=N_{b1}^c=\delta_{bc}`` and the blocks with
  ``a``, ``b`` or ``c`` the unit are identity matrices
  (`SkeletalData.UnitNormalized`).
- `pentagon`: the pentagon equation (`SkeletalData.Pentagon`).
- `invertible`: all blocks of ``F`` are invertible (`SkeletalData.FInvertible`).
- `rigid`: every label has a dual label for which the F-entries through the
  unit are nonzero (`SkeletalData.IsRigid`).
- `duals`: the dual labels found, or `nothing`.
- `pivotal`: the P-symbols `C.pivotal` are nonzero and satisfy the pivotal
  equations, for all entries (the condition in
  `SkeletalData.Cat.pivotalEquiv`); `nothing` if `C` stores no P-symbols or the
  data are not rigid.
- `spherical`: ``p_a^2=\varphi_a/\varphi'_a`` for all labels
  (`SkeletalData.Cat.isSpherical_iff`); `nothing` if `pivotal` is not `true`.
- `braiding`: the R-symbols are invertible and they and the reverse R-symbols
  satisfy the hexagon equation (`SkeletalData.IsBraiding`); `nothing` if `C`
  is not braided.
- `failures`: for each failed condition, the first instance found.

Use [`is_certified`](@ref) for the conclusion.
"""
struct SkeletalCertificate
    exact::Bool
    shape::Bool
    unit::Union{Int,Nothing}
    unit_normalized::Bool
    pentagon::Bool
    invertible::Bool
    rigid::Bool
    duals::Union{Vector{Int},Nothing}
    pivotal::Union{Bool,Nothing}
    spherical::Union{Bool,Nothing}
    braiding::Union{Bool,Nothing}
    failures::Vector{String}
end

@doc raw"""
    certify(C::SkeletalCategory; show_progress = false) -> SkeletalCertificate

Check that the skeletal data of `C` define a fusion category with the stored
pivotal structure and braiding, by the theorems on the
[Lean manual page on skeletal data](https://ulthiel.github.io/lean-formalizations/TensorCategory/Skeletal/).

Let ``F`` be the F-symbols `C.ass` in the convention of
[the conventions for skeletal data](@ref f-conventions), which is the indexing of the Lean
declaration `TensorCategory.SkeletalData`. If

1. ``F`` is normalized at the unit, satisfies the pentagon equation and has
   invertible blocks (`TensorCategory.SkeletalData.IsMonoidal`),

then the category of skeletal data is a ``K``-linear monoidal category
(`TensorCategory.SkeletalData.Cat.instMonoidalCategory`), and `C` is its
implementation. If moreover

2. the data are rigid (`TensorCategory.SkeletalData.IsRigid`),

it is a fusion category (`TensorCategory.SkeletalData.Cat.isFusion`). Then:

3. If the P-symbols `C.pivotal` are nonzero and satisfy the pivotal equations
   for all entries, they are the P-symbols of exactly one pivotal structure
   (`TensorCategory.SkeletalData.Cat.pivotalEquiv`). It is spherical if and
   only if ``p_a^2=\varphi_a/\varphi'_a`` for all labels
   (`TensorCategory.SkeletalData.Cat.isSpherical_iff`).
4. If the R-symbols `C.braiding` are invertible and they and the reverse
   R-symbols satisfy the hexagon equation
   (`TensorCategory.SkeletalData.IsBraiding`), they define a braiding
   (`TensorCategory.SkeletalData.Cat.braided`).

The P-symbols are those of [vercleyen2024lowrankmultiplicityfreefusioncategories; Definition 2.2.1](@cite): the
component of the pivotal structure on the simple object ``a`` is ``p_a``
times the identity, relative to the duality with coevaluation
``s^{aa^*}_1/\varphi_a`` and evaluation ``p^{a^*a}_1``.

`show_progress = true` shows a progress meter for loading the F- and
R-symbols, the pentagon equation, the invertibility of the F- and R-blocks, the
pivotal equations and the hexagon equations. The checks run in several threads
if Julia is started with more than one thread, for example with `julia -t 8`;
the result does not depend on the number of threads.
"""
function certify(C::SkeletalCategory; show_progress::Bool = false)
    K = base_ring(C)
    exact = !_is_numeric_field(K)
    n = rank(C)
    N = C.tensor_product
    failures = String[]
    fail(s) = (push!(failures, s); false)
    braided = is_braided(C)
    # Arithmetic with F-symbols is done in Julia and FLINT and may run in
    # several threads (see `_allows_threads`).
    check(f, v, desc) = _check_all(f, v, desc, fail; threaded = true, show_progress)

    # The blocks may be computed on first access; they are loaded here, in one
    # thread, and the threaded checks below only read them.
    load = _progress_meter(n^4 + (braided ? n^3 : 0), "Loading symbols"; enabled = show_progress)
    Fs = [(_progress_next!(load); six_j_symbol(C, a, b, c, d)) for a in 1:n, b in 1:n, c in 1:n, d in 1:n]
    Rs = braided ? [(_progress_next!(load); r_symbol(C, a, b, c)) for a in 1:n, b in 1:n, c in 1:n] : nothing
    F(a,b,c,d) = Fs[a,b,c,d]

    # Shape
    shape = true
    for a in 1:n, b in 1:n, c in 1:n, d in 1:n
        size(F(a,b,c,d)) == (_nleft(N,a,b,c,d), _nright(N,a,b,c,d)) && continue
        shape = fail("shape: C.ass[$a,$b,$c,$d] has size $(size(F(a,b,c,d)))")
        break
    end
    if braided
        for a in 1:n, b in 1:n, c in 1:n
            size(Rs[a,b,c]) == (N[a,b,c], N[b,a,c]) && continue
            shape = fail("shape: C.braiding[$a,$b,$c] has size $(size(Rs[a,b,c]))")
            break
        end
    end
    no(x) = SkeletalCertificate(exact, shape, x, false, false, false, false,
                                nothing, nothing, nothing, nothing, failures)
    shape || return no(nothing)

    # Unit
    o = count(!iszero, C.one) == 1 && sum(C.one) == 1 ? findfirst(==(1), C.one) : nothing
    o === nothing && (fail("unit: C.one = $(C.one) is not a simple object"); return no(nothing))

    P = _SkeletalPaths(N)

    unit_normalized = true
    for b in 1:n, c in 1:n
        N[o,b,c] == N[b,o,c] == (b == c ? 1 : 0) && continue
        unit_normalized = fail("unit_normalized: N[$o,$b,$c] or N[$b,$o,$c]")
        break
    end
    if unit_normalized
        for a in 1:n, b in 1:n, c in 1:n, d in 1:n
            o ∈ (a,b,c) || continue
            M = F(a,b,c,d)
            all(_scalar_equal(M[i,j], i == j ? one(base_ring(M)) : zero(base_ring(M)), exact)
                for i in 1:number_of_rows(M), j in 1:number_of_columns(M)) && continue
            unit_normalized = fail("unit_normalized: C.ass[$a,$b,$c,$d] is not the identity")
            break
        end
    end

    # Pentagon [Lean: SkeletalData.Pentagon]
    pool = _scratch_pool(K, n)
    pentagon = check(Iterators.product(1:n, 1:n, 1:n), "Pentagon") do (a,b,f)
        _with_scratch(s -> _skeletal_pentagon(F, N, P, n, exact, a, b, f, s), pool)
    end

    # Invertibility [Lean: SkeletalData.FInvertible]
    invertible = check(Iterators.product(1:n, 1:n, 1:n, 1:n), "F invertible") do (a,b,c,d)
        M = F(a,b,c,d)
        number_of_rows(M) == 0 || _scalar_nonzero(det(M), exact) ? nothing :
            "invertible: C.ass[$a,$b,$c,$d]"
    end

    # Rigidity [Lean: SkeletalData.IsRigid]
    through_unit(a, b, c, d) = [F(a,b,c,d)[_lpath(P,a,b,c,d,o,μ,ν), _rpath(P,a,b,c,d,o,ρ,σ)]
        for μ in 1:N[a,b,o], ν in 1:N[o,c,d], ρ in 1:N[b,c,o], σ in 1:N[a,o,d]]
    duals = Int[]
    for a in 1:n
        a′ = findfirst(x -> N[a,x,o] == 1 && N[x,a,o] == 1 &&
            all(y -> _scalar_nonzero(y, exact), through_unit(a,x,a,a)) &&
            all(y -> _scalar_nonzero(y, exact), through_unit(x,a,x,x)), 1:n)
        a′ === nothing && (fail("rigid: no dual label for $a"); duals = nothing; break)
        push!(duals, a′)
    end
    rigid = duals !== nothing

    # Pivotal equations [Lean: SkeletalData.Cat.pivotalEquiv]
    pivotal = spherical = nothing
    if isdefined(C, :pivotal) && rigid && unit_normalized
        p = K.(C.pivotal)
        pivotal = length(p) == n || fail("pivotal: $(length(p)) P-symbols for $n labels")
        if pivotal && !all(x -> _scalar_nonzero(x, exact), p)
            pivotal = fail("pivotal: a P-symbol is zero")
        end
        if pivotal
            pivotal = check(((a,b,c),) -> _skeletal_pivotal_equations(F, N, P, o, duals, p, exact, a, b, c),
                            Iterators.product(1:n, 1:n, 1:n), "Pivotal equations")
        end
        if pivotal
            φ(a) = F(a,duals[a],a,a)[_lpath(P,a,duals[a],a,a,o,1,1), _rpath(P,a,duals[a],a,a,o,1,1)]
            spherical = all(a -> _scalar_equal(p[a]^2 * φ(duals[a]), φ(a), exact), 1:n)
        end
    end

    # Braiding [Lean: SkeletalData.IsBraiding]
    braiding = nothing
    if braided
        R = (a,b,c) -> Rs[a,b,c]
        braiding = check(Iterators.product(1:n, 1:n, 1:n), "R invertible") do (a,b,c)
            N[a,b,c] == 0 || _scalar_nonzero(det(R(a,b,c)), exact) ? nothing :
                "braiding: R[$a,$b,$c] is not invertible"
        end
        if braiding
            Rinv = similar(Rs)
            _threaded_foreach(collect(Iterators.product(1:n, 1:n, 1:n))) do (a,b,c)
                Rinv[a,b,c] = N[b,a,c] == 0 ? zero_matrix(K,0,0) : inv(R(b,a,c))
            end
            quadruples = Iterators.product(1:n, 1:n, 1:n, 1:n)
            hexagon(R′, a, b, c, d) =
                _with_scratch(s -> _skeletal_hexagon(F, R′, N, P, n, exact, a, b, c, d, s), pool)
            braiding = check(quadruples, "Hexagons") do (a,b,c,d)
                    m = hexagon(R, a, b, c, d)
                    m === nothing ? nothing : "braiding: " * m
                end &&
                check(quadruples, "Hexagons, reverse R") do (a,b,c,d)
                    m = hexagon((a,b,c) -> Rinv[a,b,c], a, b, c, d)
                    m === nothing ? nothing : "braiding, reverse R-symbols: " * m
                end
        end
    end

    SkeletalCertificate(exact, shape, o, unit_normalized, pentagon, invertible, rigid,
                        duals, pivotal, spherical, braiding, failures)
end

# The sums in the pentagon, pivotal and hexagon checks are formed in place
# with `addmul!`, `addmul_delayed_reduction!` and `mul!`, since
# `s += x*y` creates a new field element in every step. Elements of Nemo types
# carry finalizers, and creating many of them makes the garbage collector the
# dominant cost, above all in several threads (Julia manual, Performance Tips,
# "Use MutableArithmetics for more control over allocation for mutable
# arithmetic types").

# Scratch vectors of field elements for `_skeletal_pentagon` and
# `_skeletal_hexagon`. Their entries are overwritten in place, so they are
# reused from one call to the next instead of being allocated in every call:
# with several threads, the allocations would make the garbage collector stop
# all threads. A pool holds one set per thread; `_with_scratch` takes a set for
# the duration of one call.
struct _SkeletalScratch{T}
    ys::Matrix{Vector{T}}   # pentagon: the vectors Y, by the labels h, k
    v::Vector{Vector{T}}    # hexagon: the products of the right side, by f
    w::Vector{T}            # hexagon: the products of the left side
end

_SkeletalScratch(K, n) = _SkeletalScratch([elem_type(K)[] for h in 1:n, k in 1:n],
                                          [elem_type(K)[] for f in 1:n], elem_type(K)[])

function _scratch_pool(K, n)
    pool = Channel{_SkeletalScratch{elem_type(K)}}(Threads.nthreads())
    foreach(_ -> put!(pool, _SkeletalScratch(K, n)), 1:Threads.nthreads())
    pool
end

function _with_scratch(f, pool)
    s = take!(pool)
    try
        return f(s)
    finally
        put!(pool, s)
    end
end

# `x` with at least `m` entries, new ones zero in `K`.
function _grow!(x, m, K)
    while length(x) < m
        push!(x, zero(K))
    end
    x
end

# The pentagon equation in the form of the Lean declaration
# TensorCategory.SkeletalData.Pentagon, for the outer labels a, b, f: `nothing`
# if it holds, a failure message otherwise.
#
# For the outer labels a, b, c, d, e, the rows of the equation are the trees
# ((ab)_f c)_g d → e with multiplicities (α, β, γ), and its columns the trees
# a(b(cd)_l)_k → e with multiplicities (ν, μ, κ). The left side is
#
#     Σ_δ F^{fcd}_e[(g,β,γ),(l,ν,δ)] F^{abl}_e[(f,α,δ),(k,μ,κ)],
#
# the right side
#
#     Σ_{h,ψ,ρ} Y[(h,ψ,k,ρ,κ)] F^{bcd}_k[(h,ψ,ρ),(l,ν,μ)]  with
#     Y[(h,ψ,k,ρ,κ)] = Σ_σ F^{abc}_g[(f,α,β),(h,ψ,σ)] F^{ahd}_e[(g,σ,γ),(k,ρ,κ)].
#
# Y is the row (f,α,g,β,γ) of the product of the first two F-moves of the
# right side. It does not depend on the column labels l, ν, μ, so it is formed
# once per row, in the scratch vectors `scratch.ys[h,k]`, and not once per
# entry.
# The sums are formed with `addmul_delayed_reduction!` and reduced once at the
# end, as in the matrix product of AbstractAlgebra; in a number field this
# saves the reduction modulo the defining polynomial in every term.
function _skeletal_pentagon(F, N, P, n, exact, a, b, f, scratch)
    N[a,b,f] == 0 && return nothing
    K = base_ring(F(a,b,f,f))
    lhs, rhs, t = zero(K), zero(K), zero(K)
    ys = scratch.ys
    for c in 1:n, g in 1:n
        N[f,c,g] == 0 && continue
        Fabc = F(a,b,c,g)
        for d in 1:n, e in 1:n
            N[g,d,e] == 0 && continue
            Ffcd = F(f,c,d,e)
            for α in 1:N[a,b,f], β in 1:N[f,c,g], γ in 1:N[g,d,e]
                # Y for the row (f,α,g,β,γ)
                for h in 1:n
                    (N[b,c,h] == 0 || N[a,h,g] == 0) && continue
                    Fahd = F(a,h,d,e)
                    for k in 1:n
                        (N[h,d,k] == 0 || N[a,k,e] == 0) && continue
                        y = _grow!(ys[h,k], N[b,c,h] * N[h,d,k] * N[a,k,e], K)
                        i = 0
                        for ψ in 1:N[b,c,h], ρ in 1:N[h,d,k], κ in 1:N[a,k,e]
                            i += 1
                            y[i] = Oscar.zero!(y[i])
                            for σ in 1:N[a,h,g]
                                y[i] = Oscar.addmul_delayed_reduction!(y[i],
                                    Fabc[_lpath(P,a,b,c,g,f,α,β), _rpath(P,a,b,c,g,h,ψ,σ)],
                                    Fahd[_lpath(P,a,h,d,e,g,σ,γ), _rpath(P,a,h,d,e,k,ρ,κ)], t)
                            end
                            y[i] = Oscar.reduce!(y[i])
                        end
                    end
                end
                # The entries of the row
                for l in 1:n
                    N[c,d,l] == 0 && continue
                    Fabl = F(a,b,l,e)
                    for k in 1:n
                        (N[b,l,k] == 0 || N[a,k,e] == 0) && continue
                        Fbcd = F(b,c,d,k)
                        for ν in 1:N[c,d,l], μ in 1:N[b,l,k], κ in 1:N[a,k,e]
                            lhs = Oscar.zero!(lhs)
                            for δ in 1:N[f,l,e]
                                lhs = Oscar.addmul_delayed_reduction!(lhs,
                                    Ffcd[_lpath(P,f,c,d,e,g,β,γ), _rpath(P,f,c,d,e,l,ν,δ)],
                                    Fabl[_lpath(P,a,b,l,e,f,α,δ), _rpath(P,a,b,l,e,k,μ,κ)], t)
                            end
                            lhs = Oscar.reduce!(lhs)
                            rhs = Oscar.zero!(rhs)
                            for h in 1:n
                                (N[b,c,h] == 0 || N[a,h,g] == 0 || N[h,d,k] == 0) && continue
                                y = ys[h,k]
                                for ψ in 1:N[b,c,h], ρ in 1:N[h,d,k]
                                    i = ((ψ-1) * N[h,d,k] + ρ - 1) * N[a,k,e] + κ
                                    rhs = Oscar.addmul_delayed_reduction!(rhs, y[i],
                                        Fbcd[_lpath(P,b,c,d,k,h,ψ,ρ), _rpath(P,b,c,d,k,l,ν,μ)], t)
                                end
                            end
                            rhs = Oscar.reduce!(rhs)
                            _scalar_equal(lhs, rhs, exact) && continue
                            return "pentagon: (a,b,c,d,e,f,g,k,l) = $((a,b,c,d,e,f,g,k,l))"
                        end
                    end
                end
            end
        end
    end
    nothing
end

# The pivotal equations for the labels a, b, c and all entries, in the form of
# the Lean declaration TensorCategory.FusionBasis.Fsum with the dual labels
# `d`: `nothing` if they hold, a failure message otherwise.
function _skeletal_pivotal_equations(F, N, P, o, d, p, exact, a, b, c)
    N[a,b,c] == 0 && return nothing
    a′, b′, c′ = d[a], d[b], d[c]
    F1, F2, F3 = F(a,b,c′,o), F(b,c′,a,o), F(c′,a,b,o)
    K = parent(p[1])
    s, t, u = zero(K), zero(K), zero(K)
    for α in 1:N[a,b,c], β in 1:N[a,b,c]
        s = Oscar.zero!(s)
        for μ in 1:N[b,c′,a′], κ in 1:N[c′,a,b′]
            u = Oscar.mul!(u,
                F1[_lpath(P,a,b,c′,o,c,α,1), _rpath(P,a,b,c′,o,a′,μ,1)],
                F2[_lpath(P,b,c′,a,o,a′,μ,1), _rpath(P,b,c′,a,o,b′,κ,1)])
            s = Oscar.addmul!(s, u, F3[_lpath(P,c′,a,b,o,b′,κ,1), _rpath(P,c′,a,b,o,c,β,1)], t)
        end
        lhs = α == β ? p[c] * inv(p[a] * p[b]) : zero(s)
        _scalar_equal(lhs, s, exact) && continue
        return "pivotal: equation for (a,b,c) = $((a,b,c)), entry $((α,β))"
    end
    nothing
end

# The hexagon equation in the form of the Lean declaration
# TensorCategory.SkeletalData.Hexagon, for the outer labels a, b, c, d:
# `nothing` if it holds, a failure message otherwise.
#
# Its rows are the trees (ca)_e b → d with multiplicities (α, β), its columns
# the trees a(bc)_g → d with multiplicities (ν, γ). For a row, the products
# v[f][(σ,ψ)] = Σ_δ F^{cab}_d[(e,α,β),(f,σ,δ)] R^{cf}_d[δ,ψ] of the right side
# do not depend on the column, and w[(μ,γ)] = Σ_κ R^{ca}_e[α,κ]
# F^{acb}_d[(e,κ,β),(g,μ,γ)] of the left side not on ν; both are formed once,
# in the scratch vectors `scratch.v[f]` and `scratch.w`. The sums are reduced
# once, as in `_skeletal_pentagon`.
function _skeletal_hexagon(F, R, N, P, n, exact, a, b, c, d, scratch)
    Facb, Fcab, Fabc = F(a,c,b,d), F(c,a,b,d), F(a,b,c,d)
    K = base_ring(Facb)
    lhs, rhs, t = zero(K), zero(K), zero(K)
    v, w = scratch.v, scratch.w
    for e in 1:n
        (N[c,a,e] == 0 || N[e,b,d] == 0) && continue
        Rcae = R(c,a,e)
        for α in 1:N[c,a,e], β in 1:N[e,b,d]
            for f in 1:n
                (N[a,b,f] == 0 || N[c,f,d] == 0 || N[f,c,d] == 0) && continue
                Rcfd = R(c,f,d)
                x = _grow!(v[f], N[a,b,f] * N[f,c,d], K)
                i = 0
                for σ in 1:N[a,b,f], ψ in 1:N[f,c,d]
                    i += 1
                    x[i] = Oscar.zero!(x[i])
                    for δ in 1:N[c,f,d]
                        x[i] = Oscar.addmul_delayed_reduction!(x[i],
                            Fcab[_lpath(P,c,a,b,d,e,α,β), _rpath(P,c,a,b,d,f,σ,δ)], Rcfd[δ,ψ], t)
                    end
                    x[i] = Oscar.reduce!(x[i])
                end
            end
            for g in 1:n
                (N[a,g,d] == 0 || N[b,c,g] == 0) && continue
                Rcbg = R(c,b,g)
                _grow!(w, N[c,b,g] * N[a,g,d], K)
                i = 0
                for μ in 1:N[c,b,g], γ in 1:N[a,g,d]
                    i += 1
                    w[i] = Oscar.zero!(w[i])
                    for κ in 1:N[a,c,e]
                        w[i] = Oscar.addmul_delayed_reduction!(w[i],
                            Rcae[α,κ], Facb[_lpath(P,a,c,b,d,e,κ,β), _rpath(P,a,c,b,d,g,μ,γ)], t)
                    end
                    w[i] = Oscar.reduce!(w[i])
                end
                for ν in 1:N[b,c,g], γ in 1:N[a,g,d]
                    lhs = Oscar.zero!(lhs)
                    for μ in 1:N[c,b,g]
                        lhs = Oscar.addmul_delayed_reduction!(lhs,
                            w[(μ-1) * N[a,g,d] + γ], Rcbg[μ,ν], t)
                    end
                    lhs = Oscar.reduce!(lhs)
                    rhs = Oscar.zero!(rhs)
                    for f in 1:n
                        (N[a,b,f] == 0 || N[c,f,d] == 0 || N[f,c,d] == 0) && continue
                        x = v[f]
                        for σ in 1:N[a,b,f], ψ in 1:N[f,c,d]
                            rhs = Oscar.addmul_delayed_reduction!(rhs,
                                x[(σ-1) * N[f,c,d] + ψ],
                                Fabc[_lpath(P,a,b,c,d,f,σ,ψ), _rpath(P,a,b,c,d,g,ν,γ)], t)
                        end
                    end
                    rhs = Oscar.reduce!(rhs)
                    _scalar_equal(lhs, rhs, exact) && continue
                    return "hexagon for (a,b,c,d,e,g) = $((a,b,c,d,e,g))"
                end
            end
        end
    end
    nothing
end

"""
    is_certified(c::SkeletalCertificate)

Return `true` if the data are monoidal and rigid, and the stored pivotal
structure and braiding, where present, are certified. Sphericality is reported
in `c.spherical` and not required. If `c.exact` is `false`, the equations were
tested only to the working precision.
"""
is_certified(c::SkeletalCertificate) =
    c.shape && c.unit !== nothing && c.unit_normalized && c.pentagon && c.invertible &&
        c.rigid && c.pivotal !== false && c.braiding !== false

function Base.show(io::IO, ::MIME"text/plain", c::SkeletalCertificate)
    mark(b) = b === nothing ? "–" : b ? "✓" : "✗"
    println(io, "Skeletal certificate: ", is_certified(c) ? "certified" : "not certified",
            c.exact ? "" : " (to working precision)")
    println(io, "  shape ", mark(c.shape), ", unit ", mark(c.unit !== nothing),
            ", normalized at the unit ", mark(c.unit_normalized))
    println(io, "  pentagon ", mark(c.pentagon), ", F invertible ", mark(c.invertible),
            ", rigid ", mark(c.rigid))
    print(io, "  pivotal ", mark(c.pivotal), ", spherical ", mark(c.spherical),
          ", braiding ", mark(c.braiding))
    for s in c.failures
        print(io, "\n  failed: ", s)
    end
end

Base.show(io::IO, c::SkeletalCertificate) =
    print(io, "SkeletalCertificate(", is_certified(c) ? "certified" : "not certified", ")")

#=----------------------------------------------------------
    certify(C, D): D is a skeleton of C
----------------------------------------------------------=#

@doc raw"""
    SkeletonCertificate

The result of [`certify(C::Category, D::SkeletalCategory)`](@ref certify).
Let ``X_i`` be the objects of ``\mathcal C`` representing the labels of
``D``, ``p^{ab}_{c,\mu}\colon X_a\otimes X_b\to X_c`` the projections and
``s^{ab}_{c,\mu}\colon X_c\to X_a\otimes X_b`` the inclusions dual to them.
Each field records one hypothesis of the Lean formalization (see the
[Lean manual](https://ulthiel.github.io/lean-formalizations/TensorCategory/Skeletal/));
the Lean name is given in brackets.

- `exact`: `false` if the base field of ``\mathcal C`` is a ball field or
  `ComplexField`. Then equations were tested only to the working precision.
- `semisimple`: `is_semisimple(C)` (`IsSemisimple`).
- `scalar`: ``\operatorname{End}(X_i)`` is one-dimensional
  (`FusionBasis.isScalar`).
- `disjoint`: ``\operatorname{Hom}(X_i,X_j)=0`` for ``i\neq j``
  (`FusionBasis.hom_eq_zero`).
- `complete`: every object of `simples(C)` is isomorphic to some ``X_i``.
- `multiplicities`: ``\dim\operatorname{Hom}(X_a\otimes X_b,X_c)`` is
  `D.tensor_product[a,b,c]`, and there are that many projections.
- `basis`: ``p_\nu s_\mu=\delta_{\mu\nu}`` and
  ``\sum_{c,\mu}s^{ab}_{c,\mu}p^{ab}_{c,\mu}=1_{X_a\otimes X_b}``
  (`FusionBasis.s_p`, `FusionBasis.sum_p_s`).
- `unit`: the unit label of `D`, if ``X_{\mathrm{unit}}\cong\mathbf 1``.
- `normalized`: for an isomorphism ``\varepsilon\colon X_1\to\mathbf 1``,
  ``s^{1b}_b=(\varepsilon^{-1}\otimes1)\lambda_{X_b}^{-1}`` and
  ``s^{a1}_a=(1\otimes\varepsilon^{-1})\rho_{X_a}^{-1}``
  (`FusionBasis.IsNormalized`).
- `F`: the F-symbols of the basis are `D.ass` (`FusionBasis.Fmat`).
- `R`: the R-symbols of the basis are `D.braiding` (`FusionBasis.Rmat`,
  `FusionBasis.functorBraided`); `nothing` if `C` or `D` is not braided.
- `pivotal`: `D.pivotal[a]` is ``\varphi_a\dim X_a``, the P-symbol of the
  pivotal structure of ``\mathcal C`` in this basis
  (`FusionBasis.leftDim_eq`, `FusionBasis.functor_isPivotalFunctor`); `nothing`
  if `D` stores no P-symbols.
- `failures`: for each failed condition, the first instance found.
"""
struct SkeletonCertificate
    exact::Bool
    semisimple::Bool
    scalar::Bool
    disjoint::Bool
    complete::Bool
    multiplicities::Bool
    basis::Bool
    unit::Union{Int,Nothing}
    normalized::Bool
    F::Bool
    R::Union{Bool,Nothing}
    pivotal::Union{Bool,Nothing}
    failures::Vector{String}
end

# The scalar c with f = c⋅id, or `nothing`.
function _endomorphism_scalar(f::Morphism, exact::Bool)
    X = domain(f)
    c = express_in_basis(f, [id(X)])[1]
    _certificate_equal(c * id(X), f, exact) ? c : nothing
end


@doc raw"""
    certify(C::Category, D::SkeletalCategory; objects, projections, show_progress = false) -> SkeletonCertificate

Check that the skeletal category `D` is a skeleton of `C`, as computed by
`skeletonize`, by the theorems on the
[Lean manual page on skeletal data](https://ulthiel.github.io/lean-formalizations/TensorCategory/Skeletal/).

The witnesses are objects ``X_i`` of ``\mathcal C``, one for each label of `D`,
and bases ``p^{ab}_{c,\mu}`` of ``\operatorname{Hom}(X_a\otimes X_b,X_c)``.
`skeletonize` stores them in `D`; they can also be passed as
`objects` and `projections` (a dictionary `(a,b,c) => Vector` of morphisms).
The inclusions ``s^{ab}_{c,\mu}`` are the dual basis of
``\operatorname{Hom}(X_c,X_a\otimes X_b)``. If

1. ``\mathcal C`` is semisimple (`is_semisimple(C)`), the ``X_i`` have scalar
   endomorphisms and no nonzero morphisms between each other, and every object
   of `simples(C)` is isomorphic to one of them;
2. the ``s`` and ``p`` form a fusion basis (`TensorCategory.FusionBasis`) that
   is normalized at the unit (`TensorCategory.FusionBasis.IsNormalized`);
3. its F-matrices (`TensorCategory.FusionBasis.Fmat`) are `D.ass`,

then the functor from the category of skeletal data of `D` to ``\mathcal C``
given by the basis is a ``K``-linear monoidal equivalence
(`TensorCategory.FusionBasis.monoidal`,
`TensorCategory.FusionBasis.functor_isEquivalence`). If moreover

4. ``\mathcal C`` is braided and the R-matrices
   (`TensorCategory.FusionBasis.Rmat`) are `D.braiding`, then the equivalence is
   braided for the braiding of `D` (`TensorCategory.FusionBasis.functorBraided`);
5. ``\mathcal C`` is rigid and pivotal and `D.pivotal[a]` is
   ``\varphi_a\dim X_a``, then `D` is rigid
   (`TensorCategory.FusionBasis.isRigid_of_isNormalized`) and `D.pivotal` are
   the P-symbols of the pivotal structure of ``\mathcal C`` in
   this basis (`TensorCategory.FusionBasis.leftDim_eq`). With the pivotal
   structure of `D` given by these P-symbols, the equivalence is a pivotal
   functor (`TensorCategory.FusionBasis.functor_isPivotalFunctor`) and preserves
   traces (`TensorCategory.FusionBasis.leftTrace_functor_map`).

The structures of ``\mathcal C`` itself are taken as implemented, as is the
answer of `is_semisimple`, which records declared knowledge, and that
`simples(C)` represents all simple objects of ``\mathcal C``.

If ``\mathcal C`` is a center ``\mathcal Z(\mathcal B)``, the equations in 3
and 4 are checked on the underlying morphisms in ``\mathcal B``. This is
equivalent, since the forgetful functor
``\mathcal Z(\mathcal B)\to\mathcal B`` is faithful and linear and maps
compositions, tensor products, the associator and the braiding of
``\mathcal Z(\mathcal B)`` to those of ``\mathcal B`` and to the
half-braidings.

`show_progress = true` shows a progress meter for the endomorphisms of the
``X_i``, the Hom spaces between them, the completeness, the tensor products
``X_a\otimes X_b``, the multiplicities, the fusion basis, the F-symbols, the
R-symbols and the P-symbols. These checks run
in several threads if Julia is started with more than one thread and the
morphisms of ``\mathcal C`` may be computed concurrently, as for a
`SkeletalCategory`; categories whose computations call GAP, such as
representation categories of groups, are checked in a single thread. The
result does not depend on the number of threads.
"""
function certify(C::Category, D::SkeletalCategory;
                 objects = nothing, projections = nothing, show_progress::Bool = false)
    if objects === nothing || projections === nothing
        w = get_attribute(D, :skeleton_witness)
        if w === nothing && C === D
            # A skeletal category is its own skeleton, with its simple objects
            # and the standard bases of the multiplicity spaces.
            S = simples(D)
            w = (source = D, objects = S, projections = Dict((a,b,c) => basis(Hom(S[a]⊗S[b], S[c]))
                 for a in eachindex(S), b in eachindex(S), c in eachindex(S)))
        end
        w === nothing && throw(ArgumentError(
            "no witnesses: pass `objects` and `projections`, or use `skeletonize`"))
        w.source === C || throw(ArgumentError("D was not computed from C"))
        objects === nothing && (objects = w.objects)
        projections === nothing && (projections = w.projections)
    end
    K = base_ring(C)
    exact = !_is_numeric_field(K)
    X = objects
    n = rank(D)
    length(X) == n || throw(ArgumentError("one object per label of D is required"))
    N = D.tensor_product
    failures = String[]
    fail(s) = (push!(failures, s); false)
    eq(f, g) = _certificate_equal(f, g, exact)
    scal(f) = _endomorphism_scalar(f, exact)
    meter(m, desc) = _progress_meter(m, desc; enabled = show_progress)
    # Several threads only if the morphisms of C allow it (`_allows_threads`).
    threaded = _allows_threads(X)
    check(f, v, desc) = _check_all(f, v, desc, fail; threaded, show_progress)
    # The F- and R-symbols of a skeletal C may be computed on first access;
    # they are loaded here, in one thread.
    if C isa SkeletalCategory && threaded
        m = rank(C)
        load = meter(m^4 + (is_braided(C) ? m^3 : 0), "Loading symbols of C")
        for a in 1:m, b in 1:m, c in 1:m
            for d in 1:m
                six_j_symbol(C, a, b, c, d)
                _progress_next!(load)
            end
            is_braided(C) && (r_symbol(C, a, b, c); _progress_next!(load))
        end
    end

    # IsSemisimple
    semisimple = is_semisimple(C) || fail("semisimple: is_semisimple(C) is false")
    # FusionBasis.isScalar, FusionBasis.hom_eq_zero
    scalar = check(1:n, "Endomorphisms") do i
        int_dim(End(X[i])) == 1 ? nothing : "scalar: End(X[$i])"
    end
    disjoint = check([(i,j) for i in 1:n, j in 1:n if i != j], "Hom spaces") do (i,j)
        int_dim(Hom(X[i], X[j])) == 0 ? nothing : "disjoint: Hom(X[$i], X[$j]) ≠ 0"
    end
    complete = check(simples(C), "Completeness") do T
        any(i -> int_dim(Hom(T, X[i])) > 0, 1:n) ? nothing :
            "complete: a simple object of C is not isomorphic to any X[i]"
    end

    p(a,b,c) = get(projections, (a,b,c), morphism_type(C)[])
    # X_a ⊗ X_b is formed once for all c; in a center this computes its
    # half-braidings.
    XaXb = Matrix{Object}(undef, n, n)
    _threaded_foreach(Iterators.product(1:n, 1:n); threaded,
                      progress = _progress_description(show_progress, "Tensor products")) do (a,b)
        XaXb[a,b] = X[a] ⊗ X[b]
    end
    multiplicities = check(Iterators.product(1:n, 1:n, 1:n), "Multiplicities") do (a,b,c)
        length(p(a,b,c)) == N[a,b,c] == int_dim(Hom(XaXb[a,b], X[c])) ? nothing :
            "multiplicities: (a,b,c) = $((a,b,c))"
    end

    no() = SkeletonCertificate(exact, semisimple, scalar, disjoint, complete, multiplicities, false,
                               nothing, false, false, nothing, nothing, failures)
    (scalar && disjoint && multiplicities) || return no()

    # The inclusions: the basis of Hom(X_c, X_a ⊗ X_b) dual to the projections,
    # computed for each pair (a, b) and collected in `s` afterwards.
    incl = Matrix{Dict{Int,Vector}}(undef, n, n)
    basis_ok = check(Iterators.product(1:n, 1:n), "Fusion basis") do (a,b)
        sab = incl[a,b] = Dict{Int,Vector}()
        XY = nothing
        for c in 1:n
            N[a,b,c] == 0 && continue
            P = p(a,b,c)
            XY = domain(P[1])
            H = basis(Hom(X[c], XY))
            G = matrix(K, N[a,b,c], N[a,b,c], [scal(P[ν] ∘ H[μ]) for ν in 1:N[a,b,c], μ in 1:N[a,b,c]])
            Gi = inv(G)
            sab[c] = [sum(Gi[μ,ν] * H[μ] for μ in 1:N[a,b,c]) for ν in 1:N[a,b,c]]
            for μ in 1:N[a,b,c], ν in 1:N[a,b,c]
                eq(P[ν] ∘ sab[c][μ], (μ == ν ? one(K) : zero(K)) * id(X[c])) && continue
                return "basis: p ∘ s ≠ δ at $((a,b,c,μ,ν))"
            end
        end
        XY === nothing && return nothing
        total = sum(sab[c][μ] ∘ p(a,b,c)[μ] for c in keys(sab) for μ in 1:N[a,b,c])
        eq(total, id(XY)) ? nothing : "basis: ∑ s ∘ p ≠ 1 on X[$a] ⊗ X[$b]"
    end
    basis_ok || return no()
    s = Dict{Tuple{Int,Int,Int},Vector}((a,b,c) => v for a in 1:n, b in 1:n for (c, v) in incl[a,b])

    # FusionBasis.IsNormalized
    o = count(!iszero, D.one) == 1 && sum(D.one) == 1 ? findfirst(==(1), D.one) : nothing
    if o === nothing || !is_isomorphic(X[o], one(C))[1]
        fail("unit: X at the unit label of D is not isomorphic to the unit of C")
        return SkeletonCertificate(exact, semisimple, scalar, disjoint, complete, multiplicities, true,
                                   nothing, false, false, nothing, nothing, failures)
    end
    # TensorCategories.jl implements tensor categories with strict unit
    # constraints: 1 ⊗ X = X = X ⊗ 1, with λ_X = ρ_X = id_X.
    all(b -> eq(one(C) ⊗ X[b], X[b]) && eq(X[b] ⊗ one(C), X[b]), 1:n) || throw(ArgumentError(
        "the unit constraints of C are not identities"))
    ε0 = basis(Hom(X[o], one(C)))[1]
    ε0inv = inv(ε0)
    left(b) = (ε0inv ⊗ id(X[b])) ∘ id(X[b])
    right(a) = (id(X[a]) ⊗ ε0inv) ∘ id(X[a])
    # ε = t⋅ε0 replaces ε0⁻¹ by ε0⁻¹/t; t is fixed by s^{11}_1.
    t = scal(p(o,o,o)[1] ∘ left(o))
    normalized = t !== nothing && _scalar_nonzero(t, exact)
    if normalized
        for b in 1:n
            eq(t * s[(o,b,b)][1], left(b)) ||
                (normalized = fail("normalized: s^{1b}_b for b = $b"))
            eq(t * s[(b,o,b)][1], right(b)) ||
                (normalized = fail("normalized: s^{a1}_a for a = $b"))
        end
    else
        fail("normalized: s^{11}_1 is not a multiple of the unit constraint")
    end

    # The F- and R-matrices are equations between morphisms of C. They are
    # checked on the underlying morphisms (see `_underlying`).
    Xu = map(_underlying, X)
    pu = Dict(k => map(_underlying, v) for (k, v) in projections)
    su = Dict(k => map(_underlying, v) for (k, v) in s)
    q(a,b,c) = get(pu, (a,b,c), [])

    # FusionBasis.Fmat
    Pth = _SkeletalPaths(N)
    Ds = [six_j_symbol(D, a, b, c, d) for a in 1:n, b in 1:n, c in 1:n, d in 1:n]
    Fok = check(Iterators.product(1:n, 1:n, 1:n), "F-symbols") do (a,b,c)
        α = associator(Xu[a], Xu[b], Xu[c])
        # s ⊗ id and id ⊗ p do not depend on d; they are formed once.
        s_id = [[g ⊗ id(Xu[c]) for g in get(su, (a,b,e), [])] for e in 1:n]
        id_p = [[id(Xu[a]) ⊗ g for g in q(b,c,f)] for f in 1:n]
        for d in 1:n
            M = Ds[a,b,c,d]
            size(M) == (_nleft(N,a,b,c,d), _nright(N,a,b,c,d)) ||
                return "F: size of D.ass[$a,$b,$c,$d]"
            isempty(M) && continue
            # The right paths are composed once for all left paths.
            rpaths = [[[q(a,f,d)[σ] ∘ id_p[f][ρ] for σ in 1:N[a,f,d]] for ρ in 1:N[b,c,f]]
                     for f in 1:n]
            for e in 1:n, μ in 1:N[a,b,e], ν in 1:N[e,c,d]
                tree = α ∘ s_id[e][μ] ∘ su[(e,c,d)][ν]
                for f in 1:n, ρ in 1:N[b,c,f], σ in 1:N[a,f,d]
                    x = scal(rpaths[f][ρ][σ] ∘ tree)
                    x !== nothing &&
                        _scalar_equal(x, M[_lpath(Pth,a,b,c,d,e,μ,ν), _rpath(Pth,a,b,c,d,f,ρ,σ)], exact) &&
                        continue
                    return "F: D.ass[$a,$b,$c,$d] at $((e,μ,ν)), $((f,ρ,σ))"
                end
            end
        end
        nothing
    end

    # FusionBasis.Rmat
    R = nothing
    if is_braided(C) && is_braided(D)
        Rs = [r_symbol(D, a, b, c) for a in 1:n, b in 1:n, c in 1:n]
        R = check(Iterators.product(1:n, 1:n), "R-symbols") do (a,b)
            β = _underlying_braiding(X[a], X[b])
            for c in 1:n, μ in 1:N[a,b,c], ν in 1:N[b,a,c]
                x = scal(q(b,a,c)[ν] ∘ β ∘ su[(a,b,c)][μ])
                x !== nothing && _scalar_equal(x, Rs[a,b,c][μ,ν], exact) && continue
                return "R: D.braiding[$a,$b,$c] at $((μ,ν))"
            end
            nothing
        end
    end

    # FusionBasis.leftDim_eq: p_a = φ_a dim X_a
    piv = nothing
    if isdefined(D, :pivotal)
        piv = true
        Pv = _SkeletalPaths(N)
        prog = meter(n, "P-symbols")
        for a in 1:n
            _progress_next!(prog)
            a′ = findfirst(x -> N[a,x,o] == 1 && N[x,a,o] == 1, 1:n)
            a′ === nothing && (piv = fail("pivotal: no dual label for $a"); break)
            φ = six_j_symbol(D,a,a′,a,a)[_lpath(Pv,a,a′,a,a,o,1,1), _rpath(Pv,a,a′,a,a,o,1,1)]
            _scalar_equal(K(D.pivotal[a]), φ * K(dim(X[a])), exact) && continue
            piv = fail("pivotal: D.pivotal[$a] ≠ φ_a dim X_a")
            break
        end
        _progress_done(prog, piv)
    end

    SkeletonCertificate(exact, semisimple, scalar, disjoint, complete, multiplicities, true, o,
                        normalized, Fok, R, piv, failures)
end

"""
    is_certified(c::SkeletonCertificate)

Return `true` if all hypotheses recorded in `c` hold, where `R` and
`pivotal` are only required when present. If `c.exact` is `false`, the
equations were tested only to the working precision.
"""
is_certified(c::SkeletonCertificate) =
    c.semisimple && c.scalar && c.disjoint && c.complete && c.multiplicities && c.basis &&
        c.unit !== nothing && c.normalized && c.F && c.R !== false && c.pivotal !== false

function Base.show(io::IO, ::MIME"text/plain", c::SkeletonCertificate)
    mark(b) = b === nothing ? "–" : b ? "✓" : "✗"
    println(io, "Skeleton certificate: ", is_certified(c) ? "certified" : "not certified",
            c.exact ? "" : " (to working precision)")
    println(io, "  semisimple ", mark(c.semisimple), ", End scalar ", mark(c.scalar), ", Hom = 0 ", mark(c.disjoint),
            ", complete ", mark(c.complete), ", multiplicities ", mark(c.multiplicities))
    println(io, "  fusion basis ", mark(c.basis), ", unit ", mark(c.unit !== nothing),
            ", normalized ", mark(c.normalized))
    print(io, "  F ", mark(c.F), ", R ", mark(c.R), ", pivotal ", mark(c.pivotal))
    for s in c.failures
        print(io, "\n  failed: ", s)
    end
end

Base.show(io::IO, c::SkeletonCertificate) =
    print(io, "SkeletonCertificate(", is_certified(c) ? "certified" : "not certified", ")")

# Whether the P-symbols C.pivotal define a pivotal structure, and whether it is
# spherical, decided by the criteria of the Lean declarations
# TensorCategory.SkeletalData.Cat.pivotalEquiv and TensorCategory.isSpherical_iff:
# the P-symbols are nonzero and solve the pivotal equations, and
# p_a² [F^{a'aa'}_{a'}]_{11} = [F^{aa'a}_a]_{11} for all labels a. The criteria
# assume that the F-symbols satisfy the pentagon equations; the unit
# normalization and rigidity are checked here. Returns `nothing` if they fail,
# and the pair (pivotal, spherical) otherwise.
function _skeletal_pivotal_status(C::SkeletalCategory)
    K = base_ring(C)
    exact = !_is_numeric_field(K)
    n = rank(C)
    N = C.tensor_product
    F(a,b,c,d) = six_j_symbol(C, a, b, c, d)
    o = count(!iszero, C.one) == 1 && sum(C.one) == 1 ? findfirst(==(1), C.one) : nothing
    o === nothing && return nothing
    for b in 1:n, c in 1:n
        N[o,b,c] == N[b,o,c] == (b == c ? 1 : 0) || return nothing
    end
    for a in 1:n, b in 1:n, c in 1:n, d in 1:n
        o ∈ (a,b,c) || continue
        M = F(a,b,c,d)
        all(_scalar_equal(M[i,j], i == j ? one(K) : zero(K), exact)
            for i in 1:number_of_rows(M), j in 1:number_of_columns(M)) || return nothing
    end
    P = _SkeletalPaths(N)
    through_unit(a, b, c, d) = [F(a,b,c,d)[_lpath(P,a,b,c,d,o,μ,ν), _rpath(P,a,b,c,d,o,ρ,σ)]
        for μ in 1:N[a,b,o], ν in 1:N[o,c,d], ρ in 1:N[b,c,o], σ in 1:N[a,o,d]]
    duals = Int[]
    for a in 1:n
        a′ = findfirst(x -> N[a,x,o] == 1 && N[x,a,o] == 1 &&
            all(y -> _scalar_nonzero(y, exact), through_unit(a,x,a,a)) &&
            all(y -> _scalar_nonzero(y, exact), through_unit(x,a,x,x)), 1:n)
        a′ === nothing && return nothing
        push!(duals, a′)
    end
    isdefined(C, :pivotal) && length(C.pivotal) == n || return (false, false)
    p = K.(C.pivotal)
    all(x -> _scalar_nonzero(x, exact), p) || return (false, false)
    all(((a,b,c),) -> _skeletal_pivotal_equations(F, N, P, o, duals, p, exact, a, b, c) === nothing,
        Iterators.product(1:n, 1:n, 1:n)) || return (false, false)
    φ(a) = F(a,duals[a],a,a)[_lpath(P,a,duals[a],a,a,o,1,1), _rpath(P,a,duals[a],a,a,o,1,1)]
    return (true, all(a -> _scalar_equal(p[a]^2 * φ(duals[a]), φ(a), exact), 1:n))
end
