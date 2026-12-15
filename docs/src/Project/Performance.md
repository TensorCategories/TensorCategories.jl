# Performance

## Garbage collection

Computations over number fields, such as `skeletal_category` and `certify`,
create many short-lived field elements. Julia's garbage collector frees them,
and it stops all threads while it runs. With several threads its pauses can
take a large share of the time, and more threads do not shorten them.

If enough memory is available, switch the garbage collector off for a long
computation:

```julia
GC.enable(false)
try
    F = skeletal_category(Z)
finally
    GC.enable(true)
end
```

Nothing is freed before `GC.enable(true)`, so the memory used grows with the
length of the computation. For the center of $\mathrm{Rep}(S_4)$ over
$\mathbb{Q}(\zeta_3)$, `skeletal_category` then takes 44 s instead of 63 s with
one thread and 21 s instead of 28 s with eight
[threads](@ref center-threads), and uses 22 GiB of memory instead of 6–10 GiB.
