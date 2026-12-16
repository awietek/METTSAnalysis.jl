"""
    thin(ranges, tau; nmax=nothing) -> Vector{Vector{Int}}

Steps of every chain that are far enough apart to be treated as independent, e.g. to
pick the product states that are evolved again for MBAR. Within `ranges`, one range of
steps per chain (see [`prune`](@ref)), every `ceil(2 tau)`-th step is taken, counted back
from the end of the range, with `tau` the autocorrelation time (see
[`autocorrelation`](@ref)). `nmax` limits the number of steps per chain by taking them
further apart.

# Example
```julia
p = prune(E)
steps = thin(p, autocorrelation(E, p).tau; nmax=250)
```
"""
function thin(ranges::AbstractVector{<:AbstractUnitRange{<:Integer}}, tau::Real;
              nmax::Union{Nothing,Integer}=nothing)
    return map(ranges) do r
        step = max(1, ceil(Int, 2 * tau))
        nmax === nothing || (step = max(step, cld(length(r), nmax)))
        collect(reverse(last(r):-step:first(r)))
    end
end
