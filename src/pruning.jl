"""
    prune(chains; penalty=1.5, minlen=1, support=0.1, takeoff=100) -> Vector{UnitRange{Int}}

The samples to keep of every chain of a control observable, usually the energy: one
range `start:stop` per chain, empty if the chain is dropped. What comes before `start`
is thermalization, what comes after `stop` is a takeoff.

`chains` are the time series of one simulation setup: the same model parameters,
temperature and imaginary-time evolution parameters, differing only in the random seed.
They are compared with each other, so chains of different setups must not be mixed.

A METTS chain does not always relax smoothly. It can sit on a plateau of too high energy
for many steps before it drops to the next one, and it can take off: the chain jumps to
a plateau of much higher energy, where it usually stays. A likely origin of takeoffs is
that a truncated matrix product state keeps a tail of high-energy weight [1]. The
collapse can then sample a product state that is too hot, and the chain does not find
its way back.

# Method

1. Every chain is cut into plateaus: stretches of consecutive steps that fluctuate
   around a constant level.
2. The thermal level is the lowest level that enough samples of all chains sit at. Both
   a plateau during thermalization from a hot start and a takeoff are too high in
   energy, so the lowest well-populated level is the physical one.
3. A chain is kept from its first plateau at the thermal level on.
4. It is kept up to its first takeoff: a plateau far above the thermal level (see
   `takeoff`). Plateaus that are off the thermal level by less are kept, as those of a
   chain that switches between a ground state and a gapped excited state.

A chain that never reaches the thermal level is dropped. That a chain is stuck on a
plateau can only be seen by comparing it with other chains: if all chains are stuck on
the same one, it goes unnoticed. If the chains start below the thermal level, e.g. from
a ground state, and stay there for long, the start is taken for the thermal level and is
kept. A thermalization that shifts the observable by less than its scatter over a few
tens of steps is not found either. Look at the result before using it, and set the
ranges by hand where needed (see [`prune_analysis`](@ref)).

With too few data nothing is pruned: if the chains have fewer than 20 steps in total, or
none of them has at least 10 steps, a warning is issued and every chain is returned in
full, `1:n`. Thermalization and takeoffs are then still in the data.

# Keywords

- `penalty = 1.5`: how reluctant step 1 is to see a change of level. Two neighbouring
  plateaus are told apart only if their levels differ by more than
  `sqrt(2 penalty log(n))` standard errors, with `n` the length of the chain; that is
  4.0 standard errors for 200 steps. The standard errors account for the autocorrelation
  of the fluctuations. A larger value gives fewer, longer plateaus, so that small
  changes of level are missed. A smaller value cuts a healthy chain into plateaus that
  are only fluctuations.
- `minlen = 1`: the least number of steps of a plateau. With the default a single step
  that is far off the levels around it is a plateau of its own. With a larger value
  shorter excursions do not form a plateau: they stay part of a neighbouring one and
  shift its level.
- `support = 0.1`: the fraction of all samples of all chains that must sit at a level
  for it to qualify as the thermal level in step 2. It keeps a short stretch that
  happens to fluctuate downwards from being taken for the thermal level. If less than
  this fraction of the data is thermalized, a higher level is taken instead.
- `takeoff = 100`: how far above the thermal level a plateau must lie to be a takeoff
  in step 4, in units of the fluctuations of a single step (their standard deviation
  times `sqrt(2 tau)`, see [`autocorrelation`](@ref)). In the data this was chosen on, a
  takeoff is at about 1500, the steps of a thermalization are at about 10 and a gapped
  excited level is at about 30.

# References

[1] J. M. Silvester, G. Carleo, and S. R. White, "Unusual energy spectra of matrix
product states", Phys. Rev. Lett. 134, 126503 (2025), arXiv:2408.13616.

# Example
```julia
E = read_observable.(files, "energy")
p = prune(E)
estimate(E, p)
```
"""
prune(chains::AbstractVector{<:AbstractVector{<:Real}}; kwargs...) = _prune(chains; kwargs...).ranges
prune(x::AbstractVector{<:Real}; kwargs...) = only(prune([x]; kwargs...))

# `prune` with what it found on the way: the plateaus of every chain, the thermal level,
# and the variance `v` of a sample, so that a plateau of `n` samples has the error
# sqrt(v / n)
function _prune(chains; penalty::Real=1.5, minlen::Integer=1, support::Real=0.1, takeoff::Real=100)
    total, longest = sum(length, chains; init=0), maximum(length, chains; init=0)
    if total < 20 || longest < 10
        @warn "Too few data to prune: $(length(chains)) chain(s) with $total steps in total, the longest has $longest steps (needed: 20 steps in total and a chain of at least 10). All steps of every chain are returned. Thermalization and takeoffs have not been removed; inspect the series and choose the ranges by hand."
        return (; ranges=[1:length(x) for x in chains], plateaus=[[1:length(x)] for x in chains],
                level=NaN, v=NaN)
    end
    plateaus, v = _plateaus(chains, penalty, minlen)
    z = sqrt(2 * penalty * log(max(2, maximum(length, chains; init=0))))
    level, err = _reference(chains, plateaus, v, z, support)
    ranges = map(zip(chains, plateaus)) do (x, ps)
        levels = [isempty(p) ? NaN : mean(view(x, p)) for p in ps]
        # from the first plateau at the thermal level ...
        i = findfirst(k -> abs(levels[k] - level) <= z * hypot(sqrt(v / length(ps[k])), err), eachindex(ps))
        i === nothing && return 1:0
        # ... up to the first takeoff after it
        j = something(findnext(>(level + takeoff * sqrt(v)), levels, i), length(ps) + 1) - 1
        first(ps[i]):last(ps[j])
    end
    return (; ranges, plateaus, level, v)
end

# Size of the step-to-step fluctuations, from the median of |x[i+1] - x[i]| over all
# chains. A jump between plateaus changes a single difference and a noisy minority of
# samples (a takeoff) only a minority of them, so neither moves the median much.
function _noise(chains)
    d = reduce(vcat, [abs.(diff(x)) for x in chains]; init=Float64[])
    isempty(d) && return 0.0
    s = 1.4826 * median(d) / sqrt(2)
    return s > 0 ? s : sqrt(sum(abs2, d) / length(d) / 2)
end

# The cut of x into plateaus of at least `minlen` samples that minimises the squared
# deviations from the plateau means plus `beta` for every additional plateau.
function _segments(x, beta, minlen)
    n = length(x)
    n < 2 * minlen && return [1:n]
    x = float.(x) .- median(x)
    s1, s2 = cumsum(x), cumsum(abs2.(x))
    cost(a, b) = a == 1 ? s2[b] - s1[b]^2 / b :
                 s2[b] - s2[a-1] - (s1[b] - s1[a-1])^2 / (b - a + 1)
    best = fill(Inf, n)                 # least cost of x[1:t]
    prev = zeros(Int, n)                # end of the plateau before the last one
    for t in minlen:n
        best[t] = cost(1, t)
        for s in minlen:(t - minlen)
            c = best[s] + beta + cost(s + 1, t)
            if c < best[t]
                best[t], prev[t] = c, s
            end
        end
    end
    segments = UnitRange{Int}[]
    t = n
    while t > 0
        pushfirst!(segments, (prev[t] + 1):t)
        t = prev[t]
    end
    return segments
end

# Variance of a sample around its plateau, times 2 tau: a plateau of n samples then has
# the error sqrt(v / n). The scatter is the median over all samples of the scatter of
# their plateau, and tau is pooled from the fluctuations of every plateau in units of its
# own scatter. So a noisy minority of plateaus (a takeoff) dominates neither.
function _variance(chains, plateaus)
    pieces, scatter = Vector{Float64}[], Float64[]
    for (x, ps) in zip(chains, plateaus), p in ps
        length(p) < 2 && continue
        r = x[p] .- mean(view(x, p))
        s = sqrt(sum(abs2, r) / (length(p) - 1))
        s > 0 || continue
        push!(pieces, r ./ s)
        push!(scatter, s)
    end
    isempty(pieces) && return 0.0
    order = sortperm(scatter)
    samples = cumsum(length.(pieces)[order])
    s = scatter[order][findfirst(>=(samples[end] / 2), samples)]
    return s^2 * 2 * _autocorrelation(pieces).tau
end

# The plateaus of every chain. The cut needs the variance `v`, which needs the plateaus:
# start from uncorrelated fluctuations and repeat until the plateaus no longer change.
function _plateaus(chains, penalty, minlen)
    cut(v) = [_segments(x, 2 * penalty * v * log(max(length(x), 2)), minlen) for x in chains]
    v = _noise(chains)^2
    plateaus = cut(v)
    for _ in 1:10
        v = _variance(chains, plateaus)
        new = cut(v)
        new == plateaus && break
        plateaus = new
    end
    return plateaus, v
end

# Thermal level and its error: the lowest level that enough samples of all chains sit at.
function _reference(chains, plateaus, v, z, support)
    levels = [(level=mean(view(x, p)), n=length(p))
              for (x, ps) in zip(chains, plateaus) for p in ps if !isempty(p)]
    isempty(levels) && return NaN, NaN
    total = sum(a -> a.n, levels)
    for a in sort(levels; by=a -> a.level)
        group = filter(b -> abs(a.level - b.level) <= z * sqrt(v / a.n + v / b.n), levels)
        n = sum(b -> b.n, group)
        n >= support * total && return sum(b -> b.level * b.n, group) / n, sqrt(v / n)
    end
    a = levels[argmax([a.n for a in levels])]       # no level has enough support: the longest plateau
    return a.level, sqrt(v / a.n)
end

"""
    save_pruning(file, range)
    load_pruning(file) -> UnitRange{Int}

Write the kept range of one chain (see [`prune`](@ref)) to a TOML file and read it back.
There is one file per chain, and it holds two lines that can be edited by hand:

    start = 12
    end = 28

A dropped chain has `end < start`. An existing file is overwritten, and the directory of
the file is created if needed. For a set of chains, broadcast: `save_pruning.(files, p)`
and `load_pruning.(files)`.
"""
function save_pruning(file::AbstractString, range::AbstractUnitRange{<:Integer})
    mkpath(dirname(abspath(file)))
    write(file, "start = $(first(range))\nend = $(last(range))\n")
    return file
end

function load_pruning(file::AbstractString)
    d = TOML.parsefile(file)
    return Int(d["start"]):Int(d["end"])
end
