# the samples `ranges[c]` of every chain; the sample is the last dimension
function _kept(chains, ranges)
    length(chains) == length(ranges) ||
        throw(ArgumentError("got $(length(chains)) chains but $(length(ranges)) ranges"))
    return [selectdim(c, ndims(c), r) for (c, r) in zip(chains, ranges)]
end

"""
    autocorrelation(chains) -> (; tau, dtau, window, rho)
    autocorrelation(chains, ranges)

Integrated autocorrelation time of one chain (a vector) or of several chains of the same
observable (a vector of vectors, of any lengths). `ranges` restricts every chain to the
given samples, e.g. those kept by pruning.

The autocovariance is pooled over the chains, so that many short chains still give one
usable estimate, and `tau = 1/2 + Σ_{t=1}^{W} rho(t)`.
The sum is taken over pairs of neighbouring lags and stops before the first pair with
`rho(2k) + rho(2k+1) ≤ 0`. For a Markov chain with detailed balance these pair sums are
positive, so a negative one means that only noise is left [1]. Unlike a window of a few
`tau`, this follows a slow tail of the autocorrelation function as far as it is resolved.
Returned are

- `tau`: the autocorrelation time
- `dtau`: its statistical error, `tau * sqrt(2(2W + 1) / n)` for `n` samples [2]. It
  measures the noise summed up within the window, not a tail that was cut off, and is a
  guide rather than an exact error. The error of a mean is known to about `dtau / 2tau`.
- `window`: the summation window `W`, the last lag that is summed
- `rho`: the autocorrelation function, `rho[t + 1]` at lag `t`

# Convention
Independent samples have `tau = 1/2`, not 1. The variance of a mean of `n` samples is
`2tau` times that of independent samples, `err = σ sqrt(2tau / n)`, and the effective
number of independent samples is `n / 2tau`. `tau` is never returned below `1/2`, so an
error is never smaller than that of independent samples.

# Example
```julia
ac = autocorrelation([E1, E2, E3])
ac.tau, ac.dtau
```

# References
[1] C. J. Geyer, Practical Markov chain Monte Carlo, Statistical Science 7, 473 (1992).
[2] N. Madras and A. D. Sokal, The pivot algorithm, J. Stat. Phys. 50, 109 (1988).
"""
function autocorrelation(chains::AbstractVector{<:AbstractVector{<:Real}})
    n = sum(length, chains; init=0)
    mu = n > 0 ? sum(sum, chains) / n : 0.0
    return _autocorrelation([x .- mu for x in chains])
end

autocorrelation(x::AbstractVector{<:Real}) = autocorrelation([x])
autocorrelation(chains, ranges) = autocorrelation(_kept(chains, ranges))

# the same for series that are already centred
function _autocorrelation(chains)
    n = sum(length, chains; init=0)
    c0 = n > 0 ? sum(x -> sum(abs2, x), chains) / n : 0.0
    (n < 2 || c0 == 0) &&
        return (; tau=0.5, dtau=NaN, window=0, rho=[1.0])

    rho = [1.0]
    tau = -0.5                              # tau = -1/2 + the sum of the pairs
    window = 0
    found = false
    for t in 1:(maximum(length, chains) - 1)
        num, cnt = 0.0, 0
        for x in chains
            m = length(x) - t
            m > 0 || continue
            for i in 1:m
                num += x[i] * x[i+t]
            end
            cnt += m
        end
        push!(rho, num / cnt / c0)
        if found
            t >= max(3 * window, 10) && break   # a tail beyond the window, for plots
        elseif isodd(t)
            pair = rho[t] + rho[t+1]            # lags t - 1 and t
            pair > 0 ? (tau += pair; window = t) : (found = true)
        end
    end
    tau = max(tau, 0.5)
    return (; tau, dtau=tau * sqrt(2 * (2 * window + 1) / n), window, rho)
end
