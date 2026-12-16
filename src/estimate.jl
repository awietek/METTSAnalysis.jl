"""
    estimate(chains) -> (; mean, err, err_between, tau, n)
    estimate(chains, ranges)

Mean and one-sigma statistical error of an observable from one chain or from several
independent chains (a vector of chains, of any lengths). `ranges` restricts every chain to
the given samples, e.g. those kept by pruning.

All samples of all chains are combined: `mean` is their average and

    err = σ sqrt(2 tau / n)

with their standard deviation `σ`, their number `n` and the autocorrelation time `tau`
pooled over the chains (see [`autocorrelation`](@ref)). Independent samples have
`tau = 1/2`, for which `err` is the usual `σ / sqrt(n)`.

`err_between` is a second estimate of the same error, from the scatter of the chain means
alone (`NaN` for a single chain). It is much less precise, with a relative uncertainty of
`1 / sqrt(2 (k - 1))` for `k` chains, and is not used for `err`. It serves as a test: if it
exceeds `err` by more than chance allows, a warning is issued. A chain is then not
thermalized, has taken off, or `tau` is underestimated, and `err` is not to be trusted.

For an observable with several components the chains are arrays whose last dimension is
the sample; every field of the result is then an array over the leading dimensions (and no
warning is issued).

# Example
```julia
est = estimate([E1, E2, E3])
est.mean, est.err
```
"""
function estimate(chains::AbstractVector{<:AbstractArray{<:Real}})
    isempty(chains) && throw(ArgumentError("no chains given"))
    lead = size(first(chains))[1:end-1]
    all(c -> size(c)[1:end-1] == lead, chains) ||
        throw(ArgumentError("the chains differ in the shape of the observable"))

    if isempty(lead)
        r = _estimate(chains)
        k = count(!isempty, chains)
        chi2 = (r.err_between / r.err)^2                 # reduced χ² of the chain means
        k > 1 && chi2 > 1 + 3 * sqrt(2 / (k - 1)) &&
            @warn "The means of the $k chains disagree beyond their errors (reduced χ² = $(round(chi2; digits=1))). Check the thermalization and pruning of each chain."
        return r
    end
    rs = [_estimate([view(c, i, :) for c in chains]) for i in CartesianIndices(lead)]
    fields = keys(first(rs))
    return NamedTuple{fields}(map(k -> map(r -> r[k], rs), fields))
end

estimate(x::AbstractArray{<:Real}) = estimate([x])
estimate(chains, ranges) = estimate(_kept(chains, ranges))

# one observable with a number per sample
function _estimate(chains)
    chains = filter(!isempty, chains)
    n = sum(length, chains; init=0)
    n == 0 && return (; mean=NaN, err=NaN, err_between=NaN, tau=NaN, n)
    mu = sum(sum, chains) / n
    centred = [x .- mu for x in chains]
    tau = _autocorrelation(centred).tau
    variance = sum(x -> sum(abs2, x), centred) / max(n - 1, 1)
    err = sqrt(variance * 2 * tau / n)
    # chain means weighted by length; unbiased for means with variance ∝ 1/length
    k = length(chains)
    between = k > 1 ? sqrt(sum(length(x) / n * (mean(x) - mu)^2 for x in chains) / (k - 1)) : NaN
    return (; mean=mu, err, err_between=between, tau, n)
end
