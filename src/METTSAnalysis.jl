"""
    METTSAnalysis

Statistical analysis of Markov chains from METTS simulations: pruning of thermalization
and takeoffs, autocorrelation, error estimates from one or several chains, and MBAR
reweighting of re-evolved product states.

All functions take plain arrays whose last dimension is the sample (the METTS step). A
chain is a vector, a set of chains a vector of vectors of any lengths.
"""
module METTSAnalysis

using HDF5
using Random
using Statistics
using TOML

export read_observable
export autocorrelation
export prune, prune_analysis, save_pruning, load_pruning
export thin
export estimate

include("io.jl")
include("autocorrelation.jl")
include("pruning.jl")
include("thinning.jl")
include("estimate.jl")

"""
    prune_analysis(chains; labels, files=nothing, save=nothing, prompt=true, kwargs...)
        -> Vector{UnitRange{Int}}

Plot the chains of a control observable with the ranges [`prune`](@ref) proposes, ask
whether to keep the proposal, and return the final ranges. Needs a Makie backend: load
GLMakie for a window with zoom and pan, or CairoMakie to write a file.

The figure has one panel per chain, in columns of at most five. Kept samples are green
circles on a light green background, samples thrown away are red crosses. Samples far
above the others, as after a takeoff, are outside the frame and are drawn as upward
triangles at its top edge. Blue lines
are the levels of the plateaus. The dashed line is the mean of the kept samples of all
chains and the grey band around it their standard deviation. The last row shows
all chains in one panel, the kept samples of each in its own colour, and next to it the
autocorrelation function of the kept samples on a logarithmic scale, together with the
exponential decay that has the same autocorrelation time, the summation window and the
noise level. If the measured points stay above the exponential, the autocorrelation time
is underestimated.

The terminal then asks `pruning OK?`. Enter, or `yes`, accepts the proposal. After `no`
every chain is listed with its proposed range: Enter accepts it, `10:60` sets another
range, `none` drops the chain. The figure follows the answers.

# Keywords

- `labels`: a name for every chain, shown in the figure. Default: their numbers.
- `files`: one TOML file per chain that its final range is written to (see
  [`save_pruning`](@ref)). Existing files are overwritten.
- `save`: a file the figure is written to instead of being displayed.
- `prompt = true`: with `false` nothing is asked and the proposal is returned.
- `kwargs`: `penalty`, `minlen`, `support` and `takeoff` of [`prune`](@ref).

# Example
```julia
using GLMakie
E = read_observable.(runs, "energy")
p = prune_analysis(E; labels=basename.(runs), files=replace.(runs, ".h5" => ".toml"))
```
"""
function prune_analysis end

function __init__()
    Base.Experimental.register_error_hint(MethodError) do io, exc, argtypes, kwargs
        exc.f === prune_analysis && isempty(methods(prune_analysis)) &&
            print(io, "\n`prune_analysis` needs a Makie backend: load GLMakie (a window with zoom and pan) or CairoMakie (figure files) first.")
    end
end

end
