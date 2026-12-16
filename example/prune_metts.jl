# Walk through the temperatures of a METTS.jl simulation and choose, for every
# temperature, which steps of each chain to keep.
#
# The checkpoint files of METTS.jl are read directly. Here they are laid out as
#
#   <root>/T=<T>/maxm=<maxm>_tau=<tau>_cutoff=<cutoff>_seed=<seed>.h5
#
# and hold the energy of every step in the dataset `energy`.
#
# For every temperature the energy series of all seeds are shown together with the ranges
# `prune` proposes, and the terminal asks `pruning OK?`. Enter accepts the proposal. After
# `no` every chain is asked in turn: Enter accepts its range, `10:60` sets another one,
# `none` drops the chain.
#
# The range of every chain is saved to its own small TOML file in `example/pruning/`.
# Existing files are overwritten.
#
# Needs an environment with GLMakie and METTSAnalysis.
#
#   julia example/prune_metts.jl
using GLMakie           # a window: scroll to zoom, right mouse button to pan
using METTSAnalysis

# the simulation: Hubbard model on a kagome cylinder, one directory per temperature
root = joinpath(homedir(), "Research/Projects/kagome.hubbard/metts/outfiles",
                "kagome.YC4.L.8.W.2.t1t2v1v2", "U=8.000_t1=1.000_t2=0.000_V1=0.000_V2=0.000", "n=48")

# the chains of one temperature must differ in the seed only
setup = "maxm=2000_tau=0.200_cutoff=1.0e-08"

out = joinpath(@__DIR__, "pruning", "kagome")

temperature(dir) = parse(Float64, replace(dir, "T=" => ""))
seed(file) = parse(Int, match(r"seed=(\d+)", file)[1])

for dir in sort(filter(startswith("T="), readdir(root)); by=temperature)
    files = sort(filter(f -> startswith(f, setup) && endswith(f, ".h5"), readdir(joinpath(root, dir))); by=seed)
    isempty(files) && continue
    E = [read_observable(joinpath(root, dir, f), "energy") for f in files]

    println("\n$dir")
    kept = prune_analysis(E; labels=["$dir, seed $(seed(f))" for f in files],
                          files=[joinpath(out, dir, replace(f, r"\.h5$" => ".prune.toml")) for f in files])

    e = estimate(E, kept)
    println("energy = $(round(e.mean; digits=5)) ± $(round(e.err; digits=5))",
            " from $(e.n) of $(sum(length, E)) samples")
end
