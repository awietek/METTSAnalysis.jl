# Walk through the temperatures of one dataset of the METTS library and choose, for
# every temperature, which steps of each chain to keep.
#
# For every temperature the energy series of all seeds at one bond dimension are shown
# together with the ranges `prune` proposes, and the terminal asks `pruning OK?`. Enter
# accepts the proposal. After `no` every chain is asked in turn: Enter accepts its range,
# `10:60` sets another one, `none` drops the chain.
#
# The range of every chain is saved to its own small TOML file in `example/pruning/`,
# under the path the chain has in the library. Existing files are overwritten.
#
# Needs an environment with GLMakie, METTSLibrary and METTSAnalysis.
#
#   export METTSLIBRARY_PATH=/path/to/mettslibrary
#   julia example/prune_library.jl
using GLMakie           # a window with zoom and pan
using METTSLibrary
using METTSAnalysis

# The dataset: model, project and lattice, the couplings of the Hamiltonian (T, Tp, U),
# the particle number n, and the bond dimension of the runs. The chains of one
# temperature must differ in the seed only: add further keywords (e.g. `tau = 0.5`) if
# the dataset holds runs that differ in other parameters.
# runs = ensembles(; model="Hubbard", project="wietek.hubbard.square.metts",
#                  lattice_name="square.op.nx.32.ny.4.hubbard", T=1.0, Tp=0.0, U=10.0, n=128,
#                  maxdim=2000)

runs = ensembles(; model="Hubbard", project="wietek.hubbard.square.metts",
                 lattice_name="square.op.nx.32.ny.4.hubbard", T=1.0, Tp=0.0, U=10.0, n=128,
                 maxdim=2000)

# runs = ensembles(model = "Heisenberg",
#                  project = "soares.j1j2.triangular",
#                  lattice_name = "triangular.L12.W6.YC.J1J2",
#                  J1 = 1,
#                  J2 = 0.5,
#                  maxdim = 2048)

# runs = ensembles(model = "tJ",
#                   project = "sinha.ttprime.cylinder",
#                   lattice_name = "square.L24.W4.cyl.ttpJ",
#                   J = 0.4,
#                   t = 1,
#                   t_prime = 0.2,
#                   n = 88)

out = joinpath(@__DIR__, "pruning")

# the library has one directory per temperature; sorted, they are in order of temperature
for dir in sort(unique(dirname(r["path"]) for r in runs))
    chains = sort(filter(r -> dirname(r["path"]) == dir, runs); by=r -> r["algorithm"]["seed"])
    T = round(1 / chains[1]["beta"]; sigdigits=6)
    E = [vec(load(r).observables["energy"]) for r in chains]

    println("\nT = $T")
    kept = prune_analysis(E; labels=["T = $T, seed $(r["algorithm"]["seed"])" for r in chains],
                          files=[joinpath(out, replace(r["path"], r"\.h5$" => ".prune.toml")) for r in chains])

    e = estimate(E, kept)
    println("energy = $(round(e.mean; digits=5)) ± $(round(e.err; digits=5))",
            " from $(e.n) of $(sum(length, E)) samples")
end
