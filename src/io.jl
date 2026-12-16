"""
    read_observable(file, name) -> Array

Read the dataset `name` of an HDF5 file of a METTS chain, with the sample (METTS step) as
the last dimension: a vector for a number per step, an `(n, nsteps)` matrix for a vector
per step, and so on.

Works for METTS.jl checkpoints, which store `(size..., nsteps)`, and for files written
with Dumper, which store the step first in C order and therefore last as HDF5.jl reads
them. The leading length-1 dimension Dumper gives a number per step is dropped.

# Example
```julia
E = read_observable.(files, "energy")      # the chains of one temperature
```
"""
function read_observable(file::AbstractString, name::AbstractString)
    a = h5open(f -> read(f[name]), file, "r")
    return a isa AbstractMatrix && size(a, 1) == 1 ? vec(a) : a
end
