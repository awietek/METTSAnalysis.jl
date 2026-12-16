module METTSAnalysisMakieExt

using METTSAnalysis
using Makie
using Statistics: mean
import METTSAnalysis: prune_analysis

_text(r) = isempty(r) ? "none" : "$(first(r)):$(last(r))"
_savefig(path, fig) = Makie.save(path, fig)

# "mean ± err" with the error rounded to two significant digits
function _pm(mean, err)
    digits = err > 0 ? max(0, 1 - floor(Int, log10(err))) : 5
    return "$(round(mean; digits)) ± $(round(err; digits))"
end

function prune_analysis(chains::AbstractVector{<:AbstractVector{<:Real}};
                        labels=string.(eachindex(chains)), files=nothing, save=nothing,
                        prompt::Bool=true, kwargs...)
    length(labels) == length(chains) ||
        throw(ArgumentError("got $(length(chains)) chains but $(length(labels)) labels"))
    files === nothing || (files isa AbstractVector && length(files) == length(chains)) ||
        throw(ArgumentError("`files` must be a vector with one file name for each of the $(length(chains)) chains"))
    r = METTSAnalysis._prune(chains; kwargs...)
    ranges = Observable(collect(UnitRange{Int}, r.ranges))
    fig = _figure(chains, labels, r, ranges)
    save === nothing ? display(fig) : _savefig(save, fig)
    if prompt && !_ok()
        println("Enter accepts the range in brackets, `10:60` sets another one, `none` drops the chain.")
        for i in eachindex(chains)
            ranges[][i] = _ask(labels[i], ranges[][i], length(chains[i]))
            notify(ranges)
        end
        save === nothing || _savefig(save, fig)
    end
    files === nothing || save_pruning.(files, ranges[])
    return ranges[]
end

# ask whether the proposal is accepted; an empty answer is yes
function _ok()
    while true
        print("pruning OK? [yes]: ")
        answer = lowercase(strip(readline()))
        answer in ("", "y", "yes") && return true
        answer in ("n", "no") && return false
        println("  please answer yes or no")
    end
end

# ask for the range of one chain until the answer is valid; an empty answer keeps the proposal
function _ask(label, proposal, n)
    while true
        print("$label [$(_text(proposal))]: ")
        answer = strip(readline())
        isempty(answer) && return proposal
        answer == "none" && return 1:0
        m = match(r"^(\d+)\s*:\s*(\d+)$", answer)
        if m !== nothing
            a, b = parse(Int, m[1]), parse(Int, m[2])
            1 <= a <= b <= n && return a:b
        end
        println("  not a range within 1:$n")
    end
end

function _figure(chains, labels, r, ranges)
    k = length(chains)
    # At most five chains below one another; more chains go into further columns, filled
    # from top to bottom. The figure fits on a screen of 1920 x 1080 pixels.
    ncols = max(1, cld(k, 5))
    nrows = cld(k, ncols)
    fig = Figure(size=(clamp(450 * ncols + 450, 900, 1800), min(160 * (nrows + 1) + 30, 950)))

    # The frame holds every sample up to the end of the proposed range of its chain.
    # Later samples above it (a takeoff) are drawn at its top edge.
    shown = reduce(vcat, [x[1:(isempty(p) ? 0 : last(p))] for (x, p) in zip(chains, r.ranges)]; init=Float64[])
    isempty(shown) && (shown = reduce(vcat, chains; init=Float64[]))
    lo, hi = isempty(shown) ? (0.0, 1.0) : (minimum(minimum, filter(!isempty, chains)), maximum(shown))
    pad = hi > lo ? 0.05 * (hi - lo) : 1.0
    top = hi + 0.6 * pad

    # The mean of the kept samples of all chains as a dashed line, and their standard
    # deviation as a band around it, in every panel. Hidden while nothing is kept.
    est = lift(rs -> METTSAnalysis._estimate(METTSAnalysis._kept(chains, rs)), ranges)
    sigma(e) = e.err * sqrt(e.n / (2 * e.tau))      # err = sigma * sqrt(2 tau / n)
    known = lift(e -> isfinite(e.mean) && isfinite(e.err), est)
    centre = lift(e -> isfinite(e.mean) ? e.mean : 0.0, est)
    below = lift((e, ok) -> ok ? e.mean - sigma(e) : 0.0, est, known)
    above = lift((e, ok) -> ok ? e.mean + sigma(e) : 0.0, est, known)
    function estimate!(ax)
        hspan!(ax, below, above; color=(:black, 0.12), visible=known)
        hlines!(ax, centre; color=:black, linestyle=:dash, visible=known)
    end

    axes = Axis[]
    for (i, x) in enumerate(chains)
        y = min.(x, top)
        steps = 1:length(x)
        col = cld(i, nrows)
        row = i - (col - 1) * nrows
        # every column of chains spans two columns of the grid, so that the two panels of
        # the last row can share its width half and half
        ax = Axis(fig[row, (2col-1):(2col)]; titlealign=:left, titlesize=13,
                  title=lift(rs -> "$(labels[i]): kept $(_text(rs[i])) of $(length(x))", ranges),
                  xlabel=(row == nrows || i == k) ? "step" : "",
                  yticklabelsvisible=col == 1)      # the energy axis is the same in all panels
        push!(axes, ax)
        vspan!(ax, lift(rs -> first(rs[i]) - 0.5, ranges), lift(rs -> last(rs[i]) + 0.5, ranges);
               color=(:green, 0.12))
        lines!(ax, steps, y; color=(:gray, 0.6), linewidth=1)
        for p in r.plateaus[i]
            level = isempty(p) ? NaN : mean(view(x, p))
            level <= hi && lines!(ax, [first(p) - 0.5, last(p) + 0.5], [level, level]; color=:dodgerblue, linewidth=2)
        end
        estimate!(ax)
        off = x .> top                  # samples above the frame
        scatter!(ax, lift(rs -> Point2f[Point2f(s, y[s]) for s in steps if !off[s] && !(s in rs[i])], ranges);
                 marker=:xcross, color=:red, markersize=7)
        scatter!(ax, lift(rs -> Point2f[Point2f(s, y[s]) for s in rs[i] if !off[s]], ranges);
                 marker=:circle, color=:transparent, strokecolor=:green, strokewidth=1.5, markersize=7)
        # those above the frame are upward triangles at its top edge, red if thrown away
        # and green if kept
        scatter!(ax, lift(rs -> Point2f[Point2f(s, top) for s in steps if off[s] && !(s in rs[i])], ranges);
                 marker=:utriangle, color=:red, markersize=9)
        scatter!(ax, lift(rs -> Point2f[Point2f(s, top) for s in rs[i] if off[s]], ranges);
                 marker=:utriangle, color=:green, markersize=9)
        ylims!(ax, lo - pad, hi + pad)
    end

    # The last row: all chains in one panel on the left, the autocorrelation function on
    # the right.
    overview = Axis(fig[nrows+1, 1:ncols]; titlealign=:left, titlesize=13, xlabel="step",
                    title=lift(est, known) do e, ok
                        ok || return "all chains: nothing kept"
                        "all chains: mean = $(_pm(e.mean, e.err)), standard deviation = $(round(sigma(e); sigdigits=2))"
                    end)
    colors = Makie.wong_colors()
    for (i, x) in enumerate(chains)
        y = min.(x, top)
        lines!(overview, 1:length(x), y; color=(:gray, 0.35), linewidth=1)
        scatterlines!(overview, lift(rs -> Point2f[Point2f(s, y[s]) for s in rs[i]], ranges);
                      color=colors[mod1(i, length(colors))], linewidth=1.5, markersize=4)
    end
    estimate!(overview)
    ylims!(overview, lo - pad, hi + pad)
    push!(axes, overview)
    length(axes) > 1 && linkyaxes!(axes...)

    # Autocorrelation function of the kept samples on a logarithmic scale, where an
    # exponential decay is a straight line. Values below the frame, among them the
    # negative ones, are not drawn; they are below the noise level 1 / sqrt(n).
    ac = lift(rs -> (; autocorrelation(chains, rs)..., n=sum(length, rs; init=0)), ranges)
    noise(a) = 1 / sqrt(max(a.n, 1))
    bottom(a) = 0.3 * noise(a)
    ax = Axis(fig[nrows+1, (ncols+1):(2ncols)]; titlealign=:left, titlesize=13, xlabel="lag (steps)", ylabel="autocorrelation",
              yscale=log10,
              title=lift(ac) do a
                  "tau = $(round(a.tau; digits=2)) ± $(round(a.dtau; digits=2)) " *
                  "(window $(a.window), $(a.n) kept samples)"
              end)
    # the exponential decay rho(t) = q^t whose integrated autocorrelation time is tau:
    # 1/2 + q / (1 - q) = tau
    lines!(ax, lift(ac) do a
               q = (2 * a.tau - 1) / (2 * a.tau + 1)
               Point2f[Point2f(t, q^t) for t in 0:(length(a.rho)-1) if q^t > bottom(a)]
           end; color=:dodgerblue, linewidth=2, label="exponential decay with the same tau")
    scatter!(ax, lift(a -> Point2f[Point2f(t - 1, a.rho[t]) for t in eachindex(a.rho) if a.rho[t] > bottom(a)], ac);
             color=:black, markersize=8, label="measured")
    hlines!(ax, lift(noise, ac); color=:gray, linestyle=:dot, label="noise level")
    vlines!(ax, lift(a -> a.window, ac); color=:red, linestyle=:dash, label="summation window")
    Legend(fig[nrows+2, (ncols+1):(2ncols)], ax; orientation=:horizontal, nbanks=2, framevisible=false, labelsize=11,
           tellwidth=false, tellheight=true)
    frame(a) = (xlims!(ax, -0.5, length(a.rho) - 0.5); ylims!(ax, bottom(a), 1.5))
    frame(ac[])
    on(frame, ac)
    return fig
end

end
