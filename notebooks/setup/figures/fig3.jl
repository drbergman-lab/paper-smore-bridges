# Fig 3, the models and the data: one row per case; columns: where θ* is in the CM parameter space, the time course
# at θ*, the data's profile likelihoods, and the data's joint 95% confidence region.
#
# Provides `paper.modelsDataFigure`, which the Fig 3 notebook calls. Figure code only: skip it unless you want to
# change how Fig 3 looks.

"""
    modelsDataFigure(out_dir)

Draw Fig 3, the models and the data, from the tables of all four cases in `out_dir/plot/`, save it to
`out_dir/figures/` and return it.
"""
modelsDataFigure(out_dir) = fig3(figurePaths(out_dir))

############ internal helpers ############

# Fig 3 (the models and the data)
begin
    REP_COLOR = "#9cc3ee"     # replicates, as in panel a of the case figures
    SYNTHETIC_KEYS = ["round", "correlated", "k_unidentified"]
    repColumns(t) = [n for n in names(t) if occursin(r"^rep_\d+$", n)]

    # column a: the CM parameter space with the sampled grid and θ*; rows of the synthetic complex model show the other regimes' θ* faintly
    function drawWhereTheta(fig, R, paths, case)
        c = CASES[case]
        gp = readTable(paths.W, gridPointsFile(case))
        x, y = gp[!, c.xcol], gp[!, c.ycol]
        star(key) = (ds = readTable(paths.D[key], "data_side.csv"); Point2f(ds[1, c.ts[1]], ds[1, c.ts[2]]))
        mx, my = 0.06 * log10(maximum(x) / minimum(x)), 0.06 * (maximum(y) - minimum(y))
        xlim = (minimum(x) / 10^mx, maximum(x) * 10^mx)
        ylim = (minimum(y) - my, maximum(y) + my)
        xt = [v for v in c.xticks if xlim[1] <= v <= xlim[2]]
        ax = frameAxis(fig, R; limits = (xlim..., ylim...), xscale = log10, xticks = (xt, gFormat.(xt .* c.xmul)),
                       yticks = (c.yticks, gFormat.(c.yticks)), xlabel = c.xlabel, ylabel = c.ylabel_short,
                       xticksize = 2, yticksize = 2, yticklabelpad = 1.5)
        many = length(x) > 500
        scatter!(ax, x, y; marker = Circle, markersize = many ? 0.9 : 2.4, color = many ? (MUTED, 0.75) : MUTED)
        if case != "ABM"
            for key in SYNTHETIC_KEYS
                key == case && continue
                scatter!(ax, [star(key)]; marker = :star5, markersize = starSize(6.5), color = :white,
                         strokecolor = (INK, 0.3), strokewidth = 0.6)
            end
        end
        scatter!(ax, [star(case)]; marker = :star5, markersize = starSize(7.5), color = :white, strokecolor = INK,
                 strokewidth = 0.8)
        ax
    end

    # column b: the replicates at θ*, their mean ± SD at the observation times, and the SM fit to the data
    function drawTimeCourse(fig, R, paths, case)
        D = paths.D[case]
        ds = readTable(D, "data_side.csv")
        if case == "ABM"
            tr = readTable(D, "panel_a_trajectories.csv")
            tr = tr[tr.series .== "data", :]
            fit = readTable(D, "panel_a_sm_fit.csv")
            fx, fy, reps = fit.time, fit.sm_data, [tr[!, n] for n in repColumns(tr)]
        else
            cur = readTable(D, "data_curve.csv")
            fx, fy, reps = cur.time, cur.sm_fit, [ds[!, n] for n in repColumns(ds)]
        end
        ylim = (0.0, autoTop(vcat(reps..., fy, ds.mean .+ ds.rep_sd)))
        ax = openAxis(fig, R; limits = (0.0, 75.0, ylim...), xticks = [0, 24, 48, 72], xlabel = "time (h)",
                      ylabel = "cells", yticks = numberTicks(ylim..., rectHeight(R); vertical = true))
        for rep in reps
            case == "ABM" ? lines!(ax, tr.time, rep; color = REP_COLOR, linewidth = 0.7) :
                            scatter!(ax, ds.time, rep; marker = Circle, markersize = 2.6, color = REP_COLOR)
        end
        lines!(ax, fx, fy; color = INK, linewidth = 1.0)
        errorbars!(ax, ds.time, ds.mean, ds.rep_sd; color = DATA_COLOR, linewidth = 0.9, whiskerwidth = 4)
        scatter!(ax, ds.time, ds.mean; marker = :diamond, markersize = diamondSize(3), color = DATA_COLOR,
                 strokecolor = :white, strokewidth = 0.4)
        ax
    end

    # column c: the profile likelihoods of r and K, with the 95% cutoff. Each axis shows where the profile is
    # below 2.4 × the cutoff; a profile still below that at the end of the profile range (the prior range)
    # runs to that edge, which is drawn as a dotted line.
    function drawProfiles(fig, R, paths, case)
        pr = readTable(paths.D[case], "data_profiles.csv")
        cells = splitRect(R, 1, 2; wspace = 0.34)
        for (n, p) in enumerate(["r", "K"])
            A = cells[n]
            t = pr[pr.profile .== p, :]
            dev = 2 .* (t.reference_ll .- t.log_likelihood)
            cut = 2 * (t.reference_ll[1] - t.threshold[1])
            ymax = 2.4 * cut
            shown = findall(dev .<= ymax)
            at_edge = (first(shown) == 1, last(shown) == nrow(t))
            lo, hi = t.value[first(shown)], t.value[last(shown)]
            pad = 0.08 * (hi - lo)
            xlim = (lo - pad, hi + pad)
            ax = openAxis(fig, A; limits = (xlim..., 0.0, ymax), xlabel = p == "r" ? "r (1/h)" : "K (cells)",
                          ylabel = "−2 log LR", ylabelvisible = (n == 1), yticklabelsvisible = (n == 1),
                          xticks = numberTicks(xlim..., rectWidth(A)), yticks = numberTicks(0.0, ymax, rectHeight(A); vertical = true))
            hlines!(ax, cut; color = INK2, linewidth = 0.7, linestyle = DASH_425)
            for (side, edge) in zip(at_edge, (t.value[1], t.value[end]))
                side && vlines!(ax, edge; color = INK2, linewidth = 0.8, linestyle = DOTTED)
            end
            lines!(ax, t.value, dev; color = DATA_COLOR, linewidth = 1.0)
            figText(fig, (A.l + A.r) / 2, A.t + 2, "$p profile"; align = (:center, :bottom), color = INK2)
        end
    end

    # column d: the data's joint 95% confidence region, with the box of the profile CIs (dashed, no fill)
    function drawRegion(fig, R, paths, case)
        ds = readTable(paths.D[case], "data_side.csv")[1, :]
        g = readRegions(paths, case, ["mask_data"])
        step = max(1, length(g.K) ÷ 900)   # thin very tall masks for drawing only
        Ks = g.K[1:step:end]
        m = g.masks["mask_data"] .== 1
        rr, KK = g.r[vec(any(m; dims = 2))], g.K[vec(any(m; dims = 1))]
        box = (ds.box_r_lo, ds.box_r_hi, ds.box_K_lo, ds.box_K_hi)
        rlo, rhi = min(minimum(rr), box[1]), max(maximum(rr), box[2])
        Klo, Khi = min(minimum(KK), box[3]), max(maximum(KK), box[4])
        pr, pK = 0.08 * (rhi - rlo), 0.08 * (Khi - Klo)
        edge = (r = (rlo <= PRIOR_RANGE.r[1] + 1e-9, rhi >= PRIOR_RANGE.r[2] - 1e-9),
                K = (Klo <= PRIOR_RANGE.K[1] + 1e-6, Khi >= PRIOR_RANGE.K[2] - 1e-6))
        xlim = (rlo - pr, rhi + pr)
        ylim = (Klo - pK, Khi + pK)
        ax = frameAxis(fig, R; limits = (xlim..., ylim...), xlabel = "r (1/h)", ylabel = "K (cells)",
                       xticks = numberTicks(xlim..., rectWidth(R)), yticks = numberTicks(ylim..., rectHeight(R); vertical = true))
        _, py = dataToFigure(R, xlim, ylim)
        for (side, v) in zip(edge.r, PRIOR_RANGE.r)
            side && vlines!(ax, v; color = INK2, linewidth = 0.8, linestyle = DOTTED)
        end
        for (side, v) in zip(edge.K, PRIOR_RANGE.K)
            side && hlines!(ax, v; color = INK2, linewidth = 0.8, linestyle = DOTTED)
        end
        z = Float32.(m[:, 1:step:end])
        contourf!(ax, g.r, Ks, z; levels = [0.5, 1.5], colormap = [(DATA_COLOR, 0.2), (DATA_COLOR, 0.2)])
        contour!(ax, g.r, Ks, z; levels = [0.5], color = DATA_COLOR, linewidth = 0.8)
        lines!(ax, [box[1], box[2], box[2], box[1], box[1]], [box[3], box[3], box[4], box[4], box[3]];
               color = DATA_COLOR, linewidth = 0.9, linestyle = DASH_425)
        ax
    end

    # outline of the rectangle B = (l, b, r, t) with corners rounded to radius ρ, as a closed path
    function roundedRect(B, ρ; n = 8)
        arc(cx, cy, a0) = [Point2f(cx + ρ * cos(a), cy + ρ * sin(a)) for a in range(a0, a0 + π / 2; length = n)]
        p = vcat(arc(B.r - ρ, B.b + ρ, -π / 2), arc(B.r - ρ, B.t - ρ, 0.0), arc(B.l + ρ, B.t - ρ, π / 2), arc(B.l + ρ, B.b + ρ, π))
        push!(p, p[1])
    end

    # a group of rows: a thin rounded outline around B, unfilled, with its label inside the top-left corner
    function groupBox(fig, B, label)
        lines!(fig.scene, roundedRect(B, 4.0); color = MUTED, linewidth = 0.6, space = :pixel)
        figText(fig, B.l + 6, B.t - 4, label; align = (:left, :top), fontsize = FONT_PT + 0.5)
    end

    """
        fig3(paths)

    The models and the data: one row per case (round, correlated, K-unidentifiable, ABM); columns: where θ* is
    in the CM parameter space, the time course at θ*, the profile likelihoods of r and K, and the joint 95%
    confidence region with the box of profile CIs. One box groups the rows of the synthetic complex model
    (rows 1–3), another the agent-based model (row 4). Saves `fig3` (pdf and png) and returns the figure.
    """
    function fig3(paths)
        # vertical layout in points, from the top
        titles = 19.0                  # the column titles, above the upper box
        above, below = 16.0, 28.0      # box edge above a row's panels (room for the box label) and below them (axis labels)
        ch, gap = 77.5, 48.0           # panel height; gap between the rows inside a box
        between, legend = 9.0, 40.0    # gap between the two boxes; the legend, below the lower box
        h = titles + (above + 3ch + 2gap + below) + between + (above + ch + below) + legend
        fig = paperFigure(paths, WIDTH_PT, h) do fig
            w, _ = figureSize(fig)
            cols = splitRect(fractionRect(fig; left = 0.125, right = 0.985, top = 1, bottom = 0), 1, 4;
                             widths = [1, 1.05, 1.75, 1.05], wspace = 0.42)
            tops = h - titles - above .- [0, ch + gap, 2(ch + gap), 3ch + 2gap + below + between + above]
            cells = [(l = cols[c].l, b = tops[i] - ch, r = cols[c].r, t = tops[i]) for i in 1:4, c in 1:4]
            for (i, case) in enumerate(CASE_ORDER)
                drawWhereTheta(fig, cells[i, 1], paths, case)
                drawTimeCourse(fig, cells[i, 2], paths, case)
                drawProfiles(fig, cells[i, 3], paths, case)
                drawRegion(fig, cells[i, 4], paths, case)
                A = cells[i, 1]
                # row label; none for the ABM row, where it would repeat the box label
                case == "ABM" || figText(fig, A.l - 50, (A.b + A.t) / 2, CASES[case].name; rotation = pi / 2,
                                         align = (:center, :center), fontsize = FONT_PT + 0.5, font = :bold)
            end
            for (c, title) in enumerate(["where θ* is", "time course at θ*", "profile likelihoods", "confidence region"])
                panelLetter(fig, cells[1, c], string('a' + c - 1), title; dy = above + 5)
            end
            for (rows, label) in ((1:3, "synthetic complex model"), (4:4, "agent-based model"))
                groupBox(fig, (l = 3.0, b = cells[last(rows), 1].b - below, r = w - 3.0, t = cells[first(rows), 1].t + above), label)
            end
            # legend
            dataKey = [LineElement(color = DATA_COLOR, linewidth = 0.9, points = Point2f[(0.5, -0.3), (0.5, 1.3)]),
                       markerKey(:diamond, diamondSize(3), DATA_COLOR; strokecolor = :white, strokewidth = 0.4)]
            keys = Any[markerKey(Circle, 2.4, MUTED),
                       markerKey(:star5, starSize(7), :white; strokecolor = INK, strokewidth = 0.8),
                       markerKey(:star5, starSize(6.5), :white; strokecolor = (INK, 0.3), strokewidth = 0.6),
                       [markerKey(Circle, 2.6, REP_COLOR), lineKey(REP_COLOR; linewidth = 0.7)],
                       dataKey, lineKey(INK; linewidth = 1.0), lineKey(INK2; linewidth = 0.7, linestyle = DASH_425),
                       lineKey(INK2; linewidth = 0.8, linestyle = DOTTED),
                       patchKey((DATA_COLOR, 0.2); strokecolor = DATA_COLOR, strokewidth = 0.8),
                       lineKey(DATA_COLOR; linewidth = 0.9, linestyle = DASH_425)]
            labels = Any["grid point", "θ*", "other regimes' θ*", "replicates at θ*", "data, mean ± SD", "SM fit to the data",
                         "95% cutoff", "edge of the prior range", "joint 95% confidence region", "box of profile CIs"]
            legendAt(fig, 0.5 * w, 0.5 * FONT_PT, keys, labels; valign = :bottom, ncol = 4,
                     handlelength = 1.8, columnspacing = 1.4, labelspacing = 0.35)
        end
        saveFigure(paths, fig, "fig3")
    end
end;
