# Fig 8, the summary across the four cases: a, the Jaccard index with direct calibration after each stage; b, the CR
# overlap score against direct-calibration χ²; c, Δχ² of the accepted sets.
#
# Provides `paper.summaryFigure`, which the summary notebook calls. Figure code only: skip it unless you want to
# change how Fig 8 looks.

"""
    summaryFigure(out_dir)

Draw Fig 8, the summary across the four cases, from their tables in `out_dir/plot/`, save it to
`out_dir/figures/` and return it.
"""
summaryFigure(out_dir) = fig8(figurePaths(out_dir))

############ internal helpers ############

# Fig 8, row b: the CR overlap score against direct-calibration χ² (keyed in Fig 8's legend)
function drawScoreVsChi2(fig, R, paths, case; leftmost = false)
    gp = readTable(paths.W, gridPointsFile(case))
    p = gp[(gp.cr_score .> 0) .| (gp.dc_accepted .== true), :]
    cut = gp.chi2[argmin(gp.dchi2)] + DC_CUTOFF   # the cutoff on the χ² scale
    dc = p.dc_accepted .== true
    col = METHOD_COLOR["CR overlap"]
    few = nrow(p) < 40
    ms, mew = few ? (4.2, 0.9) : (2.2, 0.5)
    top = maximum(p.cr_score)
    xlim = few ? (0.025, 70.0) : (minimum(p.chi2) * 0.6, maximum(p.chi2) * 1.8)
    ylim = (-0.04 * top, (few ? 1.14 : 1.38) * top)
    ax = openAxis(fig, R; limits = (xlim..., ylim...), xscale = log10, xlabel = "direct-calibration χ²",
                  ylabel = "CR overlap score", ylabelvisible = leftmost, xticks = decadeTicks(xlim...),
                  xminorticksvisible = true, xminorticks = decadeMinorTicks(xlim...),
                  yticks = numberTicks(ylim..., rectHeight(R); vertical = true))
    px, py = dataToFigure(R, xlim, ylim; xscale = log10)
    vlines!(ax, cut; color = INK2, linewidth = 0.7, linestyle = DASH_425)
    scatter!(ax, p.chi2[.!dc], p.cr_score[.!dc]; marker = Circle, markersize = ms, color = :white,
             strokecolor = col, strokewidth = mew)
    scatter!(ax, p.chi2[dc], p.cr_score[dc]; marker = Circle, markersize = ms, color = col,
             strokecolor = col, strokewidth = mew)
    for e in eachrow(readExamples(paths, case))   # examples are named by letter only
        e.k in p.k || continue
        q = rowByK(p, e.k)
        few || scatter!(ax, [q.chi2], [q.cr_score]; marker = Circle, markersize = 4.2, color = :transparent,
                        strokecolor = EXAMPLE_COLOR[e.letter], strokewidth = 1.0)
        # the label goes above and to the right of its point, or to the left where it would run into the cutoff line;
        # where it would cover another point it tries below, then farther above or below, then the other side
        # (label about 10 × 9 pt; `dy` is the gap between the point and the label)
        x0, y0 = px(q.chi2), py(q.cr_score)
        xs, ys = px.(p.chi2), py.(p.cr_score)
        covered(lx, ly) = count((lx[1] - ms / 2 .<= xs .<= lx[2] + ms / 2) .& (ly[1] - ms / 2 .<= ys .<= ly[2] + ms / 2))
        preferLeft = q.chi2 < cut && px(cut) - px(q.chi2) < 22
        spots = [(left, dy) for left in (preferLeft, !preferLeft) for dy in (4.0, -4.0, 10.0, -10.0)
                 if !left || x0 - 15 >= R.l]   # no label left of the axis
        left, dy = argmin(spots) do (left, dy)
            covered(left ? (x0 - 15.0, x0 - 5.0) : (x0 + 5.0, x0 + 15.0), dy > 0 ? (y0 + dy - 1, y0 + dy + 8) : (y0 + dy - 8, y0 + dy + 1))
        end
        figText(fig, x0 + (left ? -5 : 5), y0 + dy, thetaLabel(e.letter);
                align = (left ? :right : :left, dy > 0 ? :baseline : :top), font = :bold, color = EXAMPLE_COLOR[e.letter])
    end
    leftmost && panelLetter(fig, R, "b"; dx = -46, dy = 2)
    ax
end;

# Fig 8 (summary across the cases)
begin
    # row a: Jaccard index with direct calibration after each stage
    function drawStageJaccard(fig, R, paths, case; leftmost = false)
        s = caseRows(paths, "stages.csv", case)
        ax = openAxis(fig, R; limits = (0.82, 4.3, 0, 1.05), ygridvisible = true, xticks = 1:4, xticklabelsvisible = false,
                      yticks = (0:0.25:1, tickLabels(0:0.25:1)), yticklabelsvisible = leftmost,
                      ylabel = "Jaccard index\nwith direct calibration", ylabelvisible = leftmost)
        xTickText(fig, R, (0.82, 4.3), 1:4, ["1\nno filter", "2\ngate\nonly", "3\ngate +\nelbow", "4\ngate +\nbest τ"])
        vspan!(ax, 3.5, 4.3; color = (HAIR, 0.45))
        curves = map(METHODS) do m
            r = sort(s[s.method .== m, :], :stage)
            (m, r.stage, r.jaccard)
        end
        for (m, x, y) in curves
            lines!(ax, x[3:end], y[3:end]; color = METHOD_COLOR[m], linewidth = 1.0, linestyle = DOT_116)
        end
        for (m, x, y) in curves
            scatterlines!(ax, x[1:3], y[1:3]; color = METHOD_COLOR[m], linewidth = 1.1, marker = Circle,
                          markersize = 3.8, strokecolor = :white, strokewidth = 0.5)
        end
        for (m, x, y) in curves
            scatter!(ax, [x[4]], [y[4]]; marker = Circle, markersize = 4.2, color = :white,
                     strokecolor = METHOD_COLOR[m], strokewidth = 1.0)
        end
        figText(fig, (R.l + R.r) / 2, R.t + 9,
                "$(CASES[case].name)\n$(withCommas(s.n_dc[1])) direct-calibration points";
                align = (:center, :bottom), fontsize = FONT_PT + 0.5, lineheight = lineHeight(1.2))
        leftmost && panelLetter(fig, R, "a"; dx = -46, dy = 9)
        ax
    end


    # row c: Δχ² of the direct-calibration set and of each method's stage-3 set, one row per set
    function drawAcceptedDchi2(fig, R, paths, case; leftmost = false)
        gp = readTable(paths.W, gridPointsFile(case))
        xlim, ylim = (DCHI2_FLOOR * 0.7, 3e4), (-3.55, 0.55)
        ax = openAxis(fig, R; limits = (xlim..., ylim...), xscale = log10,
                      xticks = ([0.1, 1, 10, 100, 1000], ["≤0.1", "1", "10", "100", "1000"]),
                      xlabel = "Δχ² of accepted grid points", yticksize = 0, yticks = 0:-1:-3,
                      yticklabelsvisible = false)
        leftmost && yTickText(fig, R, ylim, 0:-1:-3, ["direct\ncalibration", "CR\noverlap", "box\nbridge", "trace\nbridge"])
        hlines!(ax, [-0.5, -1.5, -2.5]; color = HAIR, linewidth = 0.5)
        vlines!(ax, DC_CUTOFF; color = INK2, linewidth = 0.7, linestyle = DASH_425)
        sets = [("dc_accepted", INK2); [("$(METHOD_KEY[m])_stage3", METHOD_COLOR[m]) for m in METHODS]]
        _, py = dataToFigure(R, xlim, ylim; xscale = log10)
        n = 0   # running count, for the vertical jitter
        for (i, (col, c)) in enumerate(sets)
            d = max.(gp.dchi2[gp[!, col] .== true], DCHI2_FLOOR)
            # vertical jitter only, so that points do not hide each other (a fixed low-discrepancy sequence)
            y = Float64[-(i - 1) + 0.6 * (mod((n + k) * 0.6180339887498949, 1) - 0.5) for k in eachindex(d)]
            n += length(d)
            big = length(d) > 100
            scatter!(ax, d, y; marker = Circle, markersize = big ? 1.6 : 3.0, color = (c, big ? 0.55 : 0.9),
                     rasterize = big ? 4 : false)
            boxedText(fig, R.l + 0.985 * rectWidth(R), py(-(i - 1)), withCommas(length(d));
                      align = (:right, :center), color = c, pad = 0.8, alpha = 0.8)
        end
        leftmost && panelLetter(fig, R, "c"; dx = -46, dy = 2)
        ax
    end

    """
        fig8(paths)

    Draw the summary across the four cases (rows: Jaccard index by stage, CR overlap score against
    direct-calibration χ², Δχ² of the accepted sets), save `fig8` (pdf and png) to `paths.out` and return the figure.
    """
    function fig8(paths)
        fig = paperFigure(paths, WIDTH_PT, 7.1 * 72) do fig
            cells = splitRect(fractionRect(fig; left = 0.105, right = 0.99, top = 0.937, bottom = 0.118), 3, 4;
                              wspace = 0.26, hspace = 0.62)
            for (n, case) in enumerate(CASE_ORDER)
                drawStageJaccard(fig, cells[1, n], paths, case; leftmost = (n == 1))
                drawScoreVsChi2(fig, cells[2, n], paths, case; leftmost = (n == 1))
                drawAcceptedDchi2(fig, cells[3, n], paths, case; leftmost = (n == 1))
            end
            col = METHOD_COLOR["CR overlap"]
            keys = Any[[lineKey(METHOD_COLOR[m]) for m in METHODS]...,
                       [lineKey(INK2; linewidth = 1.0, linestyle = DOT_116),
                        markerKey(Circle, 4.2, :white; strokecolor = INK2, strokewidth = 1.0)],
                       markerKey(Circle, 3.5, col; strokecolor = col, strokewidth = 0.5),
                       markerKey(Circle, 3.5, :white; strokecolor = col, strokewidth = 0.7),
                       lineKey(INK2; linewidth = 0.7, linestyle = DASH_425)]
            labels = Any[METHODS..., "a: τ chosen with direct\ncalibration (reference)", "b: direct-calibration point",
                         "b: other grid point", "b, c: direct-calibration cutoff"]
            legendAt(fig, 0.53 * figureSize(fig)[1], 0.5 * FONT_PT, keys, labels; valign = :bottom, ncol = 4,
                     handlelength = 2.2, columnspacing = 1.6, labelspacing = 0.4)
        end
        saveFigure(paths, fig, "fig8")
    end
end;
