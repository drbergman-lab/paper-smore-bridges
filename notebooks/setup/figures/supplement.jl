# The supplement figures: the mean CM trajectories of each case, the rank agreement with direct calibration, the sorted
# gated scores, and the raw score against direct-calibration χ².
#
# Provides `paper.trajectoryFigure`, which each case notebook calls, and `paper.rankAgreementFigure`,
# `paper.sortedScoresFigure` and `paper.scoreVsChi2Figure`, which the summary notebook calls. Figure code only:
# skip it unless you want to change how a supplement figure looks.

"""
    trajectoryFigure(out_dir, key)

Supplement: the mean trajectories of the accepted and rejected CM parameters of one case, drawn twice, with the
ribbon of those removed at each stage and without it. Saves both to `out_dir/figures/` and returns them.
"""
trajectoryFigure(out_dir, key) = (paths = figurePaths(out_dir);
                                  (with_removed = suppTrajectories(paths, key), without_removed = suppTrajectories(paths, key; removed = false)))

"""
    rankAgreementFigure(out_dir)

Supplement: the rank agreement with direct calibration (r_s) of each method, on raw and on gated scores, for the four
cases. Saves it to `out_dir/figures/` and returns it.
"""
rankAgreementFigure(out_dir) = suppRankAgreement(figurePaths(out_dir))

"""
    sortedScoresFigure(out_dir)

Supplement: the sorted gated scores of each method for the four cases, with τ_elbow and the best τ. Saves it to
`out_dir/figures/` and returns it.
"""
sortedScoresFigure(out_dir) = suppSortedScores(figurePaths(out_dir))

"""
    scoreVsChi2Figure(out_dir)

Supplement: the raw score of every method against direct-calibration χ², for the four cases, colored by whether the
method (after the gate and the elbow threshold) and direct calibration accept each grid point. Saves it to
`out_dir/figures/` and returns it.
"""
scoreVsChi2Figure(out_dir) = suppScoreVsChi2(figurePaths(out_dir))

############ internal helpers ############

    # rank agreement with direct calibration, raw (open) and gated (filled) scores (supplement figure)
    function drawRankAgreement(fig, R, paths, case; leftmost = false)
        r = caseRows(paths, "rank_agreement.csv", case)
        ax = openAxis(fig, R; limits = (-0.6, 2.6, -1.05, 1.05), ygridvisible = true,
                      xticks = 0:2, xticklabelsvisible = false,
                      yticks = (-1:0.5:1, tickLabels(-1:0.5:1)), yticklabelsvisible = leftmost)
        xTickText(fig, R, (-0.6, 2.6), 0:2, [METHOD_SHORT[m] for m in METHODS])
        if leftmost   # two-line y label, left of the tick labels
            mid = (R.b + R.t) / 2
            figText(fig, R.l - 36.0, mid, "rank agreement with"; rotation = pi / 2, align = (:center, :center))
            figText(fig, R.l - 28.0, mid, rich("direct calibration (r", subText("s"), ")"); rotation = pi / 2, align = (:center, :center))
        end
        hlines!(ax, 0; color = INK2, linewidth = 0.5)
        vals = [(i - 1, m, methodRow(r, m)) for (i, m) in enumerate(METHODS)]
        for (x, m, v) in vals
            lines!(ax, [x, x], [v.rs_raw, v.rs_gated]; color = METHOD_COLOR[m], linewidth = 1.0)
        end
        for (x, m, v) in vals
            scatter!(ax, [x], [v.rs_raw]; marker = Circle, markersize = 4.4, color = :white,
                     strokecolor = METHOD_COLOR[m], strokewidth = 1.0)
        end
        for (x, m, v) in vals
            scatter!(ax, [x], [v.rs_gated]; marker = Circle, markersize = 4.4, color = METHOD_COLOR[m],
                     strokecolor = :white, strokewidth = 0.5)
        end
        ax
    end


# supplement: rank agreement with direct calibration, the four cases
"""
    suppRankAgreement(paths)

Rank agreement with direct calibration (r_s) on raw and gated scores for the four cases; saves `supp_rank_agreement`.
"""
function suppRankAgreement(paths)
    fig = paperFigure(paths, WIDTH_PT, 2.5 * 72) do fig
        cells = splitRect(fractionRect(fig; left = 0.105, right = 0.99, top = 0.88, bottom = 0.33), 1, 4; wspace = 0.14)
        for (n, case) in enumerate(CASE_ORDER)
            drawRankAgreement(fig, cells[n], paths, case; leftmost = (n == 1))
            plainTitle(fig, cells[n], CASES[case].name)
        end
        legendAt(fig, 0.53 * figureSize(fig)[1], 0.5 * FONT_PT,
                 [markerKey(Circle, 4.4, :white; strokecolor = INK2, strokewidth = 1.0),
                  markerKey(Circle, 4.4, INK2; strokecolor = :white, strokewidth = 0.5)],
                 ["raw scores", "gated scores"]; valign = :bottom, ncol = 2, handlelength = 1.4, columnspacing = 2.0)
    end
    saveFigure(paths, fig, "supp_rank_agreement")
end;

# supplement: mean CM trajectories of the accepted and rejected CM parameters, one figure per case
begin
    REJECT_FILL, REMOVED_COLOR = GATE_COLOR, "#e34948"
    STAGE_LABEL = Dict(1 => "1  no filter", 2 => "2  gate only", 3 => "3  gate + elbow")
    TRAJ_STYLE = Dict("rejected" => (fill = REJECT_FILL, line = MUTED),
                      "removed" => (fill = (REMOVED_COLOR, 0.30), line = REMOVED_COLOR),
                      "accepted" => (fill = (ACCEPT_COLOR, 0.35), line = ACCEPT_COLOR))
    trajKey(set) = [PolyElement(color = TRAJ_STYLE[set].fill), lineKey(TRAJ_STYLE[set].line; linewidth = 0.9)]
    BAND_TEXT = Dict((:min, :max) => "full range", (:q025, :q975) => "central 95%")

    # the data, mean ± SD at the observation times, drawn on top with a white halo
    function dataOnTop!(ax, ds)
        errorbars!(ax, ds.time, ds.mean, ds.rep_sd; color = :white, linewidth = 2.4, whiskerwidth = 5.5)
        errorbars!(ax, ds.time, ds.mean, ds.rep_sd; color = DATA_COLOR, linewidth = 0.9, whiskerwidth = 4)
        scatter!(ax, ds.time, ds.mean; marker = :diamond, markersize = diamondSize(3.4), color = DATA_COLOR,
                 strokecolor = :white, strokewidth = 0.6)
    end

    """
        suppTrajectories(paths, case; removed = true, band = (:q025, :q975))

    Mean CM trajectories of the accepted and rejected grid points after each stage (rows: methods, columns:
    stages 1–3, as panel d). A ribbon spans `band` (the central 95% or the full range) of the mean trajectories
    in the set, with their pointwise median as a line. With `removed`, a third ribbon shows the grid points
    removed at that stage. Saves `supp_trajectories_<case>` (`…_no_removed` without the third ribbon).
    """
    function suppTrajectories(paths, case; removed = true, band = (:q025, :q975))
        D = paths.D[case]
        rb = readTable(D, "trajectory_ribbons.csv")
        ds = readTable(D, "data_side.csv")
        sets = removed ? ["rejected", "removed", "accepted"] : ["rejected", "accepted"]
        lo, hi = band
        xlim, ylim = (0.0, 75.0), (0.0, autoTop(vcat(0.0, rb[in.(rb.set, Ref(sets)), hi], ds.mean .+ ds.rep_sd)))
        fig = paperFigure(paths, WIDTH_PT, 6.3 * 72) do fig
            cells = splitRect(fractionRect(fig; left = 0.125, right = 0.985, top = 0.94, bottom = 0.145), 3, 3;
                              wspace = 0.12, hspace = 0.52)
            yt = numberTicks(ylim..., rectHeight(cells[1]); vertical = true)
            for (i, m) in enumerate(METHODS), s in 1:3
                A = cells[i, s]
                ax = openAxis(fig, A; limits = (xlim..., ylim...), xticks = [0, 24, 48, 72], xticklabelsvisible = (i == 3),
                              xlabel = "time (h)", xlabelvisible = (i == 3), yticks = yt, yticklabelsvisible = (s == 1),
                              ylabel = "cells", ylabelvisible = (s == 1))
                rows = Dict(set => rb[(rb.method .== m) .& (rb.stage .== s) .& (rb.set .== set), :]
                            for set in ("accepted", "rejected", "removed"))
                for set in sets
                    nrow(rows[set]) > 0 && band!(ax, rows[set].time, rows[set][!, lo], rows[set][!, hi]; color = TRAJ_STYLE[set].fill)
                end
                for set in sets
                    nrow(rows[set]) > 0 && lines!(ax, rows[set].time, rows[set].median; color = TRAJ_STYLE[set].line, linewidth = 0.9)
                end
                dataOnTop!(ax, ds)
                n(set) = nrow(rows[set]) == 0 ? 0 : rows[set].n[1]
                line1 = removed && s > 1 ? "$(STAGE_LABEL[s]),  $(withCommas(n("removed"))) removed" : STAGE_LABEL[s]
                line2 = "$(withCommas(n("accepted"))) accepted,  $(withCommas(n("rejected"))) rejected"
                figText(fig, A.l, A.t + 3 + 8.3, line1; align = (:left, :baseline))
                figText(fig, A.l, A.t + 3, line2; align = (:left, :baseline))
                s == 1 && figText(fig, A.l - 38, (A.b + A.t) / 2, m; rotation = pi / 2, align = (:center, :center),
                                  fontsize = FONT_PT + 0.5, font = :bold, color = METHOD_COLOR[m])
            end
            dataKey = [LineElement(color = DATA_COLOR, linewidth = 0.9, points = Point2f[(0.5, -0.3), (0.5, 1.3)]),
                       markerKey(:diamond, diamondSize(3), DATA_COLOR; strokecolor = :white, strokewidth = 0.4)]
            keys = Any[trajKey("accepted"), trajKey("rejected")]
            labels = Any["accepted", "rejected"]
            if removed
                push!(keys, trajKey("removed"))
                push!(labels, "removed at this stage (accepted in the column to the left)")
            end
            push!(keys, dataKey)
            push!(labels, "data, mean ± SD")
            w, _ = figureSize(fig)
            legendAt(fig, 0.53 * w, 2.4 * FONT_PT, keys, labels; valign = :bottom, ncol = length(keys),
                     handlelength = 1.8, columnspacing = 1.6)
            what = case == "ABM" ? "replicate mean" : "noise-free CM curve"
            figText(fig, 0.53 * w, 0.7 * FONT_PT,
                    "Ribbon: $(BAND_TEXT[band]) of the grid points' mean trajectories ($what) in the set; line: their median.";
                    align = (:center, :bottom), color = INK2)
        end
        saveFigure(paths, fig, removed ? "supp_trajectories_$case" : "supp_trajectories_$(case)_no_removed")
    end
end;

    # sorted gated scores against rank: curve, first-to-last line, direct-calibration points,
    # the elbow (open circle) and the best τ (smaller diamond on top), both drawn unclipped
    function sortedScores!(fig, R, ax, ss, el, limits)
        px, py = dataToFigure(R, limits[1], limits[2])
        # a method with no gated score above 0 has no curve
        byMethod = [(m, ss[ss.method .== m, :], methodRow(el, m)) for m in METHODS if any(ss.method .== m)]
        for (m, s, _) in byMethod
            lines!(ax, [s.rank[1], s.rank[end]], [s.score[1], s.score[end]]; color = METHOD_COLOR[m],
                   linewidth = 0.7, linestyle = DOTTED)
        end
        for (m, s, _) in byMethod
            lines!(ax, s.rank, s.score; color = METHOD_COLOR[m], linewidth = 1.0)
        end
        for (m, s, _) in byMethod
            b = s[s.dc_accepted .== true, :]
            scatter!(ax, b.rank, b.score; marker = Circle, markersize = nrow(b) > 50 ? 1.4 : 2.6, color = INK)
        end
        for (m, s, e) in byMethod
            at = s[s.rank .== e.elbow_rank, :]
            toFront!(scatter!(fig.scene, Point2f.(px.(at.rank), py.(at.score)); marker = Circle, markersize = ELBOW_MS,
                              color = :transparent, strokecolor = METHOD_COLOR[m], strokewidth = ELBOW_SW, space = :pixel))
        end
        for (m, s, e) in sort(byMethod; by = x -> x[3].elbow_in_best_range)   # the lowest-scoring point still accepted at the best τ; own-ring ones on top
            best = s[s.score .> e.best_tau_from, :]
            nrow(best) > 0 && toFront!(scatter!(fig.scene, [Point2f(px(best.rank[end]), py(best.score[end]))];
                                                marker = :diamond, markersize = BEST_MS, color = METHOD_COLOR[m],
                                                strokecolor = :white, strokewidth = 0.4, space = :pixel); z = 201)
        end
    end
    # axis limits of a sorted-score panel: from 0, with matplotlib's 5 % margin above the data
    sortedScoreLimits(ss) = ((0.0, autoTop(ss.rank)), (0.0, autoTop(ss.score)))

# one panel of the sorted gated scores, with the elbow
function drawSortedScores(fig, R, paths, case; leftmost = true)
    ss = readTable(paths.W, "sorted_scores_gated_$case.csv")
    lims = sortedScoreLimits(ss)
    ax = openAxis(fig, R; limits = (lims[1]..., lims[2]...), xlabel = "rank, high to low", ylabel = "gated score", ylabelvisible = leftmost,
                  xticks = numberTicks(lims[1]..., rectWidth(R)), yticks = numberTicks(lims[2]..., rectHeight(R); vertical = true))
    sortedScores!(fig, R, ax, ss, caseRows(paths, "elbow.csv", case), lims)
    ax
end

# supplement: the sorted gated scores of the four cases
function suppSortedScores(paths)
    fig = paperFigure(paths, WIDTH_PT, 2.55 * 72) do fig
        cells = splitRect(fractionRect(fig; left = 0.07, right = 0.985, top = 0.90, bottom = 0.34), 1, 4; wspace = 0.24)
        for (n, case) in enumerate(CASE_ORDER)
            drawSortedScores(fig, cells[n], paths, case; leftmost = (n == 1))
            plainTitle(fig, cells[n], CASES[case].name)
        end
        keys = Any[[lineKey(METHOD_COLOR[m]) for m in METHODS]..., elbowKey(),
                   markerKey(:diamond, BEST_MS, INK2; strokecolor = :white, strokewidth = 0.4),
                   markerKey(Circle, 2.6, INK), lineKey(INK2; linewidth = 0.7, linestyle = DOTTED)]
        labels = Any[METHODS..., tauElbowLabel(), "best τ", "direct-calibration point", "line from first to last score"]
        legendAt(fig, 0.53 * figureSize(fig)[1], 0.5 * FONT_PT, keys, labels; valign = :bottom, ncol = 4,
                 handlelength = 1.6, columnspacing = 1.8, labelspacing = 0.3)
    end
    saveFigure(paths, fig, "supp_sorted_scores")
end;

# supplement: raw score against direct-calibration χ², every method and case, coloured by agreement after the gate
# and the elbow threshold
begin
    # accepted cells are blue everywhere; the other three stay apart from it, from each other, from the method colours
    # and from θA, θB, θC in normal vision and in simulated deuteranopia and protanopia
    AGREEMENT = [("neither", "#e1ca90"), ("method only", "#0ec7e4"), ("accepted and direct calibration", ACCEPT_COLOR),
                 ("direct calibration only", INK)]   # in drawing order
    AGREEMENT_MS, AGREEMENT_ALPHA = 2.0, 0.7   # in every panel: dense regions read as dense, single points stay visible
    # grid points removed by the gate are crosses with colours of their own: direct-calibration points in the red of the
    # "removed" ribbon of the trajectory figures, the others in a grey darker than that of "fails the gate" in panel d
    GATED_DC_COLOR, GATED_OTHER_COLOR = REMOVED_COLOR, "#a3a29c"
    CROSS_MS, CROSS_ALPHA = 3.0, 1.0

    # the points of Fig 8, row b, for one method: a score above 0, or in the direct-calibration set
    function scoredPoints(gp, m)
        score = gp[!, "$(METHOD_KEY[m])_score"]
        gp[(score .> 0) .| (gp.dc_accepted .== true), :]
    end
    # χ² limits shared by the three methods of a case: the widest range any of them needs, with the margins of Fig 8, row b
    function sharedChi2Limits(paths, case)
        gp = readTable(paths.W, gridPointsFile(case))
        chi2 = reduce(vcat, [scoredPoints(gp, m).chi2 for m in METHODS])
        (minimum(chi2) * 0.6, maximum(chi2) * 1.8)
    end

    function drawScoreVsChi2Fates(fig, R, paths, case, m, xlim; bottom = false, leftmost = false)
        gp = readTable(paths.W, gridPointsFile(case))
        gp.score, gp.fate = gp[!, "$(METHOD_KEY[m])_score"], gridFates(gp, m)
        p = scoredPoints(gp, m)
        cut = gp.chi2[argmin(gp.dchi2)] + DC_CUTOFF
        tau = methodRow(caseRows(paths, "elbow.csv", case), m).tau_elbow
        ms = AGREEMENT_MS
        top = maximum(p.score; init = 0.0)
        top > 0 || (top = 1.0)   # every score 0: the axis runs to 1
        ylim = (-0.04 * top, 1.08 * top)
        xt, xl = decadeTicks(xlim...)
        length(xt) > 5 && (xl = [isodd(i) ? l : "" for (i, l) in enumerate(xl)])   # every second label where they would crowd
        ax = openAxis(fig, R; limits = (xlim..., ylim...), xscale = log10, xlabel = "direct-calibration χ²", xlabelvisible = bottom,
                      ylabel = "raw score", ylabelvisible = leftmost, xticks = (xt, xl),
                      xminorticksvisible = true, xminorticks = decadeMinorTicks(xlim...),
                      yticks = numberTicks(ylim..., rectHeight(R); vertical = true))
        vlines!(ax, cut; color = INK2, linewidth = 0.7, linestyle = DASH_425)
        hlines!(ax, tau; color = INK2, linewidth = 0.7)
        dc, acc, gate = p.dc_accepted .== true, p.fate .== 4, p.fate .== 2
        group = ifelse.(acc, ifelse.(dc, 3, 2), ifelse.(dc, 4, 1))
        # circles are the points that pass the gate; crosses those removed by it, coloured by direct-calibration status (not
        # by position). Drawing order: grey crosses under every circle, the circles, the red crosses on top.
        cross!(isdc, color) = (q = p[gate .& (dc .== isdc), :];
                               scatter!(ax, q.chi2, q.score; marker = :xcross, markersize = CROSS_MS,
                                        color = (color, CROSS_ALPHA), strokewidth = 0))
        cross!(false, GATED_OTHER_COLOR)
        for (g, (_, color)) in enumerate(AGREEMENT)
            q = p[(group .== g) .& .!gate, :]
            scatter!(ax, q.chi2, q.score; marker = Circle, markersize = ms, color = (color, AGREEMENT_ALPHA), strokewidth = 0)
        end
        cross!(true, GATED_DC_COLOR)
        ax
    end

    function suppScoreVsChi2(paths)
        fig = paperFigure(paths, WIDTH_PT, 5.9 * 72) do fig
            cells = splitRect(fractionRect(fig; left = 0.115, right = 0.99, top = 0.955, bottom = 0.15), 3, 4;
                              wspace = 0.26, hspace = 0.26)
            xlims = [sharedChi2Limits(paths, case) for case in CASE_ORDER]
            for (i, m) in enumerate(METHODS), (n, case) in enumerate(CASE_ORDER)
                R = cells[i, n]
                drawScoreVsChi2Fates(fig, R, paths, case, m, xlims[n]; bottom = (i == 3), leftmost = (n == 1))
                i == 1 && figText(fig, (R.l + R.r) / 2, R.t + 6, CASES[case].name; align = (:center, :bottom), fontsize = FONT_PT + 0.5)
                n == 1 && figText(fig, R.l - 40, (R.b + R.t) / 2, m; rotation = pi / 2, align = (:center, :center),
                                  fontsize = FONT_PT + 0.5, font = :bold, color = METHOD_COLOR[m])
            end
            color = Dict(AGREEMENT)
            names = ["accepted and direct calibration", "direct calibration only", "method only", "neither"]
            keys = Any[[markerKey(Circle, 4.2, color[s]) for s in names]...,
                       markerKey(:xcross, 5.2, GATED_DC_COLOR), markerKey(:xcross, 5.2, GATED_OTHER_COLOR),
                       lineKey(INK2; linewidth = 0.7, linestyle = DASH_425), lineKey(INK2; linewidth = 0.7)]
            labels = Any[names..., "direct-calibration point\nremoved by the gate", "other grid point\nremoved by the gate",
                         "direct-calibration cutoff", tauElbowLabel()]
            legendAt(fig, 0.53 * figureSize(fig)[1], 0.5 * FONT_PT, keys, labels; valign = :bottom, ncol = 4,
                     handlelength = 2.0, columnspacing = 1.8, labelspacing = 0.4)
        end
        saveFigure(paths, fig, "supp_score_vs_chi2")
    end
end;
