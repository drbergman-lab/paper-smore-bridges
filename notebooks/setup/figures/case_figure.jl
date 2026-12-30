# The figure of each case (Figs 4-7): a, the data; b, confidence regions and CI boxes of the data and of three
# example grid points; c, direct-calibration χ² and the score maps; d, the accepted set after each stage; e, the fate of
# every grid point; f, the Jaccard index with direct calibration against the threshold τ.
#
# Provides `paper.caseFigure`, which each case notebook calls at its end. Figure code only: skip it unless you
# want to change how a case figure looks.

"""
    caseFigure(out_dir, key)

Draw one case's figure (Fig 4 round, Fig 5 correlated, Fig 6 K-unidentifiable, Fig 7 ABM) from its tables in
`out_dir/plot/`, save it and each of its panels to `out_dir/figures/`, and return the composite figure. `key` is
"round", "correlated", "k_unidentified" or "ABM".
"""
caseFigure(out_dir, key) = figCase(figurePaths(out_dir), key)

"""
    figCase(paths, case)

Draw the figure of one case ("round" → fig4, "correlated" → fig5, "k_unidentified" → fig6, "ABM" → fig7) from
the tables in `paths`, save it and its panels (`fig<N>`, `fig<N>_a` … `fig<N>_f`, pdf and png) to `paths.out`
and return the composite figure.
"""
function figCase(paths, case)
    stem = CASES[case].fig
    fig = saveFigure(paths, caseComposite(paths, case), stem)
    for (letter, panel) in casePanels(paths, case)
        saveFigure(paths, panel, "$(stem)_$letter")
    end
    fig
end

############ internal helpers ############

# the composite figure of one case: a, b, e / c, f / d
function caseComposite(paths, case)
    paperFigure(paths, WIDTH_PT, 9.9 * 72) do fig
        top = splitRect(fractionRect(fig; left = 0.075, right = 0.985, top = 0.969, bottom = 0.806), 1, 3;
                        widths = [1, 1.12, 1], wspace = 0.36)
        drawPanelA(fig, top[1], paths, case)
        drawPanelB(fig, top[2], paths, case)
        drawPanelE(fig, top[3], paths, case)
        mid = splitRect(fractionRect(fig; left = 0.075, right = 0.985, top = 0.675, bottom = 0.530), 1, 2;
                        widths = [2.9, 1], wspace = 0.24)
        drawPanelC(fig, mid[1], paths, case; narrow = true)
        drawPanelF(fig, mid[2], paths, case)
        drawPanelD(fig, fractionRect(fig; left = 0.125, right = 0.985, top = 0.419, bottom = 0.070), paths, case)
        mapLegend(fig, 0.0156)
    end
end

# each panel as its own figure; returns them by letter
function casePanels(paths, case)
    small = (a = (drawPanelA, (2.6, 3.0), (left = 0.17, right = 0.97, top = 0.93, bottom = 0.40)),
             b = (drawPanelB, (3.0, 3.0), (left = 0.16, right = 0.97, top = 0.93, bottom = 0.36)),
             e = (drawPanelE, (2.6, 2.9), (left = 0.17, right = 0.97, top = 0.92, bottom = 0.34)),
             f = (drawPanelF, (2.6, 2.9), (left = 0.19, right = 0.95, top = 0.92, bottom = 0.34)))
    figs = Dict{Symbol,Figure}()
    for (letter, (draw, size, box)) in pairs(small)
        figs[letter] = paperFigure(paths, 72 * size[1], 72 * size[2]) do fig
            draw(fig, fractionRect(fig; box...), paths, case)
        end
    end
    figs[:c] = paperFigure(paths, WIDTH_PT, 2.15 * 72) do fig
        drawPanelC(fig, fractionRect(fig; left = 0.075, right = 0.985, top = 0.86, bottom = 0.21), paths, case;
                   narrow = (case == "ABM"))
    end
    figs[:d] = paperFigure(paths, WIDTH_PT, 4.4 * 72) do fig
        drawPanelD(fig, fractionRect(fig; left = 0.125, right = 0.985, top = 0.9, bottom = 0.14), paths, case)
        mapLegend(fig, 0.03)
    end
    figs
end

# panel a (data)
function drawPanelA(fig, R, paths, case)
    D = paths.D[case]
    ds = readTable(D, "data_side.csv")
    drawn = vcat(ds.mean .- ds.rep_sd, ds.mean .+ ds.rep_sd)   # y values drawn, for the axis top
    if case == "ABM"
        tr, fit = readTable(D, "panel_a_trajectories.csv"), readTable(D, "panel_a_sm_fit.csv")
        append!(drawn, tr.mean .- tr.sd, tr.mean .+ tr.sd, fit.sm_grid_point, fit.sm_data)
    else
        cur = readTable(D, "data_curve.csv")
        append!(drawn, cur.noise_free_cm, cur.sm_fit, (ds[!, "rep_$i"] for i in 1:4)...)
    end
    xlim, ylim = (0.0, 75.0), (0.0, autoTop(drawn))
    ax = openAxis(fig, R; limits = (xlim..., ylim...), xticks = [0, 24, 48, 72], xlabel = "time (h)", ylabel = "cells",
                  yticks = numberTicks(ylim..., rectHeight(R); vertical = true))
    dataKey = [LineElement(color = DATA_COLOR, linewidth = 0.9, points = Point2f[(0.5, -0.3), (0.5, 1.3)]),
               LineElement(color = DATA_COLOR, linewidth = 0.9, points = Point2f[(0.4, -0.3), (0.6, -0.3)]),
               LineElement(color = DATA_COLOR, linewidth = 0.9, points = Point2f[(0.4, 1.3), (0.6, 1.3)]),
               markerKey(:diamond, diamondSize(3), DATA_COLOR; strokecolor = :white, strokewidth = 0.4)]
    if case == "ABM"
        series = (("grid point", EXAMPLE_COLOR["A"]), ("data", DATA_COLOR))
        for (name, col) in series
            t = tr[tr.series .== name, :]
            band!(ax, t.time, t.mean .- t.sd, t.mean .+ t.sd; color = (col, 0.22))
        end
        for (name, col) in series
            t = tr[tr.series .== name, :]
            lines!(ax, t.time, t.mean; color = col, linewidth = 0.9)
        end
        lines!(ax, fit.time, fit.sm_grid_point; color = EXAMPLE_COLOR["A"], linewidth = 0.9, linestyle = DASH_42)
        lines!(ax, fit.time, fit.sm_data; color = INK, linewidth = 0.9, linestyle = DASH_42)
        keys = [lineKey(EXAMPLE_COLOR["A"]; linewidth = 0.9), lineKey(DATA_COLOR; linewidth = 0.9),
                lineKey(EXAMPLE_COLOR["A"]; linewidth = 0.9, linestyle = DASH_42),
                lineKey(INK; linewidth = 0.9, linestyle = DASH_42), dataKey]
        labels = [rich("ABM at ", thetaLabel("A")), "ABM at θ*", rich("SM fit at ", thetaLabel("A")),
                  "SM fit to the data", "data, mean ± SD"]
        legendAt(fig, R.l - 0.02 * rectWidth(R), R.b - 0.19 * rectHeight(R), keys, labels;
                 halign = :left, handlelength = 1.6, labelspacing = 0.3)
    else
        lines!(ax, cur.time, cur.noise_free_cm; color = MUTED, linewidth = 1.0, linestyle = DASH_42)
        lines!(ax, cur.time, cur.sm_fit; color = INK, linewidth = 1.0)
        for i in 1:4
            scatter!(ax, ds.time, ds[!, "rep_$i"]; marker = Circle, markersize = 2.6, color = "#9cc3ee")
        end
        keys = [lineKey(MUTED; linewidth = 1.0, linestyle = DASH_42), lineKey(INK; linewidth = 1.0),
                markerKey(Circle, 2.6, "#9cc3ee"), dataKey]
        labels = ["noise-free CM at θ*", "SM fit to the data", "replicates (4)", "data, mean ± SD"]
        pad = 0.2 * FONT_PT
        if case == "round"
            legendAt(fig, R.r - pad, R.b + pad, keys, labels; halign = :right, valign = :bottom,
                     handlelength = 1.6, labelspacing = 0.25)
        else
            legendAt(fig, R.l + pad, R.t - pad, keys, labels; halign = :left, valign = :top,
                     handlelength = 1.6, labelspacing = 0.25)
        end
    end
    errorbars!(ax, ds.time, ds.mean, ds.rep_sd; color = DATA_COLOR, linewidth = 0.9, whiskerwidth = 4)
    scatter!(ax, ds.time, ds.mean; marker = :diamond, markersize = diamondSize(3), color = DATA_COLOR,
             strokecolor = :white, strokewidth = 0.4)
    panelLetter(fig, R, "a", "data")
    ax
end;

# panel b (confidence regions and CI boxes)
begin
    thetaText(case, x, y) = case == "ABM" ? @sprintf("(%.6f, %.2f)", x, y) : @sprintf("(%.4f, %.0f)", x, y)

    function drawPanelB(fig, R, paths, case)
        D = paths.D[case]
        ds = readTable(D, "data_side.csv")[1, :]
        ex = readExampleBoxes(paths, case)
        # the examples first, the data on top
        items = [[(name = e.letter, key = "mask_k$(e.k)", color = EXAMPLE_COLOR[e.letter], row = e) for e in eachrow(ex)];
                 [(name = "data", key = "mask_data", color = DATA_COLOR, row = ds)]]
        g = readRegions(paths, case, [it.key for it in items])
        step = max(1, length(g.K) ÷ 900)   # thin very tall masks for drawing only
        Ks = g.K[1:step:end]
        rlo, rhi, Klo, Khi = Inf, -Inf, Inf, -Inf   # extent of everything drawn
        shapes = map(items) do it
            m = g.masks[it.key] .== 1
            rr, KK = g.r[vec(any(m; dims = 2))], g.K[vec(any(m; dims = 1))]
            box = (it.row["box_r_lo"], it.row["box_r_hi"], it.row["box_K_lo"], it.row["box_K_hi"])
            rlo, rhi = min(rlo, minimum(rr), box[1]), max(rhi, maximum(rr), box[2])
            Klo, Khi = min(Klo, minimum(KK), box[3]), max(Khi, maximum(KK), box[4])
            (; it..., box, mask = m[:, 1:step:end])
        end
        pr, pK = 0.06 * (rhi - rlo), 0.06 * (Khi - Klo)
        openK = Khi >= PRIOR_RANGE.K[2] - 1e-6   # an open K side: mark the edge of the prior range
        xlim = (max(rlo - pr, PRIOR_RANGE.r[1] - pr), rhi + pr)
        ylim = (max(Klo - pK, 0.0), openK ? PRIOR_RANGE.K[2] + 2.2 * pK : Khi + pK)
        ax = frameAxis(fig, R; limits = (xlim..., ylim...), xlabel = "r (1/h)", ylabel = "K (cells)",
                       xticks = numberTicks(xlim..., rectWidth(R)),
                       yticks = numberTicks(ylim..., rectHeight(R); vertical = true))
        px, py = dataToFigure(R, xlim, ylim)
        openK && hlines!(ax, PRIOR_RANGE.K[2]; color = INK2, linewidth = 0.6, linestyle = DOTTED)
        for s in shapes
            z = Float32.(s.mask)
            contourf!(ax, g.r, Ks, z; levels = [0.5, 1.5], colormap = [(s.color, 0.20), (s.color, 0.20)])
            contour!(ax, g.r, Ks, z; levels = [0.5], color = s.color, linewidth = 0.8)
            b = s.box
            lines!(ax, [b[1], b[2], b[2], b[1], b[1]], [b[3], b[3], b[4], b[4], b[3]];
                   color = s.color, linewidth = 0.8, linestyle = DASH_425)
        end
        tr = readTable(D, "data_trace.csv")
        hasProfile = "profile" in names(tr)
        if hasProfile
            isr = tr.profile .== "r"
            scatter!(ax, tr.r[isr], tr.K[isr]; marker = Circle, markersize = 2.2, color = INK)
            scatter!(ax, tr.r[.!isr], tr.K[.!isr]; marker = :utriangle, markersize = triangleSize(2.6), color = INK)
        else
            scatter!(ax, tr.r, tr.K; marker = Circle, markersize = 2.2, color = INK)
        end
        for s in shapes   # letter at the centre of the region (label placement only)
            s.name == "data" && continue
            idx = findall(s.mask)
            cx, cy = sum(g.r[i[1]] for i in idx) / length(idx), sum(Ks[i[2]] for i in idx) / length(idx)
            scatter!(ax, [Point2f(cx, cy)]; marker = Circle, markersize = 10.6, color = s.color,
                     strokecolor = :white, strokewidth = 0.5)
            text!(ax, cx, cy; text = s.name, color = :white, font = :bold, fontsize = FONT_PT,
                  align = (:center, :center), offset = (0, 0.084 * FONT_PT))
        end
        openK && figText(fig, R.r, py(PRIOR_RANGE.K[2] + 0.25 * pK), "edge of the prior range ";
                         align = (:right, :bottom), color = INK2)
        keys = Any[patchKey((DATA_COLOR, 0.2); strokecolor = DATA_COLOR, strokewidth = 0.8)]
        labels = Any["data"]
        for e in eachrow(ex)
            col = EXAMPLE_COLOR[e.letter]
            push!(keys, patchKey((col, 0.2); strokecolor = col, strokewidth = 0.8))
            push!(labels, rich(thetaLabel(e.letter), " = ", thetaText(case, e.x, e.y)))
        end
        push!(keys, lineKey(INK2; linewidth = 0.8, linestyle = DASH_425))
        push!(labels, "CI box")
        if hasProfile
            push!(keys, markerKey(Circle, 2.6, INK), markerKey(:utriangle, triangleSize(3), INK))
            push!(labels, "trace, r profile ($(count(tr.profile .== "r")))",
                  "trace, K profile ($(count(tr.profile .== "K")))")
        else
            push!(keys, markerKey(Circle, 2.6, INK))
            push!(labels, "trace ($(nrow(tr)) points)")
        end
        legendAt(fig, R.l + 0.5 * rectWidth(R), R.b - 0.19 * rectHeight(R), keys, labels;
                 ncol = 2, handlelength = 1.4, columnspacing = 1.2, labelspacing = 0.3)
        panelLetter(fig, R, "b", "95% confidence regions and CI boxes")
        ax
    end
end;

# panel c (χ² and score maps)
function drawPanelC(fig, R, paths, case; narrow = false)
    G = loadGrid(paths, case)
    gp = G.gp
    # cells: χ² map, its colour bar, a gap, three score maps, their colour bar, room for its label.
    # The gap puts the first score map 34 pt from the χ² colour bar: room for the bar's tick labels,
    # then about 13 pt of space before the map's tick marks.
    bw, room = narrow ? (0.07, 0.3) : (0.055, 0.2)
    gap = gapCellWidth(R, [1, bw, 1, 1, 1, bw, room], 34.0; wspace = 0.09)
    cells = splitRect(R, 1, 8; wspace = 0.09, widths = [1, bw, gap, 1, 1, 1, bw, room])
    xt = (narrow && G.c.zoom) ? [0.02, 0.1] : nothing
    # direct-calibration χ²
    ax = mapAxis(fig, cells[1], G; xticks = xt)
    chi2 = gridArray(gp, "chi2")
    mapHeatmap!(ax, G, chi2; colormap = CHI2_CMAP, colorrange = CHI2_RANGE, colorscale = log10)
    mapOutline!(ax, G)
    mapStar!(ax, G)
    panelLetter(fig, cells[1], "c", "direct-calibration χ²")
    # its colour bar; a pointed top (5 % of the bar) when χ² runs past the scale
    B = cells[2]
    extend = maximum(filter(!isnan, chi2)) > CHI2_RANGE[2]
    bar = extend ? (; B..., t = B.t - rectHeight(B) * 0.05 / 1.05) : B
    Colorbar(fig; bbox = BBox(bar.l, bar.r, bar.b, bar.t), size = rectWidth(bar), colormap = CHI2_CMAP,
             limits = CHI2_RANGE, scale = log10, ticks = decadeTicks(CHI2_RANGE...),
             minorticksvisible = true, minorticks = decadeMinorTicks(CHI2_RANGE...), topspinevisible = !extend)
    if extend
        tip = Point2f[(bar.l, bar.t), ((bar.l + bar.r) / 2, B.t), (bar.r, bar.t)]
        poly!(fig.scene, tip; color = CHI2_CMAP[end], strokewidth = 0, space = :pixel)
        lines!(fig.scene, tip; color = INK2, linewidth = 0.4, space = :pixel)
    end
    # the three score maps
    axes = [ax]
    for (n, m) in enumerate(METHODS)
        A = cells[3+n]
        a = mapAxis(fig, A, G; ylabels = false, xlabel = !narrow || n == 2, xticks = xt)
        s = gridArray(gp, "$(METHOD_KEY[m])_score")
        mapHeatmap!(a, G, ifelse.(s .> 0, s, NaN); colormap = SCORE_CMAP, colorrange = (0, 1))
        mapOutline!(a, G)
        mapStar!(a, G)
        plainTitle(fig, A, m)
        push!(axes, a)
    end
    S = cells[7]
    Colorbar(fig; bbox = BBox(S.l, S.r, S.b, S.t), size = rectWidth(S), colormap = SCORE_CMAP, limits = (0, 1),
             ticks = (0:0.2:1, tickLabels(0:0.2:1)), label = "score", labelpadding = 2)
    axes
end;

# panel d (accepted set after each stage)
function drawPanelD(fig, R, paths, case; letter = "d")
    G = loadGrid(paths, case)
    st = caseRows(paths, "stages.csv", case)
    cells = splitRect(R, 3, 3; wspace = 0.07, hspace = 0.36)
    stageName = Dict(1 => "1  no filter", 2 => "2  gate only", 3 => "3  gate + elbow")
    for (i, m) in enumerate(METHODS), s in 1:3
        A = cells[i, s]
        ax = mapAxis(fig, A, G; xlabels = (i == 3), ylabels = (s == 1), ylabel = false)
        mapCells!(ax, G, G.gate_fail, GATE_COLOR)
        mapCells!(ax, G, gridMask(G.gp, "$(METHOD_KEY[m])_stage$s"), ACCEPT_COLOR)
        mapOutline!(ax, G)
        mapStar!(ax, G)
        row = st[(st.method .== m) .& (st.stage .== s), :][1, :]
        line1 = s == 3 ? rich(stageName[s], ",  ", tauElbowLabel(), " = ", fixedDigits(row.tau, 3)) : stageName[s]
        line2 = "$(withCommas(row.n_accepted)) accepted,  Jaccard index $(fixedDigits(row.jaccard, 2))"
        figText(fig, A.l, A.t + 3 + 8.3, line1; align = (:left, :baseline))
        figText(fig, A.l, A.t + 3, line2; align = (:left, :baseline))
        if s == 1
            mid = (A.b + A.t) / 2
            figText(fig, A.l - 27, mid, m; rotation = pi / 2, align = (:center, :center),
                    fontsize = FONT_PT + 0.5, font = :bold, color = METHOD_COLOR[m])
            i == 1 && figText(fig, A.l - 27, A.t + 14, letter; align = (:center, :bottom),
                              fontsize = FONT_PT + 2, font = :bold)
            i == 2 && figText(fig, A.l - 40, mid, G.c.ylabel; rotation = pi / 2, align = (:center, :center))
        end
    end
end;

# panel e (fate of every grid point)
function drawPanelE(fig, R, paths, case)
    t = caseRows(paths, "fates.csv", case)
    number(m, f, b) = only(t.n[(t.method .== m) .& (t.fate .== f) .& (t.dc .== b)])
    sets = [(DIRECT, INK); [(m, METHOD_COLOR[m]) for m in METHODS]]
    tint(c) = (k = to_color(c); RGBf((0.36 .* (k.r, k.g, k.b) .+ 0.64)...))
    total(m, f) = sum(t.n[(t.method .== m) .& (t.fate .== f)])   # 0 for the two fates direct calibration does not have
    # log axis from 0.5, so that a count of 1 has height, with 32 pt above the highest bar for its label
    H, low = rectHeight(R), 0.5
    highest = maximum(total(m, f) for (m, _) in sets for f in FATES)
    xlim, ylim = (0.5, 4.5), (low, low * (highest / low)^(1 / (1 - 32 / H)))
    ax = openAxis(fig, R; limits = (xlim..., ylim...), yscale = log10, ylabel = "grid points", xticks = 1:4,
                  xticklabelsvisible = false, xticksize = 0, yticks = decadeTicks(ylim...), yminorticksvisible = true,
                  yminorticks = decadeMinorTicks(1.0, ylim[2]))
    px, py = dataToFigure(R, xlim, ylim; yscale = log10)
    # a count of 0 has no bar
    bar(x, w, n, color) = n > 0 && toFront!(poly!(fig.scene, Rect2f(x - w / 2, R.b, w, py(n) - R.b);
                                                  color, strokewidth = 0, space = :pixel); z = 100)
    step = 0.21 * (px(2) - px(1))
    for (f, fate) in enumerate(FATES), (i, (m, color)) in enumerate(sets)
        m == DIRECT && f in (2, 3) && continue   # direct calibration has no gate and no threshold
        x, n = px(f) + (i - 2.5) * step, total(m, fate)
        bar(x, 0.9 * step, n, tint(color))
        bar(x, 0.45 * step, number(m, fate, true), color)
        # direct-calibration points / all grid points; one number for direct calibration itself and for an empty fate
        label = m == DIRECT || n == 0 ? withCommas(n) : "$(withCommas(number(m, fate, true)))/$(withCommas(n))"
        figText(fig, x, (n > 0 ? py(n) : R.b) + 2.0, label; rotation = pi / 2, align = (:left, :center), fontsize = MIN_PT)
    end
    for (f, s) in enumerate(["rejected\noutright", "rejected\nat gate", "rejected\nat\nthreshold", "accepted"])
        figText(fig, px(f), R.b - 3.0, s; align = (:center, :top), color = INK2, fontsize = MIN_PT, lineheight = lineHeight(1.05))
    end
    x0 = R.l - 0.16 * rectWidth(R)
    opts = (halign = :left, handlelength = 1.2, labelspacing = 0.3, columnspacing = 1.2, handletextpad = 0.6)
    legendAt(fig, x0, R.b - 24, [patchKey(c) for (_, c) in sets], [m for (m, _) in sets]; ncol = 2, opts...)
    legendAt(fig, x0, R.b - 43, [patchKey(tint(INK)), patchKey(INK2)], ["all grid points", "direct-calibration points"]; opts...)
    panelLetter(fig, R, "e", "fate of every grid point")
    ax
end;

# panel f (Jaccard index with direct calibration against the threshold τ)
function drawPanelF(fig, R, paths, case)
    tc = readTable(paths.W, "threshold_curves_gated_$case.csv")
    el = caseRows(paths, "elbow.csv", case)
    st = caseRows(paths, "stages.csv", case)
    ax = openAxis(fig, R; limits = (0, 1, 0, 1.04), xlabel = "threshold τ",
                  ylabel = "Jaccard index\nwith direct calibration",
                  xticks = (0:0.2:1, tickLabels(0:0.2:1)), yticks = (0:0.2:1, tickLabels(0:0.2:1)))
    jaccardCurves!(ax, tc, el, st[st.stage .== 3, :])
    keys = Any[[lineKey(METHOD_COLOR[m]) for m in METHODS]..., elbowKey(), bestRangeKey()]
    labels = Any[METHODS..., tauElbowLabel(), "best τ range"]
    legendAt(fig, R.l + 0.42 * rectWidth(R), R.b - 19, keys, labels;
             ncol = 2, handlelength = 1.6, columnspacing = 1.2, labelspacing = 0.3)
    panelLetter(fig, R, "f", "Jaccard index against τ")
    ax
end;

# threshold-curve helpers
begin
    # a threshold curve as a step line: each value holds from its τ up to the next row's τ, the last to `last`
    function stepCurve!(ax, tau, v; last = 1.0, kw...)
        stairs!(ax, vcat(tau, last), vcat(v, v[end]); step = :post, kw...)
    end
    bestRangeKey() = [LineElement(color = (INK2, 0.45), linewidth = 3.2),
                      markerKey(:diamond, BEST_MS, INK2; strokecolor = :white, strokewidth = 0.4)]

    # Jaccard index against τ with τ_elbow (open circle) and the best τ range (thick line, diamond on top)
    function jaccardCurves!(ax, tc, el, st3)
        for m in METHODS
            e = methodRow(el, m)
            lines!(ax, [e.best_tau_from, e.best_tau_to], [e.best_jaccard, e.best_jaccard];
                   color = (METHOD_COLOR[m], 0.45), linewidth = 3.2)
        end
        for m in METHODS
            t = tc[tc.method .== m, :]
            stepCurve!(ax, t.tau, t.jaccard; color = METHOD_COLOR[m], linewidth = 1.0)
        end
        for m in METHODS
            scatter!(ax, [methodRow(el, m).tau_elbow], [methodRow(st3, m).jaccard]; marker = Circle,
                     markersize = ELBOW_MS, color = :transparent, strokecolor = METHOD_COLOR[m], strokewidth = ELBOW_SW)
        end
        # diamonds that sit on their own elbow ring go on top, so a neighbouring method's diamond cannot hide them
        for m in sort(METHODS; by = m -> methodRow(el, m).elbow_in_best_range)
            e = methodRow(el, m)
            scatter!(ax, [e.best_tau_from], [e.best_jaccard]; marker = :diamond, markersize = BEST_MS,
                     color = METHOD_COLOR[m], strokecolor = :white, strokewidth = 0.4)
        end
    end
end;
