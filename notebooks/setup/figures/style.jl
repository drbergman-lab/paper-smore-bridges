# The shared style of every figure: palette, sizes, the case table (axes and labels of each case), ticks, the
# theme and fonts, layout, text and legend helpers, and the maps of the CM grid.
#
# Figure code only: nothing here is needed to follow the notebooks. Read it only to change how the figures look.
# Every figure is drawn from the tables in `notebook_out/plot/` only. Lengths are in points; each figure is
# 180 mm wide.

# where a figure reads its tables (`W`: the shared tables; `D[case]`: one case's) and where it is saved (`out`)
figurePaths(out_dir) = (W = summaryDir(out_dir),
                        D = Dict(key => joinpath(out_dir, "plot", key) for key in ("round", "correlated", "k_unidentified", "ABM")),
                        out = joinpath(out_dir, "figures"))

# palette and constants
begin
    INK, INK2, MUTED, HAIR = "#0b0b0b", "#52514e", "#898781", "#e1e0d9"
    METHODS = ["CR overlap", "box bridge", "trace bridge"]
    METHOD_KEY = Dict("CR overlap" => "cr", "box bridge" => "box", "trace bridge" => "trace")
    # method colours: purple, gold, pink, none of them a hue of the data (blue) or of θA, θB, θC (green, red, grey).
    # Under red-green colour blindness those four sit at mid lightness, so the purple is dark and the gold and pink are
    # light; that keeps all seven apart in simulated deuteranopia and protanopia.
    METHOD_COLOR = Dict("CR overlap" => "#592d73", "box bridge" => "#ec9920", "trace bridge" => "#d986ac")
    METHOD_SHORT = Dict("CR overlap" => "CR\noverlap", "box bridge" => "box\nbridge", "trace bridge" => "trace\nbridge")
    DATA_COLOR = "#2a78d6"
    ACCEPT_COLOR = "#2a78d6"
    EXAMPLE_COLOR = Dict("A" => "#008300", "B" => "#e34948", "C" => "#898781")
    GATE_COLOR = "#e2e1dd"
    SCORE_CMAP = ["#cde2fb", "#86b6ef", "#3987e5", "#256abf", "#184f95", "#0d366b"]
    CHI2_CMAP = ["#6e2a0c", "#9a3d15", "#c4501f", "#eb6834", "#f3a481", "#f9cdb8", "#fdf0e9"]
    CHI2_RANGE = (0.1, 1e4)                    # log colour scale of the χ² map
    OUTLINE_WIDTH = 0.4                        # the direct-calibration outline on the maps and its legend key, in pt
    DC_CUTOFF = 5.99                           # the direct-calibration cutoff in Δχ²
    DCHI2_FLOOR = 0.1                          # Δχ² below 0.1 is drawn at 0.1 on log axes
    PRIOR_RANGE = (r = (0.02, 1.0), K = (20.0, 2000.0))
    FONT_PT = 7.0                              # base font size at print size
    WIDTH_PT = 180 / 25.4 * 72                 # figure width: 180 mm
    DASH_42 = Linestyle([0.0, 4.0, 6.0])       # matplotlib (0, (4, 2))
    DASH_425 = Linestyle([0.0, 4.0, 6.5])      # matplotlib (0, (4, 2.5))
    DOT_116 = Linestyle([0.0, 1.0, 2.6])       # matplotlib (0, (1, 1.6))
    DOTTED = Linestyle([0.0, 1.0, 2.65])       # matplotlib ":"
    MIN_PT = 6.0                               # no text below this size, subscripts and exponents included
    subText(s) = subscript(s; fontsize = MIN_PT)
    supText(s) = superscript(s; fontsize = MIN_PT)
end;

# case table
begin
    RCM_LABEL = rich("r", subText("CM"), " (1/h)")
    KCM_LABEL = rich("K", subText("CM"), " (cells)")
    SYNTHETIC_AXES = (xcol = "r_CM", ycol = "K_CM", xlabel = RCM_LABEL, ylabel = KCM_LABEL, ylabel_short = KCM_LABEL, xmul = 1,
                  ts = ("theta_star_r", "theta_star_K"), xticks = [0.02, 0.05, 0.1, 0.2, 0.4],
                  yticks = [100, 500, 1000, 1500], zoom = true)
    CASES = Dict(
        "round" => (; fig = "fig4", name = "round", grid = "79x61", SYNTHETIC_AXES...),
        "correlated" => (; fig = "fig5", name = "correlated", grid = "79x61", SYNTHETIC_AXES...),
        "k_unidentified" => (; fig = "fig6", name = "K-unidentifiable", grid = "79x61", SYNTHETIC_AXES...),
        "ABM" => (fig = "fig7", name = "ABM", grid = "11x11", xcol = "rate", ycol = "half_max",
                  xlabel = rich("cell division rate (10", supText("−3"), "/min)"),
                  ylabel = "contact inhibition (half-max)", xmul = 1000,
                  ylabel_short = "contact inhibition\n(half-max)",   # two lines, for the short panels of Fig 3
                  ts = ("theta_star_rate", "theta_star_half_max"),
                  xticks = [0.0005, 0.001, 0.002, 0.004], yticks = [0.1, 0.7, 1.3, 1.9, 2.5], zoom = false))
    CASE_ORDER = ["round", "correlated", "k_unidentified", "ABM"]
end;

# numbers, ticks and limits
begin
    minusSign(s) = replace(s, "-" => "−")
    fixedDigits(v, d) = minusSign(Printf.format(Printf.Format("%.$(d)f"), v))
    gFormat(v) = minusSign(@sprintf("%g", v))
    withCommas(n::Integer) = replace(string(n), r"(?<=\d)(?=(\d{3})+$)" => ",")

    # tick positions as matplotlib's automatic locator picks them for an axis `len` points long
    function autoTicks(lo, hi, len; vertical = false)
        nbins = clamp(floor(Int, len / (FONT_PT * (vertical ? 2 : 3))), 1, 9)
        scale = 10.0^floor(log10((hi - lo) / nbins))
        steps = [0.1, 0.2, 0.25, 0.5, 1, 2, 2.5, 5, 10, 20] .* scale
        i0 = findfirst(>=((hi - lo) / nbins * (1 - 1e-10)), steps)
        ticks = Float64[]
        for i in i0:-1:1
            ticks = [k * steps[i] for k in floor(lo / steps[i]):ceil(hi / steps[i])]
            ticks = filter(t -> lo - 1e-9 * (hi - lo) <= t <= hi + 1e-9 * (hi - lo), ticks)
            length(ticks) >= 2 && break
        end
        ticks
    end

    # labels with the fewest decimals that show every tick exactly
    function tickLabels(ticks)
        d = something(findfirst(d -> all(t -> abs(round(t; digits = d) - t) < 1e-9 * max(1, abs(t)), ticks), 0:8), 9) - 1
        [fixedDigits(t, d) for t in ticks]
    end
    numberTicks(lo, hi, len; vertical = false) = (t = autoTicks(lo, hi, len; vertical); (t, tickLabels(t)))

    # decade ticks 10^k and the minor ticks between them, for a log axis
    function decadeTicks(lo, hi)
        ks = ceil(Int, log10(lo) - 1e-9):floor(Int, log10(hi) + 1e-9)
        (10.0 .^ ks, [rich("10", supText(minusSign(string(k)))) for k in ks])
    end
    decadeMinorTicks(lo, hi) =
        [m * 10.0^k for k in (floor(Int, log10(lo)) - 1):ceil(Int, log10(hi)) for m in 2:9 if lo <= m * 10.0^k <= hi]

    # upper axis limit as matplotlib autoscales it: 5 % of the drawn range above the largest value
    autoTop(vals) = maximum(vals) + 0.05 * (maximum(vals) - minimum(vals))
end;

# theme and fonts
begin
    # DejaVu Sans Bold if the system has it, else a bundled bold font
    function boldFont()
        f = Makie.FreeTypeAbstraction.findfont("DejaVu Sans Bold")
        f !== nothing && occursin("DejaVu", f.family_name) && occursin("Bold", f.style_name) && return f
        Makie.assetpath("fonts", "NotoSans-Bold.ttf")
    end

    function paperTheme(paths)
        Theme(fontsize = FONT_PT, fonts = (; regular = "DejaVu Sans", bold = boldFont()),
              backgroundcolor = :white, figure_padding = 0,
              Axis = (spinewidth = 0.6, leftspinecolor = INK2, rightspinecolor = INK2,
                      topspinecolor = INK2, bottomspinecolor = INK2, backgroundcolor = :transparent,
                      xgridvisible = false, ygridvisible = false, xgridcolor = HAIR, ygridcolor = HAIR,
                      xgridwidth = 0.5, ygridwidth = 0.5,
                      xtickcolor = INK2, ytickcolor = INK2, xticklabelcolor = INK2, yticklabelcolor = INK2,
                      xlabelcolor = INK, ylabelcolor = INK, xtickwidth = 0.5, ytickwidth = 0.5,
                      xticksize = 2.5, yticksize = 2.5, xticklabelpad = 2.3, yticklabelpad = 3.5,
                      xlabelpadding = -0.7, ylabelpadding = 1.5,
                      xminortickcolor = INK2, yminortickcolor = INK2, xminortickwidth = 0.4,
                      yminortickwidth = 0.4, xminorticksize = 1.5, yminorticksize = 1.5),
              Colorbar = (spinewidth = 0.4, tickcolor = INK2, ticklabelcolor = INK2, tickwidth = 0.5,
                          ticksize = 2, ticklabelpad = 1.5, labelcolor = INK, minortickcolor = INK2,
                          minortickwidth = 0.4, minorticksize = 1.2,
                          leftspinecolor = INK2, rightspinecolor = INK2, topspinecolor = INK2,
                          bottomspinecolor = INK2))
    end

    # a figure of the given size in points, drawn by `draw(fig)` under the paper theme
    function paperFigure(draw, paths, width, height)
        with_theme(paperTheme(paths)) do
            fig = Figure(size = (width, height))
            draw(fig)
            fig
        end
    end

    function saveFigure(paths, fig, stem)
        mkpath(paths.out)
        save(joinpath(paths.out, stem * ".pdf"), fig; pt_per_unit = 1)
        save(joinpath(paths.out, stem * ".png"), fig; px_per_unit = 300 / 72)
        fig
    end
end;

# layout helpers
begin
    # rectangles are (l, b, r, t) in points from the figure's lower-left corner
    figureSize(fig) = Float64.(size(fig.scene))
    function fractionRect(fig; left, right, bottom, top)
        w, h = figureSize(fig)
        (l = left * w, b = bottom * h, r = right * w, t = top * h)
    end
    rectWidth(R) = R.r - R.l
    rectHeight(R) = R.t - R.b

    # split a rectangle into nrow × ncol cells (row 1 at the top); the gaps wspace and hspace
    # are fractions of the mean cell size, as in a matplotlib GridSpec
    function splitRect(R, nrow, ncol; wspace = 0.2, hspace = 0.2, widths = ones(ncol), heights = ones(nrow))
        cw = rectWidth(R) / (ncol + wspace * (ncol - 1))
        ch = rectHeight(R) / (nrow + hspace * (nrow - 1))
        ws, hs = widths .* (cw * ncol / sum(widths)), heights .* (ch * nrow / sum(heights))
        ls = [R.l + sum(ws[1:c-1]) + (c - 1) * wspace * cw for c in 1:ncol]
        ts = [R.t - sum(hs[1:r-1]) - (r - 1) * hspace * ch for r in 1:nrow]
        [(l = ls[c], b = ts[r] - hs[r], r = ls[c] + ws[c], t = ts[r]) for r in 1:nrow, c in 1:ncol]
    end

    # the relative width of an empty cell added to a splitRect row of cells `widths`, so that its two
    # neighbours end up `space` points apart (the cell plus the wspace gaps on either side of it)
    function gapCellWidth(R, widths, space; wspace = 0.2)
        n = length(widths) + 1
        cw = rectWidth(R) / (n + wspace * (n - 1))
        g = space - 2 * wspace * cw
        g * sum(widths) / (n * cw - g)
    end

    # an axis whose frame is exactly the rectangle R
    frameAxis(fig, R; kw...) = Axis(fig; bbox = BBox(R.l, R.r, R.b, R.t), kw...)
    openAxis(fig, R; kw...) = frameAxis(fig, R; topspinevisible = false, rightspinevisible = false, kw...)

    # maps from data coordinates to figure points for an axis in R with the given limits
    function dataToFigure(R, xlim, ylim; xscale = identity, yscale = identity)
        px(x) = R.l + (xscale(x) - xscale(xlim[1])) / (xscale(xlim[2]) - xscale(xlim[1])) * rectWidth(R)
        py(y) = R.b + (yscale(y) - yscale(ylim[1])) / (yscale(ylim[2]) - yscale(ylim[1])) * rectHeight(R)
        (px, py)
    end
end;

# text and legend helpers
begin
    # CairoMakie draws plots in order of their z translation; this puts a plot above every axis
    toFront!(plot; z = 200) = (translate!(plot, 0, 0, z); plot)

    # text at a figure position in points; never clipped by an axis. `align` follows the
    # glyph box matplotlib uses, so a small shift corrects Makie's taller line box.
    function figText(fig, x, y, txt; align = (:left, :bottom), fontsize = FONT_PT, color = INK,
                     font = :regular, rotation = 0.0, lineheight = 1.0)
        toFront!(figTextPlot(fig, x, y, txt; align, fontsize, color, font, rotation, lineheight))
    end
    function figTextPlot(fig, x, y, txt; align, fontsize, color, font, rotation, lineheight)
        up = align[2] == :top ? 0.168 * fontsize : align[2] == :center ? 0.084 * fontsize : 0.0
        if align[2] == :baseline && txt isa Makie.RichText   # rich text has no baseline alignment
            align, up = (align[1], :bottom), -0.236 * fontsize
        end
        text!(fig.scene, Point2f(x - up * sin(rotation), y + up * cos(rotation)); text = txt, align,
              fontsize, color, font, rotation, lineheight, space = :pixel)
    end

    # the same with a white box behind the text
    function boxedText(fig, x, y, txt; pad = 1.2, alpha = 0.85, fontsize = FONT_PT, kw...)
        t = figText(fig, x, y, txt; fontsize, kw...)
        bb = boundingbox(t, :pixel)
        o, w = minimum(bb), widths(bb)
        h = w[2] - 0.168 * fontsize   # matplotlib's glyph box, not Makie's taller line box
        toFront!(poly!(fig.scene, Rect2f(o[1] - pad, o[2] - pad, w[1] + 2pad, h + 2pad);
                       color = (:white, alpha), strokewidth = 0, space = :pixel); z = 199)
        t
    end

    # Makie line height that reproduces a matplotlib `linespacing`
    lineHeight(linespacing) = (0.236 + 0.76 * linespacing) / 1.164

    # tick labels drawn by hand (multi-line labels with matplotlib's line spacing)
    function xTickText(fig, R, xlim, positions, labels; linespacing = 1.05)
        px, _ = dataToFigure(R, xlim, (0, 1))
        for (p, s) in zip(positions, labels)
            figText(fig, px(p), R.b - 6.0, s; align = (:center, :top), color = INK2, lineheight = lineHeight(linespacing))
        end
    end
    function yTickText(fig, R, ylim, positions, labels; linespacing = 1.0, pad = 3.5)
        _, py = dataToFigure(R, (0, 1), ylim)
        for (p, s) in zip(positions, labels)
            figText(fig, R.l - pad, py(p), s; align = (:right, :center), color = INK2, lineheight = lineHeight(linespacing))
        end
    end

    # bold panel letter with a descriptive title, above the top-left corner of R
    function panelLetter(fig, R, letter, title = nothing; dx = 0.0, dy = 4.0)
        figText(fig, R.l + dx, R.t + dy, letter; fontsize = FONT_PT + 2, font = :bold)
        title === nothing || figText(fig, R.l + dx + 10, R.t + dy + 0.6, title; fontsize = FONT_PT + 0.5)
    end
    plainTitle(fig, R, title) = figText(fig, R.l, R.t + 4.6, title; fontsize = FONT_PT + 0.5)

    # frameless legend anchored at a figure point; lengths in units of the font size,
    # as in matplotlib (handlelength, labelspacing, columnspacing, handletextpad, borderpad)
    function legendAt(fig, x, y, elements, labels; halign = :center, valign = :top, ncol = 1,
                      handlelength = 2.0, labelspacing = 0.5, columnspacing = 2.0, handletextpad = 0.8,
                      borderpad = 0.4, background = :transparent)
        # Makie fills a legend row by row; reorder so that entries run down the columns
        n = length(labels)
        len = [n ÷ ncol + (c <= n % ncol) for c in 1:ncol]
        order = [sum(len[1:c-1]) + r for r in 1:maximum(len) for c in 1:ncol if r <= len[c]]
        y += valign == :top ? 1.0 : 0.0   # Makie's line box is taller than matplotlib's
        Legend(fig, elements[order], labels[order]; bbox = BBox(x, x, y, y), halign, valign, nbanks = ncol,
               framevisible = background != :transparent, framewidth = 0, framecolor = :transparent,
               backgroundcolor = background, labelsize = FONT_PT, labelcolor = INK,
               patchsize = (handlelength * FONT_PT, 0.7 * FONT_PT), patchlabelgap = handletextpad * FONT_PT,
               rowgap = max(labelspacing * FONT_PT - 2.0, 0), colgap = columnspacing * FONT_PT,
               padding = borderpad * FONT_PT, margin = (0, 0, 0, 0))
    end

    # Makie marker sizes that match a matplotlib marker size `ms` (circles: use `Circle`, same size)
    diamondSize(ms) = ms * sqrt(2) / 0.9
    starSize(ms) = 1.12 * ms
    triangleSize(ms) = ms / 0.75
    lineKey(color; linewidth = 1.2, linestyle = :solid) = LineElement(; color, linewidth, linestyle)
    markerKey(marker, ms, color; strokecolor = :transparent, strokewidth = 0) =
        MarkerElement(; marker, markersize = ms, color, strokecolor, strokewidth)
    patchKey(color; strokecolor = :transparent, strokewidth = 0) = PolyElement(; color, strokecolor, strokewidth)
    # τ_elbow is an unfilled ring and the best τ a smaller filled diamond drawn on top of it, so that both stay
    # visible where they coincide (and rings of different methods do not hide each other)
    ELBOW_MS, ELBOW_SW, BEST_MS = 7.0, 1.1, diamondSize(2.9)
    elbowKey() = markerKey(Circle, ELBOW_MS, :white; strokecolor = INK2, strokewidth = ELBOW_SW)
    thetaLabel(letter) = rich("θ", subText(letter))
    tauElbowLabel() = rich("τ", subText("elbow"))
end;

# CM-grid maps
begin
    # a grid-point column as a matrix a[i, j] (i along x, j along y)
    function gridArray(gp, col)
        a = fill(NaN, maximum(gp.i), maximum(gp.j))
        for (i, j, v) in zip(gp.i, gp.j, gp[!, col])
            a[i, j] = v
        end
        a
    end
    gridMask(gp, col) = gridArray(gp, col) .== 1

    # fractional index of v in the increasing vector xs (clamped at the ends)
    function gridPosition(xs, v)
        v <= xs[1] && return 1.0
        v >= xs[end] && return Float64(length(xs))
        k = searchsortedlast(xs, v)
        k + (v - xs[k]) / (xs[k+1] - xs[k])
    end

    # The CM grid of one case. Maps are drawn in grid-index coordinates: cell i is centred on x = i.
    function loadGrid(paths, case)
        c = CASES[case]
        gp = readTable(paths.W, gridPointsFile(case))
        ni, nj = maximum(gp.i), maximum(gp.j)
        x, y = gridArray(gp, c.xcol)[:, 1], gridArray(gp, c.ycol)[1, :]
        ds = readTable(paths.D[case], "data_side.csv")
        dc = gridMask(gp, "dc_accepted")
        xi(v) = gridPosition(log.(x), log(v))
        yj(v) = gridPosition(y, v)
        # window: every point accepted at any stage and the direct-calibration set, plus 2 cells
        xlim, ylim = (0.5, ni + 0.5), (0.5, nj + 0.5)
        if c.zoom
            accepted = copy(dc)
            for m in METHODS, s in 1:3
                accepted .|= gridMask(gp, "$(METHOD_KEY[m])_stage$s")
            end
            ii, jj = findall(vec(any(accepted; dims = 2))), findall(vec(any(accepted; dims = 1)))
            xlim = (max(first(ii) - 2, 1) - 0.5, min(last(ii) + 2, ni) + 0.5)
            ylim = (max(first(jj) - 2, 1) - 0.5, min(last(jj) + 2, nj) + 0.5)
        end
        (; c, gp, ni, nj, x, y, dc, xi, yj, xlim, ylim, gate_fail = .!gridMask(gp, "gate_pass"),
         star = (xi(ds[1, c.ts[1]]), yj(ds[1, c.ts[2]])))
    end

    # axis for a map: ticks at the θ values of the case table, limits = the window
    function mapAxis(fig, R, G; xlabels = true, ylabels = true, xlabel = true, ylabel = true, xticks = nothing)
        c = G.c
        xv = [v for v in something(xticks, c.xticks)
              if G.xlim[1] <= G.xi(v) <= G.xlim[2] && G.x[1] * 0.99 <= v <= G.x[end] * 1.01]
        yv = [v for v in c.yticks if G.ylim[1] <= G.yj(v) <= G.ylim[2]]
        ax = frameAxis(fig, R; limits = (G.xlim..., G.ylim...), xticks = G.xi.(xv), yticks = (G.yj.(yv), gFormat.(yv)),
                       xticklabelsvisible = false, yticklabelsvisible = ylabels, xticksize = 2, yticksize = 2,
                       yticklabelpad = 1.5, ylabel = c.ylabel, ylabelvisible = ylabel && ylabels)
        if xlabels   # x tick labels by hand, so that labels near an edge stay inside the axis
            px, _ = dataToFigure(R, G.xlim, G.ylim)
            span = G.xlim[2] - G.xlim[1]
            for v in xv
                p = G.xi(v)
                ha = p - G.xlim[1] < 0.07 * span ? :left : G.xlim[2] - p < 0.07 * span ? :right : :center
                figText(fig, px(p), R.b - 3.5, gFormat(v * c.xmul); align = (ha, :top), color = INK2)
            end
            xlabel && figText(fig, (R.l + R.r) / 2, R.b - 12.0, c.xlabel; align = (:center, :top))
        end
        ax
    end

    # Map cells, drawn as vector shapes: cell (i, j) covers i ± 0.5, j ± 0.5, the coordinates mapOutline! uses, so the
    # cells and the outline line up in every output. A cell reaches halfway into a neighbour only when that neighbour
    # is filled and drawn after it, which hides the seams and leaves every edge of a set in place. `colors[i, j]` is a colour, or nothing for an empty cell.
    function mapRects!(ax, G, colors)
        filled(i, j) = 1 <= i <= G.ni && 1 <= j <= G.nj && colors[i, j] !== nothing
        rings, cols = Vector{Point2f}[], RGBAf[]
        for i in 1:G.ni, j in 1:G.nj   # j fastest, so the neighbours at i + 1 and j + 1 are drawn later
            filled(i, j) || continue
            x0, x1, y0, y1 = i - 0.5, i + 0.5, j - 0.5, j + 0.5
            r, u = filled(i + 1, j), filled(i, j + 1)
            xr, yu = x1 + 0.5 * r, y1 + 0.5 * u
            push!(rings, r && u && !filled(i + 1, j + 1) ?
                         Point2f[(x0, y0), (xr, y0), (xr, y1), (x1, y1), (x1, yu), (x0, yu)] :
                         Point2f[(x0, y0), (xr, y0), (xr, yu), (x0, yu)])
            push!(cols, colors[i, j])
        end
        isempty(rings) || poly!(ax, rings; color = cols, strokewidth = 0, strokecolor = :transparent)
    end
    # cells coloured by value as heatmap! colours them (linear in RGB along the colour map, clamped at its ends);
    # NaN cells stay empty
    function mapHeatmap!(ax, G, a; colormap, colorrange, colorscale = identity)
        cmap, lims = Makie.to_colormap(colormap), colorscale.(colorrange)
        mapRects!(ax, G, [isnan(v) ? nothing : Makie.interpolated_getindex(cmap, colorscale(v), lims) for v in a])
    end
    # cells of a Bool mask in one colour
    mapCells!(ax, G, mask, color) = mapRects!(ax, G, [m ? to_color(color) : nothing for m in mask])

    # outline of the direct-calibration set (cell edges on its boundary). The line is centred on the cell edges; at 0.4 pt it
    # leaves a visible strip of colour inside a part of the set one cell tall (cells in panel d are about 1 pt tall).
    function mapOutline!(ax, G; linewidth = OUTLINE_WIDTH)
        inSet(i, j) = 1 <= i <= G.ni && 1 <= j <= G.nj && G.dc[i, j]
        segs = Point2f[]
        for i in 1:G.ni, j in 1:G.nj
            G.dc[i, j] || continue
            inSet(i - 1, j) || push!(segs, (i - 0.5, j - 0.5), (i - 0.5, j + 0.5))
            inSet(i + 1, j) || push!(segs, (i + 0.5, j - 0.5), (i + 0.5, j + 0.5))
            inSet(i, j - 1) || push!(segs, (i - 0.5, j - 0.5), (i + 0.5, j - 0.5))
            inSet(i, j + 1) || push!(segs, (i - 0.5, j + 0.5), (i + 0.5, j + 0.5))
        end
        linesegments!(ax, segs; color = INK, linewidth, linecap = :square)
    end

    mapStar!(ax, G; ms = 5.5) = scatter!(ax, [Point2f(G.star)]; marker = :star5, markersize = starSize(ms),
                                         color = :white, strokecolor = INK, strokewidth = 0.6)

    # legend of the map symbols, centred at figure fraction (x, y)
    function mapLegend(fig, y; x = 0.5)
        w, h = figureSize(fig)
        legendAt(fig, x * w, y * h,
                 [patchKey(ACCEPT_COLOR), patchKey(:white; strokecolor = INK, strokewidth = OUTLINE_WIDTH),
                  markerKey(:star5, starSize(6.5), :white; strokecolor = INK, strokewidth = 0.6), patchKey(GATE_COLOR)],
                 ["accepted (panel d)", "direct-calibration set (Δχ² ≤ 5.99)", "θ*", "fails the identifiability gate (panel d)"];
                 valign = :center, ncol = 4, handlelength = 1.2, columnspacing = 1.8)
    end
end;
