### A Pluto.jl notebook ###
# v1.1.2

#> [frontmatter]
#> title = "Interactive Laplace equation"
#> description = "Draw conductors with the mouse and see the electric potential around them."
#> chapter = "3. Electrostatics 2"

using Markdown
using InteractiveUtils

# This Pluto notebook uses @bind for interactivity. When running this notebook outside of Pluto, the following 'mock version' of @bind gives bound variables a default value (instead of an error).
macro bind(def, element)
    #! format: off
    return quote
        local iv = try Base.loaded_modules[Base.PkgId(Base.UUID("6e696c72-6542-2067-7265-42206c756150"), "AbstractPlutoDingetjes")].Bonds.initial_value catch; b -> missing; end
        local el = $(esc(element))
        global $(esc(def)) = Core.applicable(Base.get, el) ? Base.get(el) : iv(el)
        el
    end
    #! format: on
end

# ╔═╡ 378b5d23-5fb6-4bf8-be1d-a29aabdf4d61
begin
    using HypertextLiteral: @htl
    using AbstractPlutoDingetjes: Bonds
    using AbstractPlutoDingetjes.Display: published_to_js
end

# ╔═╡ 81fd7c66-5b5d-46e4-896e-8c9d0847ace6
md"""
# Interactive Laplace equation

Draw conductors with the mouse. The Laplace equation ``\nabla^2 V = 0`` is solved on everything they leave free, and the potential is redrawn while you draw.
"""

# ╔═╡ 6b3c5c0e-4f0a-4b39-9d8c-0f3f5a0c7e21
md"""
### Drawing

Each stroke becomes a conductor held at the voltage you set, and a single click makes a thin wire. Closed shapes can be drawn filled, so the interior is held at the same voltage as the boundary. The examples are ordinary strokes, so you can add to them or undo them.

### Units

Everything in this notebook is dimensionless. Laplace's equation is scale invariant, so only ratios matter. Two plates 10 units long and 1 unit apart give the same potential whether that unit is a millimeter or a meter, and doubling every voltage doubles the whole solution.

### Boundary of the domain

The outer edge needs a condition of its own, and there are two to choose from.

**Grounded** holds it at ``V = 0``, like a metal box around everything. Field lines can end on it, so use this one for an isolated charged conductor.

**Open** imposes ``\partial V / \partial n = 0`` instead. No field lines cross the edge, so the total charge on the conductors is zero. This approximates an unbounded domain for a neutral system, such as the two plates of a capacitor. A single conductor gives a constant potential.
"""

# ╔═╡ 38f4ccdb-a719-470d-a149-ab62ad3fda66
md"""
### Grid

The physical domain. Everything reads `L` and `n` from here, so this is the one place to change extent or resolution.

| Parameter | Description |
|:----------|:-----------|
| `L`       | half width of the square domain, so it spans `[-L, L]` |
| `n`       | points per side; odd puts a grid point exactly at the origin |

At `n = 201` the solve is fast enough to follow the mouse; drop to 101 if drawing feels sluggish.
"""

# ╔═╡ 0d1c9d3e-7a55-4c47-8f5e-6a3c1f0b2d94
L = 5.0;

# ╔═╡ 560381af-e4f7-4c0e-a898-77bc97bf3157
n = 201;

# ╔═╡ b14cb25e-801b-4256-9875-ccb47e438646
begin
    "Is the point `(x, y)` within a distance `r` of the segment from `(x1, y1)` to `(x2, y2)`?"
    function near(x, y, (x1, y1), (x2, y2), r)
        dx, dy = x2 - x1, y2 - y1
        t = clamp(((x - x1) * dx + (y - y1) * dy) / (dx^2 + dy^2), 0, 1)
        (x - x1 - t * dx)^2 + (y - y1 - t * dy)^2 ≤ r^2
    end

    """
        rasterize(conductors, xs) -> V, fixed

    Put the conductors on the grid: `V` holds their voltages and `fixed` marks the points that belong to one. Where two overlap, the later one wins. Rows run over `y` and columns over `x`.
    """
    function rasterize(conductors, xs; width = 0.12)
        n, h = length(xs), step(xs)
        V, fixed = zeros(n, n), fill(false, n, n)
        r = max(width / 2, 0.75h)       # thick enough to leave no gaps on a coarse grid
        index(x) = (x - xs[1]) / h + 1
        between(a, b) = max(1, ceil(Int, index(a))):min(n, floor(Int, index(b)))
        for c in conductors
            path = c.closed ? [c.pts; c.pts[1:1]] : c.pts
            sides = [(p, q) for (p, q) in zip(path, path[2:end]) if p != q]
            for (p, q) in sides
                rows = between(min(p[2], q[2]) - r, max(p[2], q[2]) + r)
                columns = between(min(p[1], q[1]) - r, max(p[1], q[1]) + r)
                for j in columns, i in rows
                    if near(xs[j], xs[i], p, q, r)
                        V[i, j] = c.v
                        fixed[i, j] = true
                    end
                end
            end
            c.filled || continue
            for (i, y) in enumerate(xs)     # row by row, between pairs of crossings
                cuts = [p[1] + (y - p[2]) * (q[1] - p[1]) / (q[2] - p[2])
                        for (p, q) in sides if (p[2] ≤ y) != (q[2] ≤ y)]
                sort!(cuts)
                for k in 1:2:length(cuts)
                    inside = between(cuts[k], cuts[k+1])
                    V[i, inside] .= c.v
                    fixed[i, inside] .= true
                end
            end
        end
        V, fixed
    end

    md"""
    **Conductors.** `rasterize` puts the strokes on the grid. A grid point belongs to a conductor if it lies within half a stroke width of the path, and also anywhere inside if the shape is filled.
    """
end

# ╔═╡ 5b3b4779-d699-400e-a500-618c9bbefebb
begin
    """
        relax!(V, fixed; open, tol, maxiter)

    Successive over-relaxation. The points are colored like a checkerboard, and each sweep visits the two colors in turn, since the neighbors of a point always have the other color. Points in `fixed` never change.
    """
    function relax!(V, fixed; open = false, tol = 1e-5, maxiter = 10_000)
        n = size(V, 1)
        ω = 2 / (1 + sinpi(1 / (n - 1)))        # optimal over-relaxation for this grid
        for sweep in 1:maxiter
            open && mirror_edges!(V, fixed)
            for color in 0:1, j in 2:n-1
                @inbounds for i in 2+(j+color)%2:2:n-1
                    fixed[i, j] && continue
                    average = (V[i-1, j] + V[i+1, j] + V[i, j-1] + V[i, j+1]) / 4
                    V[i, j] += ω * (average - V[i, j])
                end
            end
            sweep % 10 == 0 && residual(V, fixed) < tol && break
        end
        V
    end

    "Zero normal derivative on the outer edge: copy each edge point from its inward neighbor."
    function mirror_edges!(V, fixed)
        n = size(V, 1)
        for k in 1:n
            fixed[1, k] || (V[1, k] = V[2, k])
            fixed[n, k] || (V[n, k] = V[n-1, k])
        end
        for k in 1:n
            fixed[k, 1] || (V[k, 1] = V[k, 2])
            fixed[k, n] || (V[k, n] = V[k, n-1])
        end
    end

    "Largest amount by which a free point differs from the average of its four neighbors."
    function residual(V, fixed)
        n, r = size(V, 1), 0.0
        @inbounds for j in 2:n-1, i in 2:n-1
            fixed[i, j] && continue
            average = (V[i-1, j] + V[i+1, j] + V[i, j-1] + V[i, j+1]) / 4
            r = max(r, abs(average - V[i, j]))
        end
        r
    end

    "Interpolate `V` to a grid with half the spacing."
    function refine(V)
        n = size(V, 1)
        W = zeros(2n - 1, 2n - 1)
        W[1:2:end, 1:2:end] = V
        W[2:2:end, :] = (W[1:2:end-2, :] + W[3:2:end, :]) / 2
        W[:, 2:2:end] = (W[:, 1:2:end-2] + W[:, 3:2:end]) / 2
        W
    end

    "Solve the Laplace equation around the conductors, starting from the solution on a grid that is twice as coarse."
    function solve(conductors, xs; open = false)
        V, fixed = rasterize(conductors, xs)
        if isodd(length(xs)) && length(xs) > 25
            guess = refine(solve(conductors, xs[1:2:end]; open))
            for j in 2:length(xs)-1, i in 2:length(xs)-1
                fixed[i, j] || (V[i, j] = guess[i, j])
            end
        end
        relax!(V, fixed; open)
    end

    md"""
    **Solver.** Sweeps the grid replacing each free point with the average of its four neighbors, held at the conductor voltages, until nothing moves. Each step overshoots the average to speed up convergence, and the first guess is the solution on a coarser grid. `mirror_edges!` applies the open boundary condition and `residual` measures how converged the potential is.
    """
end

# ╔═╡ 1375973e-9111-4718-8fb8-d1caca8c8769
begin
    const COLORS = [(59, 76, 192), (141, 176, 254), (221, 221, 221), (244, 152, 122), (180, 4, 38)]

    "Show the potential on the drawing pad, behind the strokes, and return its color bar."
    function show_potential(V)
        vmax = round(maximum(abs, V), sigdigits = 3)
        colors = join(("rgb$c" for c in COLORS), ", ")
        @htl("""
        <div style="display: flex; gap: 8px; align-items: center; width: 604px; font: 13px system-ui, sans-serif">
            V = $(0 - vmax)
            <div style=$("flex: 1; height: 10px; background: linear-gradient(to right, $colors)")></div>
            $vmax
        </div>
        <script>
        let pad
        while (!(pad = document.querySelector(".drawpad"))?.show) await new Promise(requestAnimationFrame)
        pad.show($(published_to_js(vec(Float32.(V)))))
        </script>
        """)
    end

    md"""
    **Picture.** `show_potential` hands the potential to the drawing pad, which paints it behind the strokes, from blue at the lowest voltage to red at the highest.
    """
end

# ╔═╡ b481f7a6-7d5c-4909-a22b-f10b44973690
begin
    "One conductor at voltage `v` with vertices `pts`. A filled one is always closed."
    conductor(v, pts; filled = false, closed = false) =
        (; v = Float64(v), filled, closed = closed || filled, pts = [Float64.(p) for p in pts])

    circle(x, y, r) = [(x + r * cospi(k / 36), y + r * sinpi(k / 36)) for k in 0:71]

    examples = [
        "NCKU" => [
            conductor(+1, [(-4.5, -1.5), (-4.5, 1.5)]),                       # N
            conductor(-1, [(-4.25, 1.5), (-3.25, -1.5)]),
            conductor(+1, [(-3.0, -1.5), (-3.0, 1.5)]),
            conductor(+1, [(-0.5, 1.0), (-1.5, 1.5), (-2.0, 1.0)]),           # C
            conductor(-1, [(-2.0, 0.75), (-2.0, -0.75)]),
            conductor(+1, [(-2.0, -1.0), (-1.5, -1.5), (-0.5, -1.0)]),
            conductor(-1, [(0.5, -1.5), (0.5, 1.5)]),                         # K
            conductor(+1, [(2.0, 1.1), (0.9, 0.0), (2.0, -1.1)]),
            conductor(-1, [(3.0, 1.5), (3.0, -1.0), (3.55, -1.5)]),           # U
            conductor(+1, [(3.95, -1.5), (4.5, -1.0), (4.5, 1.5)]),
        ],
        "capacitor" => [
            conductor(+1, [(-2.5, 0.5), (2.5, 0.5)]),
            conductor(-1, [(-2.5, -0.5), (2.5, -0.5)]),
        ],
        "sharp tip" => [
            conductor(1, [(-4.5, 4.0), (4.5, 4.0)]),
            conductor(0, [(-1.0, -4.9), (0.0, 1.0), (1.0, -4.9)]; filled = true),
        ],
        "Faraday cage" => [
            conductor(+1, [(-4.0, -3.0), (-4.0, 3.0)]),
            conductor(-1, [(4.0, -3.0), (4.0, 3.0)]),
            (conductor(0, [p, p .+ (1e-3, 0)]) for p in circle(0, 0, 2)[1:4:end])...,
        ],
    ]

    md"""
    **Examples.** The strokes that the drawing pad can load, including the letters it opens with.
    """
end

# ╔═╡ 29c6ccbc-efda-4925-8cf2-b8d85e80c7f8
begin
    """
        DrawPad(L, examples)

    A canvas you draw conductors on, bound with `@bind` like any other Pluto widget. Its value has two fields: `open`, the condition on the outer edge, and `conductors`, one `(v, filled, closed, pts)` per stroke with the points in physical coordinates. It opens with the first example.
    """
    struct DrawPad
        L::Float64
        examples::Vector
    end

    Bonds.initial_value(p::DrawPad) = (open = false, conductors = last(first(p.examples)))

    Bonds.transform_value(::DrawPad, value) = (
        open = value["open"],
        conductors = map(value["conductors"]) do c
            conductor(c["v"], Tuple.(c["pts"]); filled = c["filled"], closed = c["closed"])
        end)

    function Base.show(io::IO, m::MIME"text/html", p::DrawPad)
        show(io, m, @htl("""
        <div class="drawpad">
        <style>
            .drawpad { width: 604px; font: 13px system-ui, sans-serif }
            .drawpad .bar { display: flex; gap: 8px; align-items: center; margin: 4px 0; white-space: nowrap }
            .drawpad .val { width: 4em }
            .drawpad .stack { position: relative; width: 600px; height: 600px; border: 2px solid #777 }
            .drawpad .stack.open { border-style: dashed }
            .drawpad canvas { position: absolute; inset: 0; width: 100%; height: 100%; cursor: crosshair; touch-action: none }
            .drawpad .readout { margin-left: auto; font-variant-numeric: tabular-nums }
        </style>
        <div class="bar">
            <label>V <input class="val" type="number" value="1" step="0.25"></label>
            <select class="mode"><option>freehand<option>line<option>rectangle<option>circle</select>
            <label><input class="fill" type="checkbox"> filled</label>
            <label><input class="snap" type="checkbox" checked> snap</label>
            <button class="undo">undo</button>
            <button class="clear">clear</button>
            <button class="save">save</button>
            <select class="example" style="margin-left: auto">
                <option value="">examples…
                $((@htl("<option value=$(k - 1)>$name") for (k, (name, _)) in enumerate(p.examples)))
            </select>
        </div>
        <div class="stack"><canvas class="field"></canvas><canvas class="ink"></canvas></div>
        <div class="bar">
            <select class="edge"><option value="grounded">grounded edge<option value="open">open edge</select>
            <span class="note"></span>
            <span class="readout"></span>
        </div>
        <script>
        const pad = currentScript.parentElement, get = name => pad.querySelector("." + name)
        const L = $(p.L), W = 600, gap = 0.5, colors = $(collect.(COLORS)), examples = $(last.(p.examples))
        const ink = get("ink"), ratio = Math.max(1, Math.round(window.devicePixelRatio))
        ink.width = ink.height = W * ratio

        let strokes = [...examples[0]], current = null, start = null
        const all = () => current ? [...strokes, current] : strokes

        // from physical coordinates to pixels, and back
        const X = x => (x + L) / (2 * L) * W, Y = y => (L - y) / (2 * L) * W
        const position = e => {
            const r = ink.getBoundingClientRect()
            return [(e.clientX - r.left) / r.width * 2 * L - L, L - (e.clientY - r.top) / r.height * 2 * L]
        }

        // color for V / vmax = t, from -1 to 1
        const rgb = t => {
            const x = 2 + 2 * t, k = Math.min(Math.floor(x), 3)
            return colors[k].map((c, i) => c + (x - k) * (colors[k + 1][i] - c))
        }
        const palette = Float32Array.from(Array.from({length: 512}, (_, k) => rgb(k / 255.5 - 1)).flat())

        // the strokes on top of a faint lattice
        function draw(ctx = ink.getContext("2d"), scale = ratio) {
            const vmax = Math.max(1e-9, ...all().map(s => Math.abs(s.v)))
            ctx.setTransform(scale, 0, 0, scale, 0, 0)
            if (ctx.canvas == ink) ctx.clearRect(0, 0, W, W)
            ctx.lineCap = ctx.lineJoin = "round"
            ctx.strokeStyle = "rgba(0, 0, 0, 0.07)"
            ctx.lineWidth = 1
            ctx.beginPath()
            for (let a = gap; a < 2 * L; a += gap) {
                const s = Math.round(a / (2 * L) * W) + 0.5
                ctx.moveTo(s, 0); ctx.lineTo(s, W)
                ctx.moveTo(0, s); ctx.lineTo(W, s)
            }
            ctx.stroke()
            for (const s of all()) {
                ctx.beginPath()
                for (const [x, y] of s.pts) ctx.lineTo(X(x), Y(y))
                if (s.closed) ctx.closePath()
                ctx.strokeStyle = "rgba(0, 0, 0, 0.6)"; ctx.lineWidth = 9; ctx.stroke()
                ctx.strokeStyle = ctx.fillStyle = "rgb(" + rgb(s.v / vmax) + ")"; ctx.lineWidth = 7; ctx.stroke()
                if (s.filled) ctx.fill()
            }
        }

        // the potential and its equipotentials on N by N pixels, with V interpolated between grid points
        function paint(canvas, N, levels = 30) {
            const V = pad.potential, n = Math.sqrt(V.length), cell = N / (n - 1), width = N / 800
            const vmax = V.reduce((m, v) => Math.max(m, Math.abs(v)), 1e-9), dV = 2 * vmax / levels
            const clamp = x => Math.min(Math.max(x, 0), 1), image = new ImageData(N, N), rgba = image.data
            for (let row = 0, p = 0; row < N; row++) {
                const y = (N - row - 0.5) / cell, i = Math.floor(y), a = y - i
                for (let col = 0; col < N; col++, p += 4) {
                    const x = (col + 0.5) / cell, j = Math.floor(x), b = x - j, k = i + n * j
                    const V1 = V[k], V2 = V[k + 1], V3 = V[k + n], V4 = V[k + n + 1]
                    const left = V1 + a * (V2 - V1), right = V3 + a * (V4 - V3), v = left + b * (right - left)
                    const dy = V2 - V1 + b * (V4 - V3 - V2 + V1), dx = right - left
                    // distance to the nearest equipotential in pixels, from the slope of V
                    const slope = Math.sqrt(dx * dx + dy * dy) / (cell * dV), level = v / dV + 0.5
                    const line = clamp(0.7 * width + 0.5 - Math.abs(level - Math.round(level)) / (slope + 1e-9))
                    const light = 1 - 0.65 * line * clamp(2 - 5 * slope * width) * clamp(1e4 * slope - 1)
                    const c = 3 * Math.round(255.5 * (1 + v / vmax))
                    rgba[p] = light * palette[c]
                    rgba[p + 1] = light * palette[c + 1]
                    rgba[p + 2] = light * palette[c + 2]
                    rgba[p + 3] = 255
                }
            }
            canvas.width = canvas.height = N
            canvas.getContext("2d").putImageData(image, 0, 0)
        }
        pad.show = V => { pad.potential = V; paint(get("field"), W * ratio) }

        // the value of this widget, sent to Julia at most once per frame
        const state = () => ({open: get("edge").value == "open", conductors: all()})
        let waiting = false
        function update() {
            draw()
            if (waiting) return
            waiting = true
            requestAnimationFrame(() => {
                waiting = false
                pad.value = state()
                pad.dispatchEvent(new CustomEvent("input"))
            })
        }

        function shape(mode, [x1, y1], [x2, y2], snap) {
            if (mode == "line") return [[x1, y1], [x2 + 1e-3, y2]]
            if (mode == "rectangle") return [[x1, y1], [x2, y1], [x2, y2], [x1, y2]]
            let r = Math.hypot(x2 - x1, y2 - y1)
            if (snap) r = Math.round(r / gap) * gap
            const angles = Array.from({length: 72}, (_, k) => k * Math.PI / 36)
            return angles.map(a => [x1 + r * Math.cos(a), y1 + r * Math.sin(a)])
        }

        const snapped = p => get("snap").checked ? p.map(a => Math.round(a / gap) * gap) : p

        ink.onpointerdown = e => {
            ink.setPointerCapture(e.pointerId)
            const mode = get("mode").value, filled = get("fill").checked && mode != "line"
            const closed = filled || mode == "rectangle" || mode == "circle"
            start = mode == "freehand" ? position(e) : snapped(position(e))
            const pts = [start, [start[0] + 1e-3, start[1]]]
            current = {v: parseFloat(get("val").value) || 0, filled, closed, pts}
            update()
        }
        ink.onpointermove = e => {
            const p = position(e), potential = pad.potential, n = Math.sqrt(potential?.length ?? 0)
            const index = a => Math.round((a + L) / (2 * L) * (n - 1))
            const v = potential?.[index(p[1]) + n * index(p[0])]
            const label = "V(" + p[0].toFixed(2) + ", " + p[1].toFixed(2) + ")"
            get("readout").textContent = v === undefined ? label : label + " = " + v.toFixed(3)
            if (!current) return
            const mode = get("mode").value
            if (mode != "freehand") {
                current.pts = shape(mode, start, snapped(p), get("snap").checked)
            } else {
                const last = current.pts.at(-1)
                if (Math.hypot(p[0] - last[0], p[1] - last[1]) < 0.05) return
                current.pts.push(p)
            }
            update()
        }
        ink.onpointerup = ink.onpointercancel = () => {
            if (current) strokes = [...strokes, current]
            current = null
            update()
        }
        const cancel = e => { if (e.key == "Escape" && current) { current = null; update() } }
        window.addEventListener("keydown", cancel)
        invalidation.then(() => window.removeEventListener("keydown", cancel))

        get("undo").onclick = () => { strokes = strokes.slice(0, -1); update() }
        get("clear").onclick = () => { strokes = []; update() }
        get("example").onchange = e => { strokes = [...examples[e.target.value]]; e.target.value = ""; update() }
        const edge = () => {
            const open = get("edge").value == "open"
            get("stack").classList.toggle("open", open)
            get("note").textContent = open ? "no field lines cross it (∂V/∂n = 0)" : "field lines can end on it (V = 0)"
        }
        get("edge").onchange = () => { edge(); update() }
        get("save").onclick = () => {
            const picture = document.createElement("canvas"), link = document.createElement("a")
            paint(picture, 2 * W)
            draw(picture.getContext("2d"), 2)
            link.href = picture.toDataURL(); link.download = "potential.png"; link.click()
        }

        // events of the toolbars themselves are not a new value
        for (const bar of pad.querySelectorAll(".bar")) {
            bar.addEventListener("input", e => e.stopPropagation())
            bar.addEventListener("change", e => e.stopPropagation())
        }

        edge(); draw(); pad.value = state()
        </script>
        </div>
        """))
    end

    md"""
    **Drawing pad.** `DrawPad` is the canvas you draw on. It hands the strokes to Julia as conductors, in the same coordinates as the grid.
    """
end

# ╔═╡ 3a0f0a2b-e142-48ea-8549-0895539213e9
@bind pad DrawPad(L, examples)

# ╔═╡ 11431ed4-6b55-493a-86f1-b199f2a1a665
V = solve(pad.conductors, range(-L, L, length = n); open = pad.open);

# ╔═╡ 79176171-a27e-4082-8029-4a7abc0b16eb
show_potential(V)

# ╔═╡ 00000000-0000-0000-0000-000000000001
PLUTO_PROJECT_TOML_CONTENTS = """
[deps]
AbstractPlutoDingetjes = "6e696c72-6542-2067-7265-42206c756150"
HypertextLiteral = "ac1192a8-f4b3-4bfe-ba22-af5b92cd3ab2"

[compat]
AbstractPlutoDingetjes = "~1.4.1"
HypertextLiteral = "~1.0.0"
"""

# ╔═╡ 00000000-0000-0000-0000-000000000002
PLUTO_MANIFEST_TOML_CONTENTS = """
# This file is machine-generated - editing it directly is not advised

julia_version = "1.13.5"
manifest_format = "2.1"
project_hash = "61cfbc380af8389ec44b5e731d3d8dd2ddd784ec"

[[deps.AbstractPlutoDingetjes]]
git-tree-sha1 = "e71ee7b4aa06b045259a7d6101e1cb45ad140bce"
registries = "General"
uuid = "6e696c72-6542-2067-7265-42206c756150"
version = "1.4.1"

[[deps.HypertextLiteral]]
deps = ["Tricks"]
git-tree-sha1 = "d1a86724f81bcd184a38fd284ce183ec067d71a0"
registries = "General"
uuid = "ac1192a8-f4b3-4bfe-ba22-af5b92cd3ab2"
version = "1.0.0"

[[deps.Tricks]]
git-tree-sha1 = "311349fd1c93a31f783f977a71e8b062a57d4101"
registries = "General"
uuid = "410a4b4d-49e4-4fbc-ab6d-cb71b17b3775"
version = "0.1.13"

[registries.General]
url = "https://github.com/JuliaRegistries/General.git"
uuid = "23338594-aafe-5451-b93e-139f81909106"
"""

# ╔═╡ Cell order:
# ╟─81fd7c66-5b5d-46e4-896e-8c9d0847ace6
# ╟─3a0f0a2b-e142-48ea-8549-0895539213e9
# ╟─79176171-a27e-4082-8029-4a7abc0b16eb
# ╟─6b3c5c0e-4f0a-4b39-9d8c-0f3f5a0c7e21
# ╟─38f4ccdb-a719-470d-a149-ab62ad3fda66
# ╠═0d1c9d3e-7a55-4c47-8f5e-6a3c1f0b2d94
# ╠═560381af-e4f7-4c0e-a898-77bc97bf3157
# ╠═11431ed4-6b55-493a-86f1-b199f2a1a665
# ╟─b14cb25e-801b-4256-9875-ccb47e438646
# ╟─5b3b4779-d699-400e-a500-618c9bbefebb
# ╟─1375973e-9111-4718-8fb8-d1caca8c8769
# ╟─29c6ccbc-efda-4925-8cf2-b8d85e80c7f8
# ╟─b481f7a6-7d5c-4909-a22b-f10b44973690
# ╠═378b5d23-5fb6-4bf8-be1d-a29aabdf4d61
# ╟─00000000-0000-0000-0000-000000000001
# ╟─00000000-0000-0000-0000-000000000002
