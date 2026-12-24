### A Pluto.jl notebook ###
# v1.1.2

#> [frontmatter]
#> title = "Interactive Laplace equation"
#> description = "Draw conductors with the mouse and see the potential and the field lines around them."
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

The curves in the picture are **equipotentials**. Tick *field lines* to add the **electric field lines** in white. The flux between neighboring lines is always about the same, so the number of lines that leave a conductor is proportional to its charge.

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

At `n = 201` the solve is fast enough to follow the mouse; drop to 101 if drawing feels sluggish, or go up to 401 for more detail.
"""

# ╔═╡ 0d1c9d3e-7a55-4c47-8f5e-6a3c1f0b2d94
L = 5.0;

# ╔═╡ 560381af-e4f7-4c0e-a898-77bc97bf3157
n = 201;

# ╔═╡ b14cb25e-801b-4256-9875-ccb47e438640
md"""
### Solver

Without charge, the potential at a point is the average of the potential around it. The **relaxation method** uses this directly: put the conductors on the grid, and replace every other point by the average of its four neighbors, again and again, until nothing moves.
"""

# ╔═╡ 5b3b4779-d699-400e-a500-618c9bbefeb0
"Zero normal derivative on the edge: copy each edge point from its inward neighbor."
function mirror_edges!(V, fixed)
    n = size(V, 1)
    for (edge, inward) in ((1, 2), (n, n - 1)), k in 1:n
        fixed[edge, k] || (V[edge, k] = V[inward, k])
        fixed[k, edge] || (V[k, edge] = V[k, inward])
    end
end;

# ╔═╡ 5b3b4779-d699-400e-a500-618c9bbefebb
"""
    relax(V, fixed; open)

Replace every point that is not fixed by the average of its four neighbors, many times. Each step overshoots the average by a factor `ω`, starting from the values of two steps ago, which converges much faster.
"""
function relax(V, fixed; open = false)
    n = size(V, 1)
    ω = 2 / (1 + sinpi(1 / n))              # optimal for this grid
    weight = Float32.(ω * .!fixed)          # zero for points that are fixed
    W = copy(V)
    for step in 1:2n
        @inbounds for j in 2:n-1
            @simd for i in 2:n-1
                average = (V[i-1, j] + V[i+1, j] + V[i, j-1] + V[i, j+1]) / 4
                W[i, j] += weight[i, j] * (average - W[i, j])
            end
        end
        open && mirror_edges!(W, fixed)
        V, W = W, V
    end
    V
end;

# ╔═╡ b14cb25e-801b-4256-9875-ccb47e438641
"Is `(x, y)` within a distance `r` of the segment from `(x1, y1)` to `(x2, y2)`?"
function near(x, y, (x1, y1), (x2, y2), r)
    dx, dy = x2 - x1, y2 - y1
    t = clamp(((x - x1) * dx + (y - y1) * dy) / (dx^2 + dy^2), 0, 1)
    hypot(x - x1 - t * dx, y - y1 - t * dy) ≤ r
end;

# ╔═╡ b14cb25e-801b-4256-9875-ccb47e438646
"""
    rasterize(conductors, xs)

Put the conductors on the grid. Returns their voltages `V` and a matrix `fixed` that marks their points, with rows along `y` and columns along `x`. A point belongs to a conductor if it lies on the stroke or inside a filled shape.
"""
function rasterize(conductors, xs; width = 0.12)
    n = length(xs)
    r = max(width / 2, 0.75step(xs))        # thick enough to leave no gaps
    V, fixed = zeros(Float32, n, n), falses(n, n)
    for (; v, filled, points) in conductors
        mask = falses(n, n)
        for (p, q) in zip(points, points[2:end])
            (x1, x2), (y1, y2) = minmax(p[1], q[1]), minmax(p[2], q[2])
            columns = findall(x -> x1 - r ≤ x ≤ x2 + r, xs)
            rows = findall(y -> y1 - r ≤ y ≤ y2 + r, xs)
            for j in columns, i in rows
                mask[i, j] |= near(xs[j], xs[i], p, q, r)
            end
        end
        filled && (mask .|= inside(points, xs))
        V[mask] .= v
        fixed .|= mask
    end
    V, fixed
end;

# ╔═╡ 5b3b4779-d699-400e-a500-618c9bbefeb1
"Solve the Laplace equation, starting from the solution on a coarser grid."
function solve(conductors, xs; open = false)
    n = length(xs)
    V, fixed = rasterize(conductors, xs)
    if n > 25 && isodd(n)
        C = solve(conductors, xs[1:2:end]; open)
        a, b = (2:n+1) .÷ 2, (1:n) .÷ 2 .+ 1    # the coarse points on both sides
        V = ifelse.(fixed, V, (C[a, a] + C[b, a] + C[a, b] + C[b, b]) / 4)
    elseif open && any(fixed)
        V[.!fixed] .= sum(V[fixed]) / count(fixed)
    end
    relax(V, fixed; open)
end;

# ╔═╡ b14cb25e-801b-4256-9875-ccb47e438642
"Grid points inside a closed path. Every crossing flips between outside and inside."
function inside(points, xs)
    mask = falses(length(xs), length(xs))
    for ((x1, y1), (x2, y2)) in zip(points, points[2:end]), (i, y) in enumerate(xs)
        (y1 ≤ y) == (y2 ≤ y) && continue
        x = x1 + (y - y1) * (x2 - x1) / (y2 - y1)  # where it crosses the row
        mask[i, :] .⊻= xs .> x
    end
    mask
end;

# ╔═╡ b14cb25e-801b-4256-9875-ccb47e438643
"""
    conductor(v, points; shape, filled)

Conductor at voltage `v` along a path. A line or freehand stroke follows the points. A rectangle has them as opposite corners, and a circle as its center and a point on it.
"""
function conductor(v, points; shape = "line", filled = false)
    path = [(Float64(x), Float64(y)) for (x, y) in points]
    path[end] = path[end] .+ (0.001, 0)    # so that a single click has a length
    (x1, y1), (x2, y2) = first(path), last(path)
    if shape == "rectangle"
        path = [(x1, y1), (x2, y1), (x2, y2), (x1, y2), (x1, y1)]
    elseif shape == "circle"
        r = hypot(x2 - x1, y2 - y1)
        path = [(x1 + r * cospi(k / 36), y1 + r * sinpi(k / 36)) for k in 0:72]
    elseif filled
        path = [path; path[1]]
    end
    (; v = Float64(v), filled, points = path)
end;

# ╔═╡ 1375973e-9111-4718-8fb8-d1caca8c8760
md"""
### Picture

The potential is shown in color, blue where it is negative and red where it is positive. The equipotentials follow from the values at the corners of each grid cell, and a field line follows ``-\nabla V`` in small steps from one conductor to another.
"""

# ╔═╡ 1375973e-9111-4718-8fb8-d1caca8c8761
const COLORS = [(59, 76, 192), (141, 176, 254), (221, 221, 221), (244, 152, 122),
                (180, 4, 38)];

# ╔═╡ 1375973e-9111-4718-8fb8-d1caca8c8762
"Red, green, blue, and opacity for a value between -1 and 1."
function color(z)
    t = 2 * clamp(z, -1, 1) + 3
    k = min(floor(Int, t), 4)
    r, g, b = @. round(UInt8, COLORS[k] + (t - k) * (COLORS[k+1] - COLORS[k]))
    (r, g, b, 0xff)
end;

# ╔═╡ 1375973e-9111-4718-8fb8-d1caca8c8763
"""
    contour(xs, V, levels)

Curves on which `V` equals one of the levels. In each grid cell, a curve is a straight line between two sides of the cell. NaN separates the lines, and list `k` has the lines from cells that are crossed by about `k / 2` levels.
"""
function contour(xs, V, levels)
    lines = [Tuple{Float32,Float32}[] for k in 1:12]
    for j in 2:length(xs), i in 2:length(xs)
        corners = ((xs[j-1], xs[i-1], V[i-1, j-1]), (xs[j], xs[i-1], V[i-1, j]),
                   (xs[j], xs[i], V[i, j]), (xs[j-1], xs[i], V[i, j-1]))
        low, high = extrema(last, corners)
        points = lines[clamp(ceil(Int, 2(high - low) / step(levels)), 1, 12)]
        for level in levels
            low ≤ level ≤ high || continue
            cuts = 0
            for side in 1:4
                (x1, y1, v1), (x2, y2, v2) = corners[side], corners[side % 4 + 1]
                (v1 < level) == (v2 < level) && continue
                t = (level - v1) / (v2 - v1)
                push!(points, (x1 + t * (x2 - x1), y1 + t * (y2 - y1)))
                iseven(cuts += 1) && push!(points, (NaN, NaN))
            end
        end
    end
    lines
end;

# ╔═╡ 1375973e-9111-4718-8fb8-d1caca8c8766
"Unit vector along ``-\\nabla V``, from the four grid points around `(y, x)`."
function direction(V, y, x)
    i, j = floor(Int, y), floor(Int, x)
    a, b = y - i, x - j
    Ey = (1 - b) * (V[i, j] - V[i+1, j]) + b * (V[i, j+1] - V[i+1, j+1])
    Ex = (1 - a) * (V[i, j] - V[i, j+1]) + a * (V[i+1, j] - V[i+1, j+1])
    (Ey, Ex) ./ (hypot(Ey, Ex) + 1e-20)
end;

# ╔═╡ 1375973e-9111-4718-8fb8-d1caca8c8765
"Follow ``-\\nabla V`` in steps of `h` from a point to the next conductor, or to the edge."
function trace(V, solid, point; h = 0.5)
    n = size(V, 1)
    line = [Float64.(point)]
    for _ in 1:4n/h
        middle = line[end] .+ h/2 .* direction(V, line[end]...)
        all(1 .≤ middle .< n) || break
        next = line[end] .+ h .* direction(V, middle...)
        all(1 .≤ next .< n) || break
        push!(line, next)
        solid[round.(Int, next)...] && break
    end
    line
end;

# ╔═╡ 1375973e-9111-4718-8fb8-d1caca8c8764
"""
    field_lines(xs, V, solid, flux)

Lines along ``-\\nabla V`` from one conductor to another. The flux between neighboring lines is always about the same, so their number is proportional to the charge. NaN separates the lines.
"""
function field_lines(xs, V, solid, flux)
    # The surface consists of the sides between a solid and a free point. Each side
    # goes from one corner to the next, with the conductor on its left, and has a flux.
    Corner = Tuple{Int,Int}
    sides = Dict{Corner,Vector{Tuple{Corner,Float32}}}()
    n = size(V, 1)
    for j in 1:n, i in 1:n
        solid[i, j] || continue
        for (di, dj, from, to) in ((0, 1, (0, 1), (1, 1)), (1, 0, (1, 1), (1, 0)),
                                   (0, -1, (1, 0), (0, 0)), (-1, 0, (0, 0), (0, 1)))
            checkbounds(Bool, V, i + di, j + dj) && !solid[i+di, j+dj] || continue
            side = ((i, j) .+ to, V[i, j] - V[i+di, j+dj])
            push!(get!(Vector{Tuple{Corner,Float32}}, sides, (i, j) .+ from), side)
        end
    end

    points = Tuple{Float64,Float64}[]
    for corner in sort!(collect(keys(sides)))
        # walk around the conductor, and add up the flux of the field that leaves it
        path, total = [corner], [0.0]
        while !isempty(get(sides, path[end], ()))
            corner, f = pop!(sides[path[end]])
            push!(path, corner)
            push!(total, total[end] + max(f, 0))
        end
        # start a line after every step of flux
        N = round(Int, total[end] / flux)
        for q in total[end] * ((1:N) .- 0.5) / N
            k = searchsortedfirst(total, q)
            t = (q - total[k-1]) / (total[k] - total[k-1])
            start = @. (1 - t) * path[k-1] + t * path[k] - 0.5
            for (y, x) in trace(V, solid, start)
                push!(points, xs[1] .+ step(xs) .* (x - 1, y - 1))
            end
            push!(points, (NaN, NaN))
        end
    end
    points
end;

# ╔═╡ 1375973e-9111-4718-8fb8-d1caca8c8769
"Draw the potential, its equipotentials, the field lines, and the conductors."
function show_potential(V, xs, pad)
    n, vmax = length(xs), max(maximum(abs, V), eps(Float32))
    ΔV = vmax / 10
    curves = contour(xs[1:2:end], V[1:2:end, 1:2:end], ΔV * (-9.5:9.5))
    lines = Tuple{Float64,Float64}[]
    if pad.lines
        solid = rasterize(pad.conductors, xs)[2]
        pad.open || (solid[[1, n], :] .= true; solid[:, [1, n]] .= true)
        lines = field_lines(xs, V, solid, 3ΔV)
    end

    # everything that the browser needs to draw the picture
    image = [color(V[i, j] / vmax) for i in n:-1:1 for j in 1:n]
    floats(points) = Float32[a for point in points for a in point]
    rgb(v) = Int.(color(v / vmax)[1:3])
    data = (
        V = vec(V),
        image = collect(reinterpret(UInt8, image)),
        curves = [(points = floats(c), opacity = min(0.6, 1.2 / k)) # dense ones fade
                  for (k, c) in enumerate(curves)],
        lines = floats(lines),
        conductors = [(points = floats(c.points), c.filled, color = rgb(c.v))
                      for c in pad.conductors])

    v = round(vmax, sigdigits = 3)
    gradient = join(("rgb$c" for c in COLORS), ", ")
    @htl("""
    <div style="display: flex; gap: 8px; align-items: center; width: 604px; font: 13px system-ui, sans-serif">
        V = $(-v)
        <div style=$("flex: 1; height: 10px; background: linear-gradient(to right, $gradient)")></div>
        $v
    </div>
    <script>
    let pad
    while (!(pad = document.querySelector(".drawpad"))?.show) await new Promise(requestAnimationFrame)
    pad.show($(published_to_js(data)))
    </script>
    """)
end;

# ╔═╡ 29c6ccbc-efda-4925-8cf2-b8d85e80c7f8
begin
    """
        DrawPad(L, examples)

    A canvas you draw conductors on, bound with `@bind` like any other Pluto widget. Its value has three fields: `conductors`, `open` for the condition on the outer edge, and `lines` for whether to show the field lines. It opens with the first example.

    The browser only follows the mouse and draws what `show_potential` sends back. Everything else happens in Julia.
    """
    struct DrawPad
        L::Float64
        examples::Vector
    end

    Bonds.initial_value(p::DrawPad) = (open = false, lines = false, conductors =
        [conductor(s.v, s.points; s.shape, s.filled) for s in last(p.examples[1])])

    Bonds.transform_value(::DrawPad, value) = (open = value["open"], lines = value["lines"], conductors =
        [conductor(s["v"], s["points"]; shape = s["shape"], filled = s["filled"]) for s in value["strokes"]])

    Base.show(io::IO, m::MIME"text/html", p::DrawPad) = show(io, m, @htl("""
    <div class="drawpad">
    <style>
        .drawpad { width: 604px; font: 13px system-ui, sans-serif }
        .drawpad div { display: flex; gap: 8px; align-items: center; margin: 4px 0; white-space: nowrap }
        .drawpad canvas { width: 600px; height: 600px; border: 2px solid #777; cursor: crosshair; touch-action: none }
        .drawpad span { margin-left: auto; font-variant-numeric: tabular-nums }
    </style>
    <div>
        <label>V <input type="number" value="1" step="0.25" style="width: 4em"></label>
        <select><option>freehand<option>line<option>rectangle<option>circle</select>
        <label><input type="checkbox"> filled</label>
        <label><input type="checkbox" checked> snap</label>
        <button>undo</button>
        <button>clear</button>
        <select style="margin-left: auto">
            <option>examples…
            $((@htl("<option>$name") for (name, _) in p.examples))
        </select>
    </div>
    <canvas></canvas>
    <div>
        <select>
            <option>grounded edge: field lines can end on it (V = 0)
            <option>open edge: no field lines cross it (∂V/∂n = 0)
        </select>
        <label><input type="checkbox"> field lines</label>
        <span></span>
    </div>
    <script>
    const pad = currentScript.parentElement, canvas = pad.querySelector("canvas"), ctx = canvas.getContext("2d")
    const [voltage, filled, snap, lines] = pad.querySelectorAll("input"), [undo, clear] = pad.querySelectorAll("button")
    const [shape, example, edge] = pad.querySelectorAll("select"), readout = pad.querySelector("span")
    const L = $(p.L), examples = $(last.(p.examples))
    const N = canvas.width = canvas.height = 600 * Math.max(1, Math.round(window.devicePixelRatio))
    let strokes = [...examples[0]], drawing = false, V = [0]

    // draw the picture that Julia sends
    pad.show = data => {
        V = data.V
        const n = Math.sqrt(V.length), image = new ImageData(new Uint8ClampedArray(data.image), n)
        const small = new OffscreenCanvas(n, n)
        small.getContext("2d").putImageData(image, 0, 0)
        ctx.setTransform(1, 0, 0, 1, 0, 0)
        ctx.drawImage(small, 0.5, 0.5, n - 1, n - 1, 0, 0, N, N)

        ctx.setTransform(N / 2 / L, 0, 0, -N / 2 / L, N / 2, N / 2)     // physical coordinates
        ctx.lineJoin = "round"
        const draw = (points, width, color, cap = "butt") => {          // NaN separates the lines
            ctx.beginPath()
            for (let k = 0, pen = "moveTo"; k < points.length; k += 2) {
                if (isNaN(points[k])) pen = "moveTo"
                else { ctx[pen](points[k], points[k + 1]); pen = "lineTo" }
            }
            ctx.lineWidth = width
            ctx.lineCap = cap
            ctx.strokeStyle = ctx.fillStyle = color
            ctx.stroke()
        }
        for (let a = -L; a <= L; a += 0.5) draw([a, -L, a, L, NaN, NaN, -L, a, L, a], 0.01, "#0001")
        for (const {points, opacity} of data.curves) draw(points, 0.014, "rgb(0 0 0 / " + opacity + ")")
        draw(data.lines, 0.025, "white")
        for (const {points, filled, color} of data.conductors) {
            draw(points, 0.15, "#000a", "round")
            draw(points, 0.12, "rgb(" + color + ")", "round")
            if (filled) ctx.fill()
        }
    }

    // report the strokes to Julia
    const send = () => {
        pad.value = {open: edge.selectedIndex == 1, lines: lines.checked, strokes}
        pad.dispatchEvent(new CustomEvent("input"))
    }
    const position = e => [(2 * e.offsetX / 600 - 1) * L, (1 - 2 * e.offsetY / 600) * L]
    const corner = point => snap.checked && shape.value != "freehand" ? point.map(a => Math.round(2 * a) / 2) : point
    canvas.onpointerdown = e => {
        canvas.setPointerCapture(e.pointerId)
        const p = corner(position(e))
        strokes.push({v: +voltage.value, shape: shape.value, filled: filled.checked, points: [p, p]})
        drawing = true
        send()
    }
    canvas.onpointermove = e => {
        const p = position(e), [i, j] = p.map(a => Math.round((a / L + 1) / 2 * (Math.sqrt(V.length) - 1)))
        const v = V[j + Math.sqrt(V.length) * i] ?? 0
        readout.textContent = "V(" + p[0].toFixed(2) + ", " + p[1].toFixed(2) + ") = " + v.toFixed(3)
        if (!drawing) return
        const points = strokes.at(-1).points
        if (shape.value == "freehand") points.push(p)
        else points[1] = corner(p)
        send()
    }
    canvas.onpointerup = canvas.onpointercancel = () => drawing = false
    const cancel = e => { if (e.key == "Escape" && drawing) { drawing = false; strokes.pop(); send() } }
    window.addEventListener("keydown", cancel)
    invalidation.then(() => window.removeEventListener("keydown", cancel))

    undo.onclick = () => { strokes.pop(); send() }
    clear.onclick = () => { strokes = []; send() }
    example.onchange = () => { strokes = [...examples[example.selectedIndex - 1]]; example.selectedIndex = 0; send() }
    edge.onchange = lines.onchange = send
    pad.value = {open: false, lines: false, strokes}
    </script>
    </div>
    """))

    md"""
    **Drawing pad.** `DrawPad` is the canvas you draw on. It hands the strokes to Julia as conductors, in the same coordinates as the grid. To save the picture, right-click on it.
    """
end

# ╔═╡ b481f7a6-7d5c-4909-a22b-f10b44973690
begin
    stroke(v, points; shape = "line", filled = false) = (; v, points, shape, filled)

    examples = [
        "NCKU" => [
            stroke(+1, [(-4.5, -1.5), (-4.5, 1.5)]),                       # N
            stroke(-1, [(-4.25, 1.5), (-3.25, -1.5)]),
            stroke(+1, [(-3.0, -1.5), (-3.0, 1.5)]),
            stroke(+1, [(-0.5, 1.0), (-1.5, 1.5), (-2.0, 1.0)]),           # C
            stroke(-1, [(-2.0, 0.75), (-2.0, -0.75)]),
            stroke(+1, [(-2.0, -1.0), (-1.5, -1.5), (-0.5, -1.0)]),
            stroke(-1, [(0.5, -1.5), (0.5, 1.5)]),                         # K
            stroke(+1, [(2.0, 1.1), (0.9, 0.0), (2.0, -1.1)]),
            stroke(-1, [(3.0, 1.5), (3.0, -1.0), (3.55, -1.5)]),           # U
            stroke(+1, [(3.95, -1.5), (4.5, -1.0), (4.5, 1.5)]),
        ],
        "capacitor" => [
            stroke(+1, [(-2.5, 0.5), (2.5, 0.5)]),
            stroke(-1, [(-2.5, -0.5), (2.5, -0.5)]),
        ],
        "sharp tip" => [
            stroke(1, [(-4.5, 4.0), (4.5, 4.0)]),
            stroke(0, [(-1.0, -4.9), (0.0, 1.0), (1.0, -4.9)]; filled = true),
        ],
        "Faraday cage" => [
            stroke(+1, [(-4.0, -3.0), (-4.0, 3.0)]),
            stroke(-1, [(4.0, -3.0), (4.0, 3.0)]),
            (stroke(0, fill((2cospi(k / 9), 2sinpi(k / 9)), 2)) for k in 0:17)...,
        ],
    ]

    md"""
    **Examples.** The strokes that the drawing pad can load, including the letters it opens with.
    """
end

# ╔═╡ 3a0f0a2b-e142-48ea-8549-0895539213e9
@bind pad DrawPad(L, examples)

# ╔═╡ 11431ed4-6b55-493a-86f1-b199f2a1a665
V = solve(pad.conductors, range(-L, L, length = n); open = pad.open);

# ╔═╡ 79176171-a27e-4082-8029-4a7abc0b16eb
show_potential(V, range(-L, L, length = n), pad)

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
# ╟─b14cb25e-801b-4256-9875-ccb47e438640
# ╠═5b3b4779-d699-400e-a500-618c9bbefebb
# ╠═5b3b4779-d699-400e-a500-618c9bbefeb0
# ╠═5b3b4779-d699-400e-a500-618c9bbefeb1
# ╠═b14cb25e-801b-4256-9875-ccb47e438646
# ╠═b14cb25e-801b-4256-9875-ccb47e438641
# ╠═b14cb25e-801b-4256-9875-ccb47e438642
# ╠═b14cb25e-801b-4256-9875-ccb47e438643
# ╟─1375973e-9111-4718-8fb8-d1caca8c8760
# ╠═1375973e-9111-4718-8fb8-d1caca8c8761
# ╠═1375973e-9111-4718-8fb8-d1caca8c8762
# ╠═1375973e-9111-4718-8fb8-d1caca8c8763
# ╠═1375973e-9111-4718-8fb8-d1caca8c8764
# ╠═1375973e-9111-4718-8fb8-d1caca8c8765
# ╠═1375973e-9111-4718-8fb8-d1caca8c8766
# ╠═1375973e-9111-4718-8fb8-d1caca8c8769
# ╟─29c6ccbc-efda-4925-8cf2-b8d85e80c7f8
# ╟─b481f7a6-7d5c-4909-a22b-f10b44973690
# ╠═378b5d23-5fb6-4bf8-be1d-a29aabdf4d61
# ╟─00000000-0000-0000-0000-000000000001
# ╟─00000000-0000-0000-0000-000000000002
