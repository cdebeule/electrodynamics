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
    using AbstractPlutoDingetjes: Bonds
    using AbstractPlutoDingetjes.Display: published_to_js
end

# ╔═╡ 81fd7c66-5b5d-46e4-896e-8c9d0847ace6
md"""
# Interactive Laplace equation

Draw conductors with the mouse. This notebook solves the Laplace equation ``\nabla^2 V = 0`` in the space between them, and shows the **electric potential** while you draw.
"""

# ╔═╡ 6b3c5c0e-4f0a-4b39-9d8c-0f3f5a0c7e21
md"""
### Drawing

Each stroke becomes a conductor held at the voltage you set, and a single click makes a thin wire. Closed shapes can be drawn filled, so the interior is held at the same voltage as the boundary. The examples are ordinary strokes, so you can add to them or undo them.

The curves in the picture are **equipotentials**. Tick *field lines* to add the **electric field lines** in white. The electric flux between neighboring lines is always about the same, so the number of lines that leave a conductor is proportional to its charge.

### Things to try

Choose one of the examples from the menu above the picture:

- *Capacitor*: between the plates, the equipotentials are evenly spaced, so the field is uniform. Choose the *open edge* to see a capacitor in empty space.

- *Sharp tip*: the equipotentials are closest together around the tip, so the field is strongest there.

- *Faraday cage*: the potential is nearly constant inside the ring of wires, even though there are gaps between them.

### Units

Everything in this notebook is dimensionless. Laplace's equation is scale invariant, so only ratios matter. Two plates 10 units long and 1 unit apart give the same potential whether that unit is a millimeter or a meter, and doubling every voltage doubles the whole solution.

### Boundary of the domain

The potential also depends on what happens at the outer edge of the picture. There are two conditions to choose from.

**Grounded** holds it at ``V = 0``, like a metal box around everything. Field lines can end on it, so use this one for an isolated charged conductor.

**Open** imposes ``\partial V / \partial n = 0`` instead, so the field has no component perpendicular to the edge. No field lines cross the edge, and the total charge on the conductors is zero. This approximates an unbounded domain for a neutral system, such as the two plates of a capacitor. A single conductor then has no charge, and the potential is the same everywhere.
"""

# ╔═╡ 38f4ccdb-a719-470d-a149-ab62ad3fda66
md"""
### Grid

The potential is calculated on a square grid of points. Change its size or resolution here:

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

Where there is no charge, the potential at a point is the average of the potential around it. The **relaxation method** uses this directly. Start from a guess, and replace the potential at each point outside the conductors by the average of its four neighbors. Repeat this until the potential no longer changes.
"""

# ╔═╡ 5b3b4779-d699-400e-a500-618c9bbefeb0
# Zero normal derivative on the edge: copy each edge point from its inward neighbor.
function mirror_edges!(V, fixed)
    n = size(V, 1)
    for (edge, inward) in ((1, 2), (n, n - 1)), k in 1:n
        fixed[edge, k] || (V[edge, k] = V[inward, k])
        fixed[k, edge] || (V[k, edge] = V[k, inward])
    end
end;

# ╔═╡ 5b3b4779-d699-400e-a500-618c9bbefebb
# Replace the potential at every point that is not fixed by the average of its
# four neighbors, many times. This converges much faster if each step goes
# further than the average, by a factor ω between 1 and 2, starting from the
# values of two steps ago.
function relax(V, fixed, open)
    n = size(V, 1)
    ω = 2 / (1 + sinpi(1 / n))                  # optimal for this grid
    weight = Float32[f ? 0 : ω for f in fixed]  # zero for points that are fixed
    W = copy(V)
    for step in 1:2n
        for j in 2:n-1, i in 2:n-1
            average = (V[i-1, j] + V[i+1, j] + V[i, j-1] + V[i, j+1]) / 4
            W[i, j] += weight[i, j] * (average - W[i, j])
        end
        open && mirror_edges!(W, fixed)
        V, W = W, V
    end
    V
end;

# ╔═╡ b14cb25e-801b-4256-9875-ccb47e438650
begin
    # Conductor at voltage v along a path, filled or not.
    struct Conductor
        v::Float64
        path::Vector{Tuple{Float64,Float64}}
        filled::Bool
    end

    # The path of a line or freehand stroke follows its points. A rectangle has two
    # opposite corners as its points, and a circle has its center and a point on it.
    function Conductor(v, points, shape, filled)
        path = Tuple{Float64,Float64}[(x, y) for (x, y) in points]
        path[end] = path[end] .+ (0.001, 0)     # so that a single click has a length
        (x1, y1), (x2, y2) = first(path), last(path)
        if shape == "rectangle"
            path = [(x1, y1), (x2, y1), (x2, y2), (x1, y2), (x1, y1)]
        elseif shape == "circle"
            r = hypot(x2 - x1, y2 - y1)
            path = [(x1 + r * cospi(k / 36), y1 + r * sinpi(k / 36)) for k in 0:72]
        elseif filled
            push!(path, path[1])
        end
        Conductor(v, path, filled)
    end

    # Put the conductors on the grid. Returns their voltages V and a matrix that
    # marks their points, with rows along y and columns along x. A point belongs to
    # a conductor if it lies on the stroke or inside a filled shape.
    function rasterize(conductors, xs)
        n = length(xs)
        r = max(0.06, 0.75step(xs))             # half width, enough to leave no gaps
        V, fixed = zeros(Float32, n, n), fill(false, n, n)
        for (; v, path, filled) in conductors
            mask = filled ? inside(path, xs) : fill(false, n, n)
            for k in 2:length(path)
                p, q = path[k-1], path[k]
                for j in between(xs, p[1], q[1], r), i in between(xs, p[2], q[2], r)
                    mask[i, j] |= near(xs[j], xs[i], p, q, r)
                end
            end
            for k in eachindex(mask)
                mask[k] && (V[k] = v; fixed[k] = true)
            end
        end
        V, fixed
    end

    # Indices of the grid points from a to b, and up to a distance r around them.
    between(xs, a, b, r) =
        searchsortedfirst(xs, min(a, b) - r):searchsortedlast(xs, max(a, b) + r)

    # Is (x, y) within a distance r of the segment from (x1, y1) to (x2, y2)?
    function near(x, y, (x1, y1), (x2, y2), r)
        dx, dy = x2 - x1, y2 - y1
        t = clamp(((x - x1) * dx + (y - y1) * dy) / (dx^2 + dy^2), 0, 1)
        hypot(x - x1 - t * dx, y - y1 - t * dy) ≤ r
    end

    # Grid points inside a closed path. Along a row, each crossing of the path goes
    # in or out.
    function inside(path, xs)
        mask = fill(false, length(xs), length(xs))
        for k in 2:length(path), (i, y) in enumerate(xs)
            (x1, y1), (x2, y2) = path[k-1], path[k]
            (y1 ≤ y) == (y2 ≤ y) && continue
            x = x1 + (y - y1) * (x2 - x1) / (y2 - y1)       # where it crosses the row
            for j in eachindex(xs)
                xs[j] > x && (mask[i, j] = !mask[i, j])
            end
        end
        mask
    end

    md"""
    **Conductors on the grid.** `rasterize` finds the grid points that belong to a conductor, on its stroke or inside its filled shape, and gives them its voltage.
    """
end

# ╔═╡ 5b3b4779-d699-400e-a500-618c9bbefeb1
# Solve the Laplace equation. The solution on a coarser grid is a good first guess.
function solve(conductors, xs, open)
    n = length(xs)
    V, fixed = rasterize(conductors, xs)
    if n > 25 && isodd(n)
        C = solve(conductors, xs[1:2:end], open)
        for j in 1:n, i in 1:n              # average of the nearest coarse points
            i1, i2, j1, j2 = (i + 1) ÷ 2, i ÷ 2 + 1, (j + 1) ÷ 2, j ÷ 2 + 1
            guess = (C[i1, j1] + C[i2, j1] + C[i1, j2] + C[i2, j2]) / 4
            fixed[i, j] || (V[i, j] = guess)
        end
    elseif open
        average = sum(V) / max(sum(fixed), 1)   # of the conductors
        for k in eachindex(V)
            fixed[k] || (V[k] = average)
        end
    end
    relax(V, fixed, open)
end;

# ╔═╡ 1375973e-9111-4718-8fb8-d1caca8c8760
md"""
### Picture

The potential is shown in color, blue where it is negative and red where it is positive. The equipotentials follow from the values at the corners of each grid cell. A field line starts at the surface of a conductor and follows ``-\nabla V`` in small steps to the next conductor. Walking around a conductor, we start a line after every step of flux.

The code for this is in the hidden cells below. Click on the eye to the left of a cell to see it.
"""

# ╔═╡ 1375973e-9111-4718-8fb8-d1caca8c8770
begin
    const colors = [(59, 76, 192), (141, 176, 254), (221, 221, 221), (244, 152, 122),
                    (180, 4, 38)]

    # Red, green, and blue for a value between -1 and 1.
    function color(z)
        t = 2 * clamp(z, -1, 1) + 3
        k = min(floor(Int, t), 4)
        (r1, g1, b1), (r2, g2, b2) = colors[k], colors[k+1]
        mix(a, b) = round(UInt8, a + (t - k) * (b - a))
        mix(r1, r2), mix(g1, g2), mix(b1, b2)
    end

    # Curves on which V equals one of the levels. In each cell of the grid, a curve
    # is a straight line between two sides, and NaN separates the lines. They are
    # sorted into lists by the number of curves per unit length, so that we can draw
    # them lighter where they are dense.
    function contour(xs, V, levels)
        lines = [Float32[] for k in 0:25]
        for j in 2:length(xs), i in 2:length(xs)
            x1, x2, y1, y2 = xs[j-1], xs[j], xs[i-1], xs[i]
            a, b, c, d = V[i-1, j-1], V[i-1, j], V[i, j], V[i, j-1]
            corners = ((x1, y1, a), (x2, y1, b), (x2, y2, c), (x1, y2, d))
            low, high = min(a, b, c, d), max(a, b, c, d)
            m1 = ceil(Int, 1 + (low - levels[1]) / step(levels))
            m2 = floor(Int, 1 + (high - levels[1]) / step(levels))
            m1 ≤ m2 || continue                     # no level between the corners
            density = (high - low) / step(levels) / step(xs)
            list = lines[1 + clamp(round(Int, 10log2(density / 10)), 0, 25)]
            for m in max(m1, 1):min(m2, length(levels))
                level = levels[m]
                cuts = 0
                for side in 1:4
                    (xa, ya, Va), (xb, yb, Vb) = corners[side], corners[side % 4 + 1]
                    (Va < level) == (Vb < level) && continue
                    t = (level - Va) / (Vb - Va)
                    push!(list, xa + t * (xb - xa), ya + t * (yb - ya))
                    iseven(cuts += 1) && push!(list, NaN, NaN)
                end
            end
        end
        lines
    end

    md"""
    **Colors and equipotentials.** `contour` goes through the cells of the grid, and draws a line through the points where ``V`` equals one of the levels.
    """
end

# ╔═╡ 1375973e-9111-4718-8fb8-d1caca8c8771
begin
    # Field lines from one conductor to another. The flux between neighboring lines
    # is always about the same, so their number is proportional to the charge. NaN
    # separates the lines.
    function field_lines(xs, V, solid, flux)
        n = size(V, 1)
        lines, seen = Float32[], fill(false, n, n, 4)
        for j in 1:n, i in 1:n, d in 1:4
            solid[i, j] || continue
            surface = follow_surface(V, solid, i, j, d, seen)
            total = sum(last, surface; init=0.0)
            N = 2round(Int, total / 2flux)              # an even number of lines
            N == 0 && continue

            # Where to start? The height y of the surface as a function of the flux
            # q is a wave with period `total`. Its phase makes the lines as
            # symmetric as the conductor.
            height = sum(y * f for (y, x, dy, dx, f) in surface) / total
            q, wave = 0.0, 0.0im
            for (y, x, dy, dx, f) in surface
                wave += (y - height) * f * cispi(-2(q + f/2) / total)
                q += f
            end
            q = N * angle(wave) / 2π - 0.5              # in steps of flux from here on

            for (y, x, dy, dx, f) in surface    # a line starts at each integer q
                f *= N / total
                for k in ceil(Int, q):ceil(Int, q + f)-1
                    t = (k - q) / f - 0.5
                    trace!(lines, xs, V, solid, y + t * dy, x + t * dx)
                end
                q += f
            end
        end
        lines
    end

    # Walk around a conductor, starting from side d of the point (i, j), with the
    # conductor on the left. Returns the middle (y, x) and the direction (dy, dx) of
    # every side, and the flux of the field that leaves it.
    function follow_surface(V, solid, i, j, d, seen)
        n = size(V, 1)
        directions = ((0, 1), (1, 0), (0, -1), (-1, 0))         # right, up, left, down
        is_solid(i, j) = 1 ≤ i ≤ n && 1 ≤ j ≤ n && solid[i, j]
        surface = NTuple{5,Float64}[]
        is_solid((i, j) .+ directions[d]...) && return surface
        while !seen[i, j, d]
            seen[i, j, d] = true
            (oi, oj), (di, dj) = directions[d], directions[d % 4 + 1]   # out, and along
            a, b = i + oi, j + oj
            f = 1 ≤ a ≤ n && 1 ≤ b ≤ n ? max(V[i, j] - V[a, b], 0) : 0
            push!(surface, (i + oi/2, j + oj/2, di, dj, f))
            if is_solid(a + di, b + dj)
                i, j, d = a + di, b + dj, (d + 2) % 4 + 1       # turn right
            elseif is_solid(i + di, j + dj)
                i, j = i + di, j + dj                           # go straight on
            else
                d = d % 4 + 1                                   # turn left
            end
        end
        surface
    end

    # Follow the field from the grid position (y, x) in steps of h, and keep the
    # line if it ends on a conductor.
    function trace!(lines, xs, V, solid, y, x; h=0.5)
        n, start = size(V, 1), length(lines)
        for _ in 1:4n/h
            push!(lines, xs[1] + step(xs) * (x - 1), xs[1] + step(xs) * (y - 1))
            dy, dx = direction(V, y, x)
            dy, dx = direction(V, y + h/2 * dy, x + h/2 * dx)   # halfway the step
            y, x = y + h * dy, x + h * dx
            1 ≤ y < n && 1 ≤ x < n || break
            solid[round(Int, y), round(Int, x)] || continue
            push!(lines, xs[1] + step(xs) * (x - 1), xs[1] + step(xs) * (y - 1))
            push!(lines, NaN, NaN)
            return
        end
        resize!(lines, start)
    end

    # Direction of the field, from the four grid points around (y, x).
    function direction(V, y, x)
        n = size(V, 1)
        i, j = clamp(floor(Int, y), 1, n - 1), clamp(floor(Int, x), 1, n - 1)
        a, b = y - i, x - j
        Ey = (1 - b) * (V[i, j] - V[i+1, j]) + b * (V[i, j+1] - V[i+1, j+1])
        Ex = (1 - a) * (V[i, j] - V[i, j+1]) + a * (V[i+1, j] - V[i+1, j+1])
        E = hypot(Ey, Ex) + 1e-20
        Ey / E, Ex / E
    end

    md"""
    **Field lines.** `field_lines` walks around each conductor and starts a line after every step of flux. `trace!` follows it to the next conductor.
    """
end

# ╔═╡ 29c6ccbc-efda-4925-8cf2-b8d85e80c7f8
begin
    # Everything that the browser needs to draw the potential, its equipotentials,
    # the field lines, and the conductors.
    function show_potential(V, xs, pad)
        n, vmax = length(xs), max(maximum(abs, V), 1f-6)
        ΔV = vmax / 10
        image = UInt8[]                             # from the upper left corner
        for i in n:-1:1, j in 1:n
            r, g, b = color(V[i, j] / vmax)
            push!(image, r, g, b, 0xff)
        end
        curves = contour(xs, V, ΔV * (-9.5:9.5))
        lines = Float32[]
        if pad.lines
            solid = rasterize(pad.conductors, xs)[2]
            if !pad.open                        # field lines can end on a grounded edge
                for k in 1:n
                    solid[1, k] = solid[n, k] = solid[k, 1] = solid[k, n] = true
                end
            end
            lines = field_lines(xs, V, solid, 3ΔV)
        end
        conductors = [(path=c.path, filled=c.filled, color=color(c.v / vmax))
                      for c in pad.conductors]
        data = (; V=vec(V), image, curves, lines, conductors)
        Potential(data, round(vmax, sigdigits=3))
    end

    struct Potential
        data
        vmax
    end

    Base.show(io::IO, ::MIME{Symbol("text/html")}, p::Potential) = print(io, """
    <div style="display: flex; gap: 8px; align-items: center; width: 604px; font: 13px system-ui, sans-serif">
        V = $(-p.vmax)
        <div style="flex: 1; height: 10px; background: linear-gradient(to right, $(join(("rgb$c" for c in colors), ", ")))"></div>
        $(p.vmax)
    </div>
    <script>
    let pad
    while (!(pad = document.querySelector(".drawpad"))?.show) await new Promise(requestAnimationFrame)
    pad.show(""", published_to_js(p.data), """)
    </script>
    """)

    # A canvas you draw conductors on, bound with `@bind` like any other Pluto
    # widget. Its value has three fields: `conductors`, `open` for the condition
    # on the outer edge, and `lines` for whether to show the field lines. It
    # opens with the first example. The browser only follows the mouse and draws
    # what `show_potential` sends back.
    struct DrawPad
        L
        examples
    end

    Bonds.initial_value(p::DrawPad) =
        (open=false, lines=false, conductors=[Conductor(s...) for s in p.examples[1][2]])

    Bonds.transform_value(::DrawPad, value) =
        (open=value["open"], lines=value["lines"],
         conductors=Conductor[Conductor(s["v"], s["points"], s["shape"], s["filled"])
                              for s in value["strokes"]])

    # A stroke in the language of the browser
    script((v, points, shape, filled)) = """{v: $v, shape: "$shape", filled: $filled, points: [""" *
        join(("[$x, $y]" for (x, y) in points), ", ") * "]}"

    Base.show(io::IO, ::MIME{Symbol("text/html")}, p::DrawPad) = print(io, """
    <div class="drawpad">
    <style>
        .drawpad { width: 604px; font: 13px system-ui, sans-serif }
        .drawpad div { display: flex; gap: 8px; align-items: center; margin: 4px 0; white-space: nowrap }
        .drawpad label { display: flex; gap: 4px; align-items: center }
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
            $(join("<option>" * name for (name, _) in p.examples))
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
    const L = $(p.L), examples = [$(join(("[" * join(script.(strokes), ", ") * "]" for (_, strokes) in p.examples), ", "))]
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
        data.curves.forEach((points, k) => draw(points, 0.014, "rgb(0 0 0 / " + 0.6 * 2 ** (-k / 10) + ")"))
        draw(data.lines, 0.025, "white")
        for (const {path, filled, color} of data.conductors) {
            draw(path.flat(), 0.15, "#000a", "round")
            draw(path.flat(), 0.12, "rgb(" + color + ")", "round")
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

    // Julia compiles something at the first stroke, so we send the example again when the notebook is ready
    const busy = () => document.querySelector("pluto-cell.queued, pluto-cell.running")
    const first = setInterval(() => { if (!busy()) { clearInterval(first); send() } }, 500)
    </script>
    </div>
    """)

    md"""
    **Drawing pad.** `DrawPad` is the canvas you draw on. It hands the strokes to Julia as conductors, in the same coordinates as the grid, and draws the picture that `show_potential` sends back. To save the picture, right-click on it.
    """
end

# ╔═╡ b481f7a6-7d5c-4909-a22b-f10b44973690
begin
    stroke(v, points; shape="line", filled=false) = (v, points, shape, filled)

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
            stroke(0, [(-1.0, -4.9), (0.0, 1.0), (1.0, -4.9)]; filled=true),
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
V = solve(pad.conductors, range(-L, L, length=n), pad.open);

# ╔═╡ 79176171-a27e-4082-8029-4a7abc0b16eb
show_potential(V, range(-L, L, length=n), pad)

# ╔═╡ 3c4d89f8-1680-49c0-bc37-5009a9e749e8
# Layout of this page. The space of the drawing pad is kept free from the start, so the
# text does not move when it appears.
html"""<style>
pluto-output h1 { font-size: 1.7rem }
pluto-output :is(p, li) { text-align: justify; hyphens: auto }
pluto-output h3 + ul { margin-top: 0 }
[id$="13e9"] pluto-output { min-height: 664px }
[id$="13e9"]:not(.errored, :has(canvas)) pluto-output::before {
    content: "The drawing pad appears here when the notebook has started." }
</style>"""

# ╔═╡ 00000000-0000-0000-0000-000000000001
PLUTO_PROJECT_TOML_CONTENTS = """
[deps]
AbstractPlutoDingetjes = "6e696c72-6542-2067-7265-42206c756150"

[compat]
AbstractPlutoDingetjes = "~1.4.1"
"""

# ╔═╡ 00000000-0000-0000-0000-000000000002
PLUTO_MANIFEST_TOML_CONTENTS = """
# This file is machine-generated - editing it directly is not advised

julia_version = "1.13.5"
manifest_format = "2.1"
project_hash = "0417d83c2b17ad8ebf7a425ad51ecd4379d4a358"

[[deps.AbstractPlutoDingetjes]]
git-tree-sha1 = "e71ee7b4aa06b045259a7d6101e1cb45ad140bce"
registries = "General"
uuid = "6e696c72-6542-2067-7265-42206c756150"
version = "1.4.1"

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
# ╟─b14cb25e-801b-4256-9875-ccb47e438650
# ╟─1375973e-9111-4718-8fb8-d1caca8c8760
# ╟─1375973e-9111-4718-8fb8-d1caca8c8770
# ╟─1375973e-9111-4718-8fb8-d1caca8c8771
# ╟─29c6ccbc-efda-4925-8cf2-b8d85e80c7f8
# ╟─b481f7a6-7d5c-4909-a22b-f10b44973690
# ╠═378b5d23-5fb6-4bf8-be1d-a29aabdf4d61
# ╟─3c4d89f8-1680-49c0-bc37-5009a9e749e8
# ╟─00000000-0000-0000-0000-000000000001
# ╟─00000000-0000-0000-0000-000000000002
