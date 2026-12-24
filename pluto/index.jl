### A Pluto.jl notebook ###
# v1.1.2

#> [frontmatter]
#> title = "Electrodynamics"
#> description = "Menu of the demonstrations."

using Markdown
using InteractiveUtils

# ╔═╡ 0b6b2a52-3c1e-4a55-9f0e-7a0f5c1d2e07
using Base64

# ╔═╡ 0b6b2a52-3c1e-4a55-9f0e-7a0f5c1d2e01
md"""
# Electrodynamics

Click on a demonstration to open it in a new tab. The first one takes a few minutes, because Julia has to install the packages. After that, each of them starts in less than half a minute.
"""

# ╔═╡ 0b6b2a52-3c1e-4a55-9f0e-7a0f5c1d2e03
md"""
### Using a demonstration

Move the sliders and the figure follows. The code is shown below the figure. You can change it and run it with Shift + Enter, and Pluto then updates everything that depends on it.

Every demonstration keeps running until you stop it. To do so, click on the Pluto logo at the top and then on the cross in front of its name.
"""

# ╔═╡ 0b6b2a52-3c1e-4a55-9f0e-7a0f5c1d2e08
md"""
The functions below make the menu. It lists every notebook in this folder that has a chapter in its first lines, together with the picture of the same name in `figures`.
"""

# ╔═╡ 0b6b2a52-3c1e-4a55-9f0e-7a0f5c1d2e04
"The settings `#> key = \"value\"` in the first lines of a notebook."
function frontmatter(path)
    header = Iterators.takewhile(!startswith("using"), eachline(path))
    found = filter(!isnothing, match.(r"^#> (\w+) = \"(.*)\"$", collect(header)))
    Dict(m[1] => m[2] for m in found)
end;

# ╔═╡ 0b6b2a52-3c1e-4a55-9f0e-7a0f5c1d2e05
demonstrations = let
    notebooks = filter(endswith(".jl"), readdir(@__DIR__, join=true))
    list = [(; path, info=frontmatter(path)) for path in notebooks]
    filter!(d -> haskey(d.info, "chapter"), list)
    number(d) = tryparse(Int, first(split(d.info["chapter"], ".")))
    sort!(list, by=d -> something(number(d), 0))
end;

# ╔═╡ 0b6b2a52-3c1e-4a55-9f0e-7a0f5c1d2e06
begin
    "Link that opens a notebook and runs it."
    function link(path)
        escape(s) = join("%" * string(byte, base=16, pad=2) for byte in codeunits(s))
        "open?execution_allowed=true&amp;path=" * replace(path, r"[^A-Za-z0-9/._-]" => escape)
    end

    "Picture of a notebook, if there is one."
    function picture(path)
        name = first(splitext(basename(path)))
        file = joinpath(dirname(path), "..", "figures", name * ".png")
        isfile(file) ? "<img src=\"data:image/png;base64,$(base64encode(read(file)))\">" : ""
    end

    function menu(demonstrations)
        cards = map(demonstrations) do (; path, info)
            """
            <a href="$(link(path))" target="$(basename(path))">
                $(picture(path))
                <span>
                    <small>$(info["chapter"])</small>
                    <b>$(get(info, "title", basename(path)))</b>
                    $(get(info, "description", ""))
                </span>
            </a>
            """
        end
        HTML("""
        <div class="menu">
        <style>
            .menu { display: grid; grid-template-columns: 1fr 1fr; gap: 10px }
            .menu a { display: flex; gap: 12px; padding: 8px; border: 1px solid #8886; border-radius: 8px;
                      color: inherit; font: 13px/1.35 system-ui, sans-serif; text-decoration: none }
            .menu a:hover { border-color: #3b4cc0; box-shadow: 0 0 0 1px #3b4cc0 }
            .menu img { width: 120px; height: 120px; border-radius: 4px }
            .menu small, .menu b { display: block; margin-bottom: 3px }
            .menu small { opacity: 0.7 }
            .menu b { font-size: 14px }
        </style>
        $(join(cards))
        </div>
        """)
    end

    md"""
    **Menu.** `menu` makes a card for each demonstration, which opens the notebook in Pluto.
    """
end

# ╔═╡ 0b6b2a52-3c1e-4a55-9f0e-7a0f5c1d2e02
menu(demonstrations)

# ╔═╡ 00000000-0000-0000-0000-000000000001
PLUTO_PROJECT_TOML_CONTENTS = """
[deps]
Base64 = "2a0f44e3-6c83-55bd-87e4-b1978d98bd5f"
"""

# ╔═╡ 00000000-0000-0000-0000-000000000002
PLUTO_MANIFEST_TOML_CONTENTS = """
# This file is machine-generated - editing it directly is not advised

julia_version = "1.13.5"
manifest_format = "2.1"
project_hash = "ecb2f7abddeec74500f69ded078598dc5aa52d21"

[[deps.Base64]]
uuid = "2a0f44e3-6c83-55bd-87e4-b1978d98bd5f"
version = "1.11.0"
"""

# ╔═╡ Cell order:
# ╟─0b6b2a52-3c1e-4a55-9f0e-7a0f5c1d2e01
# ╟─0b6b2a52-3c1e-4a55-9f0e-7a0f5c1d2e02
# ╟─0b6b2a52-3c1e-4a55-9f0e-7a0f5c1d2e03
# ╟─0b6b2a52-3c1e-4a55-9f0e-7a0f5c1d2e08
# ╠═0b6b2a52-3c1e-4a55-9f0e-7a0f5c1d2e04
# ╠═0b6b2a52-3c1e-4a55-9f0e-7a0f5c1d2e05
# ╟─0b6b2a52-3c1e-4a55-9f0e-7a0f5c1d2e06
# ╠═0b6b2a52-3c1e-4a55-9f0e-7a0f5c1d2e07
# ╟─00000000-0000-0000-0000-000000000001
# ╟─00000000-0000-0000-0000-000000000002
