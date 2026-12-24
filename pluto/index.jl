### A Pluto.jl notebook ###
# v1.1.2

#> [frontmatter]
#> title = "Electrodynamics"
#> description = "Menu of the demonstrations."

using Markdown
using InteractiveUtils

# ╔═╡ 0b6b2a52-3c1e-4a55-9f0e-7a0f5c1d2e01
md"""
# Electrodynamics

Click on a demonstration to open it in a new tab. The first time, this takes a few minutes, because Julia has to install the packages. The interactive Laplace equation does not need them, so you can start with that one. After the first time, every demonstration opens in less than half a minute.
"""

# ╔═╡ 0b6b2a52-3c1e-4a55-9f0e-7a0f5c1d2e03
md"""
### Using a demonstration

Move the sliders and the figure follows. Below the figure, you find what it shows, things to try, the theory, and the code. You can change the code and run it with Shift + Enter, and Pluto then updates everything that depends on it. Some of the code is hidden. Click on the eye to the left of a cell to see it.

The next time you start, you get the original notebooks back, and the ones that you changed are in the folder `old`. To keep working on your own version, save it under another name.

Every demonstration keeps running until you stop it. To do so, click on the Pluto logo at the top and then on the cross in front of its name.
"""

# ╔═╡ 0b6b2a52-3c1e-4a55-9f0e-7a0f5c1d2e06
begin
    # Title, description, and chapter of a notebook, from the lines that start with #>.
    function frontmatter(text)
        d = Dict{String,String}()
        for line in split(text, "\n")
            startswith(line, "#>") && contains(line, " = ") || continue
            name, value = split(line[4:end], " = ")
            d[name] = strip(value, '"')
        end
        d
    end

    # Notebooks in this folder that have a chapter, in the order of the chapters.
    demonstrations = let
        list = Dict{String,String}[]
        for file in readdir()               # Pluto runs a notebook in its own folder
            endswith(file, ".jl") || continue
            d = frontmatter(read(file, String))
            d["file"] = file
            haskey(d, "chapter") && push!(list, d)
        end
        sort!(list, by=d -> parse(Int, first(split(d["chapter"], "."))))
    end

    # Address that opens a notebook in this folder and runs it.
    function link(file)
        address = "open?execution_allowed=true&amp;path="
        for byte in codeunits(joinpath(pwd(), file))
            address *= "%" * string(byte, base=16, pad=2)
        end
        address
    end

    # Picture of a notebook, if there is one.
    function picture(file)
        image = joinpath("..", "figures", replace(file, ".jl" => ".png"))
        isfile(image) || return ""
        "<img src=\"data:image/png;base64," * Markdown.stringmime("image/png", read(image)) * "\">"
    end

    function menu(demonstrations)
        cards = ""
        for d in demonstrations
            cards *= """
            <a href="$(link(d["file"]))" target="$(d["file"])">
                $(picture(d["file"]))
                <span>
                    <small>$(d["chapter"])</small>
                    <b>$(get(d, "title", d["file"]))</b>
                    $(get(d, "description", ""))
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
        $cards
        </div>
        """)
    end

    md"""
    **Menu.** The hidden code of this cell makes the menu. It lists every notebook in this folder that has a chapter in its first lines, together with the picture of the same name in `figures`.
    """
end

# ╔═╡ 0b6b2a52-3c1e-4a55-9f0e-7a0f5c1d2e02
menu(demonstrations)

# ╔═╡ 0b6b2a52-3c1e-4a55-9f0e-7a0f5c1d2e07
# Layout of this page. The space of the menu is kept free from the start, so the
# text does not move when it appears.
html"""<style>
pluto-output p { text-align: justify; hyphens: auto }
[id$="2e02"] pluto-output { min-height: 619px }
[id$="2e02"]:not(.errored, :has(a)) pluto-output::before {
    content: "The menu appears here when the notebook has started.";
}
</style>"""

# ╔═╡ 00000000-0000-0000-0000-000000000001
PLUTO_PROJECT_TOML_CONTENTS = """
[deps]
"""

# ╔═╡ 00000000-0000-0000-0000-000000000002
PLUTO_MANIFEST_TOML_CONTENTS = """
# This file is machine-generated - editing it directly is not advised

julia_version = "1.13.5"
manifest_format = "2.1"
project_hash = "71853c6197a6a7f222db0f1978c7cb232b87c5ee"

[deps]
"""

# ╔═╡ Cell order:
# ╟─0b6b2a52-3c1e-4a55-9f0e-7a0f5c1d2e01
# ╟─0b6b2a52-3c1e-4a55-9f0e-7a0f5c1d2e02
# ╟─0b6b2a52-3c1e-4a55-9f0e-7a0f5c1d2e03
# ╟─0b6b2a52-3c1e-4a55-9f0e-7a0f5c1d2e06
# ╟─0b6b2a52-3c1e-4a55-9f0e-7a0f5c1d2e07
# ╟─00000000-0000-0000-0000-000000000001
# ╟─00000000-0000-0000-0000-000000000002
