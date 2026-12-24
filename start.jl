# Open the menu of demonstrations in Pluto. Paste this line in Julia:
#
#     include(download("https://raw.githubusercontent.com/cdebeule/electrodynamics/main/start.jl"))
#
# or run `julia start.jl` in a copy of this repository.

VERSION ≥ v"1.10" || error("Please update Julia first, see https://julialang.org/downloads")

import Pkg
using p7zip_jll: p7zip

"Cells of a notebook, without the versions of its packages, which Pluto may change."
cells(file) = filter(!startswith(r"00000000|Cell order"), split(read(file, String), "# ╔═╡ ")[2:end])

"Get the newest notebooks, except for those that you changed yourself."
function update(folder)
    zip = download("https://github.com/cdebeule/electrodynamics/archive/refs/heads/main.zip")
    temporary = mktempdir()
    run(pipeline(`$(p7zip()) x -o$temporary $zip`, stdout=devnull))
    newest = joinpath(temporary, "electrodynamics-main")
    originals = joinpath(folder, ".original")       # the notebooks before you changed them

    notebooks = joinpath(folder, "pluto")
    if isdir(notebooks) && !isdir(originals)
        mv(notebooks, joinpath(folder, "pluto-old"), force=true)
    end
    for dir in ("pluto", "figures"), name in readdir(joinpath(newest, dir))
        new, yours, original = joinpath.((newest, folder, originals), dir, name)
        changed = isfile(yours) && !(isfile(original) && cells(yours) == cells(original))
        mkpath(dirname(yours))
        (changed && dir == "pluto") || cp(new, yours, force=true)
    end
    mv(newest, originals, force=true)
end

# Use the notebooks next to this file, or else those in your home folder.
folder = @__DIR__
if !isdir(joinpath(folder, "pluto"))
    folder = joinpath(homedir(), "electrodynamics")
    try
        update(folder)
    catch
        isdir(joinpath(folder, "pluto")) || rethrow()
        @warn "Could not get the newest notebooks, so you see those from last time."
    end
end

# Pluto gets its own environment, so the packages that you installed yourself do not change.
Pkg.activate("electrodynamics-v$(VERSION.major).$(VERSION.minor)", shared=true)
haskey(Pkg.project().dependencies, "Pluto") || Pkg.add("Pluto")
import Pluto

# The first time, also open a demonstration, so that its packages are installed in the background.
menu, demonstration = joinpath.(folder, "pluto", ("index.jl", "two-charges-field.jl"))
first_time = !isdir(joinpath(first(DEPOT_PATH), "packages", "Plots"))
@info "The notebooks are in $folder"
Pluto.run(notebook=first_time ? [menu, demonstration] : menu, dismiss_update_notification=true)
