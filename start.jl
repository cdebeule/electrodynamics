# Open the menu of demonstrations in Pluto. Paste this line in Julia:
#
#     include(download("https://raw.githubusercontent.com/cdebeule/electrodynamics/main/start.jl"))
#
# or run `julia start.jl` in a copy of this repository.

VERSION ≥ v"1.10" || error("Please update Julia first, see https://julialang.org/downloads")

import Pkg
using Dates: format, now
using p7zip_jll: p7zip

"Cells of a notebook, without the versions of its packages, which Pluto may change."
cells(file) = filter(!startswith(r"00000000|Cell order"), split(read(file, String), "# ╔═╡ ")[2:end])

"Get the newest notebooks. If you have a different version of one, it is moved to the folder `old`."
function update(folder)
    zip = download("https://github.com/cdebeule/electrodynamics/archive/refs/heads/main.zip")
    temporary = mktempdir()
    run(pipeline(`$(p7zip()) x -o$temporary $zip`, stdout=devnull))
    old = joinpath(folder, "old", format(now(), "yyyy-mm-dd-HHMMSS"))
    for dir in ("pluto", "figures")
        newest = joinpath(temporary, "electrodynamics-main", dir)
        for name in readdir(newest)
            new, yours = joinpath(newest, name), joinpath(folder, dir, name)
            if dir == "pluto" && isfile(yours) && cells(yours) != cells(new)
                mv(yours, joinpath(mkpath(old), name))
            end
            mkpath(dirname(yours))
            cp(new, yours, force=true)
        end
    end
    isdir(old) && @info "The notebooks that were replaced are now in $old"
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

# The first time, also open two demonstrations in the background. The Laplace equation is
# ready at once, and the two charges install the packages that the others need.
first_time = !isdir(joinpath(first(DEPOT_PATH), "packages", "Plots"))
notebooks = first_time ? ["index.jl", "laplace.jl", "two-charges-field.jl"] : ["index.jl"]
@info "The notebooks are in $folder"
Pluto.run(notebook=joinpath.(folder, "pluto", notebooks), dismiss_update_notification=true)
