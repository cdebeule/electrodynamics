# Open the menu of demonstrations in Pluto. Paste this line in Julia:
#
#     include(download("https://raw.githubusercontent.com/cdebeule/electrodynamics/main/start.jl"))
#
# or run `julia start.jl` in a copy of this repository.

VERSION ≥ v"1.10" || error("Please update Julia first, see https://julialang.org/downloads")

import Pkg
using p7zip_jll: p7zip

"Add the files of the repository that are not yet in `folder`. Existing files never change."
function add_files(folder)
    zip = download("https://github.com/cdebeule/electrodynamics/archive/refs/heads/main.zip")
    mktempdir() do tmp
        run(pipeline(`$(p7zip()) x -o$tmp $zip`, stdout=devnull))
        source = joinpath(tmp, "electrodynamics-main")
        for (dir, _, files) in walkdir(source), file in files
            target = joinpath(folder, relpath(joinpath(dir, file), source))
            ispath(target) && continue
            mkpath(dirname(target))
            cp(joinpath(dir, file), target)
        end
    end
end

# Without a copy of the repository, the notebooks go into the home folder.
folder = @__DIR__
if !isfile(joinpath(folder, "pluto", "index.jl"))
    folder = joinpath(homedir(), "electrodynamics")
    isdir(joinpath(folder, ".git")) || add_files(folder)
end

# Pluto gets its own environment, so the packages you installed yourself do not change.
Pkg.activate("electrodynamics-v$(VERSION.major).$(VERSION.minor)", shared=true)
haskey(Pkg.project().dependencies, "Pluto") || Pkg.add("Pluto")
import Pluto

@info "The notebooks are in $folder"
Pluto.run(notebook=joinpath(folder, "pluto", "index.jl"))
