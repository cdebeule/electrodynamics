# Open the menu of demonstrations in your browser. Paste this line in Julia:
#
#     include(download("https://raw.githubusercontent.com/cdebeule/electrodynamics/main/start.jl"))
#
# or run `julia start.jl` in a copy of this repository.

VERSION ≥ v"1.10" || error("Please update Julia first, see https://julialang.org/downloads")

import Pkg
using Base64: base64encode
using Dates: format, now
using Sockets: accept, listenany, localhost
using p7zip_jll: p7zip

"Cells of a notebook, without the versions of its packages, which Pluto may change."
function cells(file)
    list = split(read(file, String), "# ╔═╡ ")[2:end]
    filter(!startswith(r"00000000|Cell order"), list)
end

"Get the newest version of everything. A notebook that you changed is moved to the folder `old`."
function update(folder)
    zip = download("https://github.com/cdebeule/electrodynamics/archive/refs/heads/main.zip")
    newest = mktempdir()
    run(pipeline(`$(p7zip()) x -o$newest $zip`, stdout=devnull))
    newest = joinpath(newest, "electrodynamics-main")
    old = joinpath(folder, "old", format(now(), "yyyy-mm-dd-HHMMSS"))
    for (dir, _, files) in walkdir(newest), name in files
        new = joinpath(dir, name)
        yours = joinpath(folder, relpath(new, newest))
        if endswith(name, ".jl") && isfile(yours) && cells(yours) != cells(new)
            mv(yours, joinpath(mkpath(old), name))
        end
        mkpath(dirname(yours))
        cp(new, yours, force=true)
    end
    isdir(old) && @info "The notebooks that were replaced are now in $old"
end

"Address that opens a notebook in Pluto. The address of Pluto itself ends with a secret key."
function link(notebook, pluto)
    path = join("%" * string(byte, base=16, pad=2) for byte in codeunits(notebook))
    replace(pluto, "/?" => "/open?execution_allowed=true&path=$path&")
end

"The page `menu.html`, with a card for every notebook that has a chapter in its first lines."
function menu(folder, pluto)
    cards = []
    for notebook in readdir(joinpath(folder, "pluto"), join=true)
        lines = eachmatch(r"^#> (\w+) = \"(.*)\"$"m, read(notebook, String))
        about = Dict(line[1] => line[2] for line in lines)
        haskey(about, "chapter") || continue
        name = replace(basename(notebook), ".jl" => "")
        image = joinpath(folder, "figures", name * ".png")
        source = isfile(image) ? "data:image/png;base64," * base64encode(read(image)) : ""
        push!(cards, parse(Int, first(split(about["chapter"], "."))) => """
            <a href="$(link(notebook, pluto))" target="$name">
                <img src="$source">
                <span>
                    <small>$(about["chapter"])</small>
                    <b>$(about["title"])</b>
                    $(about["description"])
                </span>
            </a>""")
    end
    page = read(joinpath(folder, "menu.html"), String)
    replace(page, r"<!-- start.jl .* -->" => join(last.(sort(cards, by=first)), "\n"))
end

"""
Show a page in the browser. Only an address with the secret key of Pluto gives access to it.
Returns an event that tells when the browser has received the page.
"""
function show_page(page, pluto)
    key = last(split(pluto, "?"))
    port, server = listenany(localhost, 1230)
    received = Base.Event()
    @async while isopen(server)
        browser = accept(server)
        @async begin
            request = readuntil(browser, "\r\n\r\n")
            status, text = contains(request, key) ? ("200 OK", page) : ("403 Forbidden", "")
            write(browser, "HTTP/1.1 $status\r\nContent-Type: text/html; charset=utf-8\r\n",
                  "Content-Length: $(sizeof(text))\r\nConnection: close\r\n\r\n", text)
            close(browser)
            isempty(text) || notify(received)
        end
    end
    address = "http://localhost:$port/?$key"
    Pluto.open_in_default_browser(address)
    @info "The menu of demonstrations is at $address"
    received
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

# When Pluto has started, show the menu. After that, already open a demonstration in the
# background, so that the next ones open faster. The first time, this also installs the
# packages, and we start with the Laplace equation, which does not need them.
first_time = !isdir(joinpath(first(DEPOT_PATH), "packages", "Plots"))
function started(event)
    event isa Pluto.ServerStartEvent || return
    received = show_page(menu(folder, event.address), event.address)
    open_notebook(name) = download(link(joinpath(folder, "pluto", name), event.address))
    @async begin
        wait(received)
        first_time && open_notebook("laplace.jl")
        open_notebook("two-charges-field.jl")
    end
end
@info "The notebooks are in $folder"
Pluto.run(launch_browser=false, dismiss_update_notification=true, on_event=started)
