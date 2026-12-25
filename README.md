# Electrodynamics

Interactive demonstrations for a graduate-level electrodynamics course, made with [Julia](https://julialang.org), a fast programming language for scientific computing, and its [Pluto](https://plutojl.org) notebooks. You do not need to know Julia to use them.

<p align="center">
<img src="figures/ncku.png" width="600" alt="Electric potential of conductors that spell NCKU"><br>
<em>Electric potential of conductors with voltages ±1. Draw your own in the Laplace demonstration.</em>
</p>

## Getting started

### 1. Install Julia

Open a terminal (on Windows: PowerShell), paste the line for your computer, and press Enter. If it asks a question, confirm. If this does not work, there are [other options](https://julialang.org/downloads).

Windows:

```
winget install --name Julia --id 9NJNWW8PVKMN -e -s msstore
```

macOS and Linux:

```
curl -fsSL https://install.julialang.org | sh
```

### 2. Open the demonstrations

Open a *new* terminal, paste this line, and press Enter:

```
julia -e "include(download(ARGS[1]))" https://github.com/cdebeule/electrodynamics/raw/main/start.jl
```

A menu opens in your browser. Click on a demonstration to run it. The first time, this takes a few minutes, because Julia has to install the packages.

- **Stop**: press Ctrl + C in the terminal, then close it.
- **Start again**: open a terminal, press ↑ until you see the line again, and press Enter. You then also get the newest notebooks.
- **Change a notebook**: the notebooks are in the folder `electrodynamics` in your home folder. Save your version under another name. Otherwise, it is moved to the folder `old` when you start again.

## Demonstrations

Each one has an interactive figure, things to try, the theory, and the code. The titles link to the code.

<table>
<tr valign="top">
<td width="25%"><img src="figures/two-charges-field.png" alt="Field lines and equipotentials of two opposite charges"><br><sub>2. Electrostatics 1</sub><br><b><a href="pluto/two-charges-field.jl">Equipotentials and Field Lines of Two Point Charges</a></b></td>
<td width="25%"><img src="figures/laplace.png" alt="Electric potential of conductors that spell NCKU"><br><sub>3. Electrostatics 2</sub><br><b><a href="pluto/laplace.jl">Interactive Laplace equation</a></b></td>
<td width="25%"><img src="figures/dielectric-sphere.png" alt="Field lines and equipotentials of a dielectric sphere"><br><sub>4. Dielectric Matter</sub><br><b><a href="pluto/dielectric-sphere.jl">Dielectric Sphere in a Uniform Electric Field</a></b></td>
<td width="25%"><img src="figures/current-loops.png" alt="Magnetic field lines of a Helmholtz coil"><br><sub>5. Magnetostatics</sub><br><b><a href="pluto/current-loops.jl">Magnetic Field of Two Current Loops</a></b></td>
</tr>
<tr valign="top">
<td><img src="figures/switching-on-current.png" alt="Expanding field around a wire"><br><sub>7. Electrodynamics</sub><br><b><a href="pluto/switching-on-current.jl">Switching on a Current in a Long Wire</a></b></td>
<td><img src="figures/stress-tensor.png" alt="Force on a plane between two charges"><br><sub>8. Conservation Laws</sub><br><b><a href="pluto/stress-tensor.jl">Maxwell Stress Tensor of Two Point Charges</a></b></td>
<td><img src="figures/reflection-refraction.png" alt="Plane wave on an interface"><br><sub>9. Electromagnetic Waves</sub><br><b><a href="pluto/reflection-refraction.jl">Reflection and Refraction of a Plane Wave</a></b></td>
<td><img src="figures/oscillating-charge.png" alt="Field of an oscillating charge"><br><sub>10. Radiation</sub><br><b><a href="pluto/oscillating-charge.jl">Radiation of an Oscillating Charge</a></b></td>
</tr>
</table>

## Other ways to start

- **In Julia**: paste `include(download("https://github.com/cdebeule/electrodynamics/raw/main/start.jl"))`.
- **In Pluto**: paste the link of a notebook into the "Open a notebook" box.
- **In a copy of this repository**: run `julia start.jl`. The menu then opens the notebooks in that folder.

## Adding a demonstration

Save a notebook in the folder `pluto`, with a title, a description, and a chapter in its first lines, as in the others, and a picture with the same name in the folder `figures`. The menu then shows it.
