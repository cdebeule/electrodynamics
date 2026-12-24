# Electrodynamics

Educational materials for a graduate-level electrodynamics course, including interactive Julia Pluto notebooks.

![Electric potential of conductors that spell NCKU](figures/ncku.png)

*Electric potential of conductors with voltages ±1 that spell NCKU, together with the equipotentials. Drawn with [laplace.jl](pluto/laplace.jl).*

In this course, we will visualize and interactively explore electrodynamics concepts using [Julia](https://julialang.org), a fast modern programming language well suited for scientific computing, together with [Pluto](https://plutojl.org), a reactive notebook environment for Julia.

## Getting started

1. **Install Julia.** Open a terminal and paste the line for your computer. Other options are listed on https://julialang.org/downloads.

   Windows:

   ```
   winget install --name Julia --id 9NJNWW8PVKMN -e -s msstore
   ```

   macOS and Linux:

   ```
   curl -fsSL https://install.julialang.org | sh
   ```

2. **Start Julia.** Open a new terminal, type `julia`, and press Enter.

3. **Open the demonstrations.** Paste this line in Julia and press Enter:

   ```julia
   include(download("https://raw.githubusercontent.com/cdebeule/electrodynamics/main/start.jl"))
   ```

   This installs Pluto and opens a menu in your browser. Click on a demonstration to run it.

The first time takes a few minutes, because Julia has to install the packages. The next time, start Julia, press ↑ until you see the line again, and press Enter. To stop, press Ctrl + C in the terminal.

The notebooks are saved in the folder `electrodynamics` in your home folder, and you can change them as you like. When you start again, they are automatically replaced by the newest version, and the notebooks that you changed are moved to the folder `old`. To keep working on your own version of a notebook, save it under another name.

## Demonstrations

Every notebook starts with an interactive figure. Below it, you find what the figure shows, things to try, the theory, and the code.

<table>
<tr>
<td width="50%"><a href="pluto/two-charges-field.jl"><img src="figures/two-charges-field.png" width="150" align="left" alt="Field lines and equipotentials of two opposite charges"></a>2. Electrostatics 1<br><b><a href="pluto/two-charges-field.jl">Equipotentials and Field Lines of Two Point Charges</a></b><br>Move two point charges and see how their equipotentials and field lines change.</td>
<td width="50%"><a href="pluto/laplace.jl"><img src="figures/laplace.png" width="150" align="left" alt="Electric potential of conductors that spell NCKU"></a>3. Electrostatics 2<br><b><a href="pluto/laplace.jl">Interactive Laplace equation</a></b><br>Draw conductors with the mouse and see the potential and the field lines around them.</td>
</tr>
<tr>
<td><a href="pluto/dielectric-sphere.jl"><img src="figures/dielectric-sphere.png" width="150" align="left" alt="Field lines through a dielectric sphere"></a>4. Dielectric Matter<br><b><a href="pluto/dielectric-sphere.jl">Dielectric Sphere in a Uniform Electric Field</a></b><br>Change the dielectric constant of a sphere and see how it polarizes and screens the field.</td>
<td><a href="pluto/current-loops.jl"><img src="figures/current-loops.png" width="150" align="left" alt="Magnetic field lines of a Helmholtz coil"></a>5. Magnetostatics<br><b><a href="pluto/current-loops.jl">Magnetic Field of Two Current Loops</a></b><br>Move two current loops apart and find the uniform field of a Helmholtz coil.</td>
</tr>
<tr>
<td><a href="pluto/switching-on-current.jl"><img src="figures/switching-on-current.png" width="150" align="left" alt="Expanding electric and magnetic field around a wire"></a>7. Electrodynamics<br><b><a href="pluto/switching-on-current.jl">Switching on a Current in a Long Wire</a></b><br>Watch the field of a wire build up at the speed of light, and compare it with the quasistatic approximation.</td>
<td><a href="pluto/stress-tensor.jl"><img src="figures/stress-tensor.png" width="150" align="left" alt="Force on a plane between two charges"></a>8. Conservation Laws<br><b><a href="pluto/stress-tensor.jl">Maxwell Stress Tensor of Two Point Charges</a></b><br>Put a plane between two charges and read off the force between them from the field on the plane.</td>
</tr>
<tr>
<td><a href="pluto/reflection-refraction.jl"><img src="figures/reflection-refraction.png" width="150" align="left" alt="Plane wave on an interface"></a>9. Electromagnetic Waves<br><b><a href="pluto/reflection-refraction.jl">Reflection and Refraction of a Plane Wave</a></b><br>Send a plane wave onto an interface and find Brewster's angle and total internal reflection.</td>
<td><a href="pluto/oscillating-charge.jl"><img src="figures/oscillating-charge.png" width="150" align="left" alt="Field of an oscillating charge"></a>10. Radiation<br><b><a href="pluto/oscillating-charge.jl">Radiation of an Oscillating Charge</a></b><br>See how the field lines of an oscillating charge turn into an outgoing wave.</td>
</tr>
</table>

## Other ways to open a notebook

- **From a copy of this repository**: clone or download it, and run `julia start.jl` in its folder.

- **From Pluto**: if you already use Pluto, paste the link of a notebook into the "Open a notebook" box, for example:

  https://raw.githubusercontent.com/cdebeule/electrodynamics/main/pluto/two-charges-field.jl

  Pluto first shows it without running it. Click on "Run notebook code" at the top to start it.

## Adding a demonstration

Save a Pluto notebook in the folder `pluto`, with a title, a description, and a chapter in its first lines, as in the other notebooks. The menu then lists it by itself, together with the picture of the same name in the folder `figures`. The text of the menu is in `menu.html`.
