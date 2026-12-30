# Strength Test

Load a 3D model, choose where it is held and where something pulls or pushes, and see where the
load goes, what breaks first and at about how many kilograms. Made for 3D prints: it knows that
layers split more easily than the plastic tears. Metal works too.

![A shelf bracket on a wooden wall, with the place that breaks first](pictures/mount.png)

| | |
|---|---|
| ![](pictures/test-compare.png) Pull until it breaks, and compare materials and layer directions | ![](pictures/gcode-infill.png) Your sliced G-code with its real infill |
| ![](pictures/compare-layers.png) How much it holds with 100 % infill, or with badly stuck layers | ![](pictures/folding-shape.png) Long thin parts that bow out sideways |

- Opens STL, OBJ, GLB, glTF and G-code.
- PLA, PETG, ASA, PC, nylon, TPU, aluminium and steel, or your own values. Layers can lie in any direction.
- Compared with textbook formulas, classic benchmark parts and hooks that were really broken: see [VALIDATION.md](VALIDATION.md).

**The kilograms are rough. Don't use it where someone could get hurt if the part breaks.**

## Install

**Download:** get `strength-test-linux-x86_64.tar.gz` from the [latest release](https://github.com/krisstakos/strength-test/releases/latest),
unpack it and start `strength-test` in the folder. It needs 64-bit Linux from 2022 or newer (Ubuntu 22.04, Debian 12, Fedora 36 ...).

**Or build it yourself.** On Debian, Ubuntu and Pop!_OS:

```sh
sudo apt install g++ make pkg-config libglfw3-dev libgl-dev ocl-icd-libopencl1 zenity
git clone --recursive https://github.com/krisstakos/strength-test.git
cd strength-test
./run.sh
```

`run.sh` builds the program the first time and then starts it. `./run.sh part.stl` opens a file.
Use `git clone`, not **Download ZIP**: the ZIP doesn't contain the solver. `zenity` is only for the
**Open 3D model** button; dropping files works without it.
A graphics card with OpenCL makes it faster. Without one, or if the model doesn't fit into its
memory, the processor does the work.

## First test

1. Press **Open 3D model** (STL, OBJ, GLB, glTF), drop a file on the window, or pick an example.
2. **Anchors**: click the `+` on a screw hole, or press "Add anchor" and click where the part is held.
3. **Forces**: press "Add force", click the spot, set the weight and choose **Pull** or **Push**.
4. **Material**: choose the filament, the direction the layers are stacked in, and the infill.
5. **Test**: press "Test until it breaks".

The result appears by itself after a few seconds and follows every change.

## When it calculates

At the bottom left, whatever tab is open:

- **Calculate on every change** (on at first). Turn it off to change many things and calculate once: nothing
  starts until you press **Calculate** or F5. The old result stays for comparison, clearly marked as old.
  Only making the forces larger or smaller needs no calculation and shows at once. The program remembers this
  setting (in `settings.txt` next to it); it isn't part of a setup.
- While it works you see the stage, the time so far and a bar. While solving, the bar follows the
  error on its way down to the target, and the time left appears once it can be told. The break test shows the step, the load,
  the movement and how close the most stretched place is to breaking; nobody knows its end in advance.
- **Cancel** stops it. A new change also stops a calculation that is no longer needed.
- The break test has its own button and doesn't need Calculate first.

![Settings changed, not calculated yet](pictures/manual-changed.png)
![Calculating](pictures/manual-working.png)

## Controls

| | |
|---|---|
| Drag | look around |
| Wheel | zoom |
| Middle-drag | shift |
| Double-click | look at this spot |
| Drag an anchor or the foot of an arrow | move it |
| Drag the other end of an arrow | turn it (Ctrl: no snapping) |
| Delete | remove the selected anchor or force |
| Ctrl+S | save the setup |
| F5 | calculate |

The last session is saved automatically.

## Tabs

- **Anchors**: places that are held. A round spot, a whole flat side or a screw hole. "Held by" is what it is fixed to:
  perfectly stiff (as long as you don't choose anything), metal, wood, plastic, a rubber pad, foam tape or your own
  stiffness. A softer mount lets the part move more. "The mount gives" shows how much of the bending comes from there.
- **Forces**: how much and in which direction, with a Pull/Push switch. Several forces are possible.
- **Material**: filament or metal, layer direction, layer height, infill with its pattern, and walls. The layers can lie
  in any direction: along X, Y or Z, tilted by any angle, or click the side that was on the printer bed.
  The layer height only changes the picture. The graph shows
  how far the material stretches and where it snaps, along the layers and between them. The layer
  lines are drawn on the model; from far away only every 5th or 25th line.
- **Test**: moves the part farther and farther until it breaks and draws load against movement. You
  see whether it bends first or snaps without warning. It takes up to about 1 or 2 minutes. Drag in the graph to see any moment on the
  model; black is broken. Change the material or the layers and test again to compare the curves.
- **Model**: real size, weight, how fine the calculation is, and how the model stands: turn it by any
  angle, in steps of 90 degrees, or click the side that should be at the bottom. Anchors, forces and
  layers stay at their places on the model; forces keep pointing the same way, for example down.
- **View**: colors, the shape in which it would fold sideways, cut the model open, exaggerate the bending, save a picture.

## G-code

Open a `.gcode` or `.gcode.3mf` file from your slicer instead of a model. The program then uses the
lines as they are printed: layer height, walls, infill and the direction of the print. "Show the printed
lines" in the View tab draws them, and a slider takes off the upper layers so that you see the infill.

**Is the infill enough?** With "Real pockets" (Material tab, always on at first) every printed line is calculated
with the empty space next to it. The box at the top then says whether the infill, the walls or a full area gives
way first. The small blocks have to be finer than a printed line for that, and one of them clearly ahead. If not, the
program says "Can't tell if the infill is enough". Then use "Finest", or better: run the break test and press
"Compare with 100 % filled". That shows how much more infill can bring at best. "Averaged infill" takes the
infill as an even, softer material. That is quicker and meant for large parts, but gives no such answer.

Tried with files from PrusaSlicer and one from an old Cura. The styles of Bambu Studio and OrcaSlicer are
built in, but were not tried with real files yet. Files without comments work, but supports count as part of
the model then. `.bgcode` has to be exported as plain G-code.

## How it works

The part is divided into up to about 1 million small blocks. For all of them together the program solves
how they move and how much load each one carries (finite elements). Blocks at the
surface can be partly full, so walls keep their real thickness. Printed material is less stiff and
weaker across the layers, and layers can split when they are pulled apart or sheared. For the break
test this is repeated in steps: overstretched plastic gives way, then tears, and the load moves
to its neighbors.

## How far to trust it

It is good for comparing: a thicker rib, another layer direction, PLA or PETG. The kilograms are rough.
Against ten hooks broken by CNC Kitchen, the highest load was between 31 % too low and 35 % too high with values of the
same brand of filament. With the data sheet of another brand, standing hooks were up to 128 % too high, because layers stick
very differently from print to print. If a part is pulled apart between its layers, press "Compare with badly stuck
layers" in the Test tab and count on the lower number. See [VALIDATION.md](VALIDATION.md).

- "First damage" is the first spot that gives. Plastic often holds more before it snaps: see Test.
- At a sharp inner corner "First damage" is an average over about one printed line, and the program says so. "Away from
  the corner" shows the highest load elsewhere. The real load there depends on how sharp the printed corner is. A
  rounding is better anyway. The edges of anchors and forces are marked in the same way: real mounts give a little.
  Choose what holds the part at "Held by" to get rid of that.
- Infill comes out too stiff when the blocks are coarser than the printed lines, most of all grid that is sheared
  or pulled at an angle to its lines. Large parts get such coarse blocks even at "Finest".
- Roundings and grooves smaller than about 4 blocks show up to half of the real load too little. Use Fine.
- Long thin parts that are pushed bow out sideways (buckle) long before they break. The program checks this and
  shows "Folds sideways at". "Folding" in the View tab shows the shape. For real, slightly crooked parts the
  load is lowered with a rule for steel columns, so for plastic it is only a guide. With infill it only sees the
  whole part fold, not the thin walls inside, except with the real pockets of a G-code. With
  pockets it is only checked from 0.9 blocks per line on: coarser ones gave false alarms. The break test itself doesn't see folding, but warns about it.
- Some very long, thin strips end with "The calculation didn't settle". Then there is no result.
- Anchors never come loose: if the screw, the glue, the tape or the wall holds is not checked.
- A mount also pulls, as if it was glued on. A screwed side that lifts off, or a screw that only pushes against its hole,
  is not included. So right at the wall of a held hole there is no number.
- With a glued spot or side on a soft mount the program also looks at the plastic right at the glue. With "Perfectly stiff"
  it can't, so a part on a very small anchor can really be weaker than that shows.
- Not included: impacts, heat, load over months (PLA creeps, and then also folds much earlier), load that
  repeats often, and pieces that touch each other.
- Rubbery materials (TPU) and very large bending are only approximate.

**Don't use it where someone could get hurt if the part breaks.**

## Material values

- "PLA", "PETG", "ASA" and the other filaments: Bambu Lab data sheets, measured on printed bars, along
  the layers and between them. Where versions differ, the lower value is used.
- "PLA (CNC Kitchen)", "PETG (CNC Kitchen)": strength from bars tested by CNC Kitchen, see
  [VALIDATION.md](VALIDATION.md). How far they stretch is taken from the Bambu Lab data sheets.
- "PLA (Prusament)", "PETG (Prusament)", "ASA (Prusament)": Prusa's data sheets. Their value between the layers comes from
  a stricter test and is much lower. Stretch as above.
- Metals: usual textbook values.

Your printer decides too. If you have measured your own filament, use "Own values".

## Tests

```sh
./strength-test --test             # everything
./strength-test --test beam        # one of them
./strength-test --test benchmarks  # classic parts with known answers
./strength-test --test-ui out/ [--part 1|2|3|4|5] [model]   # plays through the window, saves pictures
```

## Thanks to

- **[Denis Demidov](https://github.com/ddemidov)** for AMGCL and VexCL, the solver libraries this is built on.
- **[CNC Kitchen](https://www.cnckitchen.com)** (Stefan Hermann), who breaks printed parts and publishes the numbers. His tests are
  the material values with his name and the hooks in [VALIDATION.md](VALIDATION.md).
- **Bambu Lab** and **Prusa** for data sheets with values along and between the layers.
- The authors of the benchmarks, papers and data sets listed in [VALIDATION.md](VALIDATION.md) and
  [testdata/benchmarks](testdata/benchmarks/README.md).

None of them is involved in this project.

## License

[MIT](LICENSE.md). The libraries have their own licenses, all in `third_party/`. AMGCL and VexCL are submodules, the others are included.

| Library | For | Licence |
|---|---|---|
| [AMGCL](https://github.com/ddemidov/amgcl) | solver | MIT |
| [VexCL](https://github.com/ddemidov/vexcl) | graphics card | MIT |
| [Boost](https://www.boost.org) (a few headers) | needed by VexCL | Boost Software License 1.0 |
| [OpenCL headers](https://github.com/KhronosGroup/OpenCL-Headers) and [C++ bindings](https://github.com/KhronosGroup/OpenCL-CLHPP) | graphics card | Apache 2.0 |
| [Dear ImGui](https://github.com/ocornut/imgui) | interface | MIT |
| [cgltf](https://github.com/jkuhlmann/cgltf) | glTF files | MIT |
| [LodePNG](https://github.com/lvandeve/lodepng) | pictures | zlib |

The download is made with `release/build.sh`, in a container with Ubuntu 22.04.

## Related

[filaSim](https://github.com/CNCKitchen/filaSim) by CNC Kitchen (AGPL-3.0) runs in the browser and puts
more infill where the load needs it. It calculates springy behavior only, not stretching until it breaks.
No code from it is used here.
