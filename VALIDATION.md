# How well do the numbers match reality?

Short version: the calculation itself is accurate. The break loads are rough, mostly because
printed plastic varies a lot. Expect a result to be off by a third, sometimes by half. If layers
are pulled apart and only a data sheet is known, the part can hold less than half of the number shown. Comparing two versions of a part is more reliable than a single number.

## Against textbook formulas

| Check | Difference |
|---|---|
| Printed beam, bending (layers along X, Y, Z) | about -0.5 % |
| Printed beam, stress on the top side | within 1 % |
| Steel beam, bending | +0.1 % |
| Stress at the edge of a hole in a plate | +0.2 % |
| Plates 7.8 to 9.1 blocks thick, bending / stress | within 3 % / 3 % |
| Bar with layers tilted by 40 degrees, stretch and load between the layers | 0.0 % |
| Bracket turned by three angles, compared with the straight one | 0.0 % |
| Beam with 1.2 mm walls and infill, bending | +1 % |
| Bar pulled apart along the layers, strength x area | +0.1 % |
| Bar pulled apart between the layers | -0.1 % |
| Bar bent until it folds | +10 % |

These run with `./strength-test --test`.

### First damage at sharp corners

At a perfectly sharp inner corner the stress of a single point has no limit: finer blocks always show more. So the
program takes the average over a spot of about one printed line (0.45 mm for metal). First damage at the four detail
levels, before and with this average:

| Part | | Fast | Balanced | Fine | Finest |
|---|---|---|---|---|---|
| Sharp corner (10 mm thick angle) | single points | 6.6 N | 5.8 N | 4.9 N | 4.5 N |
| | average | 5.5 N | 5.7 N | 5.4 N | 5.8 N |
| Bracket example, PLA | single points | 50 N | 47 N | 36 N | 35 N |
| | average | 32 N | 32 N | 33 N | 35 N |
| Bracket example, PLA, force on a spot | single points | 161 N | 168 N | 135 N | 106 N |
| | average | 102 N | 145 N | 115 N | 121 N |
| | away from the corner | 222 N | 207 N | 196 N | 214 N |
| Bracket example, steel | single points | 405 N | 364 N | 273 N | |
| | average | 344 N | 319 N | 298 N | 288 N |
| Hook example (rounded) | single points | 124 N | 120 N | 114 N | 109 N |
| | average | 114 N | 109 N | 108 N | 116 N |
| Plate with a hole | single points | 1788 N | 1694 N | 1672 N | 1678 N |
| | average | 1761 N | 1679 N | 1638 N | 1689 N |

- It depends on the case how steady it is: the bracket with the force on a spot is still up to 20 % off with coarse blocks,
  because the corner lies differently in the blocks at every level. The load away from the corner is steadier.
- If the blocks are coarser than the spot, the program calculates from the angle of the corner how much more there would
  be in the spot (Williams' theory) and says that the number is estimated.
- How large the spot really is for a printed plastic was not measured here. A larger one would give higher loads: at the
  corner about 30 % more with twice the size. So these numbers are steady, but not proven.
- Steel and other metals start to give at the surface. There only sharp corners are averaged, the rest as before.
- The program looks for sharp corners in the shape of the model, and for the edges of anchors and forces, and tells if
  the weakest spot is one of them. "Away from the corner" is the highest load that is not next to such a place.
- The break test doesn't use this average.

## Springy mounts

An anchor can be fixed to something that gives: then every bit of its area sits on springs. `./strength-test --test mount`

| Beam 100 x 10 x 10 mm, one end on springs | Theory | Program |
|---|---|---|
| pulled: how far it moves | 0.0130 mm | 0.0130 mm |
| bent: how much more than on a stiff mount | 6.00 mm | 6.03 mm |
| pushed lengthwise: folds sideways at | 212 N | 211 N |
| glued spot, 9 mm wide, on wood: first damage | 44.4 N | 45.1 N |

- Extremely stiff springs give the same result as a perfectly stiff anchor, within 0.2 %.
- The peak at the edge of a small anchor depends on the size of the blocks if it is perfectly stiff: 64, 61 and 55 N at Fast,
  Balanced and Fine. On wood it is 46, 44 and 45 N. The number is lower because the plastic right at the glue counts too.
- In the break test the mount hardly changes the highest load of this beam: 97 N stiff, 90 N on wood. It can matter more: the
  sliced lying hook with 30 % infill, glued on with its whole back, holds 44 kg on a stiff mount or metal and 34 kg on wood. There
  its back bends and splits next to the arm. That was only calculated at the detail level of the break test, and there is
  no measurement for it: the real hooks in this file were compared with a perfectly stiff mount. How far the part moves is
  shown without the mount, because a crack would be hidden in the movement of a soft one.
- How stiff the choices are is calculated, not measured. Metal, wood and plastic: average dent of a thick body under an even
  pressure on a circle as large as the anchor (Timoshenko; sideways Mindlin). Wood has 700 MPa: loblolly pine has
  [1070 and 458 MPa across the grain](https://bioresources.cnr.ncsu.edu/wp-content/uploads/2017/07/BioRes_12_3_5896_Moya_Bano_Elastic_Behav_Fast_Growth_Pine_Compress_Bending_Tests_11911.pdf).
  Foam tape: shear modulus 0.3 MPa and Poisson's ratio 0.35 from a [data sheet of 3M VHB 5952](https://www.strouse.com/hubfs/3M%20VHB%205952%20TDS.pdf), for a short load.
  Rubber: shear modulus 1.2 MPa, a usual value for 60 Shore A but not taken from a data sheet, with the formula of Gent for a pad that is glued on both sides.
- The springs are independent of each other. In a real board the dent also spreads to the sides.

## Against benchmark parts made for difficult cases

Classic test shapes with known answers. Where they come from: [testdata/benchmarks](testdata/benchmarks/README.md).
You can open the STL files in the program. Run them with `./strength-test --test benchmarks`.

| Part | What is difficult | Difference |
|---|---|---|
| MacNeal-Harder straight beam | very slender | -0.2 to -0.3 % |
| MacNeal-Harder curved beam | curved, so stairs in the grid | +2 and +3 % |
| MacNeal-Harder twisted beam | twisted by 90 degrees | +0.2 and +1.2 % |
| Cook's membrane | slanted, bending with shear | +0.6 % |
| Square bar, twisted | twisting | -0.2 %, stress -0.6 % |
| Square tube, twisted | hollow, thin walls | -4 %, stress -2 % |
| Bar at 45 degrees to the grid | stairs | -1 %, stress 0 and -3 % |
| Strip only 1 or 2 blocks thick | thin walls | -1 %, stress 0 % |
| Shaft with a 0.5 mm groove | rounding of only 1 to 2 blocks | **stress -41 and -52 %** |

The last one is a real weak spot. In tiny grooves and roundings the program shows about half of the
real stress, which is the unsafe side.

## Folding sideways (buckling)

Load at which a perfectly straight part folds, against textbook formulas. Run it with
`./strength-test --test buckling`.

| Part | Calculated | Formula | Difference |
|---|---|---|---|
| Column 200 x 5 x 5 mm, PLA, layers along it | 8.30 N | 8.29 N | +0.1 % |
| The same, layers across / at 45 degrees | 6.62 / 6.73 N | 6.62 / 6.72 N | +0.1 % |
| Column 150 x 4 x 12 mm | 18.2 N | 18.1 N | +0.5 % |
| Column 150 mm long, from G-code lines | 14.75 N | 14.74 N | +0.1 % |
| Column with 2 mm walls and 20 % infill | 576 N | 591 N | -2.6 % |
| Tall thin arm that tips over, 200 / 400 mm long | 4.16 / 1.02 N | 3.94 / 0.99 N | +5.6 / +3.2 % |
| Thin square tube that gets dents | 1046 N | 1000 N | +4.6 % |

The program shows a lower load than this, because real parts are never perfectly straight. That
step uses a rule for steel columns (AISC 360-16, E3). It was not compared with printed parts that folded.

## Against Ansys

The CNC Kitchen test hook in steel, held in its slot, 100 N at the bottom of the small eye. The
Ansys values are published in the documentation of
[filaSim](https://github.com/CNCKitchen/filaSim).

| Detail | Peak stress (Ansys: 11.56 MPa) | Movement (Ansys: 0.00753 mm) |
|---|---|---|
| Fast | 11.74 MPa, +1.6 % | +3.8 % |
| Balanced | 11.56 MPa, +0.1 % | +2.8 % |
| Fine | 11.55 MPa, -0.1 % | +3.1 % |

## Against hooks that were really broken

CNC Kitchen has broken many printed hooks and published the loads. "Calculated" is the highest load in the break
test ("Holds at most") of the sliced hook with its real pockets. No number was tuned to fit.

**A. With values of the same brand of filament.** The hooks at 30 % were printed with Prusament, so they get the values
from Prusa's data sheets. The full ones were DasFilament, so they get the bars of it that he tested.

| Hook | Between layers | Calculated | Measured | Difference |
|---|---|---|---|---|
| PLA Prusament, 30 %, lying | | 53 kg | 73 kg | -27 % |
| PETG Prusament, 30 %, lying | | 46 kg | 55 kg | -16 % |
| ASA Prusament, 30 %, lying | | 41 kg | 57 kg | -28 % |
| PLA DasFilament, 100 %, lying | | 119 kg | 119 kg | 0 % |
| PETG DasFilament, 100 %, lying | | 95 kg | 106 kg | -10 % |
| PLA Prusament, 30 %, standing | 17 MPa | 28 kg | 40 kg | -31 % |
| PETG Prusament, 30 %, standing | 18 MPa | 23 kg | 25 kg | -7 % |
| ASA Prusament, 30 %, standing | 11 MPa | 16 kg | 17 kg | -6 % |
| PLA DasFilament, 100 %, standing | 31 to 39 MPa | 58 to 69 kg | 69 kg | -17 to 0 % |
| PETG DasFilament, 100 %, standing | 30 to 36 MPa | 44 to 49 kg | 36 kg | **+21 to +35 %** |

**B. With the Bambu Lab data sheets**, which is what you get if you pick "PLA", "PETG" or "ASA":

| Hook | Calculated | Measured | Difference | "If layers stick badly" |
|---|---|---|---|---|
| PLA, 30 %, lying | 40 kg | 73 kg | -45 % | |
| PETG, 30 %, lying | 47 kg | 55 kg | -15 % | |
| ASA, 30 %, lying | 40 kg | 57 kg | -31 % | |
| PLA, 100 %, lying | 67 kg | 119 kg | -44 % | |
| PETG, 100 %, lying | 80 kg | 106 kg | -24 % | |
| PLA, 30 %, standing | 45 kg | 40 kg | +13 % | 26 kg |
| PETG, 30 %, standing | 39 kg | 25 kg | **+56 %** | 25 kg |
| ASA, 30 %, standing | 39 kg | 17 kg | **+128 %** | 18 kg |
| PLA, 100 %, standing | 54 kg | 69 kg | -22 % | 33 kg |
| PETG, 100 %, standing | 45 kg | 36 kg | **+25 %** | 33 kg |

What this shows:

- With values of the right brand the results are between 31 % too low and 35 % too high.
- An earlier version of this page said +26 to +61 % for the standing PETG hook. That compared a Prusament hook with bars
  of another brand. Most of the error came from the wrong input and not from the calculation.
- Lying prints come out too low or right, so on the safe side.
- Standing prints can come out far too high with a data sheet, because layers stick very differently from print to print.
  "Compare with badly stuck layers" was at most 5 % above the measured load in all five cases, and up to half of it.
- "First damage" is where the plastic starts to give at one spot. It says little about when a part with infill snaps.

### How well do layers stick?

Strength across the layers, without fibre, foam, silk and wood types:

| | Filaments | Worst tenth | Middle | Best tenth |
|---|---|---|---|---|
| PLA | 54 | 16 MPa | 27 MPa | 37 MPa |
| PETG | 27 | 20 MPa | 32 MPa | 43 MPa |
| ASA | 5 | (28) | 31 MPa | (33) |
| ABS | 11 | 21 MPa | 25 MPa | 30 MPa |

From the data sheets collected at [FilamentDB](https://filamentdb.app/). Data sheets come from good prints. Printed in open
air, ASA got only 11 MPa from Prusa and ABS 14 MPa from CNC Kitchen. "Badly stuck layers" takes 16 (PLA), 20 (PETG),
11 (ASA) and 14 MPa (ABS), half of the normal value for others, and never more than 80 % of the normal value.

The nozzle temperature matters: CNC Kitchen got 20 to 40 MPa with one PLA and 18 to 32 MPa with one PETG.
In [327 PETG bars](https://zenodo.org/records/21930215) with infill, printed fast on one printer, standing ones held 18 to 41 MPa.

### Energy of a crack

Tearing plastic takes a fixed energy per area. The break test averages the stretch over 0.8 mm for that, so strength x
stretch x 0.8 mm is the energy it takes:

| PETG | In the program | Measured |
|---|---|---|
| Across the lines | 3.9 to 4.9 kJ/m² | [4.0](https://www.mdpi.com/2076-3417/16/19/9401) |
| Between the layers | 0.8 to 1.8 kJ/m² | [1.3](https://www.mdpi.com/2076-3417/16/19/9401), [1.1](https://zaguan.unizar.es/record/144778/files/texto_completo.pdf) |

For the other filaments no value for plain plastic was found, so there this is an assumption.

### Where the inputs come from

- Prusament hooks: [PLA, PETG and ASA compared](https://www.cnckitchen.com/blog/comparing-pla-petg-amp-asa-feat-prusament).
  DasFilament hooks and a standing PETG bar, 30 MPa: [annealing in plaster](https://www.cnckitchen.com/blog/r85hx5mwi0vxk0gwdb7ko4rfj1g5y2).
- DasFilament bars, PLA 61 MPa lying and 31 standing, PETG 55 and 40:
  [re-melting in salt](https://www.cnckitchen.com/blog/testing-the-strength-of-3d-prints-re-melted-in-salt). Standing with the usual
  temperatures, PLA 37 to 40 and PETG 30 to 32 MPa: [extrusion temperature](https://www.cnckitchen.com/blog/the-influence-of-extrusion-temperature-on-layer-adhesion).
- Prusament: data sheets for [PLA](https://prusament.com/wp-content/uploads/2022/10/PLA_Prusament_TDS_2021_10_EN.pdf),
  [PETG](https://www.prusa3d.com/file/2765253/prusament-petg-technical-data-sheet.pdf) and
  [ASA](https://3d.nice-cdn.com/upload/file/prusament-asa-technical-data-sheet.pdf). "Between layers" is their "interlayer adhesion",
  measured with a test of their own.
- How far they stretch before breaking comes from the Bambu Lab data sheets in all cases, the lower stiffness across the
  layers of the last two groups is an assumption.

### Limits of this comparison

- **The infill of the Prusament hooks is not known.** The post only says that it was the same for all. 30 % with 3 walls is
  assumed here. With more or less infill every number in those rows shifts.
- The hook file is the newer one from filaSim. If the old one had another shape, the loads differ too.
- The hook is held perfectly in its slot and loaded on a small flat. Real pins slide and roll.
- Ten hooks of one shape are not many. Papers with other parts leave out the shape, the walls or the strength of the
  filament, so they could not be calculated again.

## Infill

A G-code is calculated in one of two ways, and the program shows which one:

- **Real pockets** (usual): the printed lines with the empty space between them. A block that is only
  partly filled counts with the exact amount, place and spread of its plastic.
- **Averaged infill**, for large parts: walls and full areas as printed, the infill as an even material
  with the stiffness and strength of its pattern. Plain 3D models always use this.

### Checks with a known answer

| Check | Calculated | Expected | Difference |
|---|---|---|---|
| Hollow beam with ribs, pulled | 0.00704 mm | 0.00720 mm (theory) | -2.3 % |
| The same, bent | 1.660 mm | 1.670 mm (theory) | -0.6 % |
| Lines turned by 30°, pulled | 0.00721 mm | 0.00720 mm (theory) | 0 % |
| The same, bent | 1.684 mm | 1.670 mm (theory) | +0.8 % |
| Walls of a thin closed box buckle, 1.0 blocks per line | 128 N | 122 N (theory, open ends) | +5 % |
| The same with 0.6 blocks per line | 139 N | 122 N | +13 % |
| Hook, 30 % grid, plastic | 7.96 cm³ | 7.96 cm³ (PrusaSlicer) | 0 % |

### Sliced parts: the two ways against each other

| Part | | Real pockets | Averaged |
|---|---|---|---|
| Beam 100 x 20 x 10 mm, 20 % grid, 10 N | bends | 1.199 mm | 1.214 mm |
| | first damage | 88 N | 89 N |
| The same, gyroid | bends | 1.149 mm | 1.168 mm |
| | first damage | 86 N | 89 N |
| Hook, 30 % grid, lying, 100 N | bends | 0.785 mm | 0.795 mm |
| | first damage | 31 kg, not settled | 21 kg, not settled |
| Hook, 30 % grid, standing, 100 N | bends | 0.707 mm | 0.694 mm |
| | first damage | 23 kg | 24 kg |

In the lying hook both spots are about 1 mm from where the force acts. The number there depends on the size
of the blocks: with real pockets 31, 26, 22 and 19 kg with 0.9, 1.3, 2 and 3 blocks per line. So neither is exact, and for this
hook the breaking load says more: there both agree within 7 %.

### How fine the blocks have to be

Pieces of pure infill, compared with much finer blocks. In a whole part the walls carry most of the load,
so there the difference is smaller: the hook bends 0.753, 0.782 and 0.789 mm with 0.5, 0.75 and 1.0
blocks per line. Its first damage changes more, see below.

| Too stiff by | 0.55 blocks per line | 1 block per line |
|---|---|---|
| Cubic, 20 to 30 % | 13 to 22 % | 6 to 9 % |
| Gyroid, 20 to 30 % | 42 to 133 % | 23 to 59 % |
| Grid, 20 to 30 %, pulled along its lines | -11 to -6 % | 1 to 4 % |
| Grid, 20 to 30 %, sheared (pulled at 45°) | 2 to 6 times | 1.8 to 2.1 times |

Coarse blocks can also change the answer to "is the infill enough?". In the lying hook the walls came first
with 0.5 blocks per line, the infill next to the walls with 0.75, and the walls again with 1.0. In pieces of
sheared grid the first damage of the infill came up to 3.5 times too late with 0.55 blocks per line and 2.4
times with 1. So the program only says that the infill is not the weak point if it has that much to spare: 4
times the load below 0.9 blocks per line, 2.5 times below 1.9, 1.8 times below 2.9 and 1.25 times above. It only
says that the infill is the weak point if it is ahead by 1.6 times, or 1.2 times from 1.9 blocks per line on.
Otherwise it says that it can't tell. These limits come from a few parts, so they are rules of thumb.

First damage in the walls / full areas / infill / infill next to the walls, with finer and finer blocks:

| Part | 0.8 to 0.9 blocks per line | 1.1 to 1.3 | 2 | 3 |
|---|---|---|---|---|
| Hook, 30 % grid, lying (kg) | 31 / 38 / 47 / 33 | 26 / 31 / 45 / 37 | 22 / 27 / 42 / 37 | 19 / 25 / 42 / 38 |
| Hook, 30 % grid, standing (kg) | 23 / 34 / 32 / 35 | 23 / 35 / 29 / 31 | 21 / 35 / 24 / 31 | 21 / 34 / 23 / 31 |
| Beam, 20 % grid (N) | 50 / 57 / 98 / 63 | 51 / 56 / 96 / 66 | 53 / 55 / 80 / 64 | 52 / 53 / 77 / 66 |
| Beam, 20 % gyroid (N) | 49 / 55 / 76 / 61 | 51 / 55 / 68 / 61 | 52 / 53 / 62 / 61 | 50 / 50 / **39** / 60 |

These are averages over a spot (see "First damage at sharp corners"). Without that, the walls of the beams fell from 55
to 45 N. Now the walls stay within 10 % for all parts but the lying hook. There the weakest spot is at the edge of the
force, and the program says so; away from it the load stays at 34 to 36 kg from 1.3 blocks per line on. The infill
itself, which is only one line thick, has not settled: with gyroid it still falls from 62 to 39 N. So the margins above
are still needed.

### The break test with finer blocks

The break test always uses its own coarse blocks ("Fast"). With finer ones, highest load in kg, before and after the
stretch was averaged over 0.8 mm (materials "CNC Kitchen", 30 % grid, lying):

| Hook | Fast | like Balanced | like Fine |
|---|---|---|---|
| PLA, before | 69 | 66 | 56 |
| PLA, now | 69 | 66 | 62 |
| PETG, before | 55 | 54 | 41 |
| PETG, now | 55 | 54 | at least 51, stopped early |

Blocks bigger than 0.8 mm, in larger parts, can't resolve this distance.

### Folding of sliced parts

Load at which the perfect part folds, with finer and finer blocks:

| Part | Blocks per line: folds at |
|---|---|
| Block, 8 % grid | 0.6: 285 N, 1.1: 246 N, 1.5: 226 N, 2.0: 227 N |
| Beam, 20 % grid | 0.8: 151 N, 1.2 and 2.0: far above the first damage |
| Block of 150 x 100 x 40 mm, 20 % grid | 0.16: 4200 N, 0.25: 2200 N, 0.34: 560 N, 0.6: 79 N |

The last one is a false alarm: walls at 45 degrees touch only at the edges of such coarse blocks, like hinges. So with
pockets the program checks folding only from 0.9 blocks per line on.

### Time and memory

GTX 1050 Ti, folding included, one run each:

| Part | Detail | Unknowns | Time | Main memory |
|---|---|---|---|---|
| Bracket, solid | Balanced | 0.29 million | 3 s | |
| | Fine | 0.75 million | 5 s | |
| | Finest | 3.4 million | 13 s | 1.7 GB |
| Hook, real pockets | Balanced | 0.33 million | 5 s | |
| | Fine | 0.81 million | 10 s | |
| | Finest | 2.8 million | 33 s | |
| Beam 100 x 20 x 10 mm, real pockets | Finest | 3.3 million | 35 s | 2.1 GB |

### Stiffness of infill

One repeating piece of each pattern, out of printed lines, stretched and sheared in all directions with
finer and finer blocks. Compared with solid plastic, which has 1 when pulled and 0.37 when sheared:

| Pattern | Density | Along the layers | Across the layers | Sheared within the layers |
|---|---|---|---|---|
| Grid, along its lines | 10 % | 0.053 | 0.098 | 0.0001 |
|  | 20 % | 0.107 | 0.190 | 0.0006 |
|  | 30 % | 0.161 | 0.276 | 0.0020 |
|  | 50 % | 0.272 | 0.438 | 0.010 |
| Triangles | 10 % | 0.037 | 0.098 | 0.014 |
|  | 20 % | 0.075 | 0.190 | 0.029 |
|  | 30 % | 0.115 | 0.278 | 0.044 |
|  | 50 % | 0.203 | 0.438 | 0.077 |
| Cubic | 10 % | 0.039 | 0.033 | 0.016 |
|  | 20 % | 0.080 | 0.067 | 0.032 |
|  | 30 % | 0.123 | 0.104 | 0.049 |
|  | 50 % | 0.213 | 0.180 | 0.084 |
| Gyroid | 10 % | 0.017 | 0.034 | 0.0079 |
|  | 20 % | 0.053 | 0.075 | 0.024 |
|  | 30 % | 0.074 | 0.122 | 0.034 |
|  | 50 % | 0.184 | 0.262 | 0.084 |
| Lines, along them | 10 % | 0.053 | 0.011 | 0.0003 |
|  | 20 % | 0.111 | 0.044 | 0.0030 |
|  | 30 % | 0.186 | 0.109 | 0.013 |
|  | 50 % | 0.334 | 0.277 | 0.060 |

- The rule that was used before (density to the power of 1.5) gives 0.089 at 20 % and 0.164 at 30 %, in
  every direction. Grid that is pulled at 45° to its lines has only 0.0024 and 0.008.
- Theory for thin triangles: a third of the density, 0.067 at 20 %. Crossings make it a bit stiffer.
- Cubic, against an independent calculation (filaSim, 0.6933 x density^1.3401, 20 to 70 %): 0.080 against
  0.080 at 20 %, 0.123 against 0.138 at 30 %, 0.167 against 0.203 at 40 %. Lines that cross are only
  counted once here. With the plastic that is really there as the density (27 % instead of 30 %, 35 %
  instead of 40 %) both agree within 3 % from 30 to 50 %, and within 9 % at 20 %. Whether filaSim counts it that way was not checked.
  Across the layers it has 0.84 of the stiffness along them (filaSim: 0.80), in shear 0.50 (0.42).

### Limits

- Infill strength is the load at which 5 % of its plastic is over the limit. With several stresses at
  once the rule is right on average (0.93 to 1.11 of the real load), but 0.6 to 1.9 in single cases.
- Gyroid is known to about 10 % (it still fell a bit with the finest blocks), "lines" to about 20 %. Other patterns count as cubic.
- Averaged infill can't show single infill walls that buckle. Real pockets can, but see the box above.
- Standing PETG is far too high. Coarse blocks hardly explain it: in the same hook out of PLA, finer blocks (0.9
  instead of 0.55 per line) lower the first damage by only 6 %. Probably the strength between the layers of
  his bars doesn't fit his hooks.
- Large parts don't fit with fine blocks: a block of 150 x 100 x 40 mm at 20 % gets 0.3 blocks per line with "Fine", 0.6 with "Finest".
  Its first damage was still falling: 856, 642 and 500 N with blocks of 2.8, 1.8 and 1.33 mm.
