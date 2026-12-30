# Benchmark parts

Shapes with a known answer, for checking the program. All STL files are in mm and generated from the published
definitions by `src/benchmarks.cpp`; open them in the program to try them by hand.
Run the checks with `./strength-test --test benchmarks` or one of them, for example `--test benchmarks:thin`.

| File | Edge case | Known answer | Source |
|---|---|---|---|
| macneal-harder-straight | very slender bar | tip moves 3e-5 (pulled), 0.1081 and 0.4321 (bent), for 1 N and E = 1e7 MPa | [1] |
| macneal-harder-curved | slender and curved, stairs all along | 0.08734 in its plane, 0.5022 out of it | [1] |
| macneal-harder-twisted | twisted by 90 degrees, E = 29e6 MPa | 0.005424 and 0.001754 | [1] |
| cook-membrane | slanted sides, bending and shear together, E = 1 | side moves 23.96 (older books: 23.91) | [2] |
| grooved-shaft | tiny round groove, r = 0.5 mm in a 12 mm shaft | von Mises 288.95 MPa (pulled with 100 MPa), 41.87 MPa (bent by 100 N) | [3] |
| sharp-corner | inner corner without a radius | none: the stress has no limit, it grows with (cell size)^-0.4555 | [4] |
| square-bar | twisted by two forces | twist T/(0.1406 G a^4), stress T/(0.208 a^3) | [5] |
| square-tube | hollow, 2 mm walls, twisted | twist T/(G J) with J = b^3 t + 4 b t^3 / 3, stress T/(2 b^2 t) + G twist t, with b = 18 mm between the middles of the walls | thin wall theory (Bredt) |
| thin-strip-1.0, -0.3 | only 1 to 3 cells thick | F L^3/(3 E I), M/W | beam theory |
| diagonal-bar | lies at 45 degrees to the grid | the same as the straight bar | beam theory |
| slender-column | long and thin, pushed | buckles at 8 N | Euler |

The program always uses a Poisson's ratio of 0.35; the sources use 0.22 to 0.33. For these shapes that changes less than about 1 %.

`simjeb-148.obj` (not included): a real jet engine bracket from the
[SimJEB](https://simjeb.github.io/) collection of 381 brackets with published simulations.
To check it too, download `SimJEB_sample_files.zip` (31 MB) from
[Harvard Dataverse](https://doi.org/10.7910/DVN/XFUWJG) and save its `148.obj` here under that name.
The data is under the Open Data Commons Attribution License, but the shapes come from a GrabCAD contest and are for
non-commercial use only, so the file shouldn't be passed on with this program. Expected largest movements: 2.491, 1.894 and 0.869 mm.
They were calculated with simple 2 mm tetrahedrons, which are a bit too stiff themselves.

## Not used

- NAFEMS LE1 and LE10: need supports that slide in one direction and pressure. Anchors here hold in all directions.
- NAFEMS LE11: is about heat.
- Peterson's book on stress concentrations: its formulas for fillets are up to 24 % too low [6], so [3] is the better reference.

## Sources

1. R. H. MacNeal, R. L. Harder: A proposed standard set of problems to test finite element accuracy, 1985, figures 3, 5, 6 and table 3.
   [Copy](https://x2go-cdm.ing.unimo.it/_shared/Irons_patch_test/macneal1985proposed.pdf)
2. R. D. Cook's membrane (1974); both values as given in the [solver documentation](https://solver-docs.pages.dev/v0.22.1/gallery/verification/example_verify_cooks_membrane) and other papers.
3. CNC Kitchen, [filaSim](https://github.com/CNCKitchen/filaSim), `docs/stressbench-out/groove_ansys.md`: calculated twice, with Ansys and with a very fine round mesh. Only the numbers are used.
4. M. L. Williams, 1952: stress at sharp corners; the exponent 0.5445 for a 270 degree corner is also in the documents of [3].
5. [Torsion constant](https://en.wikipedia.org/wiki/Torsion_constant), after Timoshenko.
6. [Machine Design: Shoulder-fillet stresses](https://www.machinedesign.com/3d-printing-cad/fea-and-simulation/article/21832451/shoulderfillet-stresses-finesse)
