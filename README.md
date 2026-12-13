# STL → STEP CAD benchmark

289 CAD parts with known answers, for testing any mesh-to-CAD (STL to STEP) converter.

Each part was modelled in OpenCascade, exported to STL at 0.1 mm chord tolerance, and kept as the
original STEP. A converter gets the STL; its STEP output is scored against the original CAD model,
not against the STL.

## Why

"Converts STL to STEP" can mean two very different things: wrapping every triangle in a flat face
(a valid STEP file that CAD software cannot fillet, offset or measure), or rebuilding the planes,
cylinders, cones and fillets the part was designed with. This set tells them apart with numbers
instead of screenshots.

## What's in the repository

```
parts/<id>/part.stl      the input: binary STL, 0.1 mm chord, 20° angle
parts/<id>/truth.step    the answer: the original CAD model
parts/<id>/meta.json     family, parameters, features, face counts by type, volume, area, size, triangles
subset50.txt             the 50 parts (5 per family) used in the comparison below
scripts/gen.py           regenerates all parts (same seed = identical parts)
scripts/score.py         scores one result against its original
scripts/score_all.py     scores a folder of results and prints a per-family summary
results/vertessia-289.csv      per-part scores for Vertessia on all 289 parts
results/compare-50.csv         per-part pass / face count / worst point for six converters on the 50 parts
results/vertessia-step-50/     Vertessia's STEP output for the 50 parts, so you can open and check them
```

| Family | Parts | What's in it |
|---|---|---|
| Plates | 30 | holes, counterbores, pockets, fillets, chamfers |
| Slotted plates | 30 | slots with round ends, filleted pockets, chamfers |
| L-brackets | 30 | inner and outer fillets, holes in both legs, slots |
| Shafts | 30 | steps, chamfers, grooves, keyways, cross holes |
| Hex standoffs | 30 | hexagon prisms with chamfer cones |
| Enclosures | 30 | shelled boxes with screw bosses |
| Knobs | 19 | spherical tops, fillets, grip grooves |
| Flanges | 30 | hubs, bolt circles |
| Angled blocks | 30 | inclined cuts and inclined holes |
| Gears | 30 | involute gears; the tooth flanks are B-spline surfaces |

About a third of the parts are randomly rotated, so a converter cannot rely on axis-aligned faces.
Knobs have 19 parts because 11 of the generated 30 were not valid solids in OpenCascade and were dropped.

## Pass criteria

A result passes when all four hold:

1. **One valid solid** that a CAD kernel can read and check (OpenCascade BRepCheck).
2. **Volume within 1 %** of the original.
3. **At least 95 % of the original's analytic surface area** (planes, cylinders, cones, spheres,
   tori) comes back as a face of the same type on the same surface: same axis within 0.2°,
   same position within max(0.01 mm, 1e-4 × part diagonal), same radius within that plus 0.1 %.
4. **No point more than 0.1 mm** from the original, measured in both directions. 0.1 mm is the STL's
   own chord tolerance: the result should not be further from the CAD model than the mesh it came from.

Distances are measured between finely tessellated copies of both shapes (deflection 2e-5 × diagonal,
20,000 sample points each way). The details are at the top of `scripts/score.py`.

## Results

### All 289 parts, Vertessia (December 2026)

All 289 pass. Per-part numbers are in `results/vertessia-289.csv`.

### The same 50 parts in six converters (default settings)

| Family | Parts | Vertessia | A | B | C | D | E |
|---|---|---|---|---|---|---|---|
| Shafts | 5 | 5 | 3 | 4 | 5 | 5 | 1 |
| L-brackets | 5 | 5 | 5 | 5 | 4 | 5 | 2 |
| Hex standoffs | 5 | 5 | 5 | 5 | 5 | 5 | 2 |
| Angled blocks | 5 | 5 | 5 | 5 | 5 | 4 | 3 |
| Knobs | 5 | 5 | 5 | 4 | 1 | 2 | 0 |
| Flanges | 5 | 5 | 5 | 5 | 3 | 2 | 0 |
| Plates | 5 | 5 | 5 | 5 | 4 | 0 | 0 |
| Slotted plates | 5 | 5 | 5 | 5 | 3 | 0 | 5 |
| Enclosures | 5 | 5 | 5 | 5 | 5 | 0 | 3 |
| Gears | 5 | 5 | 3 | 1 | 2 | 0 | 0 |
| **All** | **50** | **50** | **46** | **44** | **37** | **23** | **16** |

A–E are five other converters that also rebuild planes and cylinders: A, C and D are free and run in
the browser, B is open source, E is a free Windows app. B, C and D were tested on 10 December 2026,
E on 11 December 2026 and A on 20 November 2026. We don't name them: the point is the test, not the
tools. Run the parts through any converter you use, and send a pull request with your scores.

Full write-up with notes on what failed in each tool: https://vertessia.com/cad-benchmark?utm_source=github

## Score your own converter

```
pip install -r scripts/requirements.txt
```

Convert each `parts/<id>/part.stl` with the tool you want to test and save the result as
`<results folder>/<id>.step`. Then:

```
python scripts/score_all.py parts <results folder>
```

It writes `scores.jsonl` and `summary.txt` into the results folder and prints the summary. Parts
without a result file count as failures. Use `--only gear,knob` to score some families only. Scoring runs 8 parts at a time (`--procs`); the finely tessellated shapes take a lot of
memory on the larger parts, so lower it if you see a MemoryError, which counts that part as a failure.

To regenerate the parts from scratch: `python scripts/gen.py <output folder> --per 30 --seed 1`.

## Limits — read this before quoting the numbers

- **These are best-case meshes.** Every vertex of a CAD-exported STL lies exactly on the original
  surface. Real 3D scans have noise: holes and fillets on a scan are much harder to recognise, and
  organic shapes (sculptures, teeth, AI-generated models) have no "same faces" to match.
- **289 / 289 is not a guarantee** for your part. The families are generated, and they lean toward
  the features we thought of. Real parts contain shapes this set does not.
- **No design history.** None of the tools tested recover sketches and features; you get faces
  and solids.
- **One STL setting.** All parts are exported at 0.1 mm / 20°. Coarser or much finer exports behave
  differently.

## Try it on your own mesh

- Online converter, with a free 3D preview and deviation report: https://vertessia.com/stl-to-step?utm_source=github
- STEP export API for apps and AI 3D generators: https://vertessia.com/step-export-api?utm_source=github

Disclosure: this benchmark is published by [NeverBuilds](https://neverbuilds.com), the lab that builds
Vertessia. The scoring is the same for every tool, including ours.

## License

- **Parts** (`parts/`, `subset50.txt`, `results/`): [CC BY 4.0](parts/LICENSE.md). Use them for anything,
  including commercial testing and publications; credit "STL → STEP CAD benchmark by Vertessia" with a
  link to this repository or https://vertessia.com/cad-benchmark.
- **Scripts** (`scripts/`): [MIT](LICENSE).

## Citing

```
Vertessia. STL → STEP CAD benchmark: 289 CAD parts with known answers. 2026.
https://vertessia.com/cad-benchmark
```
