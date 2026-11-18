# rigTrace

![preview](examples/trace/img/preview.png)

First-party raster-to-path library. CODE ONLY. Default outline is Potrace
(via **rigPlotFinders**, GPL). Classify to primitives is opt-in.

A plate is one ink. Each island is a Path unless `classifyShapes` is on.
Classified kinds follow RigWorks `rig.geometry.*` (Line, Rect + cornerRadius,
Ellipse, Polygon, Star, Arc, Ring, Path) plus host-only Stroke / Capsule.
Circle is Ellipse with equal radii.

Pipeline is fixed:

1. Flood-select similar Lab colour (magic wand), then merge same-ink regions
2. Outline each ink mask with Potrace (islands + holes)
3. Drop holes a later ink already occupies (later plates paint on top)
4. Optional classify: Ring, Line first (a square is a Line), Stroke, Ellipse,
   Arc, Star, regular / family polygons, then Rect + cornerRadius. Expand fills
   a Line to Rect (or a Stroke to its band). Thin circular bands stay Stroke.
5. Curve-fit leftovers (handles: free / collinear / axis-straight)

Call `rigkit::trace::run(raster, settings, paths, drawRect)`. UI lives in
**rigTraceUi**. Preview paints through VectorEditor `fillMesh` / `strokeMesh`.

## Style

Format first-party `src/` and `examples/` with clang-format before commit (never `third_party/`).

```bash
./tools/format.sh
./tools/install-hooks.sh    # once per clone - pre-commit formats staged C/C++
```

Hooks only look for `clang-format` on PATH and warn, without formatting, when it is missing. Put it on PATH:

- **Windows:** install [LLVM](https://github.com/llvm/llvm-project/releases) (enable "Add LLVM to the system PATH"), or `winget install LLVM.LLVM`, then open a new shell. Confirm: `clang-format --version`.
- **macOS:** `brew install clang-format`
- **Linux:** `sudo apt install clang-format`

From a RigKit host checkout, `tools\install-hooks.bat` / `./tools/install-hooks.sh` wires every pack repo. Full policy: [RigKit packs Style](https://github.com/rigkid/RigKit/blob/main/packs/README.md#style).

[API/docs](https://rigkid.github.io/rigTrace/)
