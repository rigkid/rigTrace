# rigTrace

First-party raster-to-path library. CODE ONLY. MIT. No Potrace.

A plate is one ink. Each island is a classified shape whose kind follows
RigWorks `rig.geometry.*` (Line, Rect + cornerRadius, Ellipse, Polygon, Star,
Arc, Ring, Path) plus host-only Stroke / Capsule. Circle is Ellipse with equal
radii.

Pipeline is fixed:

1. Flood-select similar Lab colour (magic wand), then merge same-ink regions
2. Outline each ink mask (islands + holes)
3. Classify each island: Ring, Line first (a square is a Line), Stroke, Ellipse,
   Arc, Star, regular / family polygons, then Rect + cornerRadius. Expand fills
   a Line to Rect (or a Stroke to its band). Thin circular bands stay Stroke.
4. Curve-fit leftovers (handles: free / collinear / axis-straight)

Call `rigkit::trace::run(raster, settings, paths, drawRect)`. UI lives in
**rigTraceUi**. Preview paints through VectorEditor `fillMesh` / `strokeMesh`.

[API/docs](https://rigkid.github.io/rigTrace/)
