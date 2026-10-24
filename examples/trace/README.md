# trace

![preview](img/preview.png)

Seed a red square and a blue disk, then `trace::runStack` with classify on.

```bash
cmake -S . -B build
cmake --build build --target trace
./build/bin/trace
```

Preview capture (optional): set `RIGKIT_CAPTURE_PREVIEW=1` before running; PNG lands in `build/bin/data/export/`.
