# Compatibility samples

An earlier version of BeingAliveTerrain saved each Grasshopper file of this folder. A new version must open each file: no component is missing, and each component keeps its inputs, its outputs and its wires.

| File | Saved by | Content |
|---|---|---|
| `terrain-0.2.3-all.gh` | BeingAliveTerrain 0.2.3, Rhino 8.38, macOS | Each of the 8 components one time, without wires |
| `terrain-0.2.3-wired.gh` | BeingAliveTerrain 0.2.3, Rhino 8.38, macOS | 19 objects: 5 components with 18 wires, and the parameters that give their input values |
| `terrain-0.2.4-mac-all.gh` | BeingAliveTerrain 0.2.4, Rhino 8.38, macOS | The content of `terrain-0.2.3-all.gh` |
| `terrain-0.2.4-mac-wired.gh` | BeingAliveTerrain 0.2.4, Rhino 8.38, macOS | The content of `terrain-0.2.3-wired.gh` |

A script made the files. Each input value is in its file, so a file needs no other file.

## The install test

The install test opens and solves each file of `install-test.json` with the package that is installed in Rhino 8. It fails if a component is missing, if a component lost an input, an output or a wire, or if a component of the plugin has a runtime error.

```
python3 <GeoSharPlus>/core/tools/gsp_install_test.py --root . run --version X.Y.Z
```

Run the test before a release with the package of the CI run, and after the release with the package from the package server. With `--start-rhino`, the tool starts a Rhino for the run and closes it. This repository has no copy of the GeoSharPlus core, so `<GeoSharPlus>` is a checkout of https://github.com/xarthurx/GeoSharPlus (version 2.4.0 or later). Its `core/AGENTS.md` has the procedure.

`recipes.py` has the recipes that made the files with wires. To add the samples of a new version, install that version, then run:

```
python3 <GeoSharPlus>/core/tools/gsp_install_test.py --root . save --recipe all-components --file terrain-X.Y.Z-all.gh
python3 <GeoSharPlus>/core/tools/gsp_install_test.py --root . save --recipe wired --file terrain-X.Y.Z-wired.gh
```

Add the new files to `install-test.json` and to the table above.

You can also open a sample by hand: install the package of the new version and open the file in Grasshopper. Grasshopper must report no missing component, and each wire must be there.
