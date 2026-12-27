# Compatibility samples

An earlier version of BeingAliveTerrain saved each Grasshopper file of this folder. A new version must open each file: no component is missing, and each component keeps its inputs, its outputs and its wires.

| File | Saved by | Content |
|---|---|---|
| `terrain-0.2.3-all.gh` | BeingAliveTerrain 0.2.3, Rhino 8.38, macOS | Each of the 8 components one time, without wires |
| `terrain-0.2.3-wired.gh` | BeingAliveTerrain 0.2.3, Rhino 8.38, macOS | 19 objects: 5 components with 18 wires, and the parameters that give their input values |
| `terrain-0.2.4-mac-all.gh` | BeingAliveTerrain 0.2.4, Rhino 8.38, macOS | The content of `terrain-0.2.3-all.gh` |
| `terrain-0.2.4-mac-wired.gh` | BeingAliveTerrain 0.2.4, Rhino 8.38, macOS | The content of `terrain-0.2.3-wired.gh` |

A script made the files. Each input value is in its file, so a file needs no other file.

To use a sample, install the package of the new version and open the file in Grasshopper. Grasshopper must report no missing component, and each wire must be there.
