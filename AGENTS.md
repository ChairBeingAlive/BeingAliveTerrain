# BeingAliveTerrain instructions

## Commands

Build the plug-in from the repository root:

```sh
dotnet build BeingAliveTerrain.csproj -c Release
```

Prepare the Yak package files from the repository root:

```sh
python3 scripts/prepare_yak_pkg.py
```

Check the version entries:

```sh
python3 scripts/version.py check
```

## Package layout

The package script writes this layout:

```text
artifacts/yak-package/
  appIcon.png
  LICENSE.txt
  manifest.yml
  net8.0/
    BeingAliveTerrain.deps.json
    BeingAliveTerrain.gha
    BeingAliveTerrain.pdb
    BeingAliveTerrain.runtimeconfig.json
```

The package has no file of another party. Rhino supplies `System.Drawing.Common.dll`, so the
project has no package reference to it, and the package script rejects that file.

## Rules

- Keep the plug-in GUID `d3b8edbb-54d2-4d80-ac59-a04b9f77f1dd` and each component GUID.
- Keep each component's inputs and outputs. Existing `.gh` files depend on them.
- `tests/compat/` contains Grasshopper files that earlier versions saved. Its README gives their content and their use. Before and after a release, run the install test with the installed package: `python3 <GeoSharPlus>/core/tools/gsp_install_test.py --root . run --version X.Y.Z`.
- Keep each source file below 2,000 lines. `src/Analysis/WaterAnalysis.cs` has 1,550 lines.
- Do not include files that Rhino supplies in the package.
- Do not commit build output.
