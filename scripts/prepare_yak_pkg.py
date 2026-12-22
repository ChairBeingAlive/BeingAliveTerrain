"""Prepare the Rhino 8 files for a Yak package on Windows or macOS."""

from __future__ import annotations

import os
import re
import shutil
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BUILD = ROOT / "bin" / "Release" / "net8.0"
YAK_PACKAGE = ROOT / "artifacts" / "yak-package"
PROJECT = ROOT / "BeingAliveTerrain.csproj"
INFO = ROOT / "src" / "Core" / "batInfo.cs"
VERSION = re.compile(r"\d+\.\d+\.\d+")
GUID = re.compile(r"[0-9a-fA-F]{8}-[0-9a-fA-F]{4}-[0-9a-fA-F]{4}-[0-9a-fA-F]{4}-[0-9a-fA-F]{12}")
RHINO_FILES = {
    "RhinoCommon.dll",
    "Grasshopper.dll",
    "GH_IO.dll",
    "GH_Util.dll",
    "Eto.dll",
    "Ed.Eto.dll",
    "Eto.Wpf.dll",
    "Eto.macOS.dll",
    "Rhino.UI.dll",
    "RhinoWindows.dll",
    "Microsoft.macOS.dll",
}


def plugin_version() -> str:
    project_text = PROJECT.read_text(encoding="utf-8-sig")
    project = ET.fromstring(project_text)
    versions = [
        (element.text or "").strip()
        for element in project.iter()
        if element.tag.rsplit("}", 1)[-1] == "Version"
    ]
    if len(versions) != 1 or not VERSION.fullmatch(versions[0]):
        raise ValueError("BeingAliveTerrain.csproj must have one X.Y.Z Version property")
    return versions[0]


def plugin_id() -> str:
    text = INFO.read_text(encoding="utf-8")
    match = re.search(
        rf'\bId\s*=>\s*new\s+Guid\(\s*"({GUID.pattern})"\s*\)', text
    )
    if match is None:
        raise ValueError("src/Core/batInfo.cs must define the plug-in Id")
    return match.group(1).lower()


def nuget_license() -> Path:
    packages = os.environ.get("NUGET_PACKAGES")
    package_root = Path(packages).expanduser() if packages else Path.home() / ".nuget" / "packages"
    return package_root / "system.drawing.common" / "8.0.21" / "LICENSE.TXT"


def manifest_text(version: str, guid: str) -> str:
    return "\n".join(
        [
            "name: BeingAliveTerrain",
            f"version: {version}",
            "authors:",
            "  - Dr.Zhao.MA",
            "description: A mesh-based terrain modelling and analysis plugin developed at the Chair of Being Alive @ ETH Zurich.",
            "url: https://github.com/ChairBeingAlive/BeingAliveTerrain",
            "keywords:",
            "  - terrain",
            "  - landscape",
            "  - mesh",
            "  - analysis",
            f"  - guid:{guid}",
            "icon: appIcon.png",
            "",
        ]
    )


def require_inputs() -> tuple[list[Path], Path, str, str]:
    if not BUILD.is_dir():
        raise FileNotFoundError(f"{BUILD} is missing. Build the plug-in first.")

    files = sorted(path for path in BUILD.iterdir() if path.is_file())
    if any(path.is_dir() for path in BUILD.iterdir()):
        raise ValueError(f"{BUILD} must contain files only")
    assembly = BUILD / "BeingAliveTerrain.gha"
    if not assembly.is_file():
        raise FileNotFoundError(f"{assembly} is missing. Build the plug-in first.")

    prohibited = {name.casefold() for name in RHINO_FILES}
    supplied = sorted(path.name for path in files if path.name.casefold() in prohibited)
    if supplied:
        raise ValueError("Rhino supplies these package files: " + ", ".join(supplied))

    icon = ROOT / "_release" / "appIcon.png"
    license_file = ROOT / ".github" / "LICENSE.txt"
    drawing_license = nuget_license()
    missing = [path for path in (icon, license_file, drawing_license) if not path.is_file()]
    if missing:
        raise FileNotFoundError("required package files are missing: " + ", ".join(map(str, missing)))

    return files, icon, plugin_version(), plugin_id()


def prepare() -> None:
    files, icon, version, guid = require_inputs()
    license_file = ROOT / ".github" / "LICENSE.txt"
    drawing_license = nuget_license()
    manifest = manifest_text(version, guid)

    if YAK_PACKAGE.exists():
        shutil.rmtree(YAK_PACKAGE)
    runtime = YAK_PACKAGE / "net8.0"
    runtime.mkdir(parents=True)

    for source in files:
        shutil.copy2(source, runtime / source.name)
    shutil.copy2(icon, YAK_PACKAGE / "appIcon.png")
    shutil.copy2(license_file, YAK_PACKAGE / "LICENSE.txt")
    shutil.copy2(drawing_license, YAK_PACKAGE / "THIRD-PARTY-NOTICES.txt")
    with (YAK_PACKAGE / "manifest.yml").open("w", encoding="utf-8", newline="\n") as manifest_file:
        manifest_file.write(manifest)

    print("Prepared artifacts/yak-package:")
    for path in sorted(YAK_PACKAGE.rglob("*")):
        if path.is_file():
            print(f"  {path.relative_to(YAK_PACKAGE).as_posix()}")


def main() -> int:
    try:
        prepare()
    except (OSError, ValueError, ET.ParseError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
