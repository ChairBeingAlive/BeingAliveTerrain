"""Keep the project, Grasshopper plug-in and citation versions in sync.

  python3 scripts/version.py check [--tag v0.2.3]
  python3 scripts/version.py set 0.2.3
"""

import argparse
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
VERSION = re.compile(r"\d+\.\d+\.\d+")
TAG = re.compile(r"v\d+\.\d+\.\d+")

# Each pattern has one capture group for the version value.
ENTRIES = [
    ("BeingAliveTerrain.csproj", re.compile(r"<Version>([^<]+)</Version>"), "project"),
    ("src/Core/batInfo.cs", re.compile(r'AssemblyVersion\s*=>\s*"([^"]+)"'), "assembly"),
    (".github/README.md", re.compile(r"version = \{([^}]+)\}"), "citation"),
]


def read_text(path: pathlib.Path) -> str:
    with path.open("r", encoding="utf-8", newline="") as file:
        return file.read()


def find_entry(relative_path: str, pattern: re.Pattern[str], kind: str) -> tuple[pathlib.Path, str, re.Match[str]]:
    path = ROOT / relative_path
    text = read_text(path)
    matches = list(pattern.finditer(text))
    if len(matches) != 1:
        raise ValueError(f"{relative_path}: expected one {kind} entry, found {len(matches)}")
    return path, text, matches[0]


def read_entries() -> list[tuple[str, str, str]]:
    values = []
    for relative_path, pattern, kind in ENTRIES:
        _, _, match = find_entry(relative_path, pattern, kind)
        values.append((relative_path, kind, match.group(1)))
    return values


def check(tag: str | None) -> None:
    values = read_entries()
    versions = {value for _, _, value in values}
    errors = []
    if len(versions) != 1:
        errors.append("the version entries differ")
    if len(versions) == 1 and not VERSION.fullmatch(next(iter(versions))):
        errors.append("the version is not in X.Y.Z format")
    if tag is not None:
        if not TAG.fullmatch(tag):
            errors.append(f"the tag is not in vX.Y.Z format: {tag}")
        elif versions != {tag[1:]}:
            errors.append(f"the version entries do not match the tag {tag}")

    for relative_path, kind, value in values:
        print(f"{relative_path:32} {kind:10} {value}")
    if errors:
        for error in errors:
            print(f"error: {error}", file=sys.stderr)
        print("Run: python3 scripts/version.py set <version>", file=sys.stderr)
        raise SystemExit(1)
    print("All version entries match.")


def set_version(version: str) -> None:
    if not VERSION.fullmatch(version):
        raise SystemExit(f"not a version in X.Y.Z format: {version}")

    replacements = []
    for relative_path, pattern, kind in ENTRIES:
        path, text, match = find_entry(relative_path, pattern, kind)
        start, end = match.span(1)
        replacements.append((path, text[:start] + version + text[end:]))

    for path, text in replacements:
        with path.open("w", encoding="utf-8", newline="") as file:
            file.write(text)
    check(None)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    check_parser = sub.add_parser("check", help="compare all version entries")
    check_parser.add_argument("--tag", help="release tag, for example v0.2.3")

    set_parser = sub.add_parser("set", help="write one version to all entries")
    set_parser.add_argument("version", help="new version, for example 0.2.3")

    args = parser.parse_args()
    if args.command == "check":
        check(args.tag)
    else:
        set_version(args.version)


if __name__ == "__main__":
    main()
