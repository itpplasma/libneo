#!/usr/bin/env python3
"""Regenerate Nix dependency pins from fpm.toml, or check their consistency.

fpm.toml pins Fortio, FortStd, Fortnum and FortFEM. Their own dependencies
follow the revisions that their CMake builds fetch at the pinned commits.
"""

import argparse
import json
from pathlib import Path
import re
import subprocess
import tomllib

DIRECT = ("fortio", "fortstd", "fortnum", "fortfem")
TRANSITIVE = {"fortzip": "fortio", "fortrt": "fortstd", "fortsparse": "fortfem"}

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--check", action="store_true")
args = parser.parse_args()
root = Path(__file__).resolve().parents[1]
dependencies = tomllib.loads((root / "fpm.toml").read_text())["dependencies"]
flake = root / "flake.nix"
text = flake.read_text()


def nix_input_revision(name, source):
    match = re.findall(rf'github:lazy-fortran/{name}/([0-9a-f]{{40}})', source)
    if len(match) != 1:
        raise SystemExit(f"{name}: expected one Nix input URL")
    return match[0]


def cmake_pin(name, parent, revision):
    prefetch = subprocess.run(
        ["nix", "flake", "prefetch", "--json",
         f"github:lazy-fortran/{parent}/{revision}"],
        check=True, capture_output=True, text=True,
    )
    cmake = Path(json.loads(prefetch.stdout)["storePath"]) / "CMakeLists.txt"
    source = cmake.read_text()
    match = re.search(
        rf"FetchContent_Declare\({name}\s+GIT_REPOSITORY\s+\S+\s+"
        rf"GIT_TAG\s+([0-9a-f]{{40}})", source)
    if match is None:
        raise SystemExit(f"{name}: no pinned GIT_TAG in CMakeLists.txt of {parent}")
    return match.group(1)


expected = {}
for name in DIRECT:
    revision = dependencies[name]["rev"]
    if not re.fullmatch(r"[0-9a-f]{40}", revision):
        raise SystemExit(f"{name}: expected an exact commit in fpm.toml")
    expected[name] = revision
for name, parent in TRANSITIVE.items():
    if args.check:
        expected[name] = nix_input_revision(name, text)
    else:
        expected[name] = cmake_pin(name, parent, expected[parent])

updated = text
for name, revision in expected.items():
    nix_input_revision(name, updated)
    updated = re.sub(
        rf'github:lazy-fortran/{name}/[^"\s]+',
        f"github:lazy-fortran/{name}/{revision}", updated,
    )

if args.check:
    if text != updated:
        raise SystemExit("Nix inputs differ from fpm.toml; run ci/sync_dependency_pins.py")
else:
    flake.write_text(updated)
    subprocess.run(["nix", "flake", "update", *expected], cwd=root, check=True)

lock = json.loads((root / "flake.lock").read_text())
for name, revision in expected.items():
    node = lock["nodes"][name]
    for kind in ("original", "locked"):
        if node[kind]["rev"] != revision:
            raise SystemExit(f"{name}: Nix {kind} revision differs from the pins")
print("Fortio, FortStd, Fortnum and FortFEM pins agree across the build entrypoints.")
