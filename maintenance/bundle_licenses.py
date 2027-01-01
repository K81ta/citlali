#!/usr/bin/env python3
"""Generate THIRDPARTY.yml for runtime dependencies embedded in the citlali binary."""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

NOTICE_PREFIXES = ("LICENSE", "LICENCE", "COPYING", "COPYRIGHT", "NOTICE", "UNLICENSE")
EXCLUDED_SUFFIXES = (".rs", ".toml", ".json", ".lock")

NOODLES_MIT_NOTICE = """\
MIT License

Copyright (c) 2018 Michael Macias

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE."""

# The published crates.io tarballs for these noodles crates omit their LICENSE file.
# Remove an entry as soon as the upstream crate ships its own notice.
UPSTREAM_FALLBACK_NOTICES: dict[str, dict[str, str]] = {
    name: {
        "license": "MIT",
        "repository": "https://github.com/zaeleus/noodles",
        "file": "LICENSE (https://github.com/zaeleus/noodles/blob/master/LICENSE)",
        "text": NOODLES_MIT_NOTICE,
    }
    for name in (
        "noodles-bam",
        "noodles-bgzf",
        "noodles-core",
        "noodles-csi",
        "noodles-sam",
    )
}

# Linked C sources whose header comment holds a copyright notice that the
# crate's own license files omit. Recheck them when the crate is updated.
EXTRA_NOTICE_COMMENTS: dict[str, tuple[str, ...]] = {
    "zstd-sys": ("zstd/lib/common/xxhash.h", "zstd/lib/common/threading.h"),
}

# License files of vendored C code outside the crate root. Not every target
# links these crates. Recheck the paths when the crate is updated.
VENDORED_NOTICE_FILES: dict[str, tuple[str, ...]] = {
    "libmimalloc-sys": ("c_src/mimalloc/v3/LICENSE",),
}


def detect_host_target() -> str:
    output = subprocess.check_output(["rustc", "-vV"], encoding="utf-8")
    for line in output.splitlines():
        if line.startswith("host: "):
            return line.split("host: ", 1)[1].strip()
    raise RuntimeError("could not determine host target from `rustc -vV`")


def load_runtime_packages(target: str, manifest_path: Path | None) -> list[dict[str, Any]]:
    common = ["--locked"]
    if manifest_path is not None:
        common.extend(["--manifest-path", str(manifest_path)])
    metadata = json.loads(subprocess.check_output(
        ["cargo", "metadata", "--format-version", "1", "--filter-platform", target, *common],
        encoding="utf-8",
    ))

    # Metadata can include inactive weak dependencies. Let Cargo select the active
    # graph, cutting off proc macros and their host-only dependencies at the edge.
    tree = subprocess.check_output(
        [
            "cargo", "tree", *common, "--target", target, "-p", "citlali",
            "--edges", "normal,no-proc-macro", "--prefix", "none", "--format", "{p}",
        ],
        encoding="utf-8",
    )
    # {p} starts with name and version, optionally followed by a source or (*).
    # Fail closed if different sources supply the same name and version.
    packages: dict[tuple[str, str], list[dict[str, Any]]] = {}
    for pkg in metadata["packages"]:
        packages.setdefault((pkg["name"], "v" + pkg["version"]), []).append(pkg)
    linked = {}
    for line in tree.splitlines():
        if not line.strip():
            continue
        name, version, *_ = line.split()
        matches = packages.get((name, version), [])
        if len(matches) != 1:
            raise RuntimeError(f"expected one metadata match for {line!r}, found {len(matches)}")
        linked[name, version] = matches[0]
    if sum(name == "citlali" for name, _ in linked) != 1:
        raise RuntimeError("expected exactly one 'citlali' package in cargo tree")
    return [pkg for (name, _), pkg in sorted(linked.items()) if name != "citlali"]


def find_notice_files(package_dir: Path) -> list[Path]:
    matches: list[Path] = []
    for entry in os.scandir(package_dir):
        if not entry.is_file():
            continue
        upper = entry.name.upper()
        if upper.endswith(tuple(s.upper() for s in EXCLUDED_SUFFIXES)):
            continue
        if upper.startswith(NOTICE_PREFIXES):
            matches.append(Path(entry.path))
    matches.sort(key=lambda path: path.name)
    return matches


def normalize_text(raw: str) -> str:
    return raw.replace("\r\n", "\n").replace("\r", "\n").rstrip("\n")


def read_leading_comment(path: Path) -> str:
    """Return the C block comment that starts the file, unchanged."""
    if not path.is_file():
        raise RuntimeError(f"extra notice file is missing: {path}")
    text = normalize_text(path.read_text(encoding="utf-8"))
    end = text.find("*/", 2)
    if not text.startswith("/*") or end < 0:
        raise RuntimeError(f"extra notice file does not begin with a C block comment: {path}")
    return text[: end + 2]


def collect_libraries(
    linked: list[dict[str, Any]],
    fallback_notices: dict[str, dict[str, str]] | None = None,
    extra_notice_comments: dict[str, tuple[str, ...]] | None = None,
) -> list[dict[str, Any]]:
    extras = EXTRA_NOTICE_COMMENTS if extra_notice_comments is None else extra_notice_comments
    fallbacks = UPSTREAM_FALLBACK_NOTICES if fallback_notices is None else fallback_notices
    used_fallbacks: set[str] = set()
    libraries: list[dict[str, Any]] = []
    for pkg in linked:
        name = pkg["name"]
        version = pkg["version"]
        pkg_dir = Path(pkg["manifest_path"]).parent
        notice_paths = find_notice_files(pkg_dir)
        licenses: list[dict[str, str]] = []

        if notice_paths:
            if name in fallbacks:
                raise RuntimeError(
                    f"stale fallback notice for {name} {version}: "
                    f"crate now ships {[p.name for p in notice_paths]}"
                )
            for path in notice_paths:
                text = normalize_text(path.read_text(encoding="utf-8"))
                licenses.append({"file": path.name, "text": text})
        elif name in fallbacks:
            fallback = fallbacks[name]
            if pkg.get("license") != fallback["license"]:
                raise RuntimeError(
                    f"fallback license mismatch for {name} {version}: "
                    f"expected {fallback['license']!r}, got {pkg.get('license')!r}"
                )
            if pkg.get("repository") != fallback["repository"]:
                raise RuntimeError(
                    f"fallback repository mismatch for {name} {version}: "
                    f"expected {fallback['repository']!r}, got {pkg.get('repository')!r}"
                )
            used_fallbacks.add(name)
            licenses.append(
                {
                    "file": fallback["file"],
                    "text": normalize_text(fallback["text"]),
                }
            )
        else:
            raise RuntimeError(f"no license or notice files found for {name} {version} in {pkg_dir}")

        for relative in extras.get(name, ()):
            licenses.append({"file": relative, "text": read_leading_comment(pkg_dir / relative)})
        for relative in VENDORED_NOTICE_FILES.get(name, ()):
            text = normalize_text((pkg_dir / relative).read_text(encoding="utf-8"))
            licenses.append({"file": relative, "text": text})

        entry: dict[str, Any] = {
            "package_name": name,
            "version": version,
            "license": pkg.get("license") or "",
            "repository": pkg.get("repository"),
            "licenses": licenses,
        }
        libraries.append(entry)

    unused = sorted(set(fallbacks) - used_fallbacks)
    if unused:
        raise RuntimeError(f"unused fallback notices: {unused}")
    unused = sorted(set(extras) - {pkg["name"] for pkg in linked})
    if unused:
        raise RuntimeError(f"unused extra notice comments: {unused}")

    return libraries


def report_libraries() -> list[dict[str, Any]]:
    assets = Path(__file__).resolve().parents[1] / "src" / "report" / "assets"
    # Dependency notices belong to the vendored build, independent of the Rust target.
    components = [
        ("echarts", "Apache-2.0", "apache/echarts", ["ECHARTS-LICENSE", "ECHARTS-NOTICE"]),
        ("zrender", "BSD-3-Clause", "ecomfe/zrender", ["ZRENDER-LICENSE"]),
        ("d3", "BSD-3-Clause", "d3/d3", ["D3-LICENSE"]),
        ("tslib", "0BSD", "microsoft/tslib", ["TSLIB-LICENSE"]),
    ]
    return [
        {
            "package_name": name,
            "version": "6.1.0" if name == "echarts" else "bundled with echarts 6.1.0",
            "license": license_id,
            "repository": f"https://github.com/{repo}",
            "licenses": [
                {"file": file, "text": normalize_text((assets / file).read_text(encoding="utf-8"))}
                for file in files
            ],
        }
        for name, license_id, repo, files in components
    ]


def yaml_quote(value: str) -> str:
    return json.dumps(value, ensure_ascii=False)


def render_yaml(target: str, libraries: list[dict[str, Any]]) -> str:
    lines = [
        "# Generated from Cargo.lock, crate licenses and bundled report notices. Do not edit manually.",
        'root_name: "citlali"',
        f"target: {yaml_quote(target)}",
        "third_party_libraries:",
    ]
    for lib in libraries:
        lines.append(f"  - package_name: {yaml_quote(lib['package_name'])}")
        lines.append(f"    version: {yaml_quote(lib['version'])}")
        lines.append(f"    license: {yaml_quote(lib['license'])}")
        repository = lib.get("repository")
        if repository:
            lines.append(f"    repository: {yaml_quote(repository)}")
        lines.append("    licenses:")
        for notice in lib["licenses"]:
            lines.append(f"      - file: {yaml_quote(notice['file'])}")
            text = normalize_text(notice["text"])
            if not text:
                lines.append('        text: ""')
            else:
                lines.append("        text: |2-")
                for line in text.split("\n"):
                    lines.append("" if line == "" else f"          {line}")
    return "\n".join(lines) + "\n"


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path, help="Output YAML path")
    parser.add_argument("--target", help="Cargo target triple (default: rustc host target)")
    parser.add_argument("--manifest-path", type=Path, help="Path to Cargo.toml")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    target = args.target or detect_host_target()
    packages = load_runtime_packages(target, args.manifest_path)
    libraries = collect_libraries(packages) + report_libraries()
    rendered = render_yaml(target, libraries)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(rendered, encoding="utf-8", newline="\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
