#!/usr/bin/env python3
"""Rebuild and check the report bundle with Python 3.12+ and Git.

Run from any directory. Use --write to restore the verified bundle. Fetch
only the pinned npm archives, without installing Node or running npm scripts.
"""

import argparse
import hashlib
import io
import platform
import shutil
import subprocess
import tarfile
import tempfile
import urllib.request
from pathlib import Path

ASSETS = Path(__file__).resolve().parents[1] / "src" / "report" / "assets"
PATCH = ASSETS / "zrender-options.patch"
PATCH_SHA256 = "54703196a82630801c3e5c59c4eb50520f6b24d6969ab8b111ff1e85006cb96e"
BUNDLE_SHA256 = "44c136a180841fbc8b1f106593a29328561847b2e71aa1dcfe99cb7df4a937a8"
PACKAGES = {
    "echarts": ("6.1.0", "681aff88cc1038c3fa941a3a53d1b177a52250b05335efc607d6105ae13be481"),
    "zrender": ("6.1.0", "38f2fb722a638be016ca0175b139c40c886ef47fc2afdb741b2e7e7ae9683f9c"),
    "tslib": ("2.3.0", "ae285639feff7e3c39de4626352181a5d73b815725e42639b411c43848abffdb"),
}
# esbuild's native CLI is shipped in the corresponding @esbuild npm package.
ESBUILD = "0.25.12"
BINARIES = {
    "linux-x64": "f7efc127658a108dcda9d4210b01804ee8f5d6b3acbd6d63f20aa51d3b50bd5f",
    "linux-arm64": "d5e01d210e026823d559e2b82554cdcdab6fd87c4a57b519b392ef183c1f87fd",
    "darwin-x64": "bf56cdf7b330a8605395ee13de805c784c7346d0802c7cced8490b4bfac2291a",
    "darwin-arm64": "2e0d011f852e45046ca5c107db54cfc56338f77aca49d227a063696d958451d7",
    "win32-x64": "c77076b48f96323cae6257bd515e5ea96ecf38ab8f7fa34364d4fc4ae5905b74",
}
NOTICES = {
    "echarts/LICENSE": "ECHARTS-LICENSE",
    "echarts/NOTICE": "ECHARTS-NOTICE",
    "echarts/licenses/LICENSE-d3": "D3-LICENSE",
    "zrender/LICENSE": "ZRENDER-LICENSE",
    "tslib/LICENSE.txt": "TSLIB-LICENSE",
}


def verify(data: bytes, expected: str, name: str) -> None:
    digest = hashlib.sha256(data).hexdigest()
    if digest != expected:
        raise SystemExit(f"{name} SHA-256 mismatch: got {digest}, expected {expected}")


def unpack(modules: Path, name: str, version: str, digest: str) -> Path:
    filename = f"{name.split('/')[-1]}-{version}.tgz"
    url = f"https://registry.npmjs.org/{name}/-/{filename}"
    with urllib.request.urlopen(url, timeout=60) as response:
        data = response.read()
    verify(data, digest, filename)
    destination = modules / name
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as archive:
        archive.extractall(modules, filter="data")
    (modules / "package").rename(destination)
    return destination


def rebuild(work: Path) -> bytes:
    system = platform.system().lower().replace("windows", "win32")
    machine = platform.machine().lower()
    arch = {"x86_64": "x64", "amd64": "x64", "aarch64": "arm64"}.get(machine, machine)
    target = f"{system}-{arch}"
    if target not in BINARIES:
        raise SystemExit(f"no pinned esbuild binary for {target}")

    verify(PATCH.read_bytes(), PATCH_SHA256, PATCH.name)
    modules = work / "node_modules"
    for name, (version, digest) in PACKAGES.items():
        unpack(modules, name, version, digest)
    tools = unpack(modules, f"@esbuild/{target}", ESBUILD, BINARIES[target])
    esbuild = tools / ("esbuild.exe" if system == "win32" else "bin/esbuild")
    for source, notice in NOTICES.items():
        upstream = (modules / source).read_text(encoding="utf-8")
        if upstream != (ASSETS / notice).read_text(encoding="utf-8"):
            raise SystemExit(f"bundled notice differs from {source}")

    shutil.copyfile(ASSETS / "echarts-entry.js", work / "echarts-entry.js")
    subprocess.run(["git", "apply", "--check", PATCH], cwd=work, check=True)
    subprocess.run(["git", "apply", PATCH], cwd=work, check=True)
    subprocess.run(
        [
            esbuild, "echarts-entry.js", "--bundle", "--minify", "--format=iife",
            "--global-name=echarts", "--legal-comments=none",
            "--banner:js=/* CITLALI modified zrender to guard chart option cloning and merging. */",
            "--outfile=echarts.min.js",
        ],
        cwd=work,
        check=True,
    )
    data = (work / "echarts.min.js").read_bytes()
    verify(data, BUNDLE_SHA256, "rebuilt echarts.min.js")
    return data


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace the vendored bundle")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        data = rebuild(Path(directory))
    bundle = ASSETS / "echarts.min.js"
    if args.write:
        bundle.write_bytes(data)
    verify(bundle.read_bytes(), BUNDLE_SHA256, bundle.name)
    print(f"Verified report bundle and notices ({BUNDLE_SHA256})")


if __name__ == "__main__":
    main()
