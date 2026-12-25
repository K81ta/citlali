"""Tests for maintenance/bundle_licenses.py."""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import bundle_licenses

try:
    import yaml
except ImportError:  # pragma: no cover
    yaml = None


def make_metadata(
    root_dir: Path,
    crates: dict[str, dict[str, object]],
) -> dict[str, object]:
    packages = [
        {
            "id": "citlali",
            "name": "citlali",
            "version": "0.4.0",
            "license": "MIT",
            "repository": "https://example.invalid/citlali",
            "manifest_path": str(root_dir / "Cargo.toml"),
        }
    ]
    deps = []
    nodes = []
    for name, spec in crates.items():
        crate_dir = root_dir / name
        crate_dir.mkdir()
        for filename, content in spec.get("files", {}).items():
            (crate_dir / filename).write_bytes(content)
        packages.append(
            {
                "id": name,
                "name": name,
                "version": spec.get("version", "1.0.0"),
                "license": spec.get("license", "MIT"),
                "repository": spec.get("repository"),
                "manifest_path": str(crate_dir / "Cargo.toml"),
            }
        )
        deps.append({"pkg": name, "dep_kinds": [{"kind": None}]})
        nodes.append({"id": name, "deps": []})
    nodes.append({"id": "citlali", "deps": deps})
    return {"packages": packages, "resolve": {"nodes": nodes}}


class BundleLicensesTests(unittest.TestCase):
    def test_yaml_round_trips_leading_spaces_special_chars_and_crlf(self) -> None:
        raw_apache = (
            "                                 Apache License\r\n"
            "                           Version 2.0, January 2004\r\n"
            "\r\n"
            "--- special: \"quoted\" # hash 'single'\r\n"
            "\r\n"
        )
        raw_mit = "MIT License\nLine with: colon\n"
        with tempfile.TemporaryDirectory() as tmp:
            metadata = make_metadata(
                Path(tmp),
                {
                    "sample": {
                        "license": "MIT OR Apache-2.0",
                        "repository": "https://example.invalid/sample",
                        "files": {
                            "LICENSE-APACHE": raw_apache.encode("utf-8"),
                            "LICENSE-MIT": raw_mit.encode("utf-8"),
                        },
                    }
                },
            )
            libraries = bundle_licenses.collect_libraries(metadata, fallback_notices={})
            rendered = bundle_licenses.render_yaml("x86_64-unknown-linux-gnu", libraries)

        if yaml is not None:
            parsed = yaml.safe_load(rendered)
            self.assertEqual(parsed["root_name"], "citlali")
            self.assertEqual(parsed["target"], "x86_64-unknown-linux-gnu")
            entry = parsed["third_party_libraries"][0]
            self.assertEqual(entry["package_name"], "sample")
            self.assertEqual(
                [item["file"] for item in entry["licenses"]],
                ["LICENSE-APACHE", "LICENSE-MIT"],
            )
            self.assertEqual(
                entry["licenses"][0]["text"],
                bundle_licenses.normalize_text(raw_apache),
            )
            self.assertEqual(
                entry["licenses"][1]["text"],
                bundle_licenses.normalize_text(raw_mit),
            )
        else:
            self.assertIn("text: |2-", rendered)
            self.assertNotIn("\r", rendered)

    def test_missing_notice_without_fallback_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            metadata = make_metadata(Path(tmp), {"missing-license": {"files": {}}})
            with self.assertRaisesRegex(RuntimeError, "no license or notice files"):
                bundle_licenses.collect_libraries(metadata, fallback_notices={})

    def test_stale_fallback_fails_when_crate_ships_notice(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            metadata = make_metadata(
                Path(tmp),
                {"now-has-license": {"files": {"LICENSE": b"MIT\n"}}},
            )
            fallbacks = {
                "now-has-license": {
                    "license": "MIT",
                    "repository": None,
                    "file": "LICENSE",
                    "text": "MIT",
                }
            }
            with self.assertRaisesRegex(RuntimeError, "stale fallback"):
                bundle_licenses.collect_libraries(metadata, fallback_notices=fallbacks)

    def test_unused_fallback_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            metadata = make_metadata(
                Path(tmp),
                {"present": {"files": {"LICENSE": b"MIT\n"}}},
            )
            fallbacks = {
                "obsolete": {
                    "license": "MIT",
                    "repository": None,
                    "file": "LICENSE",
                    "text": "MIT",
                }
            }
            with self.assertRaisesRegex(RuntimeError, "unused fallback"):
                bundle_licenses.collect_libraries(metadata, fallback_notices=fallbacks)

    def test_workspace_generation_covers_all_linked_crates(self) -> None:
        target = bundle_licenses.detect_host_target()
        manifest = Path(__file__).resolve().parent.parent / "Cargo.toml"
        metadata = bundle_licenses.load_metadata(target, manifest)
        libraries = bundle_licenses.collect_libraries(metadata)
        rendered = bundle_licenses.render_yaml(target, libraries)

        self.assertGreaterEqual(len(libraries), 80)
        self.assertNotIn("NOT FOUND", rendered)
        by_name = {lib["package_name"]: lib for lib in libraries}
        self.assertNotIn("citlali", by_name)
        self.assertNotIn("citlali-maintenance", by_name)
        self.assertNotIn("r-efi", by_name)

        self.assertEqual(
            [item["file"] for item in by_name["zstd-sys"]["licenses"]],
            ["LICENSE", "LICENSE.BSD-2-Clause", "LICENSE.BSD-3-Clause"],
        )
        self.assertEqual(
            [item["file"] for item in by_name["zlib-rs"]["licenses"]],
            ["LICENSE"],
        )
        for name in (
            "noodles-bam",
            "noodles-bgzf",
            "noodles-core",
            "noodles-csi",
            "noodles-fasta",
            "noodles-sam",
        ):
            self.assertIn("Michael Macias", by_name[name]["licenses"][0]["text"])

        if yaml is not None:
            parsed = yaml.safe_load(rendered)
            self.assertEqual(len(parsed["third_party_libraries"]), len(libraries))
            self.assertEqual(parsed["target"], target)
        else:
            # Sanity-check JSON-quoted metadata lines even without PyYAML.
            self.assertIn(f"target: {json.dumps(target)}", rendered)


if __name__ == "__main__":
    unittest.main()
