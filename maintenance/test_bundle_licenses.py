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


def make_packages(
    root_dir: Path,
    crates: dict[str, dict[str, object]],
) -> list[dict[str, object]]:
    packages = []
    for name, spec in crates.items():
        crate_dir = root_dir / name
        crate_dir.mkdir()
        for filename, content in spec.get("files", {}).items():
            path = crate_dir / filename
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(content)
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
    return packages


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
            packages = make_packages(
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
            libraries = bundle_licenses.collect_libraries(
                packages, fallback_notices={}, extra_notice_comments={}
            )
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
            packages = make_packages(Path(tmp), {"missing-license": {"files": {}}})
            with self.assertRaisesRegex(RuntimeError, "no license or notice files"):
                bundle_licenses.collect_libraries(
                    packages, fallback_notices={}, extra_notice_comments={}
                )

    def test_stale_fallback_fails_when_crate_ships_notice(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            packages = make_packages(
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
                bundle_licenses.collect_libraries(
                    packages, fallback_notices=fallbacks, extra_notice_comments={}
                )

    def test_unused_fallback_fails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            packages = make_packages(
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
                bundle_licenses.collect_libraries(
                    packages, fallback_notices=fallbacks, extra_notice_comments={}
                )

    def collect_with_extra(
        self, files: dict[str, bytes], extras: dict[str, tuple[str, ...]]
    ) -> list[dict[str, object]]:
        with tempfile.TemporaryDirectory() as tmp:
            packages = make_packages(
                Path(tmp), {"native": {"files": {"LICENSE": b"MIT\n", **files}}}
            )
            return bundle_licenses.collect_libraries(
                packages, fallback_notices={}, extra_notice_comments=extras
            )

    def test_extra_notice_keeps_only_the_leading_comment(self) -> None:
        extras = {"native": ("lib/a.h", "lib/b.h")}
        libraries = self.collect_with_extra(
            {
                "lib/a.h": b"/*\r\n * Copyright A\r\n */\r\n\r\n/* other */\r\nint a;\r\n",
                "lib/b.h": b"/** Copyright B */ int b; /* other */\n",
            },
            extras,
        )
        self.assertEqual(
            libraries[0]["licenses"],
            [
                {"file": "LICENSE", "text": "MIT"},
                {"file": "lib/a.h", "text": "/*\n * Copyright A\n */"},
                {"file": "lib/b.h", "text": "/** Copyright B */"},
            ],
        )

    def test_missing_extra_notice_file_fails(self) -> None:
        with self.assertRaisesRegex(RuntimeError, "extra notice file is missing"):
            self.collect_with_extra({}, {"native": ("lib/a.h",)})

    def test_extra_notice_without_leading_comment_fails(self) -> None:
        for content in (b"int a; /* late */\n", b"/* unterminated\n", b"/*/ int a;\n", b""):
            with self.subTest(content=content):
                with self.assertRaisesRegex(RuntimeError, "does not begin with a C block"):
                    self.collect_with_extra({"lib/a.h": content}, {"native": ("lib/a.h",)})

    def test_unused_extra_notice_fails(self) -> None:
        with self.assertRaisesRegex(RuntimeError, "unused extra notice comments"):
            self.collect_with_extra({}, {"obsolete": ("lib/a.h",)})

    def test_musl_bundle_holds_the_allocator_license(self) -> None:
        manifest = Path(__file__).resolve().parent.parent / "Cargo.toml"
        packages = bundle_licenses.load_runtime_packages("x86_64-unknown-linux-musl", manifest)
        by_name = {lib["package_name"]: lib for lib in bundle_licenses.collect_libraries(packages)}
        notices = by_name["libmimalloc-sys"]["licenses"]
        self.assertTrue(any("Microsoft Corporation, Daan Leijen" in n["text"] for n in notices))

    def test_workspace_generation_covers_all_linked_crates(self) -> None:
        target = "x86_64-unknown-linux-gnu"
        manifest = Path(__file__).resolve().parent.parent / "Cargo.toml"
        packages = bundle_licenses.load_runtime_packages(target, manifest)
        rust = bundle_licenses.collect_libraries(packages)
        self.assertEqual(len(rust), 64)  # 65 including citlali itself.
        self.assertFalse(any(
            target["kind"] == ["proc-macro"] for pkg in packages for target in pkg["targets"]
        ))
        libraries = rust + bundle_licenses.report_libraries()
        rendered = bundle_licenses.render_yaml(target, libraries)

        self.assertNotIn("NOT FOUND", rendered)
        by_name = {lib["package_name"]: lib for lib in libraries}
        for name in ("echarts", "zrender", "d3", "tslib"):
            notices = by_name[name]["licenses"]
            self.assertEqual(notices[0]["file"], name.upper() + "-LICENSE")
            self.assertIn("Copyright", notices[0]["text"])
        self.assertEqual(by_name["echarts"]["licenses"][1]["file"], "ECHARTS-NOTICE")
        self.assertNotIn("citlali", by_name)
        self.assertNotIn("citlali-maintenance", by_name)
        self.assertNotIn("r-efi", by_name)
        excluded = {
            "borsh", "toml_edit", "winnow", "embedded-io", "clap_derive",
            "serde_derive", "thiserror-impl", "proc-macro2", "quote", "syn", "heck",
        }
        self.assertEqual(excluded.intersection(by_name), set())

        self.assertEqual(
            [item["file"] for item in by_name["zstd-sys"]["licenses"]],
            [
                "LICENSE",
                "LICENSE.BSD-2-Clause",
                "LICENSE.BSD-3-Clause",
                "zstd/lib/common/xxhash.h",
                "zstd/lib/common/threading.h",
            ],
        )
        xxhash, threading = by_name["zstd-sys"]["licenses"][-2:]
        self.assertIn("xxHash", xxhash["text"])
        self.assertIn("Yann Collet", xxhash["text"])
        self.assertIn("Tino Reichardt", threading["text"])
        self.assertEqual(
            [item["file"] for item in by_name["zlib-rs"]["licenses"]],
            ["LICENSE"],
        )
        for name in (
            "noodles-bam",
            "noodles-bgzf",
            "noodles-core",
            "noodles-csi",
            "noodles-sam",
        ):
            self.assertIn("Michael Macias", by_name[name]["licenses"][0]["text"])

        if yaml is not None:
            parsed = yaml.safe_load(rendered)
            self.assertEqual(len(parsed["third_party_libraries"]), len(libraries))
            self.assertEqual(parsed["target"], target)
            parsed_zstd = next(
                lib
                for lib in parsed["third_party_libraries"]
                if lib["package_name"] == "zstd-sys"
            )
            self.assertEqual(parsed_zstd["licenses"], by_name["zstd-sys"]["licenses"])
        else:
            # Sanity-check JSON-quoted metadata lines even without PyYAML.
            self.assertIn(f"target: {json.dumps(target)}", rendered)


if __name__ == "__main__":
    unittest.main()
