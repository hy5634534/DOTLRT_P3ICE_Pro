"""Entry cleanup filesystem/identity checks; never start MATLAB or a study."""
import ast
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]


class EntryCleanupTests(unittest.TestCase):
    def test_one_daily_entry(self):
        self.assertEqual([p.name for p in ROOT.glob("DOTLRT_FY3G_MWRI_Main_Ver8*.m")],
                         ["DOTLRT_FY3G_MWRI_Main_Ver8.m"])
        self.assertFalse(list(ROOT.glob("run_p3*")))
        self.assertFalse(list(ROOT.glob("start_p3*")))

    def test_archived_identity_and_current_entry(self):
        catalog = json.loads((ROOT / "tests/legacy_entrypoints.json").read_text())
        # The rename digest records historical provenance; the active main evolves.
        self.assertTrue((ROOT / catalog["current_main"]).is_file())
        self.assertRegex(catalog["current_main_md5_at_rename"], r"^[0-9a-f]{32}$")
        for item in catalog["files"]:
            self.assertFalse((ROOT / item["name"]).exists())
            self.assertEqual(hashlib.md5((ROOT / item["path"]).read_bytes()).hexdigest(), item["md5"])

    def test_active_test_references_and_python_syntax(self):
        for folder in (ROOT / "tests", ROOT / "analysis"):
            for path in folder.rglob("*.py"):
                ast.parse(path.read_text(), filename=str(path))
        pattern = re.compile(r"\brun_p3_scene\w*\s*\(|@run_p3_scene\w*")
        for path in (ROOT / "tests").rglob("*.m"):
            self.assertIsNone(pattern.search(path.read_text()), str(path))

    def test_manifest_never_overwrites(self):
        with tempfile.TemporaryDirectory(dir=ROOT / "scratch") as directory:
            target = Path(directory) / "existing.csv"
            target.write_bytes(b"retained historical inventory\n")
            result = subprocess.run([sys.executable, str(ROOT / "tests/refresh_manifest.py"),
                                     "--output", str(target)], capture_output=True, text=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("Refuse to overwrite", result.stderr)
            self.assertEqual(target.read_bytes(), b"retained historical inventory\n")
            self.assertFalse(Path(str(target) + ".md5").exists())


if __name__ == "__main__":
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(EntryCleanupTests)
    result = unittest.TextTestRunner().run(suite)
    if not result.wasSuccessful():
        raise SystemExit(1)
    print("ENTRY_CLEANUP_PATHS_ASSERT_PASS tests=4 one_main=1 archived_bytes_preserved=1 obsolete_calls=0 overwrite_rejected=1")
