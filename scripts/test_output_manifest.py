#!/usr/bin/env python3
"""Tests for output_manifest.py on a tiny temp folder: python3 scripts/test_output_manifest.py"""
import hashlib
import io
import os
import sys
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import output_manifest as om  # noqa: E402


def run(argv):
    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        code = om.main(argv)
    return code, out.getvalue(), err.getvalue()


class Manifest(unittest.TestCase):
    def setUp(self):
        self._d = tempfile.TemporaryDirectory()
        self.t = self._d.name
        os.makedirs(os.path.join(self.t, "runs", "b"))
        self.files = {"runs/a.tsv": b"x\t1\n", "runs/b/c.json": b"{}\n", "gmg": b"binary", "idx.gmgi": b"index"}
        for p, data in self.files.items():
            with open(os.path.join(self.t, p), "wb") as fh:
                fh.write(data)

    def tearDown(self):
        self._d.cleanup()

    def p(self, rel):
        return os.path.join(self.t, rel)

    def test_write_folder_with_binary_and_index(self):
        code, out, _ = run(["--root", self.t, "--binary", self.p("gmg"), "--index", self.p("idx.gmgi"), self.p("runs")])
        self.assertEqual(code, 0)
        lines = out.splitlines()
        self.assertEqual(lines[0], f"# binary: {self.p('gmg')}")
        self.assertEqual(lines[1], "# binary_sha256: " + hashlib.sha256(b"binary").hexdigest())
        self.assertEqual(lines[3], "# index_sha256: " + hashlib.sha256(b"index").hexdigest())
        self.assertEqual(lines[4], "path\tsize\tsha256")
        self.assertEqual(lines[5:], [
            f"runs/a.tsv\t4\t{hashlib.sha256(b'x' + bytes([9]) + b'1' + bytes([10])).hexdigest()}",
            f"runs/b/c.json\t3\t{hashlib.sha256(b'{}' + bytes([10])).hexdigest()}",
        ])

    def test_list_file_and_duplicates(self):
        lst = self.p("list.txt")
        with open(lst, "w") as fh:
            fh.write(f"# comment\n{self.p('runs/a.tsv')}\n\n{self.p('runs/a.tsv')}\n")
        code, out, _ = run(["--root", self.t, "--list", lst])
        self.assertEqual(code, 0)
        self.assertEqual([ln.split("\t")[0] for ln in out.splitlines()], ["path", "runs/a.tsv"])

    def test_missing_input_exits_2(self):
        code, _, err = run(["--root", self.t, self.p("nope")])
        self.assertEqual(code, 2)
        self.assertIn("no such file", err)

    def test_check_ok_then_changed_and_missing(self):
        man = self.p("manifest.tsv")
        _, out, _ = run(["--root", self.t, self.p("runs")])
        with open(man, "w") as fh:
            fh.write(out)
        self.assertEqual(run(["--check", man, "--root", self.t])[:2], (0, ""))
        with open(self.p("runs/a.tsv"), "ab") as fh:
            fh.write(b"more\n")
        os.remove(self.p("runs/b/c.json"))
        code, out, _ = run(["--check", man, "--root", self.t])
        self.assertEqual(code, 1)
        self.assertEqual(out.splitlines(), ["changed\truns/a.tsv", "missing\truns/b/c.json"])


if __name__ == "__main__":
    unittest.main()
