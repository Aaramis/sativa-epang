#!/usr/bin/env python3
import os
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

lib_path = os.path.abspath('..')
sys.path.append(lib_path)

from epac.epang_l1o import epang_chunk_flags, epang_placement_flags, with_chunk

SATIVA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "sativa.py")


class ChunkFlagTests(unittest.TestCase):
    def test_default_is_1000(self):
        with mock.patch.dict(os.environ, {}, clear=True):
            self.assertEqual(epang_chunk_flags(), ["--chunk-size", "1000"])

    def test_variable_sets_it(self):
        with mock.patch.dict(os.environ, {"SATIVA_EPANG_CHUNK": "200"}):
            self.assertEqual(epang_chunk_flags(), ["--chunk-size", "200"])

    def test_placement_flags_carry_it(self):
        with mock.patch.dict(os.environ, {"SATIVA_EPANG_CHUNK": "200"}):
            flags = epang_placement_flags()
        self.assertEqual(flags[flags.index("--chunk-size") + 1], "200")


class ManifestChunkTests(unittest.TestCase):
    args = ["--filter-acc-lwr", "0.99999", "--chunk-size", "1000"]

    def test_manifest_kept_when_unset(self):
        with mock.patch.dict(os.environ, {}, clear=True):
            self.assertEqual(with_chunk(self.args), self.args)

    def test_set_at_placement_replaces_manifest(self):
        with mock.patch.dict(os.environ, {"SATIVA_EPANG_CHUNK": "200"}):
            self.assertEqual(with_chunk(self.args),
                             ["--filter-acc-lwr", "0.99999", "--chunk-size", "200"])

    def test_old_manifest_without_chunk(self):
        with mock.patch.dict(os.environ, {"SATIVA_EPANG_CHUNK": "200"}):
            self.assertEqual(with_chunk(["--filter-max", "100000"]),
                             ["--filter-max", "100000", "--chunk-size", "200"])


class CommandLineTests(unittest.TestCase):
    def run_sativa(self, *args):
        return subprocess.run([sys.executable, SATIVA] + list(args), capture_output=True, text=True)

    def test_options_in_help(self):
        out = self.run_sativa("-h").stdout
        self.assertIn("-epang-chunk", out)
        self.assertIn("-final-model", out)
        self.assertIn("-fold-jobs", out)
        self.assertIn("-merge-identical", out)
        self.assertIn("-merge-min-seqs", out)

    def test_merge_min_seqs_needs_merge_identical(self):
        with tempfile.TemporaryDirectory() as d:
            proc = self.run_sativa("-s", "x.phy", "-t", "x.tax", "-x", "BAC", "-o", d,
                                   "-merge-min-seqs", "2")
        self.assertEqual(proc.returncode, 1)
        self.assertIn("-merge-min-seqs only applies with -merge-identical", proc.stdout)

    def test_fold_jobs_below_one_is_refused(self):
        with tempfile.TemporaryDirectory() as d:
            proc = self.run_sativa("-stage", "loo-place", "-taskdir", d, "-fold-jobs", "0")
        self.assertEqual(proc.returncode, 1)
        self.assertIn("-fold-jobs must be at least 1", proc.stdout)

    def test_chunk_below_one_is_refused(self):
        with tempfile.TemporaryDirectory() as d:
            proc = self.run_sativa("-stage", "loo-place", "-taskdir", d, "-epang-chunk", "0")
        self.assertEqual(proc.returncode, 1)
        self.assertIn("-epang-chunk must be at least 1", proc.stdout)


class SetOptionsTests(unittest.TestCase):
    def setUp(self):
        sys.path.insert(0, os.path.dirname(SATIVA))
        import sativa
        self.sativa = sativa

    def args(self, chunk=None, model=None, fold_jobs=None):
        return mock.Mock(epang_chunk=chunk, final_model=model, fold_jobs=fold_jobs)

    def test_fold_jobs_sets_the_variable(self):
        with mock.patch.dict(os.environ, {"SATIVA_EPANG_FOLD_JOBS": "4"}):
            self.sativa.set_epang_options(self.args(fold_jobs=1))
            self.assertEqual(os.environ["SATIVA_EPANG_FOLD_JOBS"], "1")

    def test_options_win_over_variables(self):
        with mock.patch.dict(os.environ, {"SATIVA_EPANG_CHUNK": "5000",
                                          "SATIVA_EPANG_FINAL_MODEL": "GTR+FO+I+R10"}):
            self.sativa.set_epang_options(self.args(500, "GTR+G"))
            self.assertEqual(os.environ["SATIVA_EPANG_CHUNK"], "500")
            self.assertEqual(os.environ["SATIVA_EPANG_FINAL_MODEL"], "GTR+G")

    def test_unset_options_leave_variables(self):
        with mock.patch.dict(os.environ, {"SATIVA_EPANG_CHUNK": "5000"}, clear=True):
            self.sativa.set_epang_options(self.args())
            self.assertEqual(os.environ["SATIVA_EPANG_CHUNK"], "5000")
            self.assertNotIn("SATIVA_EPANG_FINAL_MODEL", os.environ)

    def test_model_file_made_absolute(self):
        with tempfile.TemporaryDirectory() as d, mock.patch.dict(os.environ, {}, clear=True):
            path = os.path.join(d, "model.txt")
            open(path, "w").close()
            cwd = os.getcwd()
            os.chdir(d)
            try:
                self.sativa.set_epang_options(self.args(model="model.txt"))
            finally:
                os.chdir(cwd)
            self.assertEqual(os.path.realpath(os.environ["SATIVA_EPANG_FINAL_MODEL"]),
                             os.path.realpath(path))


if __name__ == "__main__":
    unittest.main()
