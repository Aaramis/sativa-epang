#!/usr/bin/env python3
import os
import sys
import json
import tempfile
import unittest
from unittest import mock

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import sativa
from epac.config import EpacConfig
from epac.taxonomy_util import Taxonomy, TaxCode
from epac.json_util import RefJsonParser, RefJsonBuilder

PREFIX = EpacConfig.REF_SEQ_PREFIX
ORIG = ["Bacteria", "Firmicutes", "Clostridia", "Clostridiales", "Clostridiaceae", "Clostridium", "Clostridium alpha"]
PROP = ["Bacteria", "Firmicutes", "Clostridia", "Clostridiales", "Clostridiaceae", "Sarcina", "Sarcina beta"]

class FakeRefJson:
    def get_uncorr_seqid(self, sid):
        return sid
    def get_uncorr_ranks(self, ranks):
        return list(ranks)

class MisColumnsTests(unittest.TestCase):

    def make_test(self, identical=None, ranktest=False):
        t = sativa.LeaveOneTest.__new__(sativa.LeaveOneTest)
        t.cfg = mock.Mock(ranktest=ranktest, verbose=False)
        t.refjson = FakeRefJson()
        t.identical_other_taxon = identical
        t.rank_mislabels = []
        return t

    def mis_rec(self, name, **extra):
        rec = {'name': PREFIX + name, 'orig_level': 5, 'level_name': "Genus", 'orig_ranks': ORIG,
               'ranks': PROP, 'lws': [1., 1., 1., 1., 1., 0.9, 0.8], 'excl': 0.95}
        rec.update(extra)
        return rec

    def header_and_rows(self, t, recs):
        t.mislabels = recs
        with tempfile.TemporaryDirectory() as d:
            t.mis_fname = os.path.join(d, "x.mis")
            with mock.patch.object(t, "write_rank_mislabels"), mock.patch.object(t, "write_stats"):
                t.write_mislabels(final=True)
            with open(t.mis_fname) as fin:
                lines = fin.read().splitlines()
        header = [l for l in lines if l.startswith(";SeqID")][0][1:].split("\t")
        rows = [l.split("\t") for l in lines if not l.startswith(";")]
        return header, rows

    def test_identical_column(self):
        t = self.make_test(identical=set([PREFIX + "SeqA1"]))
        header, rows = self.header_and_rows(t, [self.mis_rec("SeqA1"), self.mis_rec("SeqA2")])
        col = header.index("IdenticalSeqOtherTaxon")
        self.assertEqual([r[col] for r in rows], ["1", "0"])
        # appended after the columns parsers already know
        self.assertEqual(header[:9], ["SeqID", "MislabeledLevel", "OriginalLabel", "ProposedLabel", "Confidence",
                                      "OriginalTaxonomyPath", "ProposedTaxonomyPath", "PerRankConfidence",
                                      "OriginalLabelExclusion"])
        for r in rows:
            self.assertEqual(len(r), len(header))

    def test_identical_column_old_reference(self):
        t = self.make_test(identical=None)
        header, rows = self.header_and_rows(t, [self.mis_rec("SeqA1")])
        self.assertEqual(rows[0][header.index("IdenticalSeqOtherTaxon")], "NA")

    def test_ranktest_columns_stay_aligned(self):
        # a record of the final test has no HigherRankMisplacedConfidence
        t = self.make_test(identical=set([PREFIX + "SeqA1"]), ranktest=True)
        header, rows = self.header_and_rows(t, [self.mis_rec("SeqA1", rank_conf=0.7), self.mis_rec("SeqA1")])
        self.assertEqual([len(r) for r in rows], [len(header)] * 2)
        col = header.index("HigherRankMisplacedConfidence")
        self.assertEqual([r[col] for r in rows], ["0.700", "NA"])
        self.assertEqual([r[header.index("IdenticalSeqOtherTaxon")] for r in rows], ["1", "1"])

    def check(self, t, stem_ranks):
        t.tax_code = TaxCode("bac")
        t.tax_common_ranks = []
        t.mislabels = []
        lws = [1., 1., 1., 1., 1., 0.51, 0.51]
        rw_total = {Taxonomy.get_rank_uid(ORIG, 5): 0.}
        return t.check_seq_tax_labels(PREFIX + "SeqA1", ORIG, PROP, lws, rw_total, stem_ranks)

    def test_stem_column(self):
        t = self.make_test(identical=set())
        on_stem = self.check(t, set([Taxonomy.get_rank_uid(PROP, 5), Taxonomy.get_rank_uid(PROP, 6)]))
        # the stem of the proposed species only: the genus, where the mislabel is, got all of it
        below = self.check(t, set([Taxonomy.get_rank_uid(PROP, 6)]))
        none = self.check(t, set())
        self.assertEqual([on_stem['stem'], below['stem'], none['stem']], [1, 0, 0])
        header, rows = self.header_and_rows(t, [on_stem, none])
        self.assertEqual(header[-2:], ["IdenticalSeqOtherTaxon", "StemOnlyPlacement"])
        self.assertEqual([r[-1] for r in rows], ["1", "0"])

    def test_refjson_field(self):
        with tempfile.TemporaryDirectory() as d:
            fname = os.path.join(d, "x.refjson")
            jw = RefJsonBuilder()
            jw.set_identical_other_taxon([PREFIX + "SeqA1", PREFIX + "SeqB1"])
            jw.dump(fname)
            self.assertEqual(RefJsonParser(fname).get_identical_other_taxon(),
                             set([PREFIX + "SeqA1", PREFIX + "SeqB1"]))
        # an older reference does not have it
        testfile_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "testfiles")
        old = RefJsonParser(os.path.join(testfile_dir, "test.refjson.v1.6"))
        self.assertIsNone(old.get_identical_other_taxon())

if __name__ == '__main__':
    unittest.main()
