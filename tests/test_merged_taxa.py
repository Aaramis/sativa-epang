#!/usr/bin/env python3
import os
import sys
import shutil
import tempfile
import unittest

lib_path = os.path.abspath('..')
sys.path.append(lib_path)

from epac.ete2 import SeqGroup
from epac.taxonomy_util import Taxonomy
from epac.config import EpacTrainerConfig,EpacConfig
from epa_trainer import InputValidator

FAM = "Bacteria;Firmicutes;Clostridia;Clostridiales;Clostridiaceae"
OTHER_FAM = "Bacteria;Firmicutes;Clostridia;Clostridiales;Peptostreptococcaceae"

# SeqA1 (Clostridium alpha) and SeqB1 (Sarcina beta) are identical: two species of different
# genera in one family, each with a single sequence, so both qualify for a merge.
SEQS = [
    ("SeqA1", "ACGTACGTACGTAAAA", FAM + ";Clostridium;Clostridium alpha"),
    ("SeqB1", "ACGTACGTACGTAAAA", FAM + ";Sarcina;Sarcina beta"),
    ("SeqA2", "ACGTACGTACGTCCCC", FAM + ";Clostridium;Clostridium gamma"),
    ("SeqA3", "ACGTACGTACGTCCCG", FAM + ";Clostridium;Clostridium gamma"),
    ("SeqB2", "ACGTACGTACGTGGGG", FAM + ";Sarcina;Sarcina delta"),
    ("SeqF1", "TTTTACGTACGTAAAA", OTHER_FAM + ";Filifactor;Filifactor alocis"),
    ("SeqF2", "TTTTACGTACGTAAAT", OTHER_FAM + ";Filifactor;Filifactor alocis"),
]

MARKER = "__TAXCLUSTER1__Clostridium alpha"

class MergedTaxaTests(unittest.TestCase):

    def setUp(self):
        self.tmpdir = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmpdir)

    def make_validator(self, seqs, min_seqs=None, merge=True):
        name = "set%d" % len(os.listdir(self.tmpdir))
        tax_fname = os.path.join(self.tmpdir, name + ".tax")
        fa_fname = os.path.join(self.tmpdir, name + ".fa")
        with open(tax_fname, "w") as ftax, open(fa_fname, "w") as ffa:
            for sid, seq, lineage in seqs:
                ftax.write("%s\t%s\n" % (sid, lineage))
                ffa.write(">%s\n%s\n" % (sid, seq))
        cfg = EpacTrainerConfig()
        # None keeps the config default
        if merge is not None:
            cfg.taxa_merge_identical = merge
        if min_seqs:
            cfg.taxa_ident_min_seqs = min_seqs
        tax = Taxonomy(EpacConfig.REF_SEQ_PREFIX, tax_fname)
        aln = SeqGroup(sequences=fa_fname, format="fasta")
        return InputValidator(cfg, tax, aln, False)

    def test_common_ancestor(self):
        inval = self.make_validator(SEQS)
        merged_ranks = inval.check_identical_ranks()
        self.assertEqual(len(merged_ranks), 1)
        # under the family, with the genus left empty for close_taxonomy_gaps()
        expected = FAM.split(";") + [Taxonomy.EMPTY_RANK, MARKER]
        for sid in ["SeqA1", "SeqB1"]:
            self.assertEqual(inval.taxonomy.get_seq_ranks(sid), expected)
        # the other sequences keep their own lineage
        self.assertEqual(inval.taxonomy.seq_lineage_str("SeqA2"), FAM + ";Clostridium;Clostridium gamma")

    def test_gaps_closed(self):
        inval = self.make_validator(SEQS)
        inval.validate()
        expected = FAM + ";parent1_" + MARKER + ";" + MARKER
        self.assertEqual(inval.taxonomy.seq_lineage_str("SeqA1"), expected)
        self.assertEqual(inval.taxonomy.seq_lineage_str("SeqB1"), expected)

    def test_input_order(self):
        inval1 = self.make_validator(SEQS)
        inval1.validate()
        inval2 = self.make_validator(list(reversed(SEQS)))
        inval2.validate()
        for sid in ["SeqA1", "SeqB1"]:
            self.assertEqual(inval1.taxonomy.seq_lineage_str(sid), inval2.taxonomy.seq_lineage_str(sid))
        self.assertEqual(inval1.merged_taxa_rows(), inval2.merged_taxa_rows())

    def test_no_common_rank(self):
        # identical sequences in two domains: the merged taxon must still have a top rank,
        # or the reference tree would drop its sequences
        seqs = [("SeqX", "ACGTAAAA", "Bacteria;Firmicutes;Xus;Xus one"),
                ("SeqY", "ACGTAAAA", "Archaea;Euryarchaeota;Yus;Yus two"),
                ("SeqZ", "ACGTCCCC", "Archaea;Euryarchaeota;Yus;Yus three")]
        inval = self.make_validator(seqs)
        inval.validate()
        marker = "__TAXCLUSTER1__Yus two"
        expected = ["parent3_" + marker, "parent2_" + marker, "parent1_" + marker, marker]
        self.assertEqual(inval.taxonomy.get_seq_ranks("SeqY"), expected)

    def test_table(self):
        inval = self.make_validator(SEQS)
        inval.validate()
        merged_path = FAM + ";parent1_" + MARKER + ";" + MARKER
        expected = [(MARKER, merged_path, FAM + ";Clostridium;Clostridium alpha", 1),
                    (MARKER, merged_path, FAM + ";Sarcina;Sarcina beta", 1)]
        self.assertEqual(inval.merged_taxa_rows(), expected)

        fname = os.path.join(self.tmpdir, "merged_taxa.tsv")
        inval.write_merged_taxa(fname)
        with open(fname) as fin:
            lines = fin.read().splitlines()
        self.assertEqual(lines[0], "Marker\tMergedTaxonomyPath\tMemberTaxonomyPath\tMemberSequences")
        self.assertEqual(lines[1:], ["%s\t%s\t%s\t%d" % row for row in expected])

    def test_table_counts_all_sequences(self):
        # Clostridium gamma has two sequences, both identical to Sarcina delta's one
        seqs = [s for s in SEQS if s[0] not in ("SeqA3", "SeqB2")]
        seqs += [("SeqA3", "ACGTACGTACGTCCCC", FAM + ";Clostridium;Clostridium gamma"),
                 ("SeqB2", "ACGTACGTACGTCCCC", FAM + ";Sarcina;Sarcina delta")]
        inval = self.make_validator(seqs)
        inval.validate()
        rows = inval.merged_taxa_rows()
        self.assertEqual(len(set([r[0] for r in rows])), 2)
        sizes = dict((r[2].split(";")[-1], r[3]) for r in rows)
        self.assertEqual(sizes, {"Clostridium alpha": 1, "Sarcina beta": 1,
                                 "Clostridium gamma": 2, "Sarcina delta": 1})

    def test_table_original_names(self):
        # rank names are normalised before the merge; the table gives them as declared
        seqs = [("SeqA1", "ACGTAAAA", FAM + ";Clostridium;Clostridium (alpha)"),
                ("SeqB1", "ACGTAAAA", FAM + ";Sarcina;Sarcina beta"),
                ("SeqB2", "ACGTCCCC", FAM + ";Sarcina;Sarcina delta")]
        inval = self.make_validator(seqs)
        inval.validate()
        members = [r[2] for r in inval.merged_taxa_rows()]
        self.assertEqual(members, [FAM + ";Clostridium;Clostridium (alpha)", FAM + ";Sarcina;Sarcina beta"])

    def test_empty_table(self):
        inval = self.make_validator([s for s in SEQS if s[0] != "SeqB1"])
        inval.validate()
        self.assertEqual(inval.merged_taxa_rows(), [])
        fname = os.path.join(self.tmpdir, "merged_taxa.tsv")
        inval.write_merged_taxa(fname)
        with open(fname) as fin:
            self.assertEqual(len(fin.read().splitlines()), 1)

    def test_min_seqs(self):
        # with two sequences required, the two single-sequence species stay as declared
        inval = self.make_validator(SEQS, min_seqs=2)
        inval.validate()
        self.assertEqual(len(inval.merged_ranks), 0)
        self.assertEqual(inval.taxonomy.seq_lineage_str("SeqA1"), FAM + ";Clostridium;Clostridium alpha")
        self.assertEqual(inval.taxonomy.seq_lineage_str("SeqB1"), FAM + ";Sarcina;Sarcina beta")

    def test_identical_other_taxon(self):
        # SeqA1 and SeqB1 are identical and declared under two species; the others are unique
        inval = self.make_validator(SEQS, merge=False)
        inval.validate()
        prefix = EpacConfig.REF_SEQ_PREFIX
        self.assertEqual(inval.identical_other_taxon, set([prefix + "SeqA1", prefix + "SeqB1"]))

    def test_identical_same_taxon(self):
        # identical sequences under one lineage are not reported
        seqs = SEQS + [("SeqF3", "TTTTACGTACGTAAAA", OTHER_FAM + ";Filifactor;Filifactor alocis")]
        inval = self.make_validator(seqs, merge=False)
        inval.validate()
        self.assertNotIn(EpacConfig.REF_SEQ_PREFIX + "SeqF1", inval.identical_other_taxon)
        self.assertNotIn(EpacConfig.REF_SEQ_PREFIX + "SeqF3", inval.identical_other_taxon)

    def test_identical_other_taxon_with_merge(self):
        # compared as declared, so the merge, which gives both one lineage, does not hide them
        inval = self.make_validator(SEQS, merge=True)
        inval.validate()
        prefix = EpacConfig.REF_SEQ_PREFIX
        self.assertEqual(inval.identical_other_taxon, set([prefix + "SeqA1", prefix + "SeqB1"]))

    def test_identical_other_taxon_renamed(self):
        # reported under the ID the reference uses, after illegal symbols are replaced
        seqs = [("Seq(A1)", "ACGTAAAA", FAM + ";Clostridium;Clostridium alpha"),
                ("SeqB1", "ACGTAAAA", FAM + ";Sarcina;Sarcina beta")]
        inval = self.make_validator(seqs, merge=False)
        inval.validate()
        ref_sid = EpacConfig.REF_SEQ_PREFIX + "Seq(A1)"
        self.assertIn(inval.corr_seqid.get(ref_sid, ref_sid), inval.identical_other_taxon)
        self.assertEqual(len(inval.identical_other_taxon), 2)

    def test_no_merge_by_default(self):
        inval = self.make_validator(SEQS, merge=None)
        inval.validate()
        self.assertEqual(inval.merged_ranks, {})
        self.assertEqual(inval.taxonomy.seq_lineage_str("SeqA1"), FAM + ";Clostridium;Clostridium alpha")
        self.assertEqual(inval.taxonomy.seq_lineage_str("SeqB1"), FAM + ";Sarcina;Sarcina beta")
        # the table is still written, with its header only
        fname = os.path.join(self.tmpdir, "merged_taxa.tsv")
        inval.write_merged_taxa(fname)
        with open(fname) as fin:
            self.assertEqual(fin.read().splitlines(), ["Marker\tMergedTaxonomyPath\tMemberTaxonomyPath\tMemberSequences"])

if __name__ == '__main__':
    unittest.main()
