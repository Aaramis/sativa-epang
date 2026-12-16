SATIVA with EPA-ng
==================

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22660415.svg)](https://doi.org/10.5281/zenodo.22660415)
[![install with bioconda](https://img.shields.io/badge/install%20with-bioconda-brightgreen.svg)](https://anaconda.org/bioconda/sativa-epang)
[![conda version](https://img.shields.io/conda/vn/bioconda/sativa-epang.svg)](https://anaconda.org/bioconda/sativa-epang)
[![conda downloads](https://img.shields.io/conda/dn/bioconda/sativa-epang.svg)](https://anaconda.org/bioconda/sativa-epang)
[![platforms](https://img.shields.io/conda/pn/bioconda/sativa-epang.svg)](https://anaconda.org/bioconda/sativa-epang)
[![License](https://img.shields.io/badge/license-GPL3-blue.svg)](http://www.gnu.org/licenses/gpl-3.0.en.html)

This is the `epa-ng` branch of a fork of [amkozlov/sativa](https://github.com/amkozlov/sativa).
It replaces the RAxML placement engine with EPA-ng in both the leave-one-out and the final
confirmation pass, and lets the leave-one-out be driven one step at a time so a workflow
manager can distribute it. SATIVA's classification and decision logic is unchanged.
**[CHANGES-epa-ng.md](CHANGES-epa-ng.md) documents what differs, how to run the steps, and
what was measured.** Unlike upstream, taxa that share identical sequences are not merged
unless `-merge-identical` is given, and `NAME.mis` has three more columns at the end:
`OriginalLabelExclusion`, `IdenticalSeqOtherTaxon` and `StemOnlyPlacement` (see
[More columns](CHANGES-epa-ng.md#more-columns)). The README below is upstream's.

```bash
conda install -c bioconda -c conda-forge sativa-epang
sativa-epang -s aln.fasta -t taxonomy.tsv -x BOT -n run -o out
```

Citation
--------

If you use this fork, please cite the preprint, the original SATIVA paper, whose algorithm it
implements, and this record:

- Gardette A, Lundin D, Zucker J-D, Stamatakis A, Belda E. *SATIVA-epang: Rapid & Accurate
  Phylogeny-aware Taxonomic Annotation of Molecular Sequences via EPA-ng.* bioRxiv 2026.
  [doi:10.64898/2026.12.08.772175](https://doi.org/10.64898/2026.12.08.772175)
- Gardette A. *sativa-epang: SATIVA with EPA-ng as the placement engine.* Zenodo.
  [doi:10.5281/zenodo.22660415](https://doi.org/10.5281/zenodo.22660415)
- Kozlov AM, Zhang J, Yilmaz P, Glöckner FO, Stamatakis A. *Phylogeny-aware identification
  and correction of taxonomically mislabeled sequences.* Nucleic Acids Research 2016;44:5022-33.
  [doi:10.1093/nar/gkw396](https://doi.org/10.1093/nar/gkw396)
- Barbera P, Kozlov AM, Czech L, Morel B, Darriba D, Flouri T, Stamatakis A. *EPA-ng: massively
  parallel evolutionary placement of genetic sequences.* Systematic Biology 2019;68:365-9.
  [doi:10.1093/sysbio/syy054](https://doi.org/10.1093/sysbio/syy054)

---

Upstream README
===============

[![Build Status](https://travis-ci.org/amkozlov/sativa.svg?branch=master)](https://travis-ci.org/amkozlov/sativa)

SATIVA (**S**emi-**A**utomatic **T**axonomy **I**mprovement and **V**alidation **A**lgorithm) is a pipeline
that uses Evolutionary Placement Algorithm (EPA, [1]) to identify taxonomically mislabeled sequences
and suggest corrections. Internally, SATIVA relies on RAxML [2] for likelihood computations as well as on 
the ETE library[3] for tree topology manupulations in Python.

Installation
------------

Currently, only Linux and OSX (Mac) systems are supported. 

1. Make sure Python 3 is installed (Python 2 is not supported!)

2. Make sure you have a recent C compiler (we recommend GCC 4.6+ / clang 3.3+ for AVX support).
   If you have an up-to-date OS distribution (Ubuntu 12.04+, OSX 10.8+ etc.), there is nothing to worry about.
   In a cluster environment, you might need to select an appropriate compiler version, e.g.:

   `module load gcc`

   (please refer to your cluster documentation for details)

3. Run the installation script

  `./install.sh`

  If you are getting compilation errors, try to disable AVX:

  `./install.sh --no-avx`

Basic usage
-----------

SATIVA requires two files as an input: alignment (FASTA or PHYLIP) and a text file with taxonomic
annotations (matched by sequence name). Furtermore, you must choose the nomenclature code via the
-x option (e.g., BAC(teriological) for Bacteria and Archaea).

Sample command line to run SATIVA with 2 threads:

```sh
   cd example
   ../sativa.py -s test.phy -t test.tax -x BAC -T 2
```

Output is a text file which contains a list of identified mislabels, along with the corresponding 
confidence scores and proposed taxonomic corrections.

**Parallelization note**: If you omit the `-T` parameter, SATIVA will start one thread per each logical CPU
in your system. Although this is usually what you want, it might lead to a *major* slowdown
if some of the CPUs are already reserved by other running programs (e.g., if you run SATIVA on 
a shared server). If you encounter this problem, please try reducing the number of threads with `-T`!

**Handling non-preferred synonyms**: You can use `-Y` parameter to specify a file with the list of
equivalent name groups (synonyms), e.g.:

```sh
   cd example
   ../sativa.py -s test.phy -t test.tax -x BAC -T 2 -n syntest -Y synonym.txt
```

First name of each group will be considered the preferred synonym (primary name), and 
will be used in place of all other (synonymous) names in the group. 
An example synonym definition can be found in `synonym.txt` file.

For additional options, please refer to the online help:

  `./sativa.py -h`

GUI
---

SATIVA is integrated with the most recent (unstable) version of ARB software.

Development builds: ftp://ftp.arb-silva.de/ARB/builds/

Source: http://svn.mikro.biologie.tu-muenchen.de/readonly/trunk/


Support
-------

For the time being, please direct your questions to the RAxML google group:

https://groups.google.com/forum/?hl=en#!forum/raxml


Citation
--------

Alexey M. Kozlov, Jiajie Zhang, Pelin Yilmaz, Frank Oliver Glöckner and Alexandros Stamatakis (2016)
**Phylogeny-aware Identification and Correction of Taxonomically Mislabeled Sequences.**
*Nucleic Acids Research* [open access](https://nar.oxfordjournals.org/content/early/2016/05/09/nar.gkw396.full)


References
----------

[1] Berger, S. A., Krompass, D., and Stamatakis, A. (2011) 
**Performance, Accuracy, and Web Server for Evolutionary Placement of Short Sequence Reads under Maximum Likelihood.**
*Systematic Biology*, 60(3), 291–302.
doi:[10.1093/sysbio/syr010](http://sysbio.oxfordjournals.org/content/60/3/291)

[2] Stamatakis A. (2014)
**RAxML version 8: a tool for phylogenetic analysis and post-analysis of large phylogenies.**
*Bioinformatics*, 30(9): 1312-1313.
doi:[10.1093/bioinformatics/btu033](http://dx.doi.org/10.1093/bioinformatics/btu033)

[3] Huerta-Cepas, J., Dopazo, J., and Gabaldon, T. (2010) 
**ETE: a python Environment for Tree Exploration.**
*BMC bioinformatics*, 11(1), 24.
doi:[10.1186/1471-2105-11-24](http://www.biomedcentral.com/1471-2105/11/24)
