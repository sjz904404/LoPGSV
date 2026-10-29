#!/usr/bin/env python3
#
# LoPanSV
# Low-depth Pangenome-based Structural Variant caller
#
# This module was independently re-implemented for LoPanSV. The upstream
# Sniffles2 lineage is acknowledged in the LICENSE file shipped alongside
# this distribution.
#
# Modified distribution: LoPanSV project (low-depth pangenome SV calling)
#

"""LoPanSV — a structural variant caller for low-depth long-read data.

The package is organised as a pipeline:

``leadprov``
    Turns raw alignments into read-level observations ("leads").
``cluster``
    Groups the observations into candidate variants.
``sv``
    Fixes the position, the length and the genotype of a candidate.
``postprocessing``
    Applies the quality filters and derives the insertion consensus.
``vcf``
    Reads and writes the result.
``parallel``
    Distributes the work over several processes.
"""
