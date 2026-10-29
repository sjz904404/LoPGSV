#!/usr/bin/env python3
#
# LoPanSV
# Low-depth Pangenome-based Structural Variant caller
#
# This module was independently re-implemented for LoPanSV. The upstream
# Sniffles2 lineage is acknowledged in the LICENSE file shipped alongside
# this distribution; the behaviour reproduced here is documented in
# SPEC_leadprov_rewrite.md.
#
# Modified distribution: LoPanSV project (low-depth pangenome SV calling)
#

"""Small numerical and diagnostic helpers shared across the caller.

The routines here exist to give the rest of the code base a single, well
defined place for "what is the representative value of this sample of
observations" questions.  The calling code is very sensitive to the exact
tie-breaking rules, so each helper spells out its behaviour explicitly.
"""

import math
import statistics
import sys
import time
from collections import Counter


class LoPGExit(Exception):
    """Raised to unwind out of the worker processes on a fatal condition."""


# ---------------------------------------------------------------------------
# Location statistics
# ---------------------------------------------------------------------------

def stdev(observations):
    """Sample standard deviation; a single observation has no spread."""
    values = list(observations)
    if len(values) < 2:
        return 0
    return statistics.stdev(values)


def median(observations):
    """Middle value of the observations, truncated to an integer."""
    return int(statistics.median(list(observations)))


def _middle_element(ordered):
    """Upper middle element of an already sorted sequence."""
    return ordered[int(len(ordered) / 2)]


def _mode_values(observations):
    """Values whose frequency is within two of the highest frequency."""
    tally = Counter(observations)
    if not tally:
        return []
    highest = max(tally.values())
    return [value for value, count in tally.items() if highest - count < 3]


def median_modes(observations):
    """Middle value among the modal values.

    Used as the canonical "centre" of a set of observations: when several
    values occur with (almost) equal frequency the middle one is picked
    rather than an arbitrary one.
    """
    values = list(observations)
    if not values:
        return None
    return _middle_element(sorted(_mode_values(values)))

def median_or_mode(observations):
    """Median unless the observations are tightly clustered, then a mode."""
    values = list(observations)
    ranked = most_common(values)
    if not ranked:
        return None
    if len(ranked) > 1 and (ranked[0][0] - ranked[1][0]) < 2:
        return _middle_element(sorted(values))
    return median_modes(values)


def mean(observations):
    """Arithmetic mean."""
    values = list(observations)
    return sum(values) / len(values)


def mean_or_none(observations):
    """Arithmetic mean, or None when there is nothing to average."""
    values = list(observations)
    if not values:
        return None
    return sum(values) / len(values)


def mean_or_none_round(observations):
    """Rounded arithmetic mean, or None when there is nothing to average."""
    average = mean_or_none(observations)
    if average is None:
        return None
    return round(average)


def trim(observations, pct=25):
    """Drop the given percentage of observations from both tails.

    Used to make the spread statistics robust against a few outlier reads.
    """
    ordered = sorted(list(observations))
    cut = int(len(ordered) / 100.0 * pct)
    if cut <= 0:
        return ordered
    return ordered[cut:-cut]


# The canonical "centre" of a set of observations.
center = median_modes


# ---------------------------------------------------------------------------
# Frequency helpers
# ---------------------------------------------------------------------------

def most_common(observations):
    """All values paired with their frequency, most frequent first.

    Within one frequency the values are ordered descending, so the caller
    can rely on a stable, reproducible ordering.
    """
    tally = Counter(observations)
    paired = [(count, value) for value, count in tally.items()]
    return sorted(paired, reverse=True)


def most_common_top(observations):
    """The smallest of the most frequent values."""
    ranked = most_common(observations)
    if not ranked:
        return None
    highest = ranked[0][0]
    tied = [value for count, value in ranked if count == highest]
    return sorted(tied)[0]


# ---------------------------------------------------------------------------
# Diagnostics
# ---------------------------------------------------------------------------

def error(msg):
    """Report a non-fatal problem on stderr."""
    sys.stderr.write("LoPanSV Error: " + msg + "\n")
    sys.stderr.flush()


def fatal_error(msg):
    """Report a fatal problem and terminate the process."""
    error(msg + " (Fatal error, exiting.)")
    exit(1)


def fatal_error_main(msg):
    """Report a fatal problem and unwind the worker processes cleanly."""
    error(msg + " (Fatal error, exiting.)")
    raise LoPGExit


# ---------------------------------------------------------------------------
# Tandem repeat annotations
# ---------------------------------------------------------------------------

def load_tandem_repeats(filename, padding):
    """Read a BED file of tandem repeat regions.

    Returns a mapping from contig to a list of ``(start, end)`` intervals,
    each padded by ``padding`` bases.  The intervals are returned in
    ascending order; if the input file was not sorted it is sorted here.
    """
    per_contig = {}
    out_of_order = False

    with open(filename, "r") as handle:
        for line in handle:
            fields = line.split("\t")
            if len(fields) < 3:
                continue

            contig = fields[0]
            start = int(fields[1])
            end = int(fields[2])

            intervals = per_contig.setdefault(contig, [])
            if intervals:
                previous_start, previous_end = intervals[-1]
                if start < previous_start:
                    out_of_order = True

            intervals.append((max(0, start - padding), end + padding))

    if out_of_order:
        print("Info: The tandem repeat annotations file was not sorted. "
              "Sorting it in-memory after loading... (please sort the .bed file "
              "once before to save time when running multiple samples)")
        started = time.time()
        for contig in per_contig:
            per_contig[contig].sort()
        print(f"Info: Optional sorting of input tandem repeat annotations took "
              f"{time.time() - started:.2f}s.")

    return per_contig
