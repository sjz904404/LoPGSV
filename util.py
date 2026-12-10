"""Numerical and diagnostic helpers shared across the caller.

The routines here give the rest of the code base a single place for "what is
the representative value of this sample of observations" questions.
"""

import math
import statistics
import sys
import time
from collections import Counter


class LoPGExit(Exception):
    pass


def stdev(observations):
    values = list(observations)
    if len(values) < 2:
        return 0
    return statistics.stdev(values)


def median(observations):
    return int(statistics.median(list(observations)))


def _middle_element(ordered):
    return ordered[int(len(ordered) / 2)]


def _mode_values(observations):
    tally = Counter(observations)
    if not tally:
        return []
    highest = max(tally.values())
    return [value for value, count in tally.items() if highest - count < 3]


def median_modes(observations):
    values = list(observations)
    if not values:
        return None
    return _middle_element(sorted(_mode_values(values)))

def median_or_mode(observations):
    values = list(observations)
    ranked = most_common(values)
    if not ranked:
        return None
    if len(ranked) > 1 and (ranked[0][0] - ranked[1][0]) < 2:
        return _middle_element(sorted(values))
    return median_modes(values)


def mean(observations):
    values = list(observations)
    return sum(values) / len(values)


def mean_or_none(observations):
    values = list(observations)
    if not values:
        return None
    return sum(values) / len(values)


def mean_or_none_round(observations):
    average = mean_or_none(observations)
    if average is None:
        return None
    return round(average)


def trim(observations, pct=25):
    ordered = sorted(list(observations))
    cut = int(len(ordered) / 100.0 * pct)
    if cut <= 0:
        return ordered
    return ordered[cut:-cut]


center = median_modes


def most_common(observations):
    tally = Counter(observations)
    paired = [(count, value) for value, count in tally.items()]
    return sorted(paired, reverse=True)


def most_common_top(observations):
    ranked = most_common(observations)
    if not ranked:
        return None
    highest = ranked[0][0]
    tied = [value for count, value in ranked if count == highest]
    return sorted(tied)[0]


def error(msg):
    sys.stderr.write("LoPanSV Error: " + msg + "\n")
    sys.stderr.flush()


def fatal_error(msg):
    error(msg + " (Fatal error, exiting.)")
    exit(1)


def fatal_error_main(msg):
    error(msg + " (Fatal error, exiting.)")
    raise LoPGExit


def load_tandem_repeats(filename, padding):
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
