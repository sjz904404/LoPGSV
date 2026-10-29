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

"""The intermediate file format used to combine several samples.

A *snf* file holds the candidate variants of one sample, grouped into
blocks of consecutive genomic positions.  Each block is compressed and
stored separately; an index at the beginning of the file records where
every block starts, so that a reader can fetch a region without loading
the whole file.
"""

import gzip
import json
import math
import pickle

import sv


class SNFile:
    """Reads and writes a block-structured intermediate variant file."""

    def __init__(self, config, handle, filename=None):
        self.config = config
        self.handle = handle
        self.filename = filename
        self.blocks = {}
        self.index = {}
        self.total_length = 0

    def is_open(self):
        """Whether the file is currently open."""
        return self.handle is not False

    def open(self):
        """Open the file for reading."""
        if self.handle is not False:
            self.close()
        self.handle = open(self.filename, "rb")

    def store(self, svcand):
        """File a candidate under the block that contains its position."""
        block = int(svcand.pos / self.config.snf_block_size) * self.config.snf_block_size

        if block not in self.blocks:
            self.blocks[block] = {svtype: [] for svtype in sv.TYPES}
            self.blocks[block]["_COVERAGE"] = {}

        if not self.config.output_rnames:
            svcand.rnames = None

        self.blocks[block][svcand.svtype].append(svcand)

    def annotate_block_coverages(self, lead_provider, resolution=500):
        """Record the average coverage of every block.

        The coverage is averaged over the bins of the block so that the
        combined caller can tell whether a sample was actually observed
        at a given position.
        """
        start_bin = lead_provider.covrtab_min_bin
        end_bin = int(lead_provider.end / self.config.coverage_binsize) * self.config.coverage_binsize

        forward = 0
        reverse = 0
        coverage_sum = 0
        bins_seen = 0

        combine_bin_size = self.config.coverage_binsize_combine
        block_size = self.config.snf_block_size

        for bucket in range(start_bin, end_bin + self.config.coverage_binsize, self.config.coverage_binsize):
            if bucket in lead_provider.covrtab_fwd:
                forward += lead_provider.covrtab_fwd[bucket]
            if bucket in lead_provider.covrtab_rev:
                reverse += lead_provider.covrtab_rev[bucket]

            coverage_sum += forward + reverse
            bins_seen += 1

            if bucket % combine_bin_size == 0:
                block = int(bucket / block_size) * block_size

                average = math.ceil(coverage_sum / float(bins_seen))
                if average > 0:
                    if block not in self.blocks:
                        self.blocks[block] = {svtype: [] for svtype in sv.TYPES}
                        self.blocks[block]["_COVERAGE"] = {}

                    self.blocks[block]["_COVERAGE"][bucket] = average

                coverage_sum = 0
                bins_seen = 0

    def serialize_block(self, block_id):
        """Serialise one block."""
        return pickle.dumps(self.blocks[block_id])

    def unserialize_block(self, data):
        """Deserialise one block."""
        return pickle.loads(data)

    def write_and_index(self):
        """Write every block and build the index."""
        if not self.is_open():
            self.open()

        offset = 0
        for block_id in sorted(self.blocks):
            payload = gzip.compress(self.serialize_block(block_id))
            self.handle.write(payload)

            self.index[block_id] = (offset, len(payload))
            offset += len(payload)
            self.total_length += len(payload)

        if self.config.combine_close_handles:
            self.close()

    def read_header(self):
        """Read the index that precedes the block data."""
        if not self.is_open():
            self.open()

        try:
            header_text = self.handle.readline()
            self.header_length = len(header_text)
            self.header = json.loads(header_text.strip())
        except Exception as exc:
            print(f"Error when reading SNF header from '{self.filename}': {exc}. "
                  "The file may not be a valid .snf file or could have been corrupted.")
            raise exc

        self.index = self.header["index"]

        if self.config.combine_close_handles:
            self.close()

    def read_blocks(self, contig, block_index):
        """Read the blocks of one contig that carry the given block index.

        Returns None when the contig or the block is not present.
        """
        if not self.is_open():
            self.open()

        block_index = str(block_index)

        if contig not in self.index:
            if self.config.combine_close_handles:
                self.close()
            return None

        if block_index not in self.index[contig]:
            if self.config.combine_close_handles:
                self.close()
            return None

        blocks = []
        for start, length in self.index[contig][block_index]:
            try:
                self.handle.seek(self.header_length + start)
                payload = gzip.decompress(self.handle.read(length))
                blocks.append(self.unserialize_block(payload))
            except Exception as exc:
                print(f"Error when reading block '{contig}.{block_index}' from "
                      f"'{self.filename}': {exc}. The file may not be a valid .snf file "
                      "or could have been corrupted.")
                if self.config.combine_close_handles:
                    self.close()
                raise exc

        if self.config.combine_close_handles:
            self.close()

        return blocks

    def get_index(self):
        """The index of the file."""
        return self.index

    def get_total_length(self):
        """The number of bytes of block data in the file."""
        return self.total_length

    def close(self):
        """Close the file."""
        if self.handle is not False:
            self.handle.close()
            self.handle = False
