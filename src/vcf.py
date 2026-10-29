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

"""Reading and writing variant records in VCF format.

The writer emits a VCF 4.2 file that describes the called variants,
including the header lines that declare every INFO and FILTER field that
may occur.  The reader parses such a file back into the internal call
representation; it is used when a set of known variants has to be
re-genotyped.
"""

import os

import pysam

import sv
import util


# The order in which the core INFO fields appear in the output.
CORE_INFO_ORDER = ["SVTYPE", "SVLEN", "END", "SUPPORT", "RNAMES", "COVERAGE", "STRAND"]


def format_info(key, value):
    """Render one INFO field."""
    if isinstance(value, float):
        return f"{key}={value:.3f}"
    if isinstance(value, list):
        return f"{key}={','.join(value)}"
    return f"{key}={value}"


def format_genotype(gt):
    """Render one genotype column.

    The last element of the tuple is only present in combined output,
    where several sample call identifiers have to be listed.
    """
    if len(gt) == 6:
        a, b, qual, dr, dv, ps = gt
        identifier = ""
    else:
        a, b, qual, dr, dv, ps, identifier = gt

    separator = "/"
    if ps is not None and (a, b) == (0, 1):
        separator = "|"
        if ps == 1:
            a, b = b, a

    rendered = f"{a}{separator}{b}:{qual}:{dr}:{dv}"
    if len(gt) != 6:
        rendered += f":{identifier}"
    return rendered


class VCF:
    """Reads and writes variant records in VCF format."""

    def __init__(self, config, handle):
        self.config = config
        self.handle = handle
        self.call_count = 0

        self.info_order = list(CORE_INFO_ORDER)
        if config.qc_nm_measure:
            self.info_order.append("NM")

        self.default_genotype = config.genotype_none

        if config.mode == "combine":
            self.genotype_format = config.genotype_format + ":ID"
            self.default_genotype = self.default_genotype + tuple(["NULL"])
        else:
            self.genotype_format = config.genotype_format

        self.reference_handle = None

    # ------------------------------------------------------------------
    # Output
    # ------------------------------------------------------------------

    def open_reference(self):
        """Open the reference genome, indexing it first if necessary."""
        if self.config.reference is None:
            return

        if not os.path.exists(self.config.reference + ".fai") \
                and not os.path.exists(self.config.reference + ".gzi"):
            print(f"Info: Fasta index for {self.config.reference} not found. "
                  "Generating with pysam.faidx (this may take a while)")
            pysam.faidx(self.config.reference)

        self.reference_handle = pysam.FastaFile(self.config.reference)

    def write_header(self, contigs_lengths):
        """Write the VCF header."""
        self.write_header_line("fileformat=VCFv4.2")
        self.write_header_line(f"source={self.config.version}_{self.config.build}")
        self.write_header_line('command="' + self.config.command + '"')
        self.write_header_line('fileDate="' + self.config.start_date + '"')

        for contig, contig_len in contigs_lengths:
            self.write_header_line(f"contig=<ID={contig},length={contig_len}>")

        self.write_header_line('ALT=<ID=INS,Description="Insertion">')
        self.write_header_line('ALT=<ID=DEL,Description="Deletion">')
        self.write_header_line('ALT=<ID=DUP,Description="Duplication">')
        self.write_header_line('ALT=<ID=INV,Description="Inversion">')
        self.write_header_line('ALT=<ID=BND,Description="Breakend; Translocation">')

        self.write_header_line('FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
        self.write_header_line('FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">')
        self.write_header_line('FORMAT=<ID=DR,Number=1,Type=Integer,Description="Number of reference reads">')
        self.write_header_line('FORMAT=<ID=DV,Number=1,Type=Integer,Description="Number of variant reads">')
        self.write_header_line('FORMAT=<ID=ID,Number=1,Type=String,Description="Individual sample SV ID for multi-sample output">')

        self.write_header_line('FILTER=<ID=PASS,Description="All filters passed">')
        self.write_header_line('FILTER=<ID=GT,Description="Genotype filter">')
        self.write_header_line('FILTER=<ID=SUPPORT_MIN,Description="Minimum read support filter">')
        self.write_header_line('FILTER=<ID=STDEV_POS,Description="SV Breakpoint standard deviation filter">')
        self.write_header_line('FILTER=<ID=STDEV_LEN,Description="SV length standard deviation filter">')
        self.write_header_line('FILTER=<ID=COV_MIN,Description="Minimum coverage filter">')
        self.write_header_line('FILTER=<ID=COV_CHANGE,Description="Coverage change filter">')
        self.write_header_line('FILTER=<ID=COV_CHANGE_FRAC,Description="Coverage fractional change filter">')
        self.write_header_line('FILTER=<ID=MOSAIC_AF,Description="Mosaic maximum allele frequency filter">')
        self.write_header_line('FILTER=<ID=ALN_NM,Description="Length adjusted mismatch filter">')
        self.write_header_line('FILTER=<ID=STRAND,Description="Strand support filter">')
        self.write_header_line('FILTER=<ID=SVLEN_MIN,Description="SV length filter">')

        self.write_header_line('INFO=<ID=PRECISE,Number=0,Type=Flag,Description="Structural variation with precise breakpoints">')
        self.write_header_line('INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description="Structural variation with imprecise breakpoints">')
        self.write_header_line('INFO=<ID=MOSAIC,Number=0,Type=Flag,Description="Structural variation classified as putative mosaic">')
        self.write_header_line('INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length of structural variation">')
        self.write_header_line('INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variation">')
        self.write_header_line('INFO=<ID=CHR2,Number=1,Type=String,Description="Mate chromsome for BND SVs">')
        self.write_header_line('INFO=<ID=SUPPORT,Number=1,Type=Integer,Description="Number of reads supporting the structural variation">')
        self.write_header_line('INFO=<ID=SUPPORT_INLINE,Number=1,Type=Integer,Description="Number of reads supporting an INS/DEL SV (non-split events only)">')
        self.write_header_line('INFO=<ID=SUPPORT_LONG,Number=1,Type=Integer,Description="Number of soft-clipped reads putatively supporting the long insertion SV">')
        self.write_header_line('INFO=<ID=END,Number=1,Type=Integer,Description="End position of structural variation">')
        self.write_header_line('INFO=<ID=STDEV_POS,Number=1,Type=Float,Description="Standard deviation of structural variation start position">')
        self.write_header_line('INFO=<ID=STDEV_LEN,Number=1,Type=Float,Description="Standard deviation of structural variation length">')
        self.write_header_line('INFO=<ID=COVERAGE,Number=.,Type=Float,Description="Coverages near upstream, start, center, end, downstream of structural variation">')
        self.write_header_line('INFO=<ID=STRAND,Number=1,Type=String,Description="Strands of supporting reads for structural variant">')
        self.write_header_line('INFO=<ID=AC,Number=.,Type=Integer,Description="Allele count, summed up over all samples">')
        self.write_header_line('INFO=<ID=SUPP_VEC,Number=1,Type=String,Description="List of read support for all samples">')
        self.write_header_line('INFO=<ID=CONSENSUS_SUPPORT,Number=1,Type=Integer,Description="Number of reads that support the generated insertion (INS) consensus sequence">')
        self.write_header_line('INFO=<ID=RNAMES,Number=.,Type=String,Description="Names of supporting reads (if enabled with --output-rnames)">')
        self.write_header_line('INFO=<ID=AF,Number=1,Type=Float,Description="Allele Frequency">')
        self.write_header_line('INFO=<ID=NM,Number=.,Type=Float,Description="Mean number of query alignment length adjusted mismatches of supporting reads">')
        self.write_header_line('INFO=<ID=PHASE,Number=.,Type=String,Description="Phasing information derived from supporting reads, represented as list of: HAPLOTYPE,PHASESET,HAPLOTYPE_SUPPORT,PHASESET_SUPPORT,HAPLOTYPE_FILTER,PHASESET_FILTER">')

        sample_names = "\t".join(sample_id for internal_id, sample_id in self.config.sample_ids_vcf)
        self.write_raw(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_names}")

    def write_raw(self, text, endl="\n"):
        """Write raw text to the output handle."""
        if self.config.vcf_output_bgz:
            self.handle.write(text.encode())
            self.handle.write(endl.encode())
        else:
            self.handle.write(text)
            self.handle.write(endl)

    def write_header_line(self, text):
        """Write one header line."""
        self.write_raw("##" + text)

    def write_call(self, call):
        """Write one variant record."""
        # Internal coordinates are zero based, VCF coordinates are one based.
        end = call.end + 1
        pos = call.pos + 1

        allele_count = 0
        support_vector = []
        genotype_columns = []

        for internal_id, sample_id in self.config.sample_ids_vcf:
            if internal_id in call.genotypes and call.genotypes[internal_id] is not None:
                genotype = call.genotypes[internal_id]
                genotype_columns.append(format_genotype(genotype))
                if genotype[0] != "." and genotype[4] > 0:
                    allele_count += sum(genotype[:2])
                    support_vector.append("1")
                else:
                    support_vector.append("0")
            else:
                genotype_columns.append(format_genotype(self.default_genotype))
                support_vector.append("0")

        if len(self.config.sample_ids_vcf) > 1:
            call.set_info("AC", allele_count)
            call.set_info("SUPP_VEC", "".join(support_vector))
            if allele_count == 0:
                call.filter = "GT"

        fields = {
            "SVTYPE": call.svtype,
            "SVLEN": call.svlen,
            "END": end,
            "SUPPORT": call.support,
            "RNAMES": call.rnames if self.config.output_rnames else None,
            "COVERAGE": (f"{call.coverage_upstream},{call.coverage_start},"
                         f"{call.coverage_center},{call.coverage_end},"
                         f"{call.coverage_downstream}"),
            "STRAND": ("+" if call.fwd > 0 else "") + ("-" if call.rev > 0 else ""),
            "NM": call.nm,
        }

        if call.svtype == "BND":
            fields["SVLEN"] = None
            fields["END"] = None

        ordered = ["PRECISE" if call.precise else "IMPRECISE"]

        af = call.get_info("AF")
        af = af if af is not None else 0
        mosaic_like = af <= self.config.mosaic_af_max
        if mosaic_like and self.config.mosaic:
            ordered.append("MOSAIC")

        ordered.extend(format_info(key, fields[key]) for key in self.info_order if fields[key] is not None)
        info_text = ";".join(ordered)

        # Call specific annotations.
        for key in sorted(call.info):
            if call.info[key] is None:
                continue
            info_text += ";" + format_info(key, call.info[key])

        # The reference sequence of a deletion is spelled out when a
        # reference genome is available.
        if (not self.config.symbolic and call.svtype == "DEL"
                and self.reference_handle is not None
                and abs(call.svlen) <= self.config.max_del_seq_len):
            try:
                call.ref = self.reference_handle.fetch(call.contig, call.pos, call.pos - call.svlen)
                call.alt = "N"
            except KeyError:
                call.ref = "N"
                call.alt = f"<{call.svtype}>"
            except ValueError:
                call.ref = "N"
                call.alt = f"<{call.svtype}>"

        if self.config.symbolic:
            call.ref = "N"
            call.alt = f"<{call.svtype}>"

        call.qual = max(0, min(60, call.qual))

        columns = [call.contig, pos, self.config.id_prefix + call.id, call.ref, call.alt,
                   call.qual, call.filter, info_text, self.genotype_format] + genotype_columns
        self.write_raw("\t".join(str(value) for value in columns))
        self.call_count += 1

    def close(self):
        """Close the output handle."""
        self.handle.close()

    # ------------------------------------------------------------------
    # Input
    # ------------------------------------------------------------------

    def read_svs_iter(self):
        """Parse the VCF file and yield the variant records it contains."""
        self.header_str = ""
        line_index = 0

        for line in self.handle:
            try:
                if isinstance(line, bytes):
                    line = line.decode("utf-8")
                line_index += 1
                stripped = line.strip()

                if stripped == "":
                    continue
                if stripped[0] == "#":
                    self.header_str += stripped + "\n"
                    continue

                CHROM, POS, ID, REF, ALT, QUAL, FILTER, INFO = line.split("\t")[:8]

                info_fields = {}
                for item in INFO.split(";"):
                    if "=" in item:
                        key, value = item.split("=", 1)
                    else:
                        key, value = item, True
                    info_fields[key] = value

                call = sv.SVCall(
                    contig=CHROM,
                    pos=int(POS) - 1,
                    id=line_index,
                    ref=REF,
                    alt=ALT,
                    qual=QUAL,
                    filter=FILTER,
                    info=info_fields,
                    svtype=None,
                    svlen=None,
                    end=None,
                    rnames=None,
                    qc=True,
                    postprocess=None,
                    genotypes=None,
                    precise=None,
                    support=0,
                    fwd=0,
                    rev=0,
                    nm=-1,
                )

                # The shape of the ALT field tells the type of the variant.
                if len(call.alt) > len(call.ref):
                    call.svtype = "INS"
                    call.svlen = len(call.alt)
                    call.end = call.pos
                else:
                    call.svtype = "DEL"
                    call.svlen = -len(call.ref)
                    call.end = call.pos + call.svlen

                if "SVTYPE" in info_fields:
                    call.svtype = info_fields["SVTYPE"]
                    if call.svtype == "TRA":
                        call.svtype = "BND"

                if "SVLEN" in info_fields:
                    call.svlen = int(info_fields["SVLEN"])
                if "END" in info_fields:
                    call.end = int(info_fields["END"])

                if call.svtype == "BND":
                    # The mate location is encoded in the ALT field.
                    parts = call.alt.replace("]", "[").split("[")
                    if len(parts) > 2:
                        mate_contig, mate_ref_start = parts[1].split(":")
                        call.bnd_info = sv.SVCallBNDInfo(
                            mate_contig=mate_contig,
                            mate_ref_start=int(mate_ref_start),
                            is_first=(call.alt[0] == "N"),
                            is_reverse=("]" in call.alt),
                        )
                    else:
                        raise ValueError("BND ALT not formatted according to VCF 4.2 specifications")

                call.raw_vcf_line = stripped
                call.raw_vcf_line_index = line_index

                yield call

            except Exception as exc:
                util.fatal_error(f"Error parsing input VCF: Line {line_index}: {exc}")

    def rewrite_genotype(self, svcall):
        """Write a record with a replaced genotype column."""
        leading_columns = svcall.raw_vcf_line.split("\t")[:8]

        if svcall.genotype_match_sv is not None:
            if len(svcall.genotype_match_sv.genotypes) > 0:
                genotype = svcall.genotype_match_sv.genotypes[0]
            else:
                genotype = svcall.genotypes[0]
        else:
            genotype = svcall.genotypes[0]

        columns = leading_columns + [self.genotype_format, format_genotype(genotype)]
        self.write_raw("\t".join(columns))

    def rewrite_header_genotype(self, orig_header):
        """Write the header of a re-genotyped VCF file."""
        header_lines = orig_header.split("\n")
        header_lines.insert(1, '##genotypeFileDate="' + self.config.start_date + '"')
        header_lines.insert(1, '##genotypeCommand="' + self.config.command + '"')
        header_lines.insert(1, f"##genotypeSource={self.config.version}_{self.config.build}")
        self.write_raw("\n".join(header_lines), endl="")
