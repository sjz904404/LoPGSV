"""Quality control of candidate variants.

Decides which candidates are trustworthy, based on their support, their
consistency across reads, the surrounding coverage, and the genotype.
"""

import math

import platform_profile
import sv
import util
import consensus


def qc_sv_support(svcall, coverage_global, config):
    if config.mosaic:
        return True

    if config.minsupport == "auto" and _profile_of(config) in platform_profile.PROFILES:
        accepted = qc_support_platform(svcall, coverage_global, config)
    elif config.minsupport == "auto":
        accepted = qc_support_auto(svcall, coverage_global, config)
    else:
        accepted = qc_support_const(svcall, config)

    if not accepted:
        svcall.filter = "SUPPORT_MIN"
        return False

    return True


def rescale_support(svcall, config):
    if svcall.svtype != "INS" or svcall.svlen < config.long_ins_length:
        return svcall.support

    base = svcall.support + svcall.get_info("SUPPORT_LONG")
    scale = config.long_ins_rescale_mult * (float(svcall.svlen) / config.long_ins_length)
    return round(base * (config.long_ins_rescale_base + scale))


def _profile_of(config):
    """The profile that governs this run.

    Config objects built elsewhere (tests, callers of the library) may
    not carry the resolved profile, so it is derived from the platform
    name when it is missing.
    """
    profile = getattr(config, "seq_platform_profile", None)
    if profile is not None:
        return profile
    return platform_profile.profile_of(config.seq_platform)


def qc_support_platform(svcall, coverage_global, config):
    profile = _profile_of(config)

    if profile == platform_profile.PROFILE_HIFI:
        threshold = config.seq_platform_minsupport_hifi
    elif profile == platform_profile.PROFILE_ONT:
        if coverage_global < config.seq_platform_coverage_threshold:
            threshold = config.seq_platform_minsupport_ont_low
        else:
            threshold = config.seq_platform_minsupport_ont_high
    else:
        return qc_support_auto(svcall, coverage_global, config)

    return svcall.support >= threshold


def qc_support_auto(svcall, coverage_global, config):
    support = rescale_support(svcall, config)

    local = [svcall.coverage_upstream, svcall.coverage_downstream]
    local = [value for value in local if value is not None and value != 0]

    if not local:
        local = [svcall.coverage_start, svcall.coverage_center, svcall.coverage_end]
        local = [value for value in local if value is not None and value != 0]

    if not local:
        regional_coverage = coverage_global
    else:
        regional_coverage = round(sum(local) / len(local))
        if regional_coverage == 0:
            regional_coverage = coverage_global

    weight = config.minsupport_auto_regional_coverage_weight
    coverage = regional_coverage * weight + coverage_global * (1.0 - weight)
    threshold = round(config.minsupport_auto_base + config.minsupport_auto_mult * coverage)

    return support >= threshold


def qc_support_const(svcall, config):
    return svcall.support >= config.minsupport


def qc_sv(svcall, config):
    af = svcall.get_info("AF")
    af = af if af is not None else 0
    mosaic_like = af <= config.mosaic_af_max

    if config.qc_stdev:
        spread = svcall.get_info("STDEV_POS")
        if spread > config.qc_stdev_abs_max:
            svcall.filter = "STDEV_POS"
            return False
        if svcall.svtype != "BND" and spread / abs(svcall.svlen) > 2.0:
            svcall.filter = "STDEV_POS"
            return False

        length_spread = svcall.get_info("STDEV_LEN")
        if length_spread is not None:
            if svcall.svtype != "BND" and length_spread / abs(svcall.svlen) > 1.0:
                svcall.filter = "STDEV_LEN"
                return False
            if length_spread > config.qc_stdev_abs_max:
                svcall.filter = "STDEV_LEN"
                return False

    if abs(svcall.svlen) < config.minsvlen:
        svcall.filter = "SVLEN_MIN"
        return False

    if svcall.svtype == "BND":
        if config.qc_bnd_filter_strand:
            if len(set(lead.strand for lead in svcall.postprocess.cluster.leads)) < 2:
                svcall.filter = "STRAND"
                return False
    elif ((config.mosaic and mosaic_like) and config.mosaic_qc_strand) \
            or (not (config.mosaic and mosaic_like) and config.qc_strand):
        long_insertion = svcall.svtype == "INS" and svcall.svlen >= config.long_ins_length
        if not long_insertion:
            if len(set(lead.strand for lead in svcall.postprocess.cluster.leads)) < 2:
                svcall.filter = "STRAND"
                return False

    if config.mosaic and mosaic_like:
        if svcall.svtype == "INV" or (svcall.svtype == "DUP" and svcall.svlen < config.mosaic_qc_invdup_min_length):
            svcall.filter = "SVLEN_MIN"
            return False

    if (svcall.svtype != "DEL" and svcall.svtype != "INS"
            and svcall.coverage_center is not None
            and svcall.coverage_center < config.qc_coverage):
        svcall.filter = "COV_MIN"
        return False

    if (svcall.svtype == "DEL"
            and config.long_del_length != -1
            and abs(svcall.svlen) >= config.long_del_length
            and not config.mosaic):
        if (svcall.coverage_center is not None
                and svcall.coverage_upstream is not None
                and svcall.coverage_downstream is not None
                and svcall.coverage_center
                > (svcall.coverage_upstream + svcall.coverage_downstream) / 2.0 * config.long_del_coverage):
            svcall.filter = "COV_CHANGE"
            return False

    elif (svcall.svtype == "INS"
          and ((svcall.coverage_upstream is not None and svcall.coverage_upstream < config.qc_coverage)
               or (svcall.coverage_downstream is not None and svcall.coverage_downstream < config.qc_coverage))):
        svcall.filter = "COV_CHANGE"
        return False

    elif (svcall.svtype == "DUP"
          and config.long_dup_length != -1
          and abs(svcall.svlen) >= config.long_dup_length
          and not config.mosaic):
        if (svcall.coverage_center is not None
                and svcall.coverage_upstream is not None
                and svcall.coverage_downstream is not None
                and svcall.coverage_center
                < (svcall.coverage_upstream + svcall.coverage_downstream) / 2.0 * config.long_dup_coverage):
            svcall.filter = "COV_CHANGE"
            return False

    max_change = config.qc_coverage_max_change_frac
    if config.mosaic and mosaic_like:
        max_change = config.mosaic_qc_coverage_max_change_frac

    if max_change != -1.0:
        upstream = float(svcall.coverage_upstream) if svcall.coverage_upstream not in (None, 0) else 1.0
        start = float(svcall.coverage_start) if svcall.coverage_start not in (None, 0) else 1.0
        center = float(svcall.coverage_center) if svcall.coverage_center not in (None, 0) else 1.0
        end = float(svcall.coverage_end) if svcall.coverage_end not in (None, 0) else 1.0
        downstream = float(svcall.coverage_downstream) if svcall.coverage_downstream not in (None, 0) else 1.0

        for before, after in ((upstream, start), (start, center), (center, end), (end, downstream)):
            if abs(before - after) / max(before, after) > max_change:
                svcall.filter = "COV_CHANGE_FRAC"
                return False

    return True


def qc_sv_post_annotate(svcall, config):
    af = svcall.get_info("AF")
    af = af if af is not None else 0
    mosaic_like = af <= config.mosaic_af_max

    homozygous_reference = (
        len(svcall.genotypes) == 0
        or (svcall.genotypes[0][0] != "." and svcall.genotypes[0][0] + svcall.genotypes[0][1] < 2)
    )
    if (homozygous_reference
            and svcall.coverage_center is not None
            and svcall.coverage_center < config.qc_coverage):
        svcall.filter = "COV_MIN"
        return False

    check_nm = config.qc_nm
    nm_threshold = config.qc_nm_threshold * config.qc_nm_mult
    if config.mosaic and mosaic_like:
        check_nm = config.mosaic_qc_nm
        nm_threshold = config.qc_nm_threshold * config.qc_nm_mult

    if check_nm and svcall.nm > nm_threshold and (len(svcall.genotypes) == 0 or svcall.genotypes[0][1] == 0):
        svcall.filter = "ALN_NM"
        return False

    if config.mosaic:
        if mosaic_like and (af < config.mosaic_af_min or af > config.mosaic_af_max):
            svcall.filter = "MOSAIC_AF"
            return False
        if not mosaic_like and not config.mosaic_include_germline:
            svcall.filter = "MOSAIC_AF"
            return False

    return True


def add_request(svcall, field, pos, requests_for_coverage, config):
    bucket = int(pos / config.coverage_binsize) * config.coverage_binsize
    requests_for_coverage.setdefault(bucket, []).append((svcall, field))


def coverage_build_requests(calls, lead_provider, config):
    requests = {}

    for svcall in calls:
        start = svcall.pos
        if svcall.svtype == "INS":
            end = start + 1
        else:
            end = svcall.pos + abs(svcall.svlen)

        add_request(svcall, "coverage_start", start - config.coverage_binsize, requests, config)
        add_request(svcall, "coverage_center", int((start + end) / 2), requests, config)
        add_request(svcall, "coverage_end", end + config.coverage_binsize, requests, config)
        add_request(svcall, "coverage_upstream",
                    start - config.coverage_binsize * config.coverage_updown_bins, requests, config)
        add_request(svcall, "coverage_downstream",
                    end + config.coverage_binsize * config.coverage_updown_bins, requests, config)

    return requests


def coverage_fulfill(requests_for_coverage, calls, lead_provider, config):
    if not requests_for_coverage:
        return -1, -1

    start_bin = lead_provider.covrtab_min_bin
    end_bin = int(lead_provider.end / config.coverage_binsize) * config.coverage_binsize

    forward = 0
    reverse = 0
    forward_total = 0
    reverse_total = 0
    bins_seen = 0

    for bucket in range(start_bin, end_bin + config.coverage_binsize, config.coverage_binsize):
        bins_seen += 1

        if bucket in lead_provider.covrtab_fwd:
            forward += lead_provider.covrtab_fwd[bucket]
        if bucket in lead_provider.covrtab_rev:
            reverse += lead_provider.covrtab_rev[bucket]

        if bucket in requests_for_coverage:
            total = forward + reverse
            for svcall, field in requests_for_coverage[bucket]:
                setattr(svcall, field, total)

        forward_total += forward
        reverse_total += reverse

    average_forward = forward_total / float(bins_seen) if bins_seen > 0 else 0
    average_reverse = reverse_total / float(bins_seen) if bins_seen > 0 else 0

    return average_forward, average_reverse


def coverage(calls, lead_provider, config):
    requests = coverage_build_requests(calls, lead_provider, config)
    return coverage_fulfill(requests, calls, lead_provider, config)


def annotate_sv(svcall, config):
    phase = phase_sv(svcall, config) if config.phase else None

    genotype_sv(svcall, config, phase)

    if svcall.svtype == "INS" and not config.symbolic:
        with_sequence = [lead for lead in svcall.postprocess.cluster.leads if lead.seq is not None]

        if with_sequence:
            best_lead = with_sequence[0]
            best_index = 0
            best_distance = (abs(len(best_lead.seq) - svcall.svlen)
                             + abs(best_lead.ref_start - svcall.pos) * 1.5)

            for index, lead in enumerate(with_sequence):
                if index == 0:
                    continue
                distance = abs(len(lead.seq) - svcall.svlen) + abs(lead.ref_start - svcall.pos) * 1.5
                if distance < best_distance:
                    best_lead = lead
                    best_index = index
                    best_distance = distance

            with_sequence.pop(best_index)

            if len(with_sequence) >= config.consensus_min_reads and not config.no_consensus:
                klen = config.consensus_kmer_len
                skip = (config.consensus_kmer_skip_base
                        + int(len(best_lead.seq) * config.consensus_kmer_skip_seqlen_mult))
                skip_repetitive = skip

                svcall.alt = consensus.novel_from_reads(
                    best_lead, with_sequence,
                    klen=klen, skip=skip, skip_repetitive=skip_repetitive,
                )
            else:
                svcall.alt = best_lead.seq


def binomial_coef(n, k):
    return math.factorial(n) / (math.factorial(k) * math.factorial(n - k))


def binomial_probability(k, n, p):
    try:
        return (p ** k) * ((1.0 - p) ** (n - k))
    except OverflowError:
        return 1.0


def likelihood_ratio(q1, q2):
    if q1 / q2 > 0:
        try:
            return math.log(q1 / q2, 10)
        except ValueError:
            return 0
    return 0


def genotype_sv(svcall, config, phase):
    normalization_target = 250

    hom_ref_probability = config.genotype_error
    het_probability = (1.0 / config.genotype_ploidy)
    hom_var_probability = 1.0 - config.genotype_error

    coverage = 0
    support = rescale_support(svcall, config)

    if svcall.svtype == "INS":
        probes = [svcall.coverage_center]
    elif svcall.svtype == "DUP":
        probes = [svcall.coverage_start, svcall.coverage_end]
        coverage += round(support * 0.75)
    elif svcall.svtype == "INV":
        probes = [svcall.coverage_upstream, svcall.coverage_downstream]
        coverage += round(support * 0.5)
    else:
        probes = [svcall.coverage_start, svcall.coverage_center, svcall.coverage_end]

    probes = [value for value in probes if value is not None and value != 0]
    if not probes:
        return

    coverage += round(sum(probes) / len(probes))

    if support > coverage:
        coverage = support

    af = support / float(coverage)

    candidates = [
        ((0, 0), hom_ref_probability),
        ((0, 1), het_probability),
        ((1, 1), hom_var_probability),
    ]

    largest = max(support, coverage)
    if largest > normalization_target:
        factor = normalization_target / float(largest)
        scaled_support = round(support * factor)
        scaled_coverage = round(coverage * factor)
    else:
        scaled_support = support
        scaled_coverage = coverage

    likelihoods = []
    for genotype, probability in candidates:
        likelihoods.append((genotype, binomial_probability(scaled_support, scaled_coverage, probability)))
    likelihoods.sort(key=lambda item: item[1], reverse=True)

    total = sum(value for _, value in likelihoods)
    normalized = [(genotype, value / total) for genotype, value in likelihoods]

    best, best_value = normalized[0]
    second, second_value = normalized[1]
    reference_value = [value for genotype, value in normalized if genotype == (0, 0)][0]

    z_score = min(60, int((-10) * likelihood_ratio(reference_value, best_value)))
    quality = min(60, int((-10) * likelihood_ratio(second_value, best_value)))

    long_insertion = (svcall.svtype == "INS"
                       and svcall.svlen >= config.long_ins_length
                       and config.detect_large_ins)

    if z_score < config.genotype_min_z_score and not config.mosaic and not long_insertion:
        if svcall.filter == "PASS":
            svcall.filter = "GT"

    if long_insertion and best == (0, 0):
        a, b = ".", "."
    else:
        a, b = best

    svcall.genotypes[0] = (a, b, quality, coverage - support, support, phase)
    svcall.set_info("AF", af)


def phase_sv(svcall, config):
    read_phases = {
        lead.read_id[0]: (lead.read_id[1], lead.read_id[2])
        for lead in svcall.postprocess.cluster.leads
    }

    haplotype_ranking = util.most_common(hp for hp, ps in read_phases.values())
    phaseset_ranking = util.most_common(ps for hp, ps in read_phases.values())

    haplotype_support, haplotype = haplotype_ranking[0]
    phaseset_support, phaseset = phaseset_ranking[0]

    if haplotype is None:
        haplotype = "NULL"
    if phaseset is None:
        phaseset = "NULL"

    other_haplotype = sum(
        support for support, hp in haplotype_ranking
        if hp != haplotype and hp != "NULL"
    )
    other_phaseset = sum(
        support for support, ps in phaseset_ranking
        if ps != phaseset and ps != "NULL"
    )

    haplotype_filter = "FAIL"
    if (haplotype != "NULL" and haplotype_support > 0
            and float(other_haplotype) / (haplotype_support + other_haplotype)
            < config.phase_conflict_threshold):
        haplotype_filter = "PASS"

    phaseset_filter = "FAIL"
    if (phaseset != "NULL" and phaseset_support > 0
            and float(other_phaseset) / (phaseset_support + other_phaseset)
            < config.phase_conflict_threshold):
        phaseset_filter = "PASS"

    svcall.set_info(
        "PHASE",
        f"{haplotype},{phaseset},{haplotype_support},{phaseset_support},"
        f"{haplotype_filter},{phaseset_filter}",
    )

    if haplotype in config.phase_identifiers:
        return config.phase_identifiers.index(haplotype)
    return None
