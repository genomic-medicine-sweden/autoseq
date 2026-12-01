#!/usr/bin/env python
"""classify_tumor_only_variants.py

Split a VEP-annotated Mutect2 tumor-only VCF into somatic and likely germline VCFs.

Record selection:
    - Keep a record only if every FILTER tag is in KEEP_FILTERS (PASS, panel_of_normals, germline).
    - Drop all other records, including mixed tags (e.g. germline;strand_bias) and FILTER '.'.

Classification of kept records:
    - likely_germline: FILTER contains panel_of_normals.
    - likely_germline: FILTER contains germline (Mutect2).
    - likely_germline: CSQ gnomADg_AF > --gnomad-af-threshold (strictly greater).
    - somatic: everything else.
    - Missing/empty gnomADg_AF counts as no gnomAD evidence.
    - Multiple CSQ entries or '&'-joined values: the maximum gnomADg_AF is used.

Output:
    - <output>.somatic.vcf.gz + .tbi
    - <output>.likely_germline.vcf.gz + .tbi
    - INFO/GERMLINE_EVIDENCE on likely_germline records: panel_of_normals, mutect2_germline,
      gnomad_af (comma separated, every matching rule).
    - FILTER column unchanged.

Usage example:
    classify_tumor_only_variants.py --input TUMOR.vep.vcf.gz --output TUMOR \\
        --gnomad-af-threshold 0.01
"""

import argparse
import logging
import sys
from collections.abc import Sequence

import pysam
from pysam import VariantFile, VariantHeader, VariantRecord

__version__ = "1.0.0"

logger = logging.getLogger("classify_tumor_only_variants")

AF_FIELD = "gnomADg_AF"
CSQ_FIELD = "CSQ"
GERMLINE_FILTER = "germline"
PON_FILTER = "panel_of_normals"
KEEP_FILTERS = {"PASS", PON_FILTER, GERMLINE_FILTER}

EVIDENCE_TAG = "GERMLINE_EVIDENCE"
EVIDENCE_GNOMAD = "gnomad_af"
EVIDENCE_GERMLINE = "mutect2_germline"
EVIDENCE_PON = "panel_of_normals"


def csq_field_index(header: VariantHeader, field: str) -> int:
    """Index of `field` in the VEP CSQ 'Format: A|B|...' description."""
    if CSQ_FIELD not in header.info:
        raise ValueError(f"INFO/{CSQ_FIELD} header line missing; input is not VEP annotated")
    description = header.info[CSQ_FIELD].description
    if "Format: " not in description:
        raise ValueError(f"INFO/{CSQ_FIELD} description has no 'Format:' field list")
    fields = description.split("Format: ", 1)[1].strip().strip('"').split("|")
    if field not in fields:
        raise ValueError(f"{field} not found in INFO/{CSQ_FIELD} format")
    return fields.index(field)


def max_gnomad_af(record: VariantRecord, af_index: int) -> float | None:
    """Highest gnomAD AF across all CSQ entries; None when absent."""
    values = []
    for entry in record.info.get(CSQ_FIELD, ()) or ():
        columns = entry.split("|")
        if af_index >= len(columns):
            continue
        for value in columns[af_index].split("&"):
            try:
                values.append(float(value))
            except ValueError:
                continue
    return max(values) if values else None


def is_kept(filters: list[str]) -> bool:
    """True when the record has FILTER tags and all of them are in KEEP_FILTERS."""
    return bool(filters) and set(filters) <= KEEP_FILTERS


def germline_evidence(filters: list[str], gnomad_af: float | None, threshold: float) -> list[str]:
    """Germline rules matched by a kept record; empty list means somatic."""
    evidence = []
    if PON_FILTER in filters:
        evidence.append(EVIDENCE_PON)
    if GERMLINE_FILTER in filters:
        evidence.append(EVIDENCE_GERMLINE)
    if gnomad_af is not None and gnomad_af > threshold:
        evidence.append(EVIDENCE_GNOMAD)
    return evidence


def build_output_header(template: VariantHeader, threshold: float) -> VariantHeader:
    """Input header plus the GERMLINE_EVIDENCE INFO definition."""
    header = template.copy()
    header.add_meta(
        "INFO",
        items=[
            ("ID", EVIDENCE_TAG),
            ("Number", "."),
            ("Type", "String"),
            (
                "Description",
                "Likely germline evidence: panel_of_normals (FILTER), mutect2_germline (FILTER), "
                f"gnomad_af ({AF_FIELD} > {threshold})",
            ),
        ],
    )
    header.add_meta("classify_tumor_only_variants_version", __version__)
    return header


def classify(input_path: str, output_prefix: str, threshold: float) -> dict[str, int]:
    """Split the input VCF into somatic and likely germline VCFs; return record counts."""
    counts = {"read": 0, "dropped": 0, "somatic": 0, "likely_germline": 0}
    somatic_path = f"{output_prefix}.somatic.vcf.gz"
    germline_path = f"{output_prefix}.likely_germline.vcf.gz"

    with VariantFile(input_path) as in_vcf:
        af_index = csq_field_index(in_vcf.header, AF_FIELD)
        header = build_output_header(in_vcf.header, threshold)
        with (
            VariantFile(somatic_path, "wz", header=header) as somatic_vcf,
            VariantFile(germline_path, "wz", header=header) as germline_vcf,
        ):
            for record in in_vcf:
                counts["read"] += 1
                filters = list(record.filter.keys())
                if not is_kept(filters):
                    counts["dropped"] += 1
                    continue
                record.translate(header)
                evidence = germline_evidence(filters, max_gnomad_af(record, af_index), threshold)
                if evidence:
                    record.info[EVIDENCE_TAG] = evidence
                    germline_vcf.write(record)
                    counts["likely_germline"] += 1
                else:
                    somatic_vcf.write(record)
                    counts["somatic"] += 1

    for path in (somatic_path, germline_path):
        pysam.tabix_index(path, preset="vcf", force=True)
    return counts


def threshold_type(value: str) -> float:
    """argparse type: allele frequency in [0, 1]."""
    threshold = float(value)
    if not 0.0 <= threshold <= 1.0:
        raise argparse.ArgumentTypeError(f"must be between 0 and 1, got {value}")
    return threshold


def build_parser() -> argparse.ArgumentParser:
    """Build the command line parser."""
    parser = argparse.ArgumentParser(
        description=(
            "Split a VEP-annotated Mutect2 tumor-only VCF into somatic and likely germline "
            "VCFs (bgzipped + tabix indexed)."
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("-i", "--input", required=True, help="VEP-annotated Mutect2 tumor-only VCF")
    parser.add_argument(
        "-o",
        "--output",
        required=True,
        help="Output prefix; writes <prefix>.somatic.vcf.gz and <prefix>.likely_germline.vcf.gz",
    )
    parser.add_argument(
        "--gnomad-af-threshold",
        required=True,
        type=threshold_type,
        metavar="AF",
        help=f"Records with {AF_FIELD} above this value are classified as likely germline",
    )
    parser.add_argument("-v", "--version", action="version", version=f"%(prog)s {__version__}")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    """Parse arguments and run the classification."""
    args = build_parser().parse_args(argv)
    logging.basicConfig(
        level=logging.INFO,
        stream=sys.stderr,
        format="%(levelname)s %(asctime)s %(funcName)s - %(message)s",
    )
    counts = classify(args.input, args.output, args.gnomad_af_threshold)
    logger.info(
        "Read %d, dropped %d, somatic %d, likely_germline %d",
        counts["read"],
        counts["dropped"],
        counts["somatic"],
        counts["likely_germline"],
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
