#!/usr/bin/env python3

"""
One SG's contamination estimate, for filtering its mito calls, and which source it came from.

The estimate is haplocheck's, or the higher of haplocheck's and verifyBamID's FREEMIX when the SG has a verifyBamID
report, as in cpg-flow-mito's parse_contamination_results (after Broad's AlignAndCall.wdl). Without a haplocheck
report (haplocheck had no passing variants to estimate from), there is no estimate, whether or not there's a
verifyBamID report.

Writes the estimate to --estimate (empty for none), and prints the source: haplocheck+verifybamid, haplocheck or none.
Runs in the haplocheck image, so it uses the standard library only.

    parse_contamination.py --haplocheck CPG1.haplocheck.txt --verifybamid CPG1.verify-bamid.selfSM --estimate est.txt
"""

from argparse import ArgumentParser
from pathlib import Path

HAPLOCHECK_COLUMNS = 17


def haplocheck_contamination(report: str) -> float:
    """haplocheck's estimate: 0 unless it calls contamination, else from the major (or minor) heteroplasmy level."""
    lines = [[cell.strip('"') for cell in line.strip().split('\t')] for line in report.splitlines() if line.strip()]
    if len(lines) != 2 or len(lines[0]) != HAPLOCHECK_COLUMNS:  # noqa: PLR2004
        raise ValueError(f'Haplocheck report is unexpected format: {lines}')
    fields = dict(zip(lines[0], lines[1], strict=False))
    if fields['Contamination'] != 'YES':
        return 0.0
    if float(fields['MeanHetLevelMajor']) == 0:
        return float(fields['MeanHetLevelMinor'])
    return 1.0 - float(fields['MeanHetLevelMajor'])


def verifybamid_freemix(report: str) -> float:
    """verifyBamID's FREEMIX, from its .selfSM report: a header line, then one line of values."""
    lines = [line.rstrip('\n').split('\t') for line in report.splitlines() if line.strip()]
    return float(dict(zip(lines[0], lines[1], strict=False))['FREEMIX'])


def contamination(haplocheck: str | None, verifybamid: str | None) -> tuple[float | None, str]:
    """(estimate, source) from the reports' contents: (None, 'none') without a haplocheck report."""
    if haplocheck is None:
        return None, 'none'
    estimate = haplocheck_contamination(haplocheck)
    if verifybamid is None:
        return estimate, 'haplocheck'
    return max(estimate, verifybamid_freemix(verifybamid)), 'haplocheck+verifybamid'


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--haplocheck', type=Path, help="haplocheck's report; omit if it had no variants")
    parser.add_argument('--verifybamid', type=Path, help="verifyBamID's .selfSM report, if the SG has one")
    parser.add_argument('--estimate', type=Path, required=True, help='where to write the estimate')
    args = parser.parse_args()
    estimate, source = contamination(
        args.haplocheck.read_text() if args.haplocheck else None,
        args.verifybamid.read_text() if args.verifybamid else None,
    )
    args.estimate.write_text('' if estimate is None else f'{estimate}\n')
    print(source)


if __name__ == '__main__':
    main()
