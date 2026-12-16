"""bin/parse_contamination.py: haplocheck and verifyBamID reports -> the estimate and its source."""

import pytest
from parse_contamination import contamination

HEADER = [
    'SampleID', 'Contamination', 'ContaminationLevel', 'Distance', 'SampleCoverage', 'OverallHomplasmies',
    'OverallHeteroplasmies', 'MajorHaplogroup', 'MajorHaplogroupQuality', 'MinorHaplogroup',
    'MinorHaplogroupQuality', 'MajorHomoplasmies', 'MajorHeteroplasmies', 'MeanHetLevelMajor', 'MinorHomoplasmies',
    'MinorHeteroplasmies', 'MeanHetLevelMinor',
]  # fmt: skip


def haplocheck(contaminated: str, major: str, minor: str) -> str:
    values = dict.fromkeys(HEADER, '0') | {'Contamination': contaminated, 'MeanHetLevelMajor': major}
    values['MeanHetLevelMinor'] = minor
    return '\t'.join(f'"{h}"' for h in HEADER) + '\n' + '\t'.join(f'"{values[h]}"' for h in HEADER) + '\n'


def verifybamid(freemix: str) -> str:
    return f'#SEQ_ID\tRG\tCHIP_ID\t#SNPS\t#READS\tAVG_DP\tFREEMIX\tFREELK1\nCPG1\tNA\tNA\t1\t1\t30\t{freemix}\t1\n'


@pytest.mark.parametrize(
    ('report', 'expected'),
    [
        (haplocheck('NO', '0.9', '0.1'), 0.0),  # not called contaminated
        (haplocheck('YES', '0.9', '0.1'), pytest.approx(0.1)),  # 1 - major
        (haplocheck('YES', '0', '0.07'), 0.07),  # no major level: the minor
    ],
)
def test_haplocheck_alone(report, expected):
    assert contamination(report, None) == (expected, 'haplocheck')


def test_the_higher_of_haplocheck_and_verifybamid():
    assert contamination(haplocheck('YES', '0.9', '0.1'), verifybamid('0.02')) == (
        pytest.approx(0.1),
        'haplocheck+verifybamid',
    )
    assert contamination(haplocheck('NO', '0', '0'), verifybamid('0.02')) == (0.02, 'haplocheck+verifybamid')


def test_no_haplocheck_report_means_no_estimate_even_with_verifybamid():
    assert contamination(None, verifybamid('0.02')) == (None, 'none')
    assert contamination(None, None) == (None, 'none')


def test_an_unexpected_haplocheck_report_fails():
    with pytest.raises(ValueError, match='Haplocheck report is unexpected format'):
        contamination('"SampleID"\t"Contamination"\n"x"\t"NO"\n', None)
