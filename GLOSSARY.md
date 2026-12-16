# nf-mitoreport

Calling variants in the mitochondrial genome of each sequencing group in a set of Metamist cohorts, building an
interpretable HTML report for each, and merging each dataset's calls into one joint call.

## Language

### Metamist and CPG

**Metamist**:
CPG's sample-metadata service, and the system of record for projects, cohorts, sequencing groups and analyses.

**Dataset**:
A Metamist project, named without any `-test` suffix. It owns the buckets that outputs are written to. An SG's
dataset is the one its biological sample belongs to, whichever cohort brought it into a run.
_Avoid_: project (except when you specifically mean the Metamist project name, which may carry `-test`)

**Cohort**:
A named, curated set of sequencing groups in Metamist, and the unit a run is asked to process. Its SGs can belong to
several datasets.

**Sequencing group (SG)**:
All of the sequencing data for one biological sample, of one sequencing type and technology.
_Avoid_: sample

**Sequencing type**:
`genome` or `exome`. Every run handles exactly one.

**Analysis**:
A Metamist record of an output, linked to the SGs it covers. It's trusted when it is active and completed.

**Registration**:
Creating an analysis for a finished output.

### Per-SG analysis

**Mito VCF**:
One SG's filtered mitochondrial variant calls, in standard chrM coordinates.
_Avoid_: mito call, out_vcf

**Contamination estimate**:
The fraction of an SG's mitochondrial reads thought to come from another person, below which variant allele
fractions are filtered out. Taken from haplocheck, or the higher of haplocheck and verifyBamID. When it can't be made
(no passing variants to estimate from), the SG is filtered without one, and its MitoReport says so.

**Mito CRAM**:
One SG's reads from chrM, realigned to the mitochondrial reference. Its only consumer is the SG's MitoReport.
_Avoid_: mito-cram (the retired analysis type)

**MitoReport**:
One SG's interactive HTML report of its mitochondrial variants, annotated with MitoMap. Recorded as an analysis of
type `mitoreport`, with the SG's mito VCF and mito CRAM as secondary files. An SG with an active, completed MitoReport
is never analysed again; to redo one, its files and its analysis are deleted first, along with any joint call it
belongs to.
_Avoid_: web analysis, report stage

**MitoMap annotations**:
The month's snapshot of MitoMap's variant annotations, with microprotein annotations remapped to their parent genes.
Shared by every run in a calendar month. A run never falls back to an earlier month's snapshot: if this month's can't
be made, the run fails, unless one is named explicitly.

### Per-dataset outputs

**SG hash**:
The identity of one dataset's share of a run: a hash of the IDs of that dataset's SGs in the run's cohorts. Two runs
with the same SG hash for a dataset need the same joint call and index page.
_Avoid_: alignment inputs hash, cohort hash

**Joint call**:
The mito VCFs of the SGs behind one SG hash, merged into one multi-sample VCF. Recorded as an analysis of type
`mito_joint_vcf`, carrying its SG hash. One already recorded for a run's SG hash is reused. Made only when every one
of its SGs has a mito VCF; a dataset that lost an SG to failure in a run gets no joint call from that run.
_Avoid_: dataset VCF (that's nf-combine's nuclear callset), merged VCF

**Index page**:
An HTML page linking to the MitoReports of the SGs behind one SG hash, for one sequencing type. Recorded as a
dataset report of type `mitoreport`. Made only by a run that registers, and, like a joint call, only when every one
of its SGs has a MitoReport.
_Avoid_: index (alone), web analysis

**Dataset report**:
A Metamist analysis type for an HTML page summarising one dataset; its kind (e.g. `mitoreport`) is in its meta. Other
pipelines will make dataset reports of other kinds.
