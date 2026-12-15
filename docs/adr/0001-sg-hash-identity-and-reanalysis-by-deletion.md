---
status: accepted
---

# Per-dataset outputs are identified by SG hash, and reanalysis is by deletion

A dataset's joint call and index page are identified by the SG hash of the dataset's SGs in a run's cohorts. They
are written under that hash, and the hash is stored in their analysis meta (`sg_hash`). A run reuses any that are
already recorded for its hash, and makes any that aren't. Files can't be overwritten in our buckets, so an output's
path must never be reused for different content. There is deliberately no force or refresh parameter. To redo an SG,
an operator deletes its MitoReport files and `mitoreport` analysis, along with every joint call (file and analysis)
that includes the SG. The next run then analyses the SG again and rebuilds the joint call at the same path.

## Considered Options

- **Compare analysis IDs instead of hashing.** Under this option, a joint call is current if it is linked to exactly
  the run's SGs and has a higher ID than all of their `mitoreport` analyses. It would notice a reanalysed SG without
  manual deletion of the joint call. It was rejected because a rebuilt joint call would need a path that is new on
  every run (e.g. one carrying the ar-guid), so its location couldn't be predicted from its SGs. It would also make
  "is this current?" depend on Metamist's ID ordering, not on a value that is written down.
- **Force/refresh parameters, as nf-combine has.** These were rejected because the old outputs would still sit at the
  same paths, and files there can't be overwritten. The path would have to change on a forced run, which breaks the
  fixed per-SG layout that existing results are registered against.

## Consequences

- Reanalysing an SG is a manual, multi-step job in Metamist and GCS. If an operator deletes a MitoReport and forgets
  the joint call, the old joint call is reused, and it holds the SG's old calls.
- If the files are deleted but the analysis is left behind, the run fails hard: an active `mitoreport` without its
  `mito_vcf`, or a hash path with a file but no analysis. A run never quietly reanalyses or re-registers an SG.
- Two runs whose cohorts give a dataset the same SGs share one joint call and one index page. A dataset can have
  several current joint calls, one per distinct SG set it has been run with.
- Joint calls made by cpg-flow-mito (analysis type `vcf`) carry no `sg_hash`, so they are ignored. Each dataset gets
  one rebuild on its first nf-mitoreport run.
