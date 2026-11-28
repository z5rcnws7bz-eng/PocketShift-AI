# Pilot decisions and deviations

- The first release audits official annotation and fold metadata. It downloads
  BACE1 coordinates only. Benchmark-wide coordinates, label mapping,
  sequence/structure family controls and baseline reproduction remain pending.
- The OSF dataset README describes a `splits.json` file. The published
  partition manifest at the verified location is `folds.json`. The pilot
  uses its unmodified memberships and records the file digest.
- The BACE1 pair is a crystallography and coordinate-mapping pilot.
  Crypticity criteria are still to be approved.
- The official annotation archive includes held-out labels alongside train
  labels. Byte-level hashing verifies the archive, while the pilot audit only
  uses metadata. Physical separation of test labels remains pending.
