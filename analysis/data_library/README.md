# Local nanobody data library

The user authorized acquisition for noncommercial research on 22 November 2026.
The library lives at `data_library/` in this project, outside Git. Source code,
tests and documentation live here. No downloaded code is executed.

**Current progress:** open [the live acquisition report](../../data_library/STATUS.md).
Transfers and indexing run locally in the background. A collection is available
only when its files are verified; catalog entries alone are not acquisitions.
The initial queue is approximately 146.5 GB of provider files, before derived
tables. This is a checked set of accessible releases, not an exhaustive claim
about every nanobody repository worldwide.

## Storage and provenance

- `objects/sha256/`: immutable provider bytes, addressed by their SHA256 checksum.
- `raw/<resource>/<release>/`: readable source paths, hard-linked to the objects.
  Identical files share disk storage. The two paths are not two backups.
- `catalog/library.sqlite`: transactional download, checksum, license, study,
  validation-role and derived-table ledger. `files.json` is its portable export.
- `derived/oas-core-v1/`: Zstandard-compressed Parquet tables. Processing streams
  bounded batches; it never loads the complete collection into RAM. Each row
  retains its source file and row number. Full native nucleotide sequence,
  amino-acid sequence, complete CDR3 and insertion-aware numbering are retained.
- `derived/curated-v1/`: compact native records, sequence hashes and a separate
  long table of explicitly identified measurements. Equivalent CSV/XLSX exports
  and subset/all sequence exports are represented once in default curated views.
- `catalog/analysis.duckdb`: small query catalog over the Parquet files; it does
  not copy the full corpus. INDI2 views wait for every active Delta file to arrive.
- `staging/`: resumable partial files. A process lock prevents two transfers from
  touching one partial. Temporary signed connector URLs are deleted after use.
- `quarantine/`: rejected or inconsistent snapshots, excluded from analysis.

Transfers preserve at least 150 GiB free disk space. They compare published byte
counts and provider checksums when supplied, compute SHA256 for every completed
file, and rename only completed files into the raw store. HTTP gzip transfer
encoding is preserved so a compressed download does not silently become a plain
text file. Network interruptions can resume; ignored Range requests restart safely.

## Analysis boundaries

An identical sequence can occur in many studies, libraries, donors and assays.
Sequence hashes connect those observations; they do not delete provenance or
turn duplicate database entries into independent observations. Native nucleotide
hashes remain distinct from amino-acid hashes. Missing donor labels remain missing.

The twelve additional OAS-nano studies are labelled as candidate held-out sources.
Downloading, schema checks and row counting do not test their associations.
Discovery analyses should use the previously analyzed studies by default. Before
validation, freeze hypotheses, map donor/selection metadata and audit shared clones.

Experimental measurements, predictions, engineered/synthetic collections and
natural repertoires retain their separate source identities. Binding affinity,
melting temperature and expression are different outcomes. Predictor confidence
is not a measured folding probability. Preserve assay conditions and missingness.

Delta/Parquet snapshots must be interpreted using their transaction logs. A glob
over every historical data shard can count removed files twice. Archives retain
the logs and released source files so active snapshots can be reconstructed.
The reader currently supports complete version-zero-forward JSON histories and
fails closed on missing history, deletion vectors or unsupported column mapping.
Partitioned BioProject values are restored when reading INDI2 tables.

The curated measurement table currently contains 1,374 apparent melting-temperature
observations, 203 expression-yield observations and 107 refolding percentages from
the acquired NbThermo/NanoMelt snapshots. These are **not independent sequence
counts**: NanoMelt reuses published data, including NbThermo. Source IDs, methods,
units, original values, references and context are preserved. Censored values or
ranges are not silently converted to a single numeric value. Other assay tables
remain available with their native fields; predicted ANDD affinities and TNP
computed descriptors must be distinguished from experimental measurements.

UniProt and NCBI title searches supply additional **candidate** records, not a
validated VHH-only collection. The native protein/nucleotide record types remain
separate; nucleotide sequences are never treated as amino-acid sequences.

## Access scope

Acquire current freely downloadable VHH releases and relevant public supplements,
including qualifying noncommercial collections. General archives are restricted
to relevant VHH records or accession-linked source data; this is not a download
of all of GenBank, PDB, SRA or UniProt. Older releases are retained when already
present, but are not pooled as additional observations. VNAR and conventional
antibody records supplied in mixed collections stay separately labelled.

The user subsequently requested original sequencing reads too. All 274 ENA FASTQ
files for 140 runs in the OAS/INDI2 inventory are queued: 59.94 GB, with published
MD5 checksums and study/sample/experiment links. A separate NatiNb deposit adds
6.99 GB, primarily provider-merged reads. SRA copies of those same reads are not
also downloaded. ENA native run metadata and the exact acquisition manifest are
retained in `catalog/ena/` and `catalog/original_reads_manifest.json`.
One regenerated file, `ERR668436_2.fastq.gz`, is truncated at the provider despite
the larger size in ENA metadata. Its original submitted BAM was acquired instead
and passed ENA's published MD5 checksum. The broken FASTQ remains explicitly
unavailable; no truncated file is accepted as valid. The recovery is recorded in
`catalog/raw_read_recovery.json`. All 227 other pending ENA files checked by HEAD
matched their published byte counts.

The current snapshots include 4,913 PLAbDab-nano entries (VHH and VNAR), 726
NanoSaurus entries with a complete metadata-to-FASTA coverage check, 640 main and
83 external-test NanoMelt observations, and 548 native NbThermo records. Original
ASD VHH data, five NanoLAS exports, AVIDbase, TNP, Thera-SAbDab, ANDD, SAbDab2,
NAStructuralDB and CoV-AbDab releases are registered; use the live report to see
which large coordinate archives have finished.

### Remaining access limits

- [ABCD](https://web.expasy.org/abcd/faq.html): its full export requires contacting
  the maintainers. A local index of 10,583 public nanobody search hits is saved;
  the corresponding full sequence database has not been acquired. No request
  was sent on the user's behalf.
- sdAb-DB and iCAN: their published services could not be reached during checks.
- MO-IISA: the public repository and publisher PDF supplement were acquired;
  a reusable 2,053-row sequence table was not located in those files.
- TNP: the public release does not provide all proprietary candidate sequences.
- MaveDB: no specific public VHH score set was verified, so none is counted here.
- CoV-AbDab's old homology-model/tracked-dataset links and Thera-SAbDab's
  no-sequence exports returned 404. These are explicit access gaps. The CoV-AbDab
  structure URL serves an uncompressed TAR despite its `.tar.gz` name and HTTP
  gzip label; the archive checker validates its actual format.
- abYsis is licensed software, not a verified extra source of free VHH data.
  NaturalAntibody collections are acquired under the stated noncommercial scope;
  commercial licensing would be a separate provider agreement.

Noncommercial use does not erase dataset-specific conditions. Licenses remain
attached to each source. SNAC-DB has additional reserved mining/AI rights and is
an archive-only resource pending clarification of those uses. No data is uploaded
to external prediction services, redistributed or pushed to GitHub.

The Sasen external disk was not mounted during setup. This local library is not
yet an independent backup. Back up the raw object store, source paths and catalog
together to another disk; derived tables are reproducible and lower priority.
Use a backup method that preserves hard links, or copy only the object store and
catalog and reconstruct source links. A checksum validates integrity, not backup.

## Operations

Run from the project root in `.venv`:

```sh
.venv/bin/python analysis/data_library/library.py report
.venv/bin/python analysis/data_library/library.py download --source oas_nano --workers 4
.venv/bin/python analysis/data_library/library.py download --source indi2 --public-drive --workers 8
.venv/bin/python analysis/data_library/index_oas.py --watch --workers 2
.venv/bin/python analysis/data_library/index_curated.py
.venv/bin/python analysis/data_library/query_library.py
.venv/bin/python analysis/data_library/audit_library.py
.venv/bin/python -m pytest -q analysis/data_library/test_library.py
```

Completed files are skipped. The per-file lock also protects overlapping worker
queues. Source manifests and logs are in `data_library/catalog/`. Download failures
remain explicit; a catalog entry is not counted as a downloaded dataset.

The running `maintain_library.py` batch observes the initial download workers,
updates the report, retries unfinished transfers in up to three recovery passes,
finishes both indexers, and checks the final files. It reports unresolved errors
instead of declaring success. If the Mac or process stops, resume the catalog with:

Within a transfer, the retry budget resets when the saved partial grows. A large
file is therefore not abandoned merely because a server cuts several connections
short. Four consecutive attempts without progress return an explicit error for
the recovery pass. A temporary AC-power sleep hold is attached to the current
batch and ends when it exits; closing the lid or losing network access may still
interrupt work.

```sh
.venv/bin/python analysis/data_library/maintain_library.py
```

Example queries, after refreshing the query catalog:

```sh
.venv/bin/python analysis/data_library/query_library.py --sql 'SELECT study_accession, count(*) AS observations FROM discovery_observations GROUP BY study_accession'
.venv/bin/python analysis/data_library/query_library.py --sql 'SELECT endpoint, unit, count(*) AS observations FROM curated_measured_assays GROUP BY endpoint, unit'
```

`held_out_candidates` is an explicit separate view. Neither view establishes
clone independence. `oas_all_observations` is available for inventory work, but
should not be the default input for discovering and then validating the same
hypotheses. All new associations still need the study/germline/clone controls.
