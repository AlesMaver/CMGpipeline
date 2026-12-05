# Version tracking

Records which annotation database releases (and, through Cromwell metadata, which docker images)
an analysis used, so the CMG portal can store them with the analysis.

## Pieces

- `CollectVersions.wdl`, task `CollectDatabaseVersions`: given database names and files, reports
  for each one a version and a fingerprint (size + SHA-256 of the first MiB). The version comes
  from `VERSIONS.json` (while its fingerprint still matches), then the VCF header (`##fileDate`,
  `##version`), then the file name (`r2.1.1`, `_v4_`, `dbNSFP4.4a`), and otherwise
  `unversioned-<fingerprint>`. Outputs `database_versions_file` (JSON) and
  `database_versions` (the same JSON as a String, so it shows up in Cromwell metadata).
- `AnnotationPipeline.wdl` calls it for all its databases. `FastqToVCFPipeline_3.wdl` exposes
  the report as `annotation_database_versions`; `AnnotationAndCreateVariantInterpretationTable.wdl`
  does the same. All three take an optional `database_versions_manifest` input.
- `db_manifest.py`: maintains `VERSIONS.json` in the database root.

## When you update a database

After the new file is in place, record it:

```
common/versions/db_manifest.py set <db_root> GnomAD4_exomes_vcf GnomAD4_exomes/gnomAD_v4_exomes.vcf.gz \
    --version 4.1 --release-date 2024-04-19 --build GRCh37 --source-url https://gnomad.broadinstitute.org/...
common/versions/db_manifest.py check <db_root>     # lists stale or missing entries
```

The entry name is the workflow input name (`ClinVar_vcf`, `dbNSFP`, ...). The portal's ClinVar
update (`app/data/updates/ClinVar.py`) writes its entry itself.

## Portal side

`app/utils/component_versions.py` in CMGportal2 stores what it finds in each successful workflow's
metadata: any `*database_versions` output, the docker image of every call, and a hash of the
submitted WDL.
