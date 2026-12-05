version 1.0
## Copyright CMG@KIGM, Ales Maver
##
## Version tracking for annotation databases.
##
## CollectDatabaseVersions inspects the database files a workflow actually used and reports,
## for each of them, a version plus a content fingerprint. The report is returned both as a
## JSON file and as a String output, so the portal can read it straight from Cromwell metadata
## (no access to the result files needed) and store it with the analysis.
##
## Where a version comes from, in order of preference:
##   1. manifest - VERSIONS.json kept next to the databases (see common/versions/db_manifest.py),
##                 used only while its recorded fingerprint still matches the file
##   2. header   - a VCF header line such as ##fileDate (ClinVar) or ##source / ##version
##   3. filename - a version embedded in the file name (gnomad.exomes.r2.1.1..., dbNSFP4..., v2)
##   4. fingerprint - nothing better: the version is "unversioned-<fingerprint>", so a changed
##                 file still shows up as a new version
##
## The fingerprint is size + SHA-256 of the first MiB. It is cheap on 100+ GB files, survives
## copies and hard links (unlike mtime), and changes when a release changes the header.

task CollectDatabaseVersions {
  input {
    # Parallel arrays: database_names[i] is the logical name (usually the workflow input
    # name, e.g. "ClinVar_vcf") of database_files[i].
    Array[String] database_names
    Array[File] database_files
    File? database_versions_manifest
    String workflow_name = "AnnotateVCF"
    String docker = "python:3.11-slim"
  }

  parameter_meta {
    database_files: {localization_optional: true}
  }

  command <<<
    set -euo pipefail
    # Localised paths are only known inside the command, so the lists are written here.
    printf '%s\n' ~{sep=" " database_names} > names.txt
    printf '%s\n' ~{sep=" " database_files} > paths.txt
    python3 - names.txt paths.txt "~{default='' database_versions_manifest}" "~{workflow_name}" <<'PYEOF'
import datetime, gzip, hashlib, json, os, re, sys

names_file, paths_file, manifest_path, workflow_name = sys.argv[1:5]
names = [l.rstrip("\n") for l in open(names_file) if l.strip()]
paths = [l.rstrip("\n") for l in open(paths_file) if l.strip()]
if len(names) != len(paths):
    sys.exit("database_names and database_files differ in length: %d vs %d" % (len(names), len(paths)))

manifest = {}
if manifest_path and os.path.exists(manifest_path):
    try:
        manifest = json.load(open(manifest_path)).get("databases", {})
    except Exception as e:
        print("WARNING: cannot read manifest %s: %s" % (manifest_path, e), file=sys.stderr)

HEADER_KEYS = ("fileDate", "source", "version", "reference", "dbSNP_BUILD_ID", "release", "VEP")
FILENAME_PATTERNS = [
    re.compile(r"(?:^|[._-])r(\d+(?:\.\d+)+)(?=[._-])", re.I),       # gnomad...r2.1.1.sites
    re.compile(r"(?:^|[._-])v(\d+(?:\.\d+)*(?:[a-z](?![a-z]))?)(?=[._-]|$)", re.I),  # gnomAD_v4_, blacklist.v2.
    re.compile(r"(?:dbNSFP|dbscSNV|dbSNP|exomiser-cli-)(\d+(?:\.\d+)*(?:[a-z](?![a-z]))?)", re.I),
    re.compile(r"(?<!\d)(20\d\d[-_]?\d\d[-_]?\d\d)(?!\d)"),           # dated file names
]


def fingerprint(path):
    size = os.path.getsize(path)
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        h.update(fh.read(1 << 20))
    return "%d:%s" % (size, h.hexdigest()[:16]), size


def read_header(path, max_lines=2000):
    """'##key=value' lines from a (b)gzipped or plain text file; stops at the first data line."""
    found = {}
    opener = gzip.open if path.endswith((".gz", ".bgz")) else open
    try:
        with opener(path, "rt", errors="replace") as fh:
            for i, line in enumerate(fh):
                if i >= max_lines or not line.startswith("#"):
                    break
                m = re.match(r"##([A-Za-z_]+)=(.*)", line.rstrip("\n"))
                if m and m.group(1) in HEADER_KEYS and m.group(1) not in found:
                    found[m.group(1)] = m.group(2)[:300]
    except Exception as e:
        found["_error"] = str(e)[:200]
    return found


def from_filename(path):
    base = os.path.basename(path)
    for pat in FILENAME_PATTERNS:
        m = pat.search(base)
        if m:
            return m.group(1)
    return None


def logical_name(name):
    return re.sub(r"_(vcf|bed|file)$", "", name, flags=re.I)


entries = []
for name, path in zip(names, paths):
    real = os.path.realpath(path)
    entry = {"input": name, "name": logical_name(name), "file_name": os.path.basename(real), "path": real}
    try:
        entry["fingerprint"], entry["size"] = fingerprint(path)
        entry["mtime"] = datetime.datetime.utcfromtimestamp(os.path.getmtime(path)).strftime("%Y-%m-%dT%H:%M:%SZ")
    except OSError as e:
        entry["error"] = "cannot read file: %s" % e
        entries.append(entry)
        continue

    header = read_header(path)
    if header:
        entry["header"] = header

    m = manifest.get(name) or manifest.get(entry["name"])
    if m and m.get("fingerprint") and m["fingerprint"] != entry["fingerprint"]:
        entry["manifest_stale"] = True   # file changed since the manifest was written
        m = None
    if m and m.get("version"):
        entry.update(version=str(m["version"]), version_source="manifest")
        for k in ("release_date", "source_url", "build", "notes"):
            if m.get(k):
                entry[k] = m[k]
    elif header.get("fileDate"):
        entry.update(version=header["fileDate"], version_source="header:fileDate", release_date=header["fileDate"])
    elif header.get("version"):
        entry.update(version=header["version"], version_source="header:version")
    elif from_filename(real) or from_filename(path):
        entry.update(version=from_filename(real) or from_filename(path), version_source="filename")
    else:
        entry.update(version="unversioned-" + entry["fingerprint"].split(":")[1][:8], version_source="fingerprint")
    entries.append(entry)

report = {
    "schema": 1,
    "kind": "database_versions",
    "workflow": workflow_name,
    "collected_at": datetime.datetime.utcnow().strftime("%Y-%m-%dT%H:%M:%SZ"),
    "databases": entries,
}
with open("database_versions.json", "w") as out:
    json.dump(report, out, indent=1, sort_keys=True)
# Compact single-line copy for the String output.
with open("database_versions.min.json", "w") as out:
    json.dump(report, out, separators=(",", ":"), sort_keys=True)
for e in entries:
    print("%-28s %-24s %s" % (e["name"], e.get("version", "?"), e.get("version_source", e.get("error", ""))))
PYEOF
  >>>

  runtime {
    docker: docker
    cpu: 1
    memory: "1 GB"
    maxRetries: 1
  }

  output {
    File database_versions_file = "database_versions.json"
    String database_versions = read_string("database_versions.min.json")
  }
}
