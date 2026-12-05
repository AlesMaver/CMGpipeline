#!/usr/bin/env python3
"""Maintain VERSIONS.json, the version manifest kept in an annotation database root.

CollectDatabaseVersions (CollectVersions.wdl) reads this manifest. An entry is trusted only while
its fingerprint matches the file, so a database that is replaced without updating the manifest
falls back to header/file-name detection instead of reporting a stale version.

Run this whenever a database is downloaded or rebuilt:

  db_manifest.py set   ROOT ClinVar_vcf ClinVar/clinvar.hg19.vcf.gz --version 2026-11-30 \
                       --source-url https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh37/clinvar.vcf.gz
  db_manifest.py show  ROOT
  db_manifest.py check ROOT        # exit 1 if any entry no longer matches its file

ROOT is the database directory (e.g. .../VariantAnnotationPipeline_databases). Entry names are
the workflow input names (ClinVar_vcf, GnomAD4_exomes_vcf, dbNSFP, ...). Python 3.6+, stdlib only.
"""
import argparse
import datetime
import hashlib
import json
import os
import sys
import tempfile

MANIFEST = "VERSIONS.json"


def fingerprint(path):
    """size + SHA-256 of the first MiB; must match CollectVersions.wdl."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        h.update(fh.read(1 << 20))
    return "%d:%s" % (os.path.getsize(path), h.hexdigest()[:16])


def load(root):
    path = os.path.join(root, MANIFEST)
    if not os.path.exists(path):
        return {"schema": 1, "databases": {}}
    with open(path) as fh:
        return json.load(fh)


def save(root, data):
    # Atomic replace: workflows may read the manifest while it is being written.
    fd, tmp = tempfile.mkstemp(dir=root, prefix=".VERSIONS.", suffix=".json")
    with os.fdopen(fd, "w") as fh:
        json.dump(data, fh, indent=2, sort_keys=True)
        fh.write("\n")
    os.chmod(tmp, 0o664)
    os.replace(tmp, os.path.join(root, MANIFEST))


def cmd_set(a):
    data = load(a.root)
    full = os.path.join(a.root, a.file)
    entry = dict(data["databases"].get(a.name, {}))
    history = entry.pop("history", [])
    if entry.get("version"):
        history.insert(0, {k: entry[k] for k in ("version", "fingerprint", "updated") if k in entry})
    entry.update(
        file=a.file,
        version=a.version,
        fingerprint=fingerprint(full),
        updated=datetime.datetime.utcnow().strftime("%Y-%m-%dT%H:%M:%SZ"),
    )
    for key in ("release_date", "source_url", "build", "notes"):
        value = getattr(a, key)
        if value:
            entry[key] = value
    entry["history"] = history[:20]
    data["databases"][a.name] = entry
    save(a.root, data)
    print("%s -> %s (%s)" % (a.name, a.version, entry["fingerprint"]))


def cmd_show(a):
    for name, e in sorted(load(a.root)["databases"].items()):
        print("%-26s %-22s %-12s %s" % (name, e.get("version"), e.get("release_date", ""), e.get("file")))


def cmd_check(a):
    bad = 0
    for name, e in sorted(load(a.root)["databases"].items()):
        full = os.path.join(a.root, e.get("file", ""))
        if not os.path.exists(full):
            state, bad = "MISSING", bad + 1
        elif fingerprint(full) != e.get("fingerprint"):
            state, bad = "STALE (file changed, manifest not updated)", bad + 1
        else:
            state = "ok"
        print("%-26s %-22s %s" % (name, e.get("version"), state))
    return 1 if bad else 0


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd")
    s = sub.add_parser("set", help="record the version of one database file")
    s.add_argument("root")
    s.add_argument("name", help="workflow input name, e.g. ClinVar_vcf")
    s.add_argument("file", help="path relative to ROOT")
    s.add_argument("--version", required=True)
    s.add_argument("--release-date")
    s.add_argument("--source-url")
    s.add_argument("--build", help="genome build, e.g. GRCh37")
    s.add_argument("--notes")
    s.set_defaults(func=cmd_set)
    for name, func in (("show", cmd_show), ("check", cmd_check)):
        q = sub.add_parser(name)
        q.add_argument("root")
        q.set_defaults(func=func)
    a = p.parse_args(argv)
    if not getattr(a, "func", None):
        p.print_help()
        return 2
    return a.func(a) or 0


if __name__ == "__main__":
    sys.exit(main())
