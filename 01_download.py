#!/usr/bin/env python3
"""Fresh, open GDC inputs. Standard library only; no access token required."""
import argparse
import csv
import datetime
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from urllib.request import Request, urlopen

API = "https://api.gdc.cancer.gov"

def request_json(endpoint, payload=None):
    last = None
    for attempt in range(5):
        try:
            body = None if payload is None else json.dumps(payload).encode()
            req = Request(API + endpoint, data=body,
                          headers={"Content-Type": "application/json",
                                   "User-Agent": "QBIO490-LUAD-step4"})
            with urlopen(req, timeout=180) as response:
                return json.load(response)
        except Exception as error:
            last = error
            if attempt < 4:
                time.sleep(min(5 * 2**attempt, 30))
    raise RuntimeError("GDC request failed: {}: {}".format(endpoint, last))

def eq(field, value):
    return {"op": "in", "content": {"field": field, "value": [value]}}

def search(endpoint, filters, fields, expand=""):
    hits, offset = [], 0
    while True:
        payload = {"filters": {"op": "and", "content": filters},
                   "fields": fields, "format": "JSON", "size": 500,
                   "from": offset, "sort": ("file_id:asc" if endpoint == "files"
                                               else "case_id:asc")}
        if expand:
            payload["expand"] = expand
        answer = request_json("/" + endpoint, payload)["data"]
        batch = answer["hits"]
        hits.extend(batch)
        offset += len(batch)
        if offset >= answer["pagination"]["total"]:
            return hits
        if not batch:
            raise RuntimeError("GDC pagination ended before the reported total")

def tsv(path, rows, fields):
    with open(str(path), "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)

def write_json(path, obj):
    with open(str(path), "w") as handle:
        json.dump(obj, handle, indent=2, sort_keys=True)

def one_value(values):
    values = {str(v).strip() for v in values if v is not None
              and str(v).strip().lower() not in ("", "not reported", "unknown",
                                                    "not available", "--")}
    return next(iter(values)) if len(values) == 1 else ""

def nodal_group(value):
    value = re.sub(r"\s+", "", str(value or "").upper())
    value = re.sub(r"^PN", "N", value)
    if value == "N0":
        return "N0"
    if re.match(r"^N[123](?:[ABC]|MI)?$", value):
        return "Nplus"
    return ""

def clinical_row(case):
    diagnoses = case.get("diagnoses") or []
    raw = sorted({str(d["ajcc_pathologic_n"]) for d in diagnoses
                  if d.get("ajcc_pathologic_n") is not None})
    groups = {nodal_group(v) for v in raw} - {""}
    group = next(iter(groups)) if len(groups) == 1 else ""
    age = one_value(d.get("age_at_diagnosis") for d in diagnoses)
    try:
        age = float(age) / 365.25
    except (ValueError, TypeError):
        age = ""
    demo = case.get("demographic") or {}
    if isinstance(demo, list):
        demo = demo[0] if len(demo) == 1 else {}
    sex = one_value([demo.get("gender")])
    smoke = one_value(x.get("tobacco_smoking_status")
                      for x in (case.get("exposures") or []))
    return {"patient_id": case["submitter_id"], "nodal_group": group,
            "raw_pathologic_n": ";".join(raw), "age": age,
            "sex": sex, "smoking": smoke,
            "nodal_reason": ("conflicting_nodal_groups" if len(groups) > 1
                             else "unknown_nodal_status" if not group else "known")}

def file_row(hit, assay):
    cases = hit.get("cases") or []
    if len(cases) != 1:
        raise ValueError("File does not identify exactly one case: " + hit["file_id"])
    case = cases[0]
    keys = set()
    for sample in case.get("samples", []):
        if sample.get("sample_type") != "Primary Tumor":
            continue
        names = [sample.get("submitter_id", "")]
        for portion in sample.get("portions", []):
            for analyte in portion.get("analytes", []):
                names.extend(a.get("submitter_id", "")
                             for a in analyte.get("aliquots", []))
        for name in names:
            match = re.match(r"^(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-01[A-Z])(?:$|-)",
                             str(name).upper())
            if match:
                keys.add(match.group(1))
    if len(keys) != 1:
        raise ValueError("Ambiguous primary sample/vial for file {}: {}".format(
            hit["file_id"], sorted(keys)))
    key = next(iter(keys))
    if key[:12] != case["submitter_id"]:
        raise ValueError("File sample and case IDs disagree")
    name = hit["file_name"]
    if Path(name).name != name:
        raise ValueError("Unexpected GDC filename")
    return {"assay": assay, "patient_id": key[:12], "sample_key": key,
            "file_id": hit["file_id"], "file_name": name,
            "md5sum": hit["md5sum"], "file_size": hit["file_size"],
            "workflow": hit.get("analysis", {}).get("workflow_type", ""),
            "local_path": str(Path("data") / assay / hit["file_id"] / name)}

def select_pairs(methylation, rna, clinical):
    def first_files(rows):
        chosen = {}
        for row in sorted(rows, key=lambda r: (r["file_name"], r["file_id"])):
            chosen.setdefault(row["sample_key"], row)
        return chosen
    meth, expr = first_files(methylation), first_files(rna)
    common = sorted(set(meth) & set(expr))
    patient_key = {}
    for key in common:
        patient_key.setdefault(key[:12], key)
    cohort, selected, audit = [], [], []
    for row in sorted(clinical, key=lambda r: r["patient_id"]):
        pid = row["patient_id"]
        key = patient_key.get(pid)
        reason = row["nodal_reason"] if not row["nodal_group"] else (
            "included" if key else "no_exact_primary_vial_pair")
        entry = dict(row, sample_key=key or "", inclusion=reason)
        audit.append(entry)
        if reason == "included":
            cohort.append(entry)
            selected.extend([meth[key], expr[key]])
    return cohort, selected, audit

def md5_file(path):
    digest = hashlib.md5()
    with open(str(path), "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()

def fetch_file(root, row):
    target = root / row["local_path"]
    target.parent.mkdir(parents=True, exist_ok=True)
    if target.exists() and target.stat().st_size == int(row["file_size"]):
        if md5_file(target) == row["md5sum"]:
            return "VERIFIED " + row["file_id"]
    partial = Path(str(target) + ".part")
    last = None
    for attempt in range(5):
        try:
            req = Request(API + "/data/" + row["file_id"],
                          headers={"User-Agent": "QBIO490-LUAD-step4"})
            with urlopen(req, timeout=300) as source, open(str(partial), "wb") as out:
                shutil.copyfileobj(source, out, 1024 * 1024)
            if partial.stat().st_size != int(row["file_size"]) or (
                    md5_file(partial) != row["md5sum"]):
                raise ValueError("File size or MD5 mismatch")
            os.replace(str(partial), str(target))
            return "DOWNLOADED " + row["file_id"]
        except Exception as error:
            last = error
            if attempt < 4:
                time.sleep(min(5 * 2**attempt, 30))
    raise RuntimeError("Download failed for {}: {}".format(row["file_id"], last))

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--metadata-only", action="store_true")
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    os.chdir(str(root))
    cfg = json.loads((root / "config.json").read_text())
    meta = root / "metadata"; meta.mkdir(exist_ok=True)
    config_hash = hashlib.sha256((root / "config.json").read_bytes()).hexdigest()
    snapshot = meta / "selection_snapshot.json"
    if snapshot.exists():
        frozen = json.loads(snapshot.read_text())
        if frozen["config_sha256"] != config_hash:
            raise ValueError("Config changed. Use a new project copy/output directory; "
                             "do not overwrite the frozen cohort.")
        cohort, selected = frozen["cohort"], frozen["selected_files"]
    else:
        status = request_json("/status")
        write_json(meta / "gdc_status.json", status)
        project = cfg["project"]
        case_hits = search("cases", [eq("project.project_id", project)],
                           "case_id,submitter_id,diagnoses.ajcc_pathologic_n,"
                           "diagnoses.age_at_diagnosis,demographic.gender,"
                           "exposures.tobacco_smoking_status",
                           "diagnoses,demographic,exposures")
        write_json(meta / "clinical_raw.json", case_hits)
        clinical = [clinical_row(c) for c in case_hits]
        if len({r["patient_id"] for r in clinical}) != len(clinical):
            raise ValueError("Clinical case IDs are not unique")
        base = [eq("cases.project.project_id", project), eq("access", "open"),
                eq("cases.samples.sample_type", "Primary Tumor")]
        fields = ("file_id,file_name,md5sum,file_size,analysis.workflow_type,"
                  "cases.submitter_id,cases.samples.submitter_id,"
                  "cases.samples.sample_type,"
                  "cases.samples.portions.analytes.aliquots.submitter_id")
        mh = search("files", base + [eq("data_category", "DNA Methylation"),
                    eq("data_type", "Methylation Beta Value"),
                    eq("platform", "Illumina Human Methylation 450")], fields)
        rh = search("files", base + [eq("data_category", "Transcriptome Profiling"),
                    eq("data_type", "Gene Expression Quantification"),
                    eq("analysis.workflow_type", "STAR - Counts")], fields)
        write_json(meta / "all_methylation_files.json", mh)
        write_json(meta / "all_rna_files.json", rh)
        if not mh or not rh:
            raise ValueError("No matching open GDC files; inspect metadata and GDC schema")
        workflows = sorted({h.get("analysis", {}).get("workflow_type", "") for h in mh})
        wanted = cfg["methylation_workflow"]
        if wanted == "auto":
            sesame = [w for w in workflows if "sesame" in w.lower()]
            if len(sesame) == 1:
                wanted = sesame[0]
            elif len(workflows) == 1:
                wanted = workflows[0]
            else:
                raise ValueError("Set methylation_workflow to ONE of: " + str(workflows))
        mh = [h for h in mh if h.get("analysis", {}).get("workflow_type", "") == wanted]
        if not mh:
            raise ValueError("Requested methylation workflow was not found")
        methylation = [file_row(h, "methylation") for h in mh]
        rna = [file_row(h, "rna") for h in rh]
        cohort, selected, audit = select_pairs(methylation, rna, clinical)
        tsv(meta / "cohort_selection_audit.tsv", audit,
            ["patient_id", "sample_key", "raw_pathologic_n", "nodal_group", "inclusion"])
        for group in ["N0", "Nplus"]:
            if sum(r["nodal_group"] == group for r in cohort) < cfg["min_group_n"]:
                raise ValueError("Insufficient matched patients in " + group)
        tsv(meta / "all_file_records.tsv", methylation + rna,
            ["assay", "patient_id", "sample_key", "file_id", "file_name", "workflow"])
        frozen = {"date_utc": datetime.datetime.utcnow().isoformat()+"Z",
                  "config_sha256": config_hash, "methylation_workflow": wanted,
                  "cohort": cohort, "selected_files": selected}
        write_json(snapshot, frozen)
    tsv(meta / "cohort.tsv", cohort, ["patient_id", "sample_key", "nodal_group",
        "raw_pathologic_n", "age", "sex", "smoking"])
    tsv(meta / "selected_files.tsv", selected, ["assay", "patient_id", "sample_key",
        "file_id", "file_name", "md5sum", "file_size", "workflow", "local_path"])
    total = sum(int(r["file_size"]) for r in selected)
    print("Matched patients:", len(cohort), "; N0:",
          sum(r["nodal_group"] == "N0" for r in cohort), "; N+:",
          sum(r["nodal_group"] == "Nplus" for r in cohort), flush=True)
    print("Selected download: {:.2f} GiB; {} files".format(total/2**30, len(selected)),
          flush=True)
    if args.metadata_only:
        return
    free = shutil.disk_usage(str(root)).free
    if free < total * 2 + 5 * 2**30:
        raise ValueError("Insufficient filesystem free space for inputs and outputs")
    with ThreadPoolExecutor(max_workers=int(cfg["download_workers"])) as pool:
        for msg in pool.map(lambda row: fetch_file(root, row), selected):
            print(msg, flush=True)
    write_json(meta / "download_complete.json", {"files": len(selected),
               "config_sha256": config_hash, "verified": True})
    print("Download and checksum validation complete", flush=True)

if __name__ == "__main__":
    main()
