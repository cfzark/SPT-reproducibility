"""Rebuild the two complete-case model tables from the four public annotation files."""
import csv
import gzip
import hashlib
import io
import sys
from pathlib import Path

if len(sys.argv) != 3:
    raise SystemExit("Usage: python clinical/prepare_data.py RAW_DIRECTORY OUTPUT_DIRECTORY")
raw, out = map(Path, sys.argv[1:])
release_data = Path(__file__).resolve().parents[1] / "data"
columns = ["id", "age", "size", "node", "grade", "er", "pr", "her2", "Y", "delta"]
tables = {}


def hashes(name):
    with (release_data / name).open(encoding="utf-8", newline="") as stream:
        return {r["file"]: r["sha256"] for r in csv.DictReader(stream)}


def file_sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


for name, expected in hashes("raw_input_hashes.csv").items():
    path = raw / name
    if not path.is_file():
        raise SystemExit(f"Missing input {name}. See data/README.md for download links.")
    if file_sha256(path) != expected:
        print(f"Raw checksum differs for {name}. Checking the regenerated tables against the study hashes.", file=sys.stderr)
expected_tables = hashes("analysis_input_hashes.csv")


def clinical_file(name):
    with (raw / name).open(encoding="utf-8") as stream:
        return list(csv.DictReader((s for s in stream if not s.startswith("#")), delimiter="\t"))


def positive(value):
    return value not in ("", "NA") and float(value) > 0


def save(cohort, rows, expected):
    assert len(rows) == len({r[0] for r in rows}) == expected
    name = cohort + ".csv"
    stream = io.StringIO(newline="")
    writer = csv.writer(stream)
    writer.writerow(columns)
    writer.writerows(rows)
    content = stream.getvalue().encode("utf-8")
    if hashlib.sha256(content).hexdigest() != expected_tables[name]:
        raise SystemExit(f"{name} differs from the study input. Check the original data versions before using the split map.")
    tables[name] = content


samples = {r["PATIENT_ID"]: r for r in clinical_file("data_clinical_sample.txt")}
rows = []
for patient in clinical_file("data_clinical_patient.txt"):
    pid = patient["PATIENT_ID"]
    sample = samples[pid]
    age, size, months = patient["AGE_AT_DIAGNOSIS"], sample["TUMOR_SIZE"], patient["OS_MONTHS"]
    nodes, grade = patient["LYMPH_NODES_EXAMINED_POSITIVE"], sample["GRADE"]
    status = patient["OS_STATUS"]
    receptors = [sample[k] for k in ("ER_STATUS", "PR_STATUS", "HER2_STATUS")]
    if not all(positive(v) for v in (age, size, months)) or grade not in ("1", "2", "3"):
        continue
    if nodes in ("NA", "") or int(nodes) < 0 or status not in ("1:DECEASED", "0:LIVING"):
        continue
    if not all(v in ("Positive", "Negative") for v in receptors):
        continue
    group = "0" if int(nodes) == 0 else "1-3" if int(nodes) <= 3 else "4+"
    rows.append([pid, float(age), float(size), group, grade, *[int(v=="Positive") for v in receptors],
                 float(months), int(status=="1:DECEASED")])
save("METABRIC", rows, 1815)

rows = []
groups = {"NodeNegative": "0", "1to3": "1-3", "4toX": "4+"}
for platform in ("GPL11154", "GPL18573"):
    fields = {}
    with gzip.open(raw / f"GSE96058-{platform}_series_matrix.txt.gz", "rt", encoding="utf-8") as stream:
        for r in csv.reader(stream, delimiter="\t"):
            if not r:
                continue
            if r[0] == "!series_matrix_table_begin":
                break
            if r[0] == "!Sample_title":
                fields["id"] = r[1:]
            if r[0] == "!Sample_characteristics_ch1":
                key = r[1].partition(": ")[0]
                fields[key] = [x.partition(": ")[2] for x in r[1:]]
    for values in zip(*fields.values(), strict=True):
        r = dict(zip(fields, values))
        age, size, days = [r[k] for k in ("age at diagnosis", "tumor size", "overall survival days")]
        receptors = [r[k] for k in ("er status", "pgr status", "her2 status")]
        grade, event, group = r["nhg"], r["overall survival event"], r["lymph node group"]
        if r["id"].endswith("repl") or not all(positive(v) for v in (age,size,days)):
            continue
        if grade not in ("G1","G2","G3") or event not in ("0","1") or group not in groups:
            continue
        if all(v in ("0","1") for v in receptors):
            rows.append([r["id"],float(age),float(size),groups[group],grade[1],*receptors,float(days)/30.4375,event])
save("SCAN-B", rows, 2648)

out.mkdir(exist_ok=True, parents=True)
for name, content in tables.items():
    (out / name).write_bytes(content)
    print(f"Verified and wrote {out / name}")
