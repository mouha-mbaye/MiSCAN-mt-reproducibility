"""Prepare the evaluation locally or execute its label-free package on Kaggle CPU."""
import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import fcntl
import shutil
import struct
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "kaggle_identity"))
from execution import OPTIONS, diagnostics, timed, validate_paf
from verify_inputs import BUNDLE, sha, software, table, write

from artifacts import dump

FASTA = "GRCh38.p14.primary_assembly.nuclear_only.fasta"
INDEX = "GRCh38.p14.primary_assembly.nuclear_only.mmi"
HISTORIC_RSS = 11167596 * 1024
MINIMUM_RAM = HISTORIC_RSS + 1024**3


def timestamp():
    return datetime.now(timezone.utc).isoformat()


def verify_sources(reference_root, binary, rscript):
    contract_file = BUNDLE / "scientific_contract.json"
    contract = json.loads(contract_file.read_text())
    # The host verifies the binary by digest. Its version is queried on Kaggle.
    binary_sha = sha(binary)
    assert binary_sha == contract["minimap2_binary_sha256"]
    r_version = subprocess.check_output([str(rscript), "--vanilla", "-e",
        "cat(as.character(getRversion()), as.character(packageVersion('dplyr')))"], text=True).strip()
    assert r_version == "4.5.1 1.1.4"
    identity = dict(minimap2_version_locked=contract["minimap2_version"],
                    minimap2_binary_sha256=binary_sha, R_version="4.5.1", dplyr_version="1.1.4")
    assert OPTIONS == contract["minimap2_arguments"]
    locked = {r["path"]: r for r in table(BUNDLE / "protected_input_manifest.tsv")
              if r["storage_group"] == "bundle"}
    hashes = {}
    for name in ("scientific_contract.json", "classify_identity.R", "execution.py",
                 "verify_inputs.py", "evaluate_identity.py", "payload/production_expressions.R"):
        actual = sha(BUNDLE / name)
        assert actual == locked[name]["sha256"], name
        hashes[str(BUNDLE / name)] = actual
    for r in contract["source_snapshots"]:
        assert sha(r["source"]) == sha(BUNDLE / r["bundle_path"]) == r["sha256"], r["source"]
        hashes[r["source"]] = r["sha256"]
    for r in contract["producer_extraction"]:
        assert sha(r["source"]) == r["source_sha256"], r["source"]
        hashes[r["source"]] = r["source_sha256"]
    ast_check = r'''
args <- commandArgs(TRUE)
contract <- read.delim(args[[1]], header=FALSE)
snap <- as.list(parse(args[[2]], keep.source=FALSE))
for (i in seq_len(nrow(contract))) {
  expr <- as.list(parse(contract[i,1], keep.source=FALSE))
  pick <- function(e, n) Filter(function(x) is.call(x) &&
    identical(x[[1]], as.name("<-")) && identical(x[[2]], as.name(n)), e)
  a <- pick(expr, contract[i,2]); b <- pick(snap, contract[i,2])
  stopifnot(length(a)==1L, length(b)==1L, identical(a[[1]], b[[1]]))
}
cat(nrow(contract), "production expressions AST-identical\n")
'''
    reference = Path("assets/reference/NC_012920.1.fasta")
    nuclear = contract["nuclear_reference"]
    fasta = reference_root / "GRCh38.p14.primary_assembly.nuclear_only.fasta"
    index = reference_root / "GRCh38.p14.primary_assembly.nuclear_only.mmi"
    for path, count, digest in [(reference, contract["rCRS"]["size_bytes"], contract["rCRS"]["sha256"]),
                                (fasta, nuclear["fasta_size_bytes"], nuclear["fasta_sha256"]),
                                (index, nuclear["index_size_bytes"], nuclear["index_sha256"])]:
        assert path.stat().st_size == count, path
        if path == reference:
            assert sha(path) == digest, path
        hashes[str(path)] = digest
    with index.open("rb") as f:
        assert f.read(4) == b"MMI\x02"
        w, k, bucket, target_count, flags = struct.unpack("<5I", f.read(20))
    assert target_count == nuclear["sequence_count"] == 190
    return contract, identity, hashes, dict(w=w, k=k, buckets=bucket, records=target_count, flags=flags), ast_check


def format_raw(path, raw_fastq, recipes, manifest):
    targets = {r["locus"]: (int(r["start"])-1, int(r["end"]))
               for r in table("assets/regions/mtDNA_targets.tsv")}

    def locus(recipe):
        seqs = recipe["segments"]
        mt = [r for r in seqs if r["accession"] == "NC_012920.1"]
        if mt:
            valid = []
            for name, (a, b) in targets.items():
                end = b + 16569 if b <= a else b
                if all(any(a <= s["start0"]+j and s["end0"]+j <= end for j in (0, 16569, -16569)) for s in mt):
                    valid.append(name)
        else:
            valid = [name for name in targets if all("_"+name+"_" in r["source"].upper() for r in seqs)]
        assert len(valid) == 1, (recipe["id"], valid)
        return valid[0]

    raw = raw_fastq.read_text().splitlines()
    assert len(raw) == 4 * len(manifest) == 204
    rows = []
    for header, seq, plus, q in zip(raw[::4], raw[1::4], raw[2::4], raw[3::4]):
        id = header[1:]
        assert header.startswith("@") and plus == "+" and id in manifest and id in recipes
        assert re.fullmatch(r"[A-Za-z0-9_:.-]+", id) and set(seq) <= set("ACGTN")
        assert len(seq) == len(q) == manifest[id]["raw_length"] and all(33 <= ord(b) <= 126 for b in q)
        rows.append(dict(read_id=id, locus=locus(recipes[id]), sequence=seq,
                         qualities=",".join(str(ord(b)-33) for b in q)))
    assert len(rows) == len({r["read_id"] for r in rows}) == len(recipes) == len(manifest)
    write(path, rows)
    return {r["read_id"]: r["locus"] for r in rows}


def stage(out, name, inputs, action):
    """Resume only a fully validated directory bound to these inputs."""
    final = out / name
    if not final.exists():
        attempts = out / ".attempts"
        attempts.mkdir(exist_ok=True)
        attempt = Path(tempfile.mkdtemp(prefix=name + "-", dir=attempts))
        try:
            command = action(attempt)
            files = {str(p.relative_to(attempt)): sha(p) for p in sorted(attempt.rglob("*")) if p.is_file()}
            assert files and all(not p.is_symlink() for p in attempt.rglob("*"))
            dump(attempt / "complete.json", dict(stage=name, inputs=inputs, outputs=files,
                                                command=command, finished_at_utc=timestamp()))
            attempt.rename(final)
        except Exception as error:
            raise RuntimeError(f"{name} failed. Evidence retained in {attempt}") from error
    record = json.loads((final / "complete.json").read_text())
    assert record["stage"] == name and record["inputs"] == inputs, final
    assert set(record["outputs"]) == {str(p.relative_to(final)) for p in final.rglob("*")
                                     if p.is_file() and p != final / "complete.json"}, final
    assert all(sha(final / p) == digest for p, digest in record["outputs"].items()), final
    return final


def prepare(out, reference_root, rscript, gate_record):
    from gate import CONSTRUCTION, jsonl

    binary = (reference_root / "tools/minimap2").resolve()
    adapter_files = {p.name: sha(p) for p in (Path(__file__), HERE / "native_trim.R",
                     HERE / "artifacts.py", HERE / "gate.py")}
    v1_files = {name: sha(BUNDLE / name) for name in
                ("scientific_contract.json", "protected_input_manifest.tsv",
                 "classify_identity.R", "execution.py", "verify_inputs.py", "evaluate_identity.py")}
    inputs = dict(gate_sha256=sha(out / "g3_preflight.json"), adapters=adapter_files, v1=v1_files)
    assert sys.executable == gate_record["python"]
    for name, expected in gate_record["runner_inputs"].items():
        assert sha(CONSTRUCTION / name) == expected, name

    def action(work):
        contract, identity, hashes, header, ast_check = verify_sources(reference_root, binary, rscript)
        pairs = [(entry["source"], name) for entry in contract["producer_extraction"] for name in entry["names"]]
        ast_file = work / "producer_assignments.tsv"
        ast_file.write_text("".join(f"{a}\t{b}\n" for a, b in pairs))
        command = [str(rscript), "--vanilla", "-e", ast_check, str(ast_file),
                   str(BUNDLE / "payload/production_expressions.R")]
        ast_proof = subprocess.check_output(command, text=True).strip()
        assert ast_proof == "19 production expressions AST-identical"
        manifests = [{v["id"]: v for v in jsonl(CONSTRUCTION / file)}
                     for file in ("recipes.jsonl", "manifest.jsonl")]
        routes = format_raw(work / "basecalled_input.tsv", CONSTRUCTION / "raw.fastq", *manifests)
        original = (BUNDLE / "classify_identity.R").read_text()
        assert original.count("800L") == 2 and original.count("800 synthetic reads") == 1
        adapter = work / "classify_v2.R"
        adapter.write_text(original.replace("800L", "51L").replace("800 synthetic reads", "51 synthetic reads"))
        assert adapter.read_text().replace("51L", "800L").replace("51 synthetic reads", "800 synthetic reads") == original
        before = diagnostics(out)
        swap = Path("/proc/meminfo").read_text()
        dump(work / "production_preflight.json", dict(status="G3_EXECUTION_PREFLIGHT_PASSED",
             at_utc=timestamp(), versions={**identity, "python": sys.version.split()[0],
             "python_executable": sys.executable, "rscript": str(rscript)},
             reference_and_code_sha256=hashes, benchmark_adapter_sha256={**adapter_files, adapter.name: sha(adapter)},
             source_commit=contract["source_commit"], ast=ast_proof,
             locus_route_counts={name: list(routes.values()).count(name) for name in sorted(set(routes.values()))},
             nuclear_header=header, nuclear_sha256_verification="KAGGLE_REQUIRED",
             resource_check={**before, "minimum_ram_bytes": MINIMUM_RAM,
             "historic_rss_bytes": HISTORIC_RSS, "wsl_swap": re.findall(r"^Swap(?:Total|Free):.*$", swap, re.M),
             "local_nuclear_authorized": False}, runner_reference_labels_used=False))
        return command

    preflight = stage(out, "preflight", inputs, action)
    proof = json.loads((preflight / "production_preflight.json").read_text())
    for source, digest in proof["reference_and_code_sha256"].items():
        path = Path(source)
        # The remote worker hashes the exact nuclear files before mapping.
        if path.name not in (FASTA, INDEX):
            assert sha(path) == digest, source
    assert sha(binary) == proof["versions"]["minimap2_binary_sha256"]
    assert str(rscript) == proof["versions"]["rscript"] and sys.executable == gate_record["python"]
    return preflight


def execute_kaggle(out, reference_root, rscript, package):
    """Run production predictions using only the inputs in the submitted notebook."""
    assert Path("/kaggle/working").is_dir()
    assert reference_root.resolve().is_relative_to(Path("/kaggle/input"))
    contract = json.loads((BUNDLE / "scientific_contract.json").read_text())
    assert OPTIONS == contract["minimap2_arguments"]
    index = reference_root / INDEX
    fasta = reference_root / FASTA
    ref = contract["nuclear_reference"]
    payload = BUNDLE / "payload"
    rcrs = package / "rCRS.fasta"
    raw = package / "basecalled_input.tsv"
    ids = {row["read_id"] for row in table(raw)}
    assert len(ids) == len(table(raw)) == 51
    with (package / "package_manifest.json").open() as handle:
        plan = json.load(handle)
    for name, digest in plan["files"].items():
        assert sha(package / name) == digest, name
    plan_sha = sha(package / "package_manifest.json")

    def preflight_action(work):
        resources = diagnostics(out)
        assert resources["effective_available_ram_bytes"] >= MINIMUM_RAM, resources
        binary = work / "minimap2"
        shutil.copyfile(reference_root / "tools/minimap2", binary)
        assert sha(binary) == contract["minimap2_binary_sha256"]
        binary.chmod(0o700)
        versions = software(binary, rscript, reference_root)
        expected = ((rcrs, contract["rCRS"]["size_bytes"], contract["rCRS"]["sha256"]),
                    (fasta, ref["fasta_size_bytes"], ref["fasta_sha256"]),
                    (index, ref["index_size_bytes"], ref["index_sha256"]))
        for path, size, digest in expected:
            assert path.stat().st_size == size and sha(path) == digest, path
        with index.open("rb") as handle:
            assert handle.read(4) == b"MMI\x02"
            w, k, buckets, targets, flags = struct.unpack("<5I", handle.read(20))
        assert targets == ref["sequence_count"] == 190
        dump(work / "environment.json", dict(
            status="G3_KAGGLE_PREFLIGHT_PASSED", versions=versions, resources=resources,
            package_manifest_sha256=plan_sha, dataset=plan["dataset"],
            references={str(p): h for p, _, h in expected},
            index_header=dict(w=w, k=k, buckets=buckets, targets=targets, flags=flags),
            alignment_options=OPTIONS, minimum_ram_bytes=MINIMUM_RAM))
        return None

    preflight = stage(out, "preflight", {"package": plan_sha, "reference_root": str(reference_root),
                                        "rscript": str(rscript)}, preflight_action)
    binary = preflight / "minimap2"
    os.environ["MTDNA_EXEC_PREFIX"] = ""
    os.environ["PATH"] = os.pathsep.join((str(binary.parent), str(Path(sys.executable).parent),
                                         os.environ["PATH"]))
    assert Path(shutil.which("minimap2")).resolve() == binary.resolve()
    assert shutil.which("python3")

    def step(name, parents, command, validate, stdout=None):
        def action(work):
            native = work / "native"
            native.mkdir()
            cmd = command(native)
            try:
                timed(cmd, native, name, stdout=native / stdout if stdout else None)
            except Exception:
                log = native / (name + ".log")
                if log.is_file():
                    print("\n".join(log.read_text().splitlines()[-12:]), file=sys.stderr)
                raise
            validate(native)
            return cmd

        inputs = {parent.name: sha(parent / "complete.json") for parent in parents}
        result = stage(out, name, inputs, action)
        print(f"{name}: vérifié", flush=True)
        return result

    def check_ids(path):
        rows = table(path)
        assert len(rows) == len(ids) and {row["filename"] for row in rows} == {i + ".ab1" for i in ids}
        return rows

    def check_trim(native):
        observed = check_ids(native / "metrics.tsv")
        query_ids = [line[1:] for line in (native / "trimmed.fasta").read_text().splitlines()
                     if line.startswith(">")]
        assert len(query_ids) == len(set(query_ids)) and set(query_ids) == {
            v["filename"][:-4] for v in observed if int(v["trimmed_length"]) > 0}
        assert {r["read_id"] for r in table(native / "trimmed.tsv")} == ids
        assert len(table(native / "production_parameters.tsv")) == 1

    r = [str(rscript), "--vanilla"]
    trim = step("trim", [preflight], lambda native: r + [
        str(HERE / "native_trim.R"), str(payload), str(raw), str(native)], check_trim)
    query = trim / "native" / "trimmed.fasta"
    metrics = trim / "native" / "metrics.tsv"
    query_count = sum(line.startswith(">") for line in query.read_text().splitlines())
    mt = step("mt", [trim], lambda native: [
        "bash", str(payload / "bin/run_alignment.sh"), str(rcrs), str(query),
        str(native / "mt.paf"), str(metrics)], lambda native: validate_paf(native / "mt.paf", query))

    def nuclear_command(native):
        current = diagnostics(out)
        dump(native / "before_nuclear.json", current)
        assert current["effective_available_ram_bytes"] >= MINIMUM_RAM, current
        return [str(binary), *OPTIONS, str(index), str(query)]

    def check_nuclear(native):
        validate_paf(native / "nuclear.paf", query)
        log = (native / "nuclear.log").read_text()
        assert re.findall(r"loaded/built the index for (\d+) target sequence", log) == [str(ref["sequence_count"])]
        assert re.findall(r"total length: (\d+)", log) == [str(ref["total_bases"])]
        assert re.findall(r"mapped (\d+) sequences", log) == [str(query_count)]
        assert "Version: " + contract["minimap2_version"] in log

    nuclear = step("nuclear", [preflight, trim], nuclear_command, check_nuclear, "nuclear.paf")

    def classify_command(native):
        for source in (metrics, mt / "native" / "mt.paf", nuclear / "native" / "nuclear.paf"):
            shutil.copyfile(source, native / source.name)
        return r + [str(package / "classify_v2.R"), str(payload), str(native)]

    def check_classes(native):
        check_ids(native / "alignment.tsv")
        assert all(r["identity_class"] for r in check_ids(native / "identity.tsv"))
        for name in ("metrics.tsv", "mt.paf", "nuclear.paf"):
            (native / name).unlink()

    classification = step("classify", [trim, mt, nuclear], classify_command, check_classes)
    files = {str(p.relative_to(out)): sha(p)
             for folder in (preflight, trim, mt, nuclear, classification)
             for p in sorted(folder.rglob("*")) if p.is_file() and p != binary}
    seal = out / "execution_manifest.json"
    record = dict(status="OFFICIAL_PREDICTIONS_SEALED", input_ids=51, alignment_queries=query_count,
                  nuclear_records=ref["sequence_count"], nuclear_bases=ref["total_bases"],
                  package_manifest_sha256=plan_sha, dataset=plan["dataset"], outputs=files,
                  runner_reference_labels_used=False)
    if seal.exists():
        saved = json.loads(seal.read_text())
        assert saved == {**record, "sealed_at_utc": saved["sealed_at_utc"]}
    else:
        dump(seal, dict(**record, sealed_at_utc=timestamp()))



def main():
    if not __debug__:
        raise RuntimeError("Python optimization disables contract checks")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("out", type=Path)
    cli.add_argument("--reference-root", type=Path, default=Path("assets/reference/grch38"))
    cli.add_argument("--rscript", type=Path, required=True)
    cli.add_argument("--kaggle-package", type=Path)
    args = cli.parse_args()
    if args.kaggle_package is not None:
        args.out.mkdir(exist_ok=True)
        with (args.out / ".runner.lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            execute_kaggle(args.out.resolve(), args.reference_root, args.rscript, args.kaggle_package)
        return
    from gate import FREEZE_SHA
    gate = json.loads((args.out / "g3_preflight.json").read_text())
    assert gate["status"] == "FREEZE_AND_ALLOCATION_VERIFIED" and gate["freeze_sha256"] == FREEZE_SHA
    with (args.out / ".runner.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        prepare(args.out.resolve(), args.reference_root, args.rscript, gate)
    print("G3_EXECUTION_PREFLIGHT_PASSED", flush=True)


if __name__ == "__main__":
    main()
