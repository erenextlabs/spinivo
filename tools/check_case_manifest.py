"""Check case manifest provenance and split independence using committed metadata."""

import argparse
import csv
import hashlib
import io
import json
import sys
from pathlib import Path, PurePosixPath

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from tools.build_case_manifest import PILOT_PATHS, STORED_ROOT, _local_key, _run_files

PROJECT = Path(__file__).resolve().parents[1]
MANIFEST = PROJECT / "data/case_manifest.json"
INVENTORY = PROJECT / "data/manifest.csv"
SPLITS = {"development", "final_holdout", "excluded"}
PINNED_PILOT_IDS = {f"pilot-{figure}" for figure in PILOT_PATHS}
SCHEMA_VERSIONS = {1}  # Versions build_case_manifest.py emits.


def _index(rows, kind):
    result = {}
    for row in rows:
        identity = row["id"]
        if not isinstance(identity, str) or not identity:
            raise ValueError(f"Invalid {kind} id: {identity!r}")
        if identity in result:
            raise ValueError(f"Duplicate {kind} id: {identity}")
        result[identity] = row
    return result


def _file_key(inventory, key, field, digest=None):
    key = tuple(key)
    if key not in inventory:
        raise ValueError(f"{field} missing from inventory: {key}")
    if not inventory[key] or (digest is not None and inventory[key] != digest):
        raise ValueError(f"{field} sha256 mismatch: {key}")
    return key


def _read_inventory(path):
    contents = path.read_bytes()
    if path == INVENTORY:
        rules = json.loads((PROJECT / "data/redistribution.json").read_text(encoding="utf-8"))["rules"]
        entry = next((rule for rule in rules if rule.get("path") == "data/manifest.csv"), {})
        if hashlib.sha256(contents).hexdigest() != entry.get("sha256"):
            raise ValueError("Committed inventory sha256 mismatch")
    inventory, kinds = {}, {}
    for row in csv.DictReader(io.StringIO(contents.decode("utf-8"), newline="")):
        key = row["deposit_id"], row["archive"], row["path"]
        if key in inventory:
            raise ValueError(f"Duplicate inventory key: {key}")
        inventory[key] = row["sha256"]
        name = PurePosixPath(key[2]).name
        inferred = "jdf" if name.lower().endswith(".jdf") else {"fid": "bruker_fid", "ser": "bruker_ser"}.get(name)
        kinds[key] = inferred if row.get("kind") is None else row["kind"]
    return inventory, kinds


def _check_fixture_alias(path, raw, kind, inventory, reference, legacy):
    if {".", ".."}.intersection(path.split("/")):
        raise ValueError(f"Invalid fixture alias path {path}")
    root = PROJECT / "tests/fixtures"
    fixture = (PROJECT / path).resolve()
    if not path.startswith("tests/fixtures/") or fixture == root or not fixture.is_relative_to(root):
        raise ValueError(f"Invalid fixture alias path {path}")
    if legacy and kind is None and not fixture.exists():
        return None

    name = PurePosixPath(path).name
    jeol = name.lower().endswith(".jdf")
    mismatch = f"Fixture alias {path} must match its claimant {raw}"
    if kind != ("jdf" if jeol else "bruker_fid"):
        raise ValueError(mismatch)
    keys = {name: raw} if jeol else {
        "fid": raw, "acqus": (*raw[:2], str(PurePosixPath(raw[2]).with_name("acqus"))),
    }
    actual = {}
    for name, key in keys.items():
        file = fixture if jeol else (fixture / name).resolve()
        if not file.is_relative_to(root) or not file.is_file():
            raise ValueError(f"Missing fixture file {name} for alias {path}")
        actual[name] = hashlib.sha256(file.read_bytes()).hexdigest()
        if inventory.get(key) != actual[name] or reference.get(key) != actual[name]:
            raise ValueError(mismatch)
    return actual


def validate(manifest_path, inventory_csv, *, reference_inventory=INVENTORY):
    """Return sorted components, checking processed digests against the reference inventory."""
    manifest = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
    legacy = "schema_version" not in manifest
    if not legacy and manifest["schema_version"] not in SCHEMA_VERSIONS:
        raise ValueError(f"Unknown schema_version {manifest['schema_version']!r}")
    inventory_path = Path(inventory_csv).resolve()
    reference_path = Path(reference_inventory).resolve()
    inventory, kinds = _read_inventory(inventory_path)
    reference, reference_kinds = (inventory, {}) if inventory_path == reference_path else _read_inventory(reference_path)
    kinds.update(reference_kinds)
    raw_files = _run_files(kinds)

    runs = _index(manifest["runs"], "run")
    cases = _index(manifest["cases"], "case")
    preparations = _index(manifest["preparations"], "preparation")
    edges = {(kind, identity): set() for kind, rows in
             (("run", runs), ("case", cases), ("preparation", preparations)) for identity in rows}

    def connect(left, right):
        if right not in edges:
            raise ValueError(f"Dangling {right[0]} reference {right[1]!r} from {left[1]}")
        edges[left].add(right)
        edges[right].add(left)

    files, digests, acquisitions, fixtures = {}, {}, {}, {}
    for identity, run in runs.items():
        node = "run", identity
        digest = run["sha256"]
        if not isinstance(digest, str) or not digest:
            raise ValueError(f"Invalid raw_key sha256 for {identity}")
        raw = _file_key(inventory, run["raw_key"], "raw_key", digest)
        connect(node, files.setdefault(raw, node))
        connect(node, digests.setdefault(digest, node))
        sibling = None
        if run["processed_key"] is not None:
            sibling = _file_key(reference, run["processed_key"], "processed_key", run.get("processed_sha256"))
            _file_key(inventory, sibling, "processed_key", reference[sibling])
            connect(node, files.setdefault(sibling, node))
        acquisition = run["acquisition_id"]
        if acquisition is not None:
            if isinstance(acquisition, dict):
                acquisition = tuple(sorted(acquisition.items()))
            connect(node, acquisitions.setdefault((raw[0], acquisition), node))
        if run["alias_of"] is not None:
            connect(node, ("run", run["alias_of"]))
        if run["preparation_id"] is not None:
            connect(node, ("preparation", run["preparation_id"]))
        kind = kinds[raw]
        for path in run["fixture_aliases"]:
            actual = _check_fixture_alias(path, raw, kind, inventory, reference, legacy)
            if not legacy and identity != "/".join(raw):
                raise ValueError(f"Fixture claimant run ID must match its raw_key: {identity}")
            owners, _ = fixtures.setdefault(path, (set(), actual))
            if owners:
                connect(node, next(iter(owners)))
            owners.add(node)
        if raw not in raw_files and (kind is not None or not legacy):
            raise ValueError(f"raw_key is not eligible for run {identity}: {raw}")
        if raw in raw_files and sibling != raw_files[raw]:
            raise ValueError(f"processed_key must match the expected sibling for {identity}: {raw_files[raw]}")

    for link in manifest["links"]:
        left, right = (("preparation", identity) for identity in link["preparation_ids"])
        if left not in edges:
            raise ValueError(f"Dangling preparation reference {left[1]!r} in link")
        connect(left, right)

    pilot_pairs = _index(manifest["pilot_pairs"], "pilot pair")
    for identity, case in cases.items():
        if case["split"] not in SPLITS:
            raise ValueError(f"Unknown split {case['split']!r} for {identity}")
        if not isinstance(case["run_ids"], list) or not case["run_ids"]:
            raise ValueError(f"Case {identity} has no run references")
        kind = case.get("kind")
        if identity in pilot_pairs and kind != "pilot_pair":
            raise ValueError(f"Case {identity} for a pilot pair must declare kind 'pilot_pair'")
        if kind not in ("window", "overlap", "pilot_pair"):
            raise ValueError(f"Missing or invalid kind for case {identity}")
        if kind == "pilot_pair" and identity not in pilot_pairs:
            if identity in PINNED_PILOT_IDS:
                # Preserve the policy CLI's diagnostic for a missing pinned pair.
                raise ValueError("Manifest pilot pairs differ from the pinned pilot pairs")
            raise ValueError(f"Pilot case {identity} has no matching pilot pair")
        if "path" in case and kind != "window":
            raise ValueError(f"Case {identity} with a path must declare kind 'window'")
        if kind == "window":
            path = case["path"]
            if not isinstance(path, str):
                raise ValueError(f"Invalid window path for {identity}")
            if path.startswith("tests/fixtures/"):
                owners, actual = fixtures.get(path, ((), None))
                if not any(("run", run_id) in owners for run_id in case["run_ids"]):
                    raise ValueError(f"Fixture window {identity} has no owner run for {path}")
                if actual is not None and len(case["run_ids"]) != 1:
                    raise ValueError(f"Fixture window {identity} must reference its owner run for {path}")
                if case.get("digests") != actual or (actual is None and "digests" in case):
                    raise ValueError(f"Fixture window {identity} fixture sha256 mismatch for {path}")
            else:
                run = runs.get(case["run_ids"][0])
                digests = case.get("digests")
                name = PurePosixPath(path).name
                if (len(case["run_ids"]) != 1 or run is None or not isinstance(digests, dict)
                        or path != STORED_ROOT + _local_key(run["raw_key"])
                        or digests.get(name) != run["sha256"]):
                    raise ValueError(f"Stored window {identity} must reference its owner run for {path}")
                if digests.keys() != {name}:
                    raise ValueError(f"Stored window {identity} digest keys must match the file name {name!r}")
        for run_id in case["run_ids"]:
            connect(("case", identity), ("run", run_id))

    for identity, pair in pilot_pairs.items():
        case = cases.get(identity)
        if case is None:
            raise ValueError(f"Pilot pair {identity} has no matching case")
        ordered = []
        for role in ("sample", "ec"):
            member = pair.get(role)
            run = runs.get(member.get("run_id")) if isinstance(member, dict) else None
            if run is None or run["raw_key"] != member.get("raw_key"):
                raise ValueError(f"Invalid {role} run reference in pilot pair {identity}")
            ordered.append(run["id"])
        if case["run_ids"] != ordered:
            raise ValueError(f"Pilot pair {identity} must match its case's ordered run_ids")

    exposed, unresolved = set(), []
    for exposure in manifest["exposures"]:
        if not isinstance(exposure, dict):
            raise ValueError("Exposure must be an object")
        run_ids = exposure.get("run_ids")
        if not run_ids:
            unresolved.append(exposure["scope"])
            continue
        if not isinstance(run_ids, list) or any(run_id not in runs for run_id in run_ids):
            raise ValueError(f"Dangling exposure run reference: {exposure['scope']}")
        exposed.update(run_ids)

    components, seen = [], set()
    for node in sorted(edges):
        if node in seen:
            continue
        pending, component = [node], []
        seen.add(node)
        while pending:
            member = pending.pop()
            component.append(member)
            for neighbor in edges[member] - seen:
                seen.add(neighbor)
                pending.append(neighbor)
        component = tuple(sorted(component))
        components.append(component)
        splits = {cases[identity]["split"] for kind, identity in component if kind == "case"}
        if "final_holdout" not in splits:
            continue
        label = next(identity for kind, identity in component
                     if kind == "case" and cases[identity]["split"] == "final_holdout")
        if "development" in splits:
            raise ValueError(f"Split conflict for {label}: component contains development and final_holdout")
        run_ids = [identity for kind, identity in component if kind == "run"]
        if any(runs[identity]["preparation_id"] is None for identity in run_ids):
            raise ValueError(f"Final holdout {label} has a null preparation_id in its component")
        if unresolved:
            raise ValueError(f"Final holdout {label} blocked by unresolved exposure: {unresolved[0]}")
        if exposed.intersection(run_ids):
            raise ValueError(f"Final holdout {label} has an exposed run in its component")
    return tuple(components)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, default=MANIFEST)
    parser.add_argument("--inventory", type=Path, default=INVENTORY)
    args = parser.parse_args()
    try:
        components = validate(args.manifest, args.inventory)
    except (OSError, ValueError, KeyError, TypeError, csv.Error) as error:
        detail = " ".join(str(error).splitlines())
        print(f"case manifest: INVALID ({detail})", file=sys.stderr)
        return 1
    print(f"case manifest: OK ({len(components)} components, {sum(map(len, components))} nodes)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
