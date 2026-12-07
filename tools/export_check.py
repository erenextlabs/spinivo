"""Dry run of a release export: check each file against data/redistribution.json.

From the repository, run python tools/export_check.py, or git ls-files -z | python tools/export_check.py -z.
Exit status 1 means an invalid input, an unknown, missing or changed file, or an attribution failure.
"""

import argparse
import fnmatch
import hashlib
import json
import os
import re
import sys
from pathlib import Path, PurePosixPath

PROJECT = Path(__file__).resolve().parents[1]
LOCAL_BUILD_DIRS = {".cache", ".venv", ".pytest_cache", "dist", "build"}
TEXT_FIELDS = ("licence", "source", "modifications", "reason")
FAILURES = ("unknown", "missing", "mismatch", "attribution")
CC_ATTRIBUTION = re.compile(
    r"\b(?:CC|Creative\s+Commons)[\s-]+(?:BY\b|Attribution\b|"
    r"(?:(?:NC|Non[\s-]*Commercial)[\s-]+)?Sampling(?:\+(?![\w+])|[\s-]+Plus\b))"
    r"|(?<![\w.-])(?:www\.)?creativecommons\.org/licenses/"
    r"(?:by(?:-nc(?:-sa|-nd)?|-nd|-sa)?|(?:nc-)?sampling(?:\+|%2b))(?![\w.-])"
    # The deed title, e.g. "Attribution 4.0 International", without a leading CC or Creative Commons.
    r"|\bAttribution(?:[\s-]+(?:Non[\s-]*Commercial|ShareAlike|NoDerivatives))*[\s-]+\d", re.IGNORECASE)
# Unicode dash variants that a licence string may use in place of a plain hyphen.
_DASH_TRANSLATION = str.maketrans("\u2010\u2011\u2012\u2013\u2014\u2212", "-" * 6)


def _needs_credit(licence):
    return bool(CC_ATTRIBUTION.search(licence.translate(_DASH_TRANSLATION)))


def load_allowlist(path):
    """Return the rules and the folder prefixes where only exact, hashed path rules apply."""
    allowlist = json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(allowlist, dict) or not isinstance(allowlist.get("rules"), list):
        raise ValueError("allowlist must be an object with a rules list")
    rules = allowlist["rules"]
    exact_only = allowlist.get("exact_only", [])
    if not isinstance(exact_only, list) or any(
            not isinstance(prefix, str) for prefix in exact_only):
        raise ValueError("allowlist exact_only must be a list of path prefixes")
    exact_only = tuple(exact_only)
    paths = set()
    for index, rule in enumerate(rules, 1):
        label = f"rule {index}"
        if not isinstance(rule, dict):
            raise ValueError(f"{label} must be an object")
        if ("path" in rule) == ("pattern" in rule):
            raise ValueError(f"{label} needs exactly one of path or pattern")
        path_field = "path" if "path" in rule else "pattern"
        selector = rule[path_field]
        if not isinstance(selector, str) or not selector or "\0" in selector:
            raise ValueError(f"{label} {path_field} must be a non-empty string without NUL")
        for field in TEXT_FIELDS:
            if not isinstance(rule.get(field), str) or not rule[field].strip():
                raise ValueError(f"{label} {field} must be a non-empty string")
        if type(rule.get("distributable")) is not bool:
            raise ValueError(f"{label} distributable must be true or false")
        digest = rule.get("sha256")
        if "sha256" in rule and ("pattern" in rule or not isinstance(digest, str)
                                 or not re.fullmatch(r"[0-9a-f]{64}", digest)):
            raise ValueError(f"{label} sha256 must be 64 lowercase hex digits on a path rule")
        if "path" in rule:
            canonical = PurePosixPath(rule["path"])
            if canonical.is_absolute() or ".." in canonical.parts or canonical.as_posix() != rule["path"]:
                raise ValueError(f"{label} path must be a canonical relative path")
            if rule["path"] in paths:
                raise ValueError(f"{label} repeats path {rule['path']}")
            paths.add(rule["path"])
            if rule["path"].startswith(exact_only) and digest is None:
                raise ValueError(f"{label} needs sha256 under {exact_only}")
        credits = rule.get("credit_files", [])
        if not isinstance(credits, list) or any(
                not isinstance(credit, str) or not credit.strip() or "\0" in credit
                or any(part in ("", ".", "..") for part in credit.split("/"))
                for credit in credits):
            raise ValueError(f"{label} credit_files must be a list of relative file paths")
        if not credits and _needs_credit(rule["licence"]):
            raise ValueError(f"{label} {rule['licence']} needs credit_files")
    return rules, exact_only


def default_files(root):
    def fail(error):
        raise error

    files = []
    for folder, subfolders, filenames in os.walk(root, onerror=fail):
        folder = Path(folder)
        ignored = {".git", "__pycache__"}
        if folder == root:
            ignored.update(LOCAL_BUILD_DIRS)
        descend = []
        for name in subfolders:
            path = folder / name
            if path.is_symlink():
                files.append(path.relative_to(root).as_posix())
            elif name not in ignored and not name.endswith(".egg-info"):
                descend.append(name)
        subfolders[:] = descend
        files.extend((folder / name).relative_to(root).as_posix()
                     for name in filenames if (folder / name).is_symlink() or name != ".git")
    return sorted(files)


def read_names(stream, null):
    """Split NUL separated or line separated paths; line mode removes only the line ending."""
    data = stream.read()
    names = data.split(b"\0") if null else [line.removesuffix(b"\r") for line in data.split(b"\n")]
    return [os.fsdecode(name) for name in names if name]


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def has_symlink(root, relative):
    path = root
    for part in relative.parts:
        path = path / part
        if path.is_symlink():
            return True
    return False


def check(root, names, rules, exact_only=()):
    """Return (status, path, licence, sha256, reason) per file; status is cleared, excluded or a failure."""
    exact = {rule["path"]: rule for rule in rules if "path" in rule}
    patterns = [rule for rule in rules if "pattern" in rule]
    results, credits = [], {}
    for name in names:
        relative = PurePosixPath(name)
        if relative.is_absolute() or ".." in relative.parts:
            results.append(("missing", name, "-", "-", "not a path inside the root"))
            continue
        name = relative.as_posix()
        path = root / relative
        if has_symlink(root, relative):
            results.append(("unknown", name, "-", "-", "symlink"))
            continue
        if not path.is_file():
            results.append(("missing", name, "-", "-", "not a regular file inside the root"))
            continue
        digest = sha256(path)
        rule = exact.get(name)
        if rule is None and not name.startswith(exact_only):
            matching = [rule for rule in patterns if fnmatch.fnmatchcase(name, rule["pattern"])]
            # A later deny pattern must win over an earlier allow pattern, not just the first match.
            rule = next((rule for rule in matching if not rule["distributable"]), None) or next(iter(matching), None)
        if rule is None:
            results.append(("unknown", name, "-", digest, "no allowlist rule"))
        elif rule.get("sha256", digest) != digest:
            results.append(("mismatch", name, rule["licence"], digest, f"allowlist sha256 {rule['sha256']}"))
        else:
            status = "cleared" if rule["distributable"] else "excluded"
            results.append((status, name, rule["licence"], digest, rule["reason"]))
            if rule["distributable"]:
                for credit in rule.get("credit_files", ()):
                    credits.setdefault(credit, []).append(name)
    cleared = {result[1] for result in results if result[0] == "cleared"}
    unpinned = {credit for rule in rules for credit in rule.get("credit_files", ())
                if not exact.get(credit, {}).get("sha256")}
    for credit in sorted(unpinned):
        results.append(("attribution", credit, "-", "-", "credit file needs an exact path rule with sha256"))
    for credit, needed_by in credits.items():
        if credit not in cleared and credit not in unpinned:
            results.append(("attribution", credit, "-", "-", f"attribution missing for {', '.join(needed_by)}"))
    return results


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--root", type=Path, default=PROJECT, help="repository folder")
    parser.add_argument("--allowlist", type=Path, help="default: ROOT/data/redistribution.json")
    parser.add_argument("--stdin", action="store_true", help="read file paths, one per line, from stdin")
    parser.add_argument("-z", "--null", action="store_true", help="read NUL separated paths from stdin")
    args = parser.parse_args(argv)
    try:
        root = args.root.resolve(strict=True)
        if not root.is_dir():
            raise ValueError(f"Export root {root} must be a directory")
        rules, exact_only = load_allowlist(args.allowlist or root / "data/redistribution.json")
        if args.stdin or args.null:
            names = read_names(sys.stdin.buffer, args.null)
            if not names:
                raise ValueError("explicit export file list is empty")
        else:
            names = default_files(root)
    except (OSError, ValueError) as error:
        print(error, file=sys.stderr)
        return 1
    results = check(root, names, rules, exact_only)
    for status, name, licence, digest, reason in results:
        print("\t".join((status, licence, digest, name, reason)))
    counts = {status: sum(result[0] == status for result in results)
              for status in ("cleared", "excluded", *FAILURES)}
    print(", ".join(f"{status} {count}" for status, count in counts.items()))
    return 1 if any(counts[status] for status in FAILURES) else 0


if __name__ == "__main__":
    sys.exit(main())
