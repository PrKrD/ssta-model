"""Verify the E00 snapshots and documentation crosswalk without ocean products."""

import hashlib
import json
import re
import subprocess
from pathlib import Path

BASE = "87c4aa254faad4f16b9754c21812103b6bbb75a5"
ARCHIVE = Path("docs/archive/pre_e00")
ORIGINALS = ("PROJECT_STATE.md", "docs/model_data_and_process_provenance.md")


def verify_archive(root, git_objects=False):
    manifest = json.loads((root / ARCHIVE / "archive_manifest.json").read_bytes())
    if manifest["commit"] != BASE or [
        d["original"] for d in manifest["documents"]
    ] != list(ORIGINALS):
        raise ValueError("unexpected historical identity")
    for record in manifest["documents"]:
        name = record["original"]
        path = ARCHIVE / Path(name).name
        if record["archive"] != str(path) or (root / path).is_symlink():
            raise ValueError(f"unexpected archive path: {name}")
        data = (root / path).read_bytes()
        if (len(data), hashlib.sha256(data).hexdigest()) != (
            record["bytes"],
            record["sha256"],
        ):
            raise ValueError(f"snapshot mismatch: {name}")
        if git_objects:
            obj = f"{BASE}:{name}"
            blob = (
                subprocess.check_output(["git", "rev-parse", obj], cwd=root)
                .decode()
                .strip()
            )
            if blob != record["blob"] or data != subprocess.check_output(
                ["git", "show", obj], cwd=root
            ):
                raise ValueError(f"Git mismatch: {name}")


def check_links(root, path, text):
    """Check local inline links and simple GitHub headings used in E00."""
    links = re.findall(r"\]\(([^)]+)\)", text)
    for link in links:
        if (
            link.startswith(f"https://github.com/PrKrD/ssta-model/blob/{BASE}/")
            and link.split(BASE + "/")[1] in ORIGINALS
        ):
            continue  # These two objects are checked directly by verify_archive.
        name, _, anchor = link.partition("#")
        target = (root / path).parent / name if name else root / path
        if not target.resolve().is_relative_to(root.resolve()) or not target.is_file():
            raise ValueError(f"{path}: missing target {link}")
        if anchor:
            body = target.read_text()
            anchors = set(re.findall(r'<a id="([^"]+)"', body))
            for title in re.findall(r"^#+ (.+)$", body, re.M):
                anchors.add(re.sub(r"[^\w -]", "", title.lower()).replace(" ", "-"))
            if anchor not in anchors:
                raise ValueError(f"{path}: missing anchor {link}")
    return len(links)


def verify_crosswalk(root):
    index = (root / "docs/experiment_index.md").read_text()
    genealogy = json.loads((root / "docs/a14_index.json").read_bytes())["genealogy"]
    for entry in genealogy:
        if f"]({entry['report'].removeprefix('docs/')})" not in index:
            raise ValueError(entry["id"])
    topics = (root / "PROVENANCE.md").read_text()
    coverage = json.loads((root / ARCHIVE / "coverage.json").read_bytes())
    for topic in coverage["topics"]:
        if f"## {topic}\n" not in topics.lower():
            raise ValueError(topic)
    register = (root / "docs/a13_audit_register_closure.md").read_text()
    for i in range(1, 21):
        key = f"F{i:02}"
        row = next(
            line for line in register.splitlines() if line.startswith(f"| {key} |")
        )
        if (
            "|".join(row.split("|")[:4]) + "|" not in topics
            or coverage["closure"][key] != row.split("|")[3].strip()
        ):
            raise ValueError(key)


if __name__ == "__main__":
    root = Path.cwd()
    verify_archive(root, git_objects=True)
    verify_crosswalk(root)
    for doc in (
        *ORIGINALS,
        "PROVENANCE.md",
        "docs/experiment_index.md",
        ARCHIVE / "README.md",
        "docs/e00_documentation_migration.md",
        "AGENTS.md",
    ):
        print(doc, check_links(root, doc, Path(doc).read_text()))
