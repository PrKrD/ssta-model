"""Durable exact-case journal for the authorized long historical reference."""

import fcntl
import json
import os
import socket
import uuid
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path

from ssta_model.data.prepare import checksum


class ActiveWriter(RuntimeError):
    pass


def atomic_json(path, value):
    """Publish an immutable complete receipt atomically, never replace an old one."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        raise FileExistsError(path)
    pending = path.with_name("." + path.name + "." + uuid.uuid4().hex + ".pending")
    with pending.open("x") as stream:
        json.dump(value, stream, sort_keys=True, indent=2, allow_nan=False)
        stream.write("\n")
        stream.flush()
        os.fsync(stream.fileno())
    os.link(pending, path)  # Atomic no-clobber publication, unlike replace().
    pending.unlink()
    fd = os.open(path.parent, os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


@contextmanager
def exclusive_writer(out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    stream = (out / "writer.lock").open("a")
    try:
        try:
            fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise ActiveWriter(
                "Existing V04-L writer owns the output; do not launch a duplicate"
            ) from error
        yield {"pid": os.getpid(), "hostname": socket.gethostname()}
    finally:
        stream.close()


def file_records(root, folder):
    return {
        str(p.relative_to(root)): checksum(p)
        for p in sorted(Path(folder).rglob("*"))
        if p.is_file() and p.name != ".DS_Store"
    }


def verify_files(root, records):
    for name, digest in records.items():
        if checksum(Path(root) / name) != digest:
            raise ValueError("Accepted file/dependency changed: " + name)


def durable_files(root, records):
    """Flush accepted state/proof data before publishing its durable receipt."""
    directories = set()
    root = Path(root).resolve()
    for name in records:
        path = root / name
        with path.open("rb") as stream:
            os.fsync(stream.fileno())
        parent = path.parent
        while parent != root and root in parent.parents:
            directories.add(parent)
            parent = parent.parent
    for directory in sorted(directories, key=lambda p: len(p.parts), reverse=True):
        fd = os.open(directory, os.O_RDONLY)
        try:
            os.fsync(fd)
        finally:
            os.close(fd)


class AcceptedHistory:
    """Only a contiguous prefix of the predeclared global dependency order is valid."""

    def __init__(self, root, out, identity, order):
        self.root, self.out, self.identity, self.order = (
            Path(root),
            Path(out),
            identity,
            order,
        )

    def marker(self, key):
        return self.out / "accepted" / (key + ".json")

    def verified_prefix(self):
        count = 0
        gap = False
        prior_digest = None
        for key in self.order:
            path = self.marker(key)
            if not path.exists():
                gap = True
                continue
            if gap:
                raise ValueError("Noncontiguous accepted history: " + key)
            receipt = json.loads(path.read_text())
            if receipt["identity"] != self.identity or receipt["key"] != key:
                raise ValueError(
                    "Accepted configuration/source identity mismatch: " + key
                )
            if receipt["previous_global_receipt_sha256"] != prior_digest:
                raise ValueError("Accepted receipt chain changed: " + key)
            verify_files(self.root, receipt["files"])
            verify_files(self.root, receipt["dependencies"])
            verify_files(self.root, receipt["verification_files"])
            prior_digest = checksum(path)
            count += 1
        actual = (
            len(list((self.out / "accepted").rglob("*.json")))
            if (self.out / "accepted").exists()
            else 0
        )
        if actual != count:
            raise ValueError("Unknown accepted-case marker; not part of declared order")
        return count

    def accept(self, position, files, dependencies, verification_files, audit):
        key = self.order[position]
        if position and not self.marker(self.order[position - 1]).is_file():
            raise ValueError(
                "Cannot accept a case before its preceding control/model dependency"
            )
        verify_files(self.root, files)
        verify_files(self.root, dependencies)
        verify_files(self.root, verification_files)
        durable_files(self.root, files | dependencies | verification_files)
        atomic_json(
            self.marker(key),
            {
                "key": key,
                "identity": self.identity,
                "files": files,
                "dependencies": dependencies,
                "verification_files": verification_files,
                "audit": audit,
                "accepted_at_UTC": datetime.now(timezone.utc).isoformat(),
                "previous_global_receipt_sha256": checksum(
                    self.marker(self.order[position - 1])
                )
                if position
                else None,
            },
        )


def recover_or_compute(
    root, folder, required_names, incomplete_root, compute, validate
):
    """Adopt complete audited output after interruption; only incomplete work may rerun."""
    folder = Path(folder)
    if folder.exists():
        if any(
            (folder / name).exists()
            for name in ["failure.json", "cell_closure_failure.json"]
        ):
            raise RuntimeError(
                "Preserved failed numerical/physical case requires diagnosis: "
                + str(folder)
            )
        incomplete_error = None
        if all((folder / name).is_file() for name in required_names):
            try:
                return validate(folder), "reused_complete_candidate"
            except (json.JSONDecodeError, EOFError, OSError) as error:
                # No receipt exists for this candidate. Interrupted output can
                # leave a truncated final JSON/NetCDF despite all names existing.
                # Physical/configuration AssertionError is deliberately NOT caught.
                incomplete_error = repr(error)
        destination = Path(incomplete_root) / uuid.uuid4().hex
        destination.parent.mkdir(parents=True, exist_ok=True)
        records = file_records(root, folder)
        folder.rename(destination)
        atomic_json(
            destination.parent / (destination.name + "_accounting.json"),
            {
                "original_path": str(folder.relative_to(root)),
                "archive_path": str(destination.relative_to(root)),
                "original_file_sha256": records,
                "archived_file_sha256": file_records(root, destination),
                "reason": "Interrupted incomplete unaccepted case only; no accepted interval repeated",
                "incomplete_output_error": incomplete_error,
            },
        )
    compute(folder)
    return validate(folder), "computed_missing_or_incomplete_case"
