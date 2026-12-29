"""Durable exact-case journal for the authorized long historical reference."""

import fcntl
import json
import os
import re
import socket
import uuid
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path

from ssta_model.file_identity import digest as checksum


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
    if out.is_symlink() or (out / "writer.lock").is_symlink():
        raise ValueError("Unsafe writer directory or lock")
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


def pending(path):
    """Scratch links left by atomic_json are not published transaction members."""
    return re.fullmatch(r"\..+\.json\.[0-9a-f]{32}\.pending", path.name) is not None


def file_records(root, folder):
    return {
        str(p.relative_to(root)): checksum(p)
        for p in sorted(Path(folder).rglob("*"))
        if p.is_file() and p.name != ".DS_Store" and not pending(p)
    }


def verify_files(root, records):
    for name, digest in records.items():
        if checksum(Path(root) / name) != digest:
            raise ValueError("Accepted file/dependency changed: " + name)


def durable_files(root, records):
    """Flush accepted state/proof data before publishing its durable receipt."""
    root = Path(root).resolve()
    directories = {root}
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


def checked_path(root, path):
    """Only plain root-relative names, no symlinks even in parent components."""
    path = Path(path)
    if path.is_absolute() or ".." in path.parts or not path.parts:
        raise ValueError(f"Unsafe transaction path: {path}")
    target = Path(root)
    for part in path.parts:
        target /= part
        if target.is_symlink():
            raise ValueError(f"Symlink in transaction: {target}")
    return target


class AcceptedHistory:
    """V2: an independently specified inventory and one immutable head per prefix."""

    def __init__(self, root, out, identity, order, contract):
        self.root, self.out = Path(root), Path(out)
        checked_path(self.root, self.out.relative_to(self.root))
        self.identity, self.order, self.contract = identity, tuple(order), contract
        if len(set(self.order)) != len(self.order):
            raise ValueError("Duplicate transaction")
        self.count = None
        self.previous = None

    def marker(self, key):
        return self.out / "accepted" / (key + ".json")

    def head(self, key):
        return self.out / "committed" / (key + ".json")

    def draft(self, key):
        return self.out / "prepared" / (key + ".json")

    def _validate(self, key, receipt):
        if not isinstance(receipt, dict) or not isinstance(receipt.get("audit"), dict):
            raise ValueError("Malformed acceptance record")
        if set(receipt) != {
            "version",
            "identity",
            "key",
            "previous_global_receipt_sha256",
            "accepted_at_UTC",
            "audit",
            "files",
            "dependencies",
            "verification_files",
            "sizes",
        } or (
            receipt["version"] != 2
            or receipt["identity"] != self.identity
            or receipt["key"] != key
            or receipt["previous_global_receipt_sha256"] != self.previous
            or receipt["audit"].get("passed") is not True
            or datetime.fromisoformat(receipt["accepted_at_UTC"]).tzinfo is None
        ):
            raise ValueError("Invalid receipt or chain: " + key)
        expected = self.contract(key, receipt["audit"])
        sizes = {}
        for field, names in zip(
            ("files", "dependencies", "verification_files"), expected, strict=True
        ):
            records = receipt[field]
            if not isinstance(records, dict) or set(records) != set(names):
                raise ValueError("Wrong transaction membership: " + field)
            for name in records:
                p = checked_path(self.root, name)
                if not p.is_file() or p.stat().st_size == 0:
                    raise ValueError("Missing or empty product: " + name)
                sizes[name] = p.stat().st_size
            verify_files(self.root, records)
        if receipt["sizes"] != sizes:
            raise ValueError("Transaction size mismatch")

    def _binding(self, position, digest):
        return dict(
            version=2,
            position=position,
            key=self.order[position],
            receipt_sha256=digest,
        )

    def verified_prefix(self):
        self.count = None
        self.previous = None
        known = set()
        count = 0
        for position, key in enumerate(self.order):
            marker, head, draft = self.marker(key), self.head(key), self.draft(key)
            for path in (marker, head, draft):
                checked_path(self.root, path.relative_to(self.root))
                if path.exists() and not path.is_file():
                    raise ValueError("Invalid journal entry")
            if not head.exists() and not marker.exists() and not draft.exists():
                break
            if draft.exists():
                known.add(draft)
                if marker.exists() and not draft.samefile(marker):
                    raise ValueError("Conflicting prepared receipt")
            if not head.exists():
                if not draft.exists():
                    raise ValueError("Missing committed head")
                self._validate(key, json.loads(draft.read_bytes()))
                if marker.exists():
                    known.add(marker)
                break  # must re-audit and explicitly finish publication
            if not marker.is_file():
                raise ValueError("Missing accepted receipt")
            digest = checksum(marker)
            if json.loads(head.read_bytes()) != self._binding(position, digest):
                raise ValueError("Changed committed receipt")
            self._validate(key, json.loads(marker.read_bytes()))
            known.update((marker, head))
            self.previous = digest
            count += 1
        for directory in ("accepted", "committed", "prepared"):
            for p in (self.out / directory).rglob("*"):
                if p.is_symlink() or (
                    not p.is_dir() and p not in known and not pending(p)
                ):
                    raise ValueError(
                        "Unknown or noncontiguous journal entry: " + str(p)
                    )
        self.count = count
        return count

    def accept(
        self,
        position,
        files,
        dependencies,
        verification_files,
        audit,
        *,
        before_commit=None,
    ):
        if self.count is None:
            self.verified_prefix()
        if position != self.count or not 0 <= position < len(self.order):
            raise ValueError("Not the next uncommitted transaction")
        key = self.order[position]
        marker, head, draft = self.marker(key), self.head(key), self.draft(key)
        for path in (marker, head, draft):
            checked_path(self.root, path.relative_to(self.root))
        if position and (
            checksum(self.marker(self.order[position - 1])) != self.previous
            or json.loads(self.head(self.order[position - 1]).read_bytes())
            != self._binding(position - 1, self.previous)
        ):
            raise ValueError("Predecessor changed")
        records = files | dependencies | verification_files
        receipt = dict(
            version=2,
            key=key,
            identity=self.identity,
            files=files,
            dependencies=dependencies,
            verification_files=verification_files,
            audit=audit,
            previous_global_receipt_sha256=self.previous,
            accepted_at_UTC=datetime.now(timezone.utc).isoformat(),
            sizes={
                name: checked_path(self.root, name).stat().st_size for name in records
            },
        )
        self._validate(key, receipt)
        durable_files(self.root, records)
        if draft.exists():
            prior = json.loads(draft.read_bytes())
            receipt["accepted_at_UTC"] = prior["accepted_at_UTC"]
            if prior != receipt:
                raise ValueError("Prepared transaction changed")
        else:
            atomic_json(draft, receipt)
            durable_files(self.root, [draft.relative_to(self.root)])
        marker.parent.mkdir(parents=True, exist_ok=True)
        if not marker.exists():
            os.link(draft, marker)
        elif not draft.samefile(marker):
            raise ValueError("Conflicting receipt")
        durable_files(self.root, [marker.relative_to(self.root)])
        digest = checksum(marker)
        if before_commit is not None:
            before_commit()
        atomic_json(head, self._binding(position, digest))
        durable_files(self.root, [head.relative_to(self.root)])
        draft.unlink()
        self.previous = digest
        self.count += 1


def recover_or_compute(
    root, folder, required_names, incomplete_root, compute, validate
):
    """Adopt complete audited output after interruption; only incomplete work may rerun."""
    folder = Path(folder)
    checked_path(root, folder.relative_to(root))
    checked_path(root, Path(incomplete_root).relative_to(root))
    if folder.exists():
        if any(p.is_symlink() or not p.is_file() for p in folder.iterdir()):
            raise ValueError("Unsafe candidate member")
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
                # A missing dependency or device/permission failure is not a
                # truncated product. Do not archive and rerun on arbitrary I/O.
                if isinstance(error, OSError) and (
                    error.errno not in (-51, -101)
                    or not error.filename
                    or Path(error.filename).parent != folder
                ):
                    raise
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
