"""Deterministic result naming and in-file provenance for docking runs.

Why this module exists:
Three result files in this repository hold one identical set of coordinates
under three different nominal protocols, and nothing recorded says how that
happened. The paper's provenance section documents it. This module provides:
1. Canonical path derivation from immutable RunSpec parameters.
2. In-file REMARK PROVENANCE stamping and sidecar JSON records.
3. Single-pass coordinate digesting and duplicate/tampering auditing.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import re
import shlex
import subprocess
import uuid
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

PROVENANCE_VERSION = 1
REMARK_PREFIX = "REMARK PROVENANCE"
_REMARK_PREFIX_B = b"REMARK PROVENANCE"
SPLIT_RE = re.compile(r"_split_\d+\.pdbqt$")
_REMARK2_RES_RE = re.compile(
    r"^\s*REMARK\s+2\s+RESOLUTION\.\s*([0-9]+(?:\.[0-9]+)?)(?:\s+ANGSTROMS?\.?)?\s*$",
    re.IGNORECASE,
)
NAME_HASH_CHARS = 10


class ResultPathExists(FileExistsError):
    """Raised when a result would overwrite an existing file without consent."""


def _norm_float(v: float) -> float:
    f = float(v)
    if not math.isfinite(f):
        raise ValueError(f"Non-finite RunSpec numeric coordinate/dimension: {v!r}")
    r = round(f, 4)
    return 0.0 if r == 0.0 else r


def file_digest(path: os.PathLike | str) -> str:
    """MD5 over the raw bytes of a file. Reads in chunks, never decodes."""
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def scan_pdbqt_provenance_and_digest(
    path: os.PathLike | str,
    with_canonical: bool = False,
) -> Tuple[Optional[Dict[str, str]], Optional[str]]:
    """Single-pass binary stream returning (header_provenance_record, coordinate_digest)."""
    rec: Dict[str, str] = {}
    in_header = True
    h = hashlib.md5()
    has_coords = False
    prefix_len = len(_REMARK_PREFIX_B)
    pts = [] if with_canonical else None

    with open(path, "rb") as fh:
        for line in fh:
            b0 = line[:1]
            if b0 == b"A":
                if line[:4] == b"ATOM":
                    in_header = False
                    seg = line[30:54]
                    if seg.endswith((b"\n", b"\r")):
                        seg = line.rstrip(b"\r\n")[30:54]
                    if seg:
                        h.update(seg)
                        has_coords = True
                        if pts is not None:
                            toks = (b" " + seg).replace(b" -0.000", b"  0.000").split()
                            if len(toks) != 3:
                                toks = (b" " + line[30:]).replace(b" -0.000", b"  0.000").split()[:3]
                            pts.append(b" ".join(toks))
                    continue
            elif b0 == b"H":
                if line[:6] == b"HETATM":
                    in_header = False
                    seg = line[30:54]
                    if seg.endswith((b"\n", b"\r")):
                        seg = line.rstrip(b"\r\n")[30:54]
                    if seg:
                        h.update(seg)
                        has_coords = True
                        if pts is not None:
                            toks = (b" " + seg).replace(b" -0.000", b"  0.000").split()
                            if len(toks) != 3:
                                toks = (b" " + line[30:]).replace(b" -0.000", b"  0.000").split()[:3]
                            pts.append(b" ".join(toks))
                    continue
            if in_header:
                if line[:5] == b"MODEL":
                    in_header = False
                elif line[:17] == _REMARK_PREFIX_B:
                    rest = line[prefix_len:].decode("utf-8", errors="replace").strip().split(" ", 1)
                    if rest and rest[0]:
                        val = rest[1].strip() if len(rest) > 1 else ""
                        if rest[0].lower() == "run_id" and not val:
                            continue
                        rec[rest[0].lower()] = val

    raw_d = h.hexdigest() if has_coords else None
    if pts is not None:
        if has_coords:
            pts.sort()
            canon_d = hashlib.md5(b"\n".join(pts)).hexdigest()
        else:
            canon_d = None
        return (rec or None), raw_d, canon_d  # type: ignore[return-value]
    return (rec or None), raw_d


def coordinate_digest(path: os.PathLike | str) -> Optional[str]:
    """MD5 over columns 31 to 54 of every ATOM and HETATM record across all models."""
    _, digest = scan_pdbqt_provenance_and_digest(path)
    return digest


def parse_remark2_resolution(source: os.PathLike | str) -> Optional[float]:
    """Parse PDB `REMARK   2 RESOLUTION.  X.XX ANGSTROMS.` robustly.

    Accepts either a path to a PDB/PDBQT file or raw PDB header text. Returns None
    when resolution is absent, commented as NOT APPLICABLE, non-existent file, or unparseable.
    """
    if isinstance(source, os.PathLike):
        p = Path(source)
        if not p.is_file():
            return None
        text = p.read_text(encoding="utf-8", errors="replace")
    elif isinstance(source, str) and "\n" not in source and len(source) < 4096 and os.path.isfile(source):
        text = Path(source).read_text(encoding="utf-8", errors="replace")
    else:
        text = str(source)

    for line in text.splitlines():
        if "REMARK" not in line.upper() or "RESOLUTION" not in line.upper():
            continue
        m = _REMARK2_RES_RE.match(line)
        if m:
            val = float(m.group(1))
            if math.isfinite(val) and val > 0.0:
                return val
    return None


def engine_version(binary: Optional[str]) -> str:
    """Return the docking engine's version string, or why it is unavailable."""
    if not binary:
        return "unavailable: no engine binary resolved"
    try:
        res = subprocess.run([binary, "--version"], capture_output=True, text=True, timeout=30)
    except FileNotFoundError:
        return f"unavailable: {Path(binary).name} not found"
    except Exception as exc:  # pragma: no cover
        return f"unavailable: {type(exc).__name__}"
    out = (res.stdout or res.stderr or "").strip().splitlines()
    return out[0].strip() if out else "unavailable: engine printed no version"


@dataclass(frozen=True)
class RunSpec:
    """Everything that determines a docking result, and nothing that does not."""

    target: str
    ligand_id: str
    receptor_digest: str
    ligand_digest: str
    box_center: Tuple[float, float, float]
    box_size: Tuple[float, float, float]
    exhaustiveness: int
    seed: Optional[int] = None
    protonation: str = "neutral"
    scoring: str = "vina"

    def __post_init__(self) -> None:
        if len(self.box_center) != 3 or len(self.box_size) != 3:
            raise ValueError("box_center and box_size must have exactly 3 elements")
        for v in self.box_center:
            _norm_float(v)
        for v in self.box_size:
            if _norm_float(v) <= 0.0:
                raise ValueError(f"box_size dimensions must be positive, got {v!r}")
        if isinstance(self.exhaustiveness, bool) or int(self.exhaustiveness) <= 0:
            raise ValueError(f"exhaustiveness must be a positive integer, got {self.exhaustiveness!r}")
        if isinstance(self.seed, bool):
            raise ValueError(f"seed cannot be bool, got {self.seed!r}")
        for label, val in (
            ("target", self.target),
            ("ligand_id", self.ligand_id),
            ("protonation", self.protonation),
            ("scoring", self.scoring),
        ):
            s = str(val)
            if (
                not s
                or s.strip() != s
                or s in (".", "..")
                or "/" in s
                or "\\" in s
                or ".." in s
                or "\x00" in s
                or any(ord(ch) < 32 or (0x202A <= ord(ch) <= 0x202E) or (0x2066 <= ord(ch) <= 0x2069) for ch in s)
            ):
                raise ValueError(f"Unsafe or malformed RunSpec.{label}: {val!r}")

    def canonical_fields(self) -> Dict[str, Any]:
        d = asdict(self)
        d["box_center"] = [_norm_float(v) for v in self.box_center]
        d["box_size"] = [_norm_float(v) for v in self.box_size]
        return d

    def spec_id(self) -> str:
        """Deterministic identity of the question, independent of run time."""
        blob = json.dumps(
            self.canonical_fields(),
            sort_keys=True,
            separators=(",", ":"),
            allow_nan=False,
        )
        return hashlib.md5(blob.encode()).hexdigest()

    def stem(self) -> str:
        seed = "unset" if self.seed is None else str(self.seed)
        return "_".join((
            self.target,
            self.ligand_id,
            self.protonation,
            f"e{self.exhaustiveness}",
            f"s{seed}",
            self.scoring,
            self.spec_id()[:NAME_HASH_CHARS],
        ))

    def canonical_name(self) -> str:
        return f"{self.stem()}.pdbqt"

    def result_path(self, root: os.PathLike | str) -> Path:
        return Path(root) / self.canonical_name()

    @classmethod
    def for_run(
        cls,
        target: str,
        ligand_id: str,
        receptor: os.PathLike | str,
        ligand: os.PathLike | str,
        box_center: Sequence[float],
        box_size: Sequence[float],
        exhaustiveness: int,
        seed: Optional[int] = None,
        protonation: str = "neutral",
        scoring: str = "vina",
    ) -> "RunSpec":
        """Build a spec, hashing the two input files as they exist on disk now."""
        return cls(
            target=target,
            ligand_id=ligand_id,
            receptor_digest=file_digest(receptor),
            ligand_digest=file_digest(ligand),
            box_center=tuple(float(v) for v in box_center),
            box_size=tuple(float(v) for v in box_size),
            exhaustiveness=int(exhaustiveness),
            seed=None if seed is None else int(seed),
            protonation=protonation,
            scoring=scoring,
        )


def new_run_id() -> str:
    """Unique identifier per execution so duplicate coordinates cannot masquerade."""
    return uuid.uuid4().hex


def build_record(
    spec: RunSpec,
    command: Sequence[str],
    run_id: Optional[str] = None,
    engine: Optional[str] = None,
    written_path: Optional[os.PathLike | str] = None,
) -> Dict[str, Any]:
    rec: Dict[str, Any] = {
        "provenance_version": PROVENANCE_VERSION,
        "run_id": run_id or new_run_id(),
        "spec_id": spec.spec_id(),
        "utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "canonical_name": spec.canonical_name(),
        "command": shlex.join(str(c) for c in command),
        "engine_version": engine if engine is not None else "unavailable: not probed",
    }
    rec.update(spec.canonical_fields())
    if written_path is not None:
        rec["written_name"] = Path(written_path).name
    return rec


def _remark_lines(record: Dict[str, Any]) -> List[str]:
    lines = []
    for key in sorted(record):
        value = record[key]
        if isinstance(value, (list, tuple)):
            value = " ".join(str(v) for v in value)
        text = str(value).replace("\n", " ").replace("\r", " ")
        lines.append(f"{REMARK_PREFIX} {key.upper()} {text}")
    return lines


def stamp(
    path: os.PathLike | str, record: Dict[str, Any], sidecar: bool = True
) -> Dict[str, Any]:
    """Write the provenance record above all coordinate lines without altering coordinates."""
    path = Path(path)
    body = path.read_text(encoding="utf-8")
    body = "\n".join(l for l in body.splitlines() if not l.startswith(REMARK_PREFIX))
    header = "\n".join(_remark_lines(record))
    path.write_text(f"{header}\n{body}\n" if body else f"{header}\n", encoding="utf-8")
    if sidecar:
        path.with_suffix(path.suffix + ".provenance.json").write_text(
            json.dumps(record, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )
    return record


def read_record(path: os.PathLike | str) -> Optional[Dict[str, str]]:
    """Read a stamped header provenance record, or None if absent."""
    try:
        rec, _ = scan_pdbqt_provenance_and_digest(path)
        return rec
    except OSError:
        return None


def reserve_result_path(path: os.PathLike | str, overwrite: bool = False) -> Path:
    """Refuse to overwrite an existing result unless explicitly requested."""
    path = Path(path)
    if path.exists() and not overwrite:
        raise ResultPathExists(
            f"{path} already exists. Pass overwrite=True to replace it, or dock "
            f"to a path derived from the parameters you actually mean to use."
        )
    path.parent.mkdir(parents=True, exist_ok=True)
    return path


def is_derived_split(path: os.PathLike | str) -> bool:
    """True for the per-mode files vina_split writes from a parent result."""
    return bool(SPLIT_RE.search(Path(path).name))


def audit(
    paths: Iterable[os.PathLike | str],
    baseline: Optional[Dict[str, Any]] = None,
    include_splits: bool = False,
) -> Dict[str, Any]:
    """Single-pass audit finding shared coordinates and canonical name mismatches."""
    baseline = baseline or {}
    known = set(baseline.get("accepted_coordinate_digests", {}))

    by_digest: Dict[str, List[str]] = {}
    by_canon: Dict[str, List[str]] = {}
    records_by_path: Dict[str, Optional[Dict[str, str]]] = {}
    unreadable_files: List[str] = []
    splits_skipped = 0
    examined_count = 0

    for raw_p in paths:
        p = Path(raw_p)
        if not include_splits and SPLIT_RE.search(p.name):
            splits_skipped += 1
            continue
        try:
            rec, d, canon_d = scan_pdbqt_provenance_and_digest(p, with_canonical=True)  # type: ignore[misc]
        except OSError:
            unreadable_files.append(str(p))
            continue
        if d:
            p_str = str(p)
            by_digest.setdefault(d, []).append(p_str)
            if canon_d:
                by_canon.setdefault(canon_d, []).append(p_str)
            if p_str not in records_by_path:
                records_by_path[p_str] = rec
                examined_count += 1

    groups, findings, baselined = [], [], []
    seen_member_sets = set()
    for digest, members in sorted(by_digest.items()):
        if len(members) < 2:
            continue
        members = sorted(members)
        seen_member_sets.add(tuple(members))
        run_ids = {((records_by_path.get(m) or {}).get("run_id") or None) for m in members}
        if None in run_ids:
            kind = "unprovenanced"
        elif len(run_ids) == 1:
            kind = "one_run_many_names"
        else:
            kind = "contradiction"
        group: Dict[str, Any] = {
            "coordinate_digest": digest,
            "files": members,
            "kind": kind,
            "run_ids": sorted(x for x in run_ids if x),
        }
        groups.append(group)
        if digest in known:
            group["baseline_note"] = baseline["accepted_coordinate_digests"][digest]
            baselined.append(group)
        else:
            findings.append(group)

    # Catch canonical coordinate clones (-0.000, whitespace shifts, reordered atoms)
    for canon_d, members in sorted(by_canon.items()):
        if len(members) < 2:
            continue
        members = sorted(members)
        if tuple(members) in seen_member_sets:
            continue
        run_ids = {((records_by_path.get(m) or {}).get("run_id") or None) for m in members}
        kind = "unprovenanced" if None in run_ids else ("one_run_many_names" if len(run_ids) == 1 else "contradiction")
        group = {
            "coordinate_digest": canon_d,
            "files": members,
            "kind": kind,
            "run_ids": sorted(x for x in run_ids if x),
        }
        groups.append(group)
        findings.append(group)

    for bad_path in sorted(unreadable_files):
        findings.append({
            "coordinate_digest": "unreadable",
            "files": [bad_path],
            "kind": "unreadable",
            "run_ids": [],
        })

    mismatches = []
    for p_str in sorted(records_by_path):
        rec = records_by_path[p_str]
        if rec and rec.get("canonical_name") and os.path.basename(p_str) != rec["canonical_name"]:
            mismatches.append(
                {"file": p_str, "recorded_canonical_name": rec["canonical_name"]}
            )

    return {
        "groups": groups,
        "findings": findings,
        "baselined": baselined,
        "name_mismatch": mismatches,
        "derived_splits_skipped": splits_skipped,
        "files_examined": examined_count,
        "distinct_coordinate_sets": len(by_digest),
    }
