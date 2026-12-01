"""
Foundry Contender Vault: SQLite Database and Ledger for Cyclic Peptide Candidates
Author: Dr. Roi Castrellon, DDS (DrNemo Caries Foundry)

Schema: 20 fields recording AutoDock Vina, Vinardo, OpenMM relaxation,
Stephan-curve pH switches, Donnan equilibrium, and falsification status.
"""

import csv
import math
import sqlite3
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple
from datetime import datetime, timezone

AFFINITY_CUTOFF_KCAL = -7.50
SELECTIVITY_CUTOFF_KCAL = -0.80
STEPHAN_SWITCH_CUTOFF = 1.0
DISULFIDE_MIN_ANGSTROM = 1.95
DISULFIDE_MAX_ANGSTROM = 2.25
DONNAN_MAX_CHARGE_PH6 = 4.0

# Falsification status vocabulary (single source of truth).
# A candidate that clears every in silico gate is NOT corroborated: surviving a
# screen is not evidence of enzyme inhibition.
STATUS_SURVIVED = "SURVIVED_ALL_GATES"
LEGACY_SURVIVED_STATUSES = ("CORROBORATED", "NOT_CORROBORATED")
SURVIVED_STATUSES = (STATUS_SURVIVED,) + LEGACY_SURVIVED_STATUSES

STATUS_MEANINGS = {
    STATUS_SURVIVED: "cleared every in silico gate; not evidence of inhibition",
    "FALSIFIED_BROKEN_DISULFIDE": "disulfide distance outside the accepted range",
    "FALSIFIED_ORAL_BARRIER": (
        "failed at least one of three unrelated oral-barrier criteria, which share this one status: "
        "Donnan charge ceiling at pH 6.0, Stephan switch delta_q >= 1.0 (equivalent to a histidine "
        "count of two or more when D = E = Y = 0), or any trypsin cleavage site."
    ),
    "FALSIFIED_AMYLASE_CROSSREACTIVITY": "failed the human salivary amylase selectivity gate",
    "SUBTHRESHOLD_AFFINITY": "docked above the affinity gate",
    "SCRAMBLED_NULL_CONTROL": "charge-matched sequence permutation control, not a design",
    "EVALUATION_ERROR": "pipeline failure, no verdict",
}

_SURVIVED_SQL = "(" + ", ".join(f"'{s}'" for s in SURVIVED_STATUSES) + ")"
CONTENDER_FIELDS = [
    "contender_id", "sequence", "generation", "heavy_atoms",
    "vina_3aic_kcal", "vinardo_3aic_kcal", "ligand_efficiency",
    "vina_1smd_kcal", "selectivity_ddg", "openmm_relaxed_kj",
    "ss_bond_angstrom", "q_ph72", "q_ph60", "q_ph52",
    "delta_q_stephan", "protease_sites", "pareto_rank",
    "falsification_status", "pose_sha256", "evaluated_at_utc",
]

REPO_ROOT = Path(__file__).parent.resolve()
DATA_DIR = REPO_ROOT / "data"
DEFAULT_DB_PATH = DATA_DIR / "foundry_contenders.sqlite"
DEFAULT_CSV_PATH = DATA_DIR / "contenders_ledger.csv"


def _is_finite_num(val: Any) -> bool:
    if val is None or isinstance(val, bool):
        return False
    try:
        return math.isfinite(float(val))
    except (TypeError, ValueError):
        return False


def _is_valid_disulfide(val: Any) -> bool:
    return _is_finite_num(val) and DISULFIDE_MIN_ANGSTROM <= float(val) <= DISULFIDE_MAX_ANGSTROM


def classify_contender(
    vina_3aic_kcal: Any,
    selectivity_ddg: Any,
    ss_bond_angstrom: Any,
    q_ph60: Any,
    delta_q_stephan: Any,
    protease_sites: Any,
    donnan_max_charge: float = DONNAN_MAX_CHARGE_PH6,
) -> Tuple[str, int]:
    """Assign canonical falsification status and rank across all screening gates."""
    if isinstance(delta_q_stephan, dict):
        delta_q_stephan = delta_q_stephan.get("delta_q_stephan")
    if not _is_valid_disulfide(ss_bond_angstrom):
        return "FALSIFIED_BROKEN_DISULFIDE", 3
    if (
        not _is_finite_num(q_ph60)
        or float(q_ph60) > donnan_max_charge
        or not _is_finite_num(delta_q_stephan)
        or float(delta_q_stephan) < STEPHAN_SWITCH_CUTOFF
        or not _is_finite_num(protease_sites)
        or int(float(protease_sites)) != 0
    ):
        return "FALSIFIED_ORAL_BARRIER", 2
    if not _is_finite_num(selectivity_ddg) or float(selectivity_ddg) > SELECTIVITY_CUTOFF_KCAL:
        return "FALSIFIED_AMYLASE_CROSSREACTIVITY", 2
    if not _is_finite_num(vina_3aic_kcal) or float(vina_3aic_kcal) > AFFINITY_CUTOFF_KCAL:
        return "SUBTHRESHOLD_AFFINITY", 2
    return STATUS_SURVIVED, 1


class ContenderVault:
    def __init__(self, db_path: Path = DEFAULT_DB_PATH, ledger_csv: Optional[Path] = None):
        self.db_path = Path(db_path)
        if ledger_csv is not None:
            self.ledger_csv = Path(ledger_csv)
        elif self.db_path == DEFAULT_DB_PATH:
            self.ledger_csv = DEFAULT_CSV_PATH
        else:
            self.ledger_csv = self.db_path.parent / f"{self.db_path.stem}_ledger.csv"

        self.db_path.parent.mkdir(parents=True, exist_ok=True)
        self.ledger_csv.parent.mkdir(parents=True, exist_ok=True)
        self._init_db()

    def _connect(self, row_factory: bool = False) -> sqlite3.Connection:
        conn = sqlite3.connect(self.db_path)
        if row_factory:
            conn.row_factory = sqlite3.Row
        return conn

    def _fetch_one(self, sql: str, params: tuple = ()) -> Optional[Dict[str, Any]]:
        with self._connect(row_factory=True) as conn:
            row = conn.execute(sql, params).fetchone()
        return dict(row) if row else None

    def _fetch_all(self, sql: str, params: tuple = ()) -> List[Dict[str, Any]]:
        with self._connect(row_factory=True) as conn:
            rows = conn.execute(sql, params).fetchall()
        return [dict(r) for r in rows]

    def _contenders_table_sql(self, table_name: str = "contenders") -> str:
        return f"""
            CREATE TABLE IF NOT EXISTS {table_name} (
                contender_id TEXT PRIMARY KEY,
                sequence TEXT NOT NULL,
                generation INTEGER NOT NULL,
                heavy_atoms INTEGER NOT NULL,
                vina_3aic_kcal REAL NOT NULL,
                vinardo_3aic_kcal REAL NOT NULL,
                ligand_efficiency REAL NOT NULL,
                vina_1smd_kcal REAL NOT NULL,
                selectivity_ddg REAL NOT NULL,
                openmm_relaxed_kj REAL,
                ss_bond_angstrom REAL NOT NULL,
                q_ph72 REAL NOT NULL,
                q_ph60 REAL NOT NULL,
                q_ph52 REAL NOT NULL,
                delta_q_stephan REAL NOT NULL,
                protease_sites INTEGER NOT NULL,
                pareto_rank INTEGER NOT NULL,
                falsification_status TEXT NOT NULL,
                pose_sha256 TEXT NOT NULL,
                evaluated_at_utc TEXT NOT NULL
            );
        """

    def _create_contenders_indexes(self, conn: sqlite3.Connection):
        conn.executescript("""
            CREATE INDEX IF NOT EXISTS idx_status ON contenders(falsification_status);
            CREATE INDEX IF NOT EXISTS idx_vina ON contenders(vina_3aic_kcal);
            CREATE INDEX IF NOT EXISTS idx_rank ON contenders(pareto_rank);
            CREATE INDEX IF NOT EXISTS idx_sequence ON contenders(sequence);
        """)

    def _migrate_openmm_nullable(self, conn: sqlite3.Connection) -> bool:
        """Upgrade legacy contenders tables where openmm_relaxed_kj had NOT NULL."""
        cols = conn.execute("PRAGMA table_info(contenders)").fetchall()
        needs_migration = any(c[1] == "openmm_relaxed_kj" and c[3] == 1 for c in cols)
        if not needs_migration:
            return False
        col_list = ", ".join(CONTENDER_FIELDS)
        conn.execute("DROP TABLE IF EXISTS contenders_migrated")
        conn.execute(self._contenders_table_sql("contenders_migrated"))
        conn.execute(f"INSERT INTO contenders_migrated ({col_list}) SELECT {col_list} FROM contenders")
        conn.execute("DROP TABLE contenders")
        conn.execute("ALTER TABLE contenders_migrated RENAME TO contenders")
        self._create_contenders_indexes(conn)
        return True

    def _init_db(self):
        """Initialize the SQLite schema with the 20 canonical fields and priority queue."""
        with self._connect() as conn:
            conn.executescript(self._contenders_table_sql("contenders") + """
                CREATE INDEX IF NOT EXISTS idx_status ON contenders(falsification_status);
                CREATE INDEX IF NOT EXISTS idx_vina ON contenders(vina_3aic_kcal);
                CREATE INDEX IF NOT EXISTS idx_rank ON contenders(pareto_rank);
                CREATE INDEX IF NOT EXISTS idx_sequence ON contenders(sequence);
                CREATE TABLE IF NOT EXISTS priority_queue (
                    id INTEGER PRIMARY KEY AUTOINCREMENT,
                    sequence TEXT NOT NULL,
                    generation INTEGER DEFAULT 4,
                    status TEXT NOT NULL DEFAULT 'QUEUED',
                    submitted_at TEXT NOT NULL,
                    completed_at TEXT,
                    result_vina REAL,
                    result_status TEXT,
                    error TEXT
                );
                CREATE INDEX IF NOT EXISTS idx_pq_status ON priority_queue(status);
            """)

    def add_contender(self, data: Dict[str, Any]):
        """Insert a contender record into SQLite and append to CSV ledger."""
        rec = dict(data)
        if "evaluated_at_utc" not in rec:
            rec["evaluated_at_utc"] = datetime.now(timezone.utc).isoformat()

        invalid_core = False
        for inf_field in ("generation", "heavy_atoms", "protease_sites", "pareto_rank"):
            v = rec.get(inf_field)
            if isinstance(v, bool):
                raise ValueError(f"Boolean is invalid for integer column {inf_field}")
            if v is None:
                rec[inf_field] = 0
                invalid_core = True
                continue
            try:
                f = float(v)
            except (TypeError, ValueError) as exc:
                raise ValueError(f"Invalid value for integer column {inf_field}: {v!r}") from exc
            if not math.isfinite(f):
                rec[inf_field] = 0
                invalid_core = True
            else:
                iv = int(f)
                rec[inf_field] = iv
                if inf_field in ("generation", "heavy_atoms", "protease_sites") and iv < 0:
                    invalid_core = True

        # Optional openmm_relaxed_kj preserves None as SQL NULL when minimization was not run/failed,
        # while strictly rejecting NaN/Inf floats and non-numeric values rather than fabricating 0.0.
        om = rec.get("openmm_relaxed_kj")
        if isinstance(om, bool):
            raise ValueError("Boolean is invalid for openmm_relaxed_kj")
        if om is None:
            rec["openmm_relaxed_kj"] = None
        else:
            try:
                omf = float(om)
            except (TypeError, ValueError) as exc:
                raise ValueError(f"Invalid value for openmm_relaxed_kj: {om!r}") from exc
            if not math.isfinite(omf):
                raise ValueError(f"Non-finite value for openmm_relaxed_kj: {om!r}")
            rec["openmm_relaxed_kj"] = omf

        # Core numeric gate fields: reject non-numeric strings, map NaN/Inf/None to 0.0 + failed status.
        ss_raw = rec.get("ss_bond_angstrom")
        if isinstance(ss_raw, bool):
            raise ValueError("Boolean is invalid for ss_bond_angstrom")
        for nf in (
            "vina_3aic_kcal", "vinardo_3aic_kcal", "ligand_efficiency",
            "vina_1smd_kcal", "selectivity_ddg",
            "ss_bond_angstrom", "q_ph72", "q_ph60", "q_ph52", "delta_q_stephan",
        ):
            v = rec.get(nf)
            if isinstance(v, bool):
                raise ValueError(f"Boolean is invalid for float column {nf}")
            if v is None:
                rec[nf] = 0.0
                if nf != "ss_bond_angstrom":
                    invalid_core = True
                continue
            try:
                f = float(v)
            except (TypeError, ValueError) as exc:
                raise ValueError(f"Invalid value for float column {nf}: {v!r}") from exc
            if not math.isfinite(f):
                rec[nf] = 0.0
                if nf != "ss_bond_angstrom":
                    invalid_core = True
            else:
                rec[nf] = f

        if not _is_valid_disulfide(ss_raw):
            rec["falsification_status"] = "FALSIFIED_BROKEN_DISULFIDE"
            rec["pareto_rank"] = 3
        elif invalid_core:
            rec["falsification_status"] = "EVALUATION_ERROR"
            rec["pareto_rank"] = 3

        row = [rec.get(f) for f in CONTENDER_FIELDS]
        placeholders = ", ".join(["?"] * len(CONTENDER_FIELDS))
        insert_sql = (
            f"INSERT OR REPLACE INTO contenders ({', '.join(CONTENDER_FIELDS)}) "
            f"VALUES ({placeholders})"
        )
        cid = rec.get("contender_id")
        with self._connect() as conn:
            existed = (
                conn.execute("SELECT 1 FROM contenders WHERE contender_id = ? LIMIT 1", (cid,)).fetchone()
                is not None
            )
            try:
                conn.execute(insert_sql, row)
            except sqlite3.IntegrityError:
                if rec["openmm_relaxed_kj"] is None and self._migrate_openmm_nullable(conn):
                    conn.execute(insert_sql, row)
                else:
                    raise

        if existed:
            self.export_ledger_csv()
        else:
            file_exists = self.ledger_csv.exists() and self.ledger_csv.stat().st_size > 0
            with open(self.ledger_csv, "a", newline="", encoding="utf-8") as f:
                writer = csv.DictWriter(f, fieldnames=CONTENDER_FIELDS)
                if not file_exists:
                    writer.writeheader()
                writer.writerow({f: rec.get(f) for f in CONTENDER_FIELDS})

    def get_contender(self, contender_id: str) -> Optional[Dict[str, Any]]:
        return self._fetch_one(
            "SELECT * FROM contenders WHERE contender_id = ? OR sequence = ? LIMIT 1;",
            (contender_id, contender_id),
        )

    def get_contender_by_sequence(self, sequence: str) -> Optional[Dict[str, Any]]:
        return self._fetch_one(
            "SELECT * FROM contenders WHERE sequence = ? LIMIT 1;",
            (sequence.strip().upper(),),
        )

    def has_sequence(self, sequence: str) -> bool:
        with self._connect() as conn:
            row = conn.execute(
                "SELECT 1 FROM contenders WHERE sequence = ? LIMIT 1;",
                (sequence.strip().upper(),),
            ).fetchone()
        return row is not None

    def get_all_contenders(self) -> List[Dict[str, Any]]:
        return self._fetch_all(
            "SELECT * FROM contenders ORDER BY pareto_rank ASC, vina_3aic_kcal ASC"
        )

    def get_top_contenders(self, limit: int = 10) -> List[Dict[str, Any]]:
        return self._fetch_all(
            f"""
            SELECT * FROM contenders
            ORDER BY
                CASE
                    WHEN falsification_status IN {_SURVIVED_SQL}
                         AND delta_q_stephan >= 1.0
                         AND protease_sites = 0
                         AND selectivity_ddg <= -0.80
                         AND q_ph60 <= 4.0 THEN 1
                    WHEN falsification_status IN {_SURVIVED_SQL} THEN 3
                    ELSE pareto_rank
                END ASC,
                vina_3aic_kcal ASC
            LIMIT ?
            """,
            (limit,),
        )

    def get_count(self) -> int:
        with self._connect() as conn:
            return conn.execute("SELECT COUNT(*) FROM contenders").fetchone()[0]

    def get_pareto_champion(self) -> Optional[Dict[str, Any]]:
        """Return best-scoring row that survived every gate."""
        return self._fetch_one(f"""
            SELECT * FROM contenders
            WHERE falsification_status IN {_SURVIVED_SQL}
              AND delta_q_stephan >= 1.0
              AND protease_sites = 0
              AND selectivity_ddg <= -0.80
              AND q_ph60 <= 4.0
              AND ss_bond_angstrom >= 1.95 AND ss_bond_angstrom <= 2.25
            ORDER BY pareto_rank ASC, vina_3aic_kcal ASC, selectivity_ddg ASC
            LIMIT 1
        """)

    def get_rank_1_contenders(self) -> List[Dict[str, Any]]:
        return self._fetch_all(f"""
            SELECT * FROM contenders
            WHERE pareto_rank = 1
              AND falsification_status IN {_SURVIVED_SQL}
              AND delta_q_stephan >= 1.0
              AND protease_sites = 0
              AND selectivity_ddg <= -0.80
              AND q_ph60 <= 4.0
              AND ss_bond_angstrom >= 1.95 AND ss_bond_angstrom <= 2.25
            ORDER BY vina_3aic_kcal ASC, selectivity_ddg ASC
        """)

    def export_ledger_csv(self):
        rows = self.get_all_contenders()
        if not rows:
            return
        with open(self.ledger_csv, "w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=CONTENDER_FIELDS)
            writer.writeheader()
            writer.writerows(rows)

    def get_latest_contender(self) -> Optional[Dict[str, Any]]:
        return self._fetch_one("SELECT * FROM contenders ORDER BY evaluated_at_utc DESC LIMIT 1")

    def enqueue_priority(self, sequence: str, generation: int = 4) -> int:
        now_utc = datetime.now(timezone.utc).isoformat()
        with self._connect() as conn:
            cur = conn.execute(
                "INSERT INTO priority_queue (sequence, generation, status, submitted_at) VALUES (?, ?, 'QUEUED', ?)",
                (sequence.strip().upper(), generation, now_utc),
            )
            return cur.lastrowid

    def get_next_priority_item(self) -> Optional[Dict[str, Any]]:
        return self._fetch_one(
            "SELECT * FROM priority_queue WHERE status = 'QUEUED' ORDER BY id ASC LIMIT 1"
        )

    def update_priority_status(
        self,
        item_id: int,
        status: str,
        result_vina: Optional[float] = None,
        result_status: Optional[str] = None,
        error: Optional[str] = None,
    ):
        completed_at = datetime.now(timezone.utc).isoformat() if status in ("COMPLETED", "FAILED") else None
        with self._connect() as conn:
            conn.execute(
                """
                UPDATE priority_queue
                SET status = ?,
                    completed_at = COALESCE(?, completed_at),
                    result_vina = COALESCE(?, result_vina),
                    result_status = COALESCE(?, result_status),
                    error = COALESCE(?, error)
                WHERE id = ?
                """,
                (status, completed_at, result_vina, result_status, error, item_id),
            )

    def get_priority_queue(self, limit: int = 10) -> List[Dict[str, Any]]:
        return self._fetch_all("SELECT * FROM priority_queue ORDER BY id DESC LIMIT ?", (limit,))


if __name__ == "__main__":
    v = ContenderVault()
    print(f"Contender Vault ready at {v.db_path}. Total records: {v.get_count()}")
