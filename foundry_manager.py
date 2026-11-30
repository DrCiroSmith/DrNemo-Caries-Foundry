"""Foundry Manager: Daemon Control, Priority Queueing, and Peptide Pre-Checks."""

import os
import signal
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

REPO_ROOT = Path(__file__).parent.resolve()
sys.path.insert(0, str(REPO_ROOT))

from vault import ContenderVault
from solubility_shield import (
    calc_net_charge_at_ph,
    calc_stephan_switch,
    count_protease_cleavage_sites,
    MAX_DONNAN_CHARGE_PH6,
)

LOG_FILE = REPO_ROOT / "data" / "logs" / "continuous_hunter.log"
SERVICE_NAME = "drnemo-discovery.service"
DASHBOARD_SERVICE_NAME = "drnemo-dashboard.service"
SAFE_AA = "ACFGHMNPQRSTVWY"
ALL_AA = "ACDEFGHIKLMNPQRSTVWY"


def _run_cmd(cmd: List[str]) -> Tuple[int, str, str]:
    try:
        res = subprocess.run(cmd, capture_output=True, text=True, timeout=30)
        return res.returncode, res.stdout.strip(), res.stderr.strip()
    except Exception as e:
        return 1, "", str(e)


def get_child_pids(parent_pid: int) -> List[int]:
    if parent_pid <= 0:
        return []
    code, stdout, _ = _run_cmd(["pgrep", "-P", str(parent_pid)])
    if code != 0 or not stdout:
        return []
    pids = []
    for line in stdout.splitlines():
        if line.strip().isdigit():
            cpid = int(line.strip())
            pids.append(cpid)
            pids.extend(get_child_pids(cpid))
    return list(set(pids))


def get_process_state(pid: int) -> Optional[str]:
    status_path = Path(f"/proc/{pid}/status")
    if not status_path.exists():
        return None
    try:
        for line in status_path.read_text(encoding="utf-8", errors="replace").splitlines():
            if line.startswith("State:"):
                return line.split(":", 1)[1].strip()
    except Exception:
        return None
    return None


def get_daemon_status() -> Dict[str, Any]:
    vault = ContenderVault()
    code, stdout, _ = _run_cmd([
        "systemctl", "--user", "show", SERVICE_NAME, "--property=ActiveState,SubState,MainPID"
    ])
    props = dict(
        (k.strip(), v.strip()) for line in stdout.splitlines() if "=" in line for k, v in [line.split("=", 1)]
    ) if code == 0 else {}
    active_state = props.get("ActiveState", "inactive")
    main_pid = int(props["MainPID"]) if props.get("MainPID", "0").isdigit() else 0

    status, badge, proc_state, child_pids = "STOPPED", "STOPPED", None, []
    if active_state == "active" and main_pid > 0:
        proc_state = get_process_state(main_pid)
        child_pids = get_child_pids(main_pid)
        is_paused = bool(proc_state and "T" in proc_state.split()[0])
        status, badge = ("PAUSED", "PAUSED") if is_paused else ("ACTIVE", "HUNTING (Active)")
    elif active_state == "active":
        status, badge = "ACTIVE", "HUNTING (Active)"

    last_logs = []
    if LOG_FILE.exists():
        try:
            last_logs = [l.strip() for l in LOG_FILE.read_text(encoding="utf-8", errors="replace").splitlines()[-5:] if l.strip()]
        except Exception:
            pass

    return {
        "status": status, "badge": badge, "active_state": active_state,
        "pid": main_pid if main_pid > 0 else None, "child_pids": child_pids, "proc_state": proc_state,
        "vault_count": vault.get_count(), "latest_contender": vault.get_latest_contender(),
        "top_leads": vault.get_top_contenders(limit=5), "priority_queue": vault.get_priority_queue(limit=10),
        "last_logs": last_logs,
    }


def _signal_tree(status_info: Dict[str, Any], sig: int):
    pid = status_info.get("pid")
    if not pid:
        return []
    signaled = []
    for p in [pid] + status_info.get("child_pids", []):
        try:
            os.kill(p, sig)
            signaled.append(p)
        except ProcessLookupError:
            pass
    return signaled


def _systemctl_action(verb: str) -> Tuple[bool, str]:
    cur = get_daemon_status()
    if cur["status"] == "PAUSED" and verb in ("restart", "stop"):
        _signal_tree(cur, signal.SIGCONT)
    code, out, err = _run_cmd(["systemctl", "--user", verb, SERVICE_NAME])
    if code == 0:
        return True, f"Executed {verb} on {SERVICE_NAME} cleanly."
    return False, f"Failed to {verb} service: {err or out}"


def start_or_resume_daemon() -> Tuple[bool, str]:
    cur = get_daemon_status()
    if cur["status"] == "PAUSED" and cur.get("pid"):
        _signal_tree(cur, signal.SIGCONT)
        return True, f"Resumed hunter process (PID {cur['pid']}) with SIGCONT."
    return _systemctl_action("start")


def pause_daemon() -> Tuple[bool, str]:
    cur = get_daemon_status()
    if cur["status"] == "STOPPED" or not cur.get("pid"):
        return False, "Daemon is not currently running; cannot pause."
    try:
        pids = _signal_tree(cur, signal.SIGSTOP)
        return True, f"Paused hunter processes (PIDs: {pids}) with SIGSTOP."
    except Exception as e:
        return False, f"Failed to pause daemon: {e}"


def restart_daemon() -> Tuple[bool, str]:
    return _systemctl_action("restart")


def stop_daemon() -> Tuple[bool, str]:
    return _systemctl_action("stop")


def run_immediate_cycle() -> Tuple[bool, str]:
    python_bin = REPO_ROOT / ".venv" / "bin" / "python"
    if not python_bin.exists():
        python_bin = Path(sys.executable)
    try:
        subprocess.Popen(
            [str(python_bin), str(REPO_ROOT / "scripts" / "continuous_hunter.py"), "--single-cycle"],
            cwd=str(REPO_ROOT), stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, start_new_session=True,
        )
        return True, "Triggered 1 immediate evolutionary cycle in background worker."
    except Exception as e:
        return False, f"Failed to launch immediate cycle: {e}"


def compute_dynamic_box_size(seq: str) -> float:
    return round(28.0 + max(0.0, (len(seq.strip()) - 9) * 1.2), 2)


def get_torsion_warning(seq: str) -> Optional[str]:
    seq_len = len(seq.strip())
    if seq_len > 20:
        return f"Caution: Macrocycle length ({seq_len} residues) exceeds 20 residues; Vina torsion search degrades."
    return None


def validate_cyclic_sequence(seq: str) -> Tuple[bool, str]:
    seq = seq.strip().upper()
    if not seq:
        return False, "Sequence cannot be empty."
    if len(seq) < 5 or len(seq) > 30:
        return False, f"Sequence length {len(seq)} outside supported range (5-30 residues)."
    if not (seq.startswith("C") and seq.endswith("C")):
        return False, "Cyclic peptide must start and end with Cysteine ('C')."
    invalid = set(seq) - set(ALL_AA)
    if invalid:
        return False, f"Sequence contains invalid amino acid codes: {', '.join(sorted(invalid))}"
    return True, seq


def precheck_sequence(seq: str) -> Dict[str, Any]:
    seq = seq.strip().upper()
    if not seq or any(c not in ALL_AA for c in seq):
        return {
            "sequence": seq, "length": len(seq), "valid": False,
            "error": "Sequence contains empty or non-standard amino acid characters.",
            "precheck_passed": False,
        }
    q72, q60, q52 = (calc_net_charge_at_ph(seq, p) for p in (7.2, 6.0, 5.2))
    delta_q = calc_stephan_switch(seq)["delta_q_stephan"]
    p_sites = count_protease_cleavage_sites(seq)["cleavage_site_count"]
    donnan_ok, stephan_ok, protease_ok = q60 <= MAX_DONNAN_CHARGE_PH6, delta_q >= 1.0, p_sites == 0
    return {
        "sequence": seq, "length": len(seq), "valid": True, "q_ph72": q72, "q_ph60": q60, "q_ph52": q52,
        "delta_q_stephan": delta_q, "protease_sites": p_sites,
        "donnan_pass": donnan_ok, "stephan_pass": stephan_ok, "protease_pass": protease_ok,
        "precheck_passed": bool(donnan_ok and stephan_ok and protease_ok),
        "box_size_angstrom": compute_dynamic_box_size(seq),
        "torsion_warning": get_torsion_warning(seq),
    }


def mutate_sequence(seq: str, pos: int, target_aa: str) -> Tuple[bool, str]:
    seq, target_aa = seq.strip().upper(), target_aa.strip().upper()
    if pos < 2 or pos > len(seq) - 1:
        return False, f"Position {pos} is invalid. Can only mutate internal residues (2..{len(seq)-1})."
    if target_aa not in ALL_AA:
        return False, f"Target amino acid '{target_aa}' is invalid."
    chars = list(seq)
    chars[pos - 1] = target_aa
    return True, "".join(chars)


def generate_all_single_site_variants(seq: str, aa_palette: str = SAFE_AA) -> List[str]:
    seq = seq.strip().upper()
    return [
        seq[:pos] + aa + seq[pos + 1:]
        for pos in range(1, len(seq) - 1)
        for aa in aa_palette
        if aa != seq[pos]
    ]


def enqueue_sequence_for_docking(seq: str, generation: int = 4) -> Tuple[bool, str, int]:
    valid, res = validate_cyclic_sequence(seq)
    if not valid:
        return False, res, -1
    clean_seq = res
    item_id = ContenderVault().enqueue_priority(clean_seq, generation=generation)
    status = get_daemon_status()["status"]
    if status == "STOPPED":
        run_immediate_cycle()
        msg = f"Enqueued #{item_id}: {clean_seq} (Launched background worker)"
    elif status == "PAUSED":
        msg = f"Enqueued #{item_id}: {clean_seq} (Daemon PAUSED)"
    else:
        msg = f"Enqueued #{item_id}: {clean_seq} (Queued for active daemon)"
    return True, msg, item_id
