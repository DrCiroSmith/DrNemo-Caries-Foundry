import json
import os
import re
import sqlite3
import sys
from pathlib import Path

import pandas as pd
import streamlit as st
import streamlit.components.v1 as components

try:
    from dotenv import load_dotenv
except ImportError:
    load_dotenv = lambda: None

REPO_ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO_ROOT))

import foundry_manager as fm
from vault import ContenderVault, STATUS_SURVIVED

load_dotenv()


def resolve_base_dir():
    if "DRNEMO_DATA_DIR" in os.environ and Path(os.environ["DRNEMO_DATA_DIR"]).exists():
        return Path(os.environ["DRNEMO_DATA_DIR"]), False
    home_dir = Path.home() / "drnemo_research"
    if (home_dir / "results" / "master_scores.csv").exists():
        return home_dir, False
    bundled_demo = REPO_ROOT / "demo_data"
    if bundled_demo.exists():
        return bundled_demo, True
    return home_dir, False


BASE_DIR, IS_DEMO_DATA = resolve_base_dir()
DATA_DIR = REPO_ROOT / "data"
RESULTS_DIR = BASE_DIR / "results"
DEMO_RESULTS = REPO_ROOT / "demo_data" / "results"
SQLITE_FILE = DATA_DIR / "foundry_contenders.sqlite"
LEDGER_FILE = DATA_DIR / "contenders_ledger.csv"
SCORES_FILE = LEDGER_FILE if LEDGER_FILE.exists() else (RESULTS_DIR / "master_scores.csv")
BENCHMARK_FILE = DEMO_RESULTS / "falsification_benchmark.json"
POSES_DIR = DATA_DIR / "poses"
ANALYSIS_DIR = RESULTS_DIR / "analysis"
COMPLETED_DIR = BASE_DIR / "jobs" / "completed"
PENDING_DIR = BASE_DIR / "jobs" / "pending"
TARGETS_FILE = REPO_ROOT / "targets.json"
VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")

_LEGACY_PROJECT_MAP = {
    "S_mutans_GtfB_Insoluble": "S_mutans_GTF_SI_3AIC",
    "S_mutans_Baseline": "S_mutans_GTF_SI_3AIC",
    "smutans": "S_mutans_GTF_SI_3AIC",
    "smutans_adhesion_blocker_01": "S_mutans_GTF_SI_3AIC",
    "sample_smutans": "S_mutans_GTF_SI_3AIC",
    "S_mutans_GtfB_Glucan": "S_mutans_GTF_SI_3AIC",
}

_AA_COLOR = {
    **dict.fromkeys("AILMFWYV", "#e67e22"),
    **dict.fromkeys("STNQ", "#2ecc71"),
    **dict.fromkeys("RHK", "#3498db"),
    **dict.fromkeys("DE", "#e74c3c"),
    **dict.fromkeys("CGP", "#95a5a6"),
}


def extract_peptide(job_id):
    text = str(job_id)
    return text.split("variant_")[-1] if "variant_" in text else text


def is_duplicate(peptide_seq, project, df_scores=None):
    job_id = f"{project}_variant_{peptide_seq}"
    if PENDING_DIR.exists() and (PENDING_DIR / f"{job_id}.json").exists():
        return True, "already queued in pending"
    if df_scores is not None and not df_scores.empty:
        if "Job_ID" in df_scores.columns and job_id in df_scores["Job_ID"].values:
            return True, "already evaluated in contenders vault"
        if "sequence" in df_scores.columns and peptide_seq in df_scores["sequence"].values:
            return True, "sequence already evaluated in contenders vault"
    return False, ""


def create_job_json(peptide_seq, project, targets_data, note=""):
    if project not in targets_data:
        return False, f"Project {project} not in targets.json"
    job_id = f"{project}_variant_{peptide_seq}"
    job = {
        "job_id": job_id,
        "protein_sequence": targets_data[project].get("sequence", ""),
        "peptide_sequence": peptide_seq,
        "project": project,
        "notes": note or "Manual submission from dashboard.",
    }
    PENDING_DIR.mkdir(parents=True, exist_ok=True)
    (PENDING_DIR / f"{job_id}.json").write_text(json.dumps(job, indent=4), encoding="utf-8")
    return True, job_id


def load_foundry_data():
    df = None
    if SQLITE_FILE.exists():
        try:
            with sqlite3.connect(SQLITE_FILE) as conn:
                df = pd.read_sql_query(
                    "SELECT * FROM contenders ORDER BY pareto_rank ASC, vina_3aic_kcal ASC",
                    conn,
                )
        except Exception:
            df = None

    for candidate in (LEDGER_FILE, SCORES_FILE):
        if df is None and candidate.exists():
            try:
                df = pd.read_csv(candidate)
            except Exception:
                df = None

    if df is not None and not df.empty:
        if "Timestamp" not in df.columns:
            df["Timestamp"] = df.get("evaluated_at_utc", "2026-11-16T20:00:00")
        if "Job_ID" not in df.columns:
            df["Job_ID"] = (
                df["contender_id"]
                if "contender_id" in df.columns
                else (df["sequence"].apply(lambda s: f"contender_{s}") if "sequence" in df.columns else "contender_00")
            )
        if "Peptide_Sequence" not in df.columns:
            if "sequence" in df.columns:
                df["Peptide_Sequence"] = df["sequence"]
            elif "Peptide_Seq" in df.columns:
                df["Peptide_Sequence"] = df["Peptide_Seq"]
            else:
                df["Peptide_Sequence"] = df["Job_ID"].apply(extract_peptide)
        if "Status" not in df.columns:
            if "falsification_status" in df.columns:
                def _display_status(raw_status):
                    s = str(raw_status).upper()
                    if s in (STATUS_SURVIVED, "SURVIVED", "CORROBORATED", "NOT_CORROBORATED", "SUCCESS", "PASS"):
                        return "SURVIVED"
                    if s == "SCRAMBLED_NULL_CONTROL":
                        return "SCRAMBLED_NULL"
                    return "FALSIFIED"

                df["Status"] = df["falsification_status"].apply(_display_status)
            else:
                df["Status"] = "SURVIVED"
        if "Project" not in df.columns or df["Project"].isnull().all():
            df["Project"] = "S_mutans_GTF_SI_3AIC"
        else:
            df["Project"] = df["Project"].map(lambda p: _LEGACY_PROJECT_MAP.get(p, p))
        if "Timestamp" in df.columns:
            df = df.sort_values(by="Timestamp", ascending=False)
    return df


def colorize_sequence(seq):
    return "".join(
        f"<span style='color:{_AA_COLOR.get(c.upper(), '#ffffff')}; font-weight:bold;' title='Amino Acid: {c}'>{c}</span>"
        for c in str(seq)
    )


def apply_lab_styling(df_to_style):
    good = "background-color: #064e3b; color: #6ee7b7; font-weight: bold;"
    great = "background-color: #1e3a8a; color: #93c5fd; font-weight: bold;"
    bad = "background-color: #7f1d1d; color: #fca5a5;"

    def _rule_styler(pred):
        def _fn(val):
            try:
                return pred(float(val))
            except (TypeError, ValueError):
                return ""
        return _fn

    rules = {
        "vina_3aic_kcal": _rule_styler(lambda v: great if v <= -8.0 else (good if v <= -7.5 else bad)),
        "selectivity_ddg": _rule_styler(lambda v: good if v <= -0.80 else bad),
        "delta_q_stephan": _rule_styler(lambda v: good if v >= 1.0 else bad),
        "protease_sites": _rule_styler(lambda v: good if int(v) == 0 else bad),
    }
    styler = df_to_style.style
    for col, fn in rules.items():
        if col in df_to_style.columns:
            styler = styler.map(fn, subset=[col])
    return styler


_VENDORED_3DMOL = REPO_ROOT / "docs" / "vendor" / "3Dmol-min.js"
_3DMOL_JS_TAG = (
    f"<script>{_VENDORED_3DMOL.read_text(encoding='utf-8')}</script>"
    if _VENDORED_3DMOL.exists()
    else '<script src="https://3Dmol.org/build/3Dmol-min.js"></script>'
)


def _render_3dmol_panel(container, title, caption, dom_id, var_name, safe_pdb, style_js, zoom_js="v.zoomTo();"):
    nav = (
        f"<div style='position:absolute;bottom:8px;left:50%;transform:translateX(-50%);z-index:100;"
        f"background:rgba(10,12,20,0.85);padding:4px 8px;border-radius:8px;display:flex;gap:4px;'>"
        f"<button onclick='window.{var_name}.zoom(1.3)'>+</button>"
        f"<button onclick='window.{var_name}.zoom(0.7)'>-</button>"
        f"<button onclick='window.{var_name}.spin(\"y\",0.5)'>Spin</button>"
        f"<button onclick='window.{var_name}.spin(false)'>Stop</button>"
        f"<button onclick='window.{var_name}.zoomTo()'>Reset</button></div>"
    )
    html = f"""
    <div style="height:350px;width:100%;position:relative;">
      <div id="{dom_id}" style="height:100%;width:100%;position:absolute;"></div>
    </div>
    {_3DMOL_JS_TAG}
    <script>
      function render_{dom_id}() {{
        if (typeof $3Dmol === 'undefined') {{ setTimeout(render_{dom_id}, 100); return; }}
        let el = document.getElementById('{dom_id}');
        let v = $3Dmol.createViewer(el, {{backgroundColor:'#0f172a'}});
        window.{var_name} = v;
        v.addModel({safe_pdb}, "pdb");
        {style_js}
        {zoom_js}
        v.render();
        el.insertAdjacentHTML('beforeend', `{nav}`);
      }}
      render_{dom_id}();
    </script>
    """
    with container:
        st.markdown(f"##### {title}")
        components.html(html, height=380)
        st.caption(caption)


st.set_page_config(page_title="Dr. Nemo: In-Silico Dental Lab", layout="wide", initial_sidebar_state="expanded")
st.markdown(
    """
    <style>
    .main { background-color: #0e1117; color: #c8d6e5; }
    .seq-box { font-family: monospace; background: #1e293b; padding: 12px; border-radius: 6px; border: 1px solid #334155; }
    .workflow-card { background: #1e293b; border-left: 4px solid #38bdf8; padding: 14px; border-radius: 8px; margin-bottom: 12px; }
    </style>
    """,
    unsafe_allow_html=True,
)

_, title_col = st.columns([1, 14])
with title_col:
    st.title("Dr. Nemo: In-Silico Dental Lab")
    st.caption("28 A Active-Site Cleft Docking | AutoDock Vina v1.2.7 & Vinardo | RCSB 1SMD Amylase Counter-Screen | OpenMM Amber14/GBn2")

targets_data = json.loads(TARGETS_FILE.read_text(encoding="utf-8")) if TARGETS_FILE.exists() else {}
target_list = list(targets_data.keys()) or ["S_mutans_GTF_SI_3AIC"]

st.sidebar.header("Target Project Control")
selected_project = st.sidebar.selectbox("Active Target Protein", target_list)
if selected_project in targets_data:
    tinfo = targets_data[selected_project]
    st.sidebar.info(f"**Target:** {tinfo.get('name', selected_project)}\n\n{tinfo.get('description', '')}")

st.sidebar.divider()
st.sidebar.header("Biophysical Falsification Gates")
st.sidebar.markdown("""
- **Vina / Vinardo DG**: <= -7.50 kcal/mol (3AIC active cleft affinity)
- **1SMD Selectivity DDG**: <= -0.80 kcal/mol (Salivary amylase exclusion)
- **Stephan Switch DQ**: >= +1.00 (pH 5.2 acid-activation)
- **Donnan Barrier**: Q(pH 6.0) <= +4.0 (Chitosan compatibility)
- **Protease Resistance**: 0 Cleavage Sites (RP motif steric shield)
- **Disulfide Geometry**: S-S bond 1.95-2.25 A (Macrocycle lock; all 260 archive rows lie in 2.050-2.070 A)
""")

st.sidebar.divider()
st.sidebar.markdown("### Live Foundry Daemon")
sb_d = fm.get_daemon_status()
st.sidebar.metric("Daemon Status", sb_d["badge"])
st.sidebar.metric("Contenders Vault", f"{sb_d['vault_count']} candidates")
if sb_d.get("pid"):
    st.sidebar.caption(f"Main PID: `{sb_d['pid']}`")

sb_c1, sb_c2 = st.sidebar.columns(2)
with sb_c1:
    if st.sidebar.button("Start/Resume", key="sb_btn_start"):
        ok, msg = fm.start_or_resume_daemon()
        st.sidebar.success(msg) if ok else st.sidebar.error(msg)
        st.rerun()
with sb_c2:
    if st.sidebar.button("Pause", key="sb_btn_pause"):
        ok, msg = fm.pause_daemon()
        st.sidebar.info(msg) if ok else st.sidebar.error(msg)
        st.rerun()

df_scores = load_foundry_data()
if df_scores is not None and not df_scores.empty:
    project_df = df_scores[df_scores["Project"] == selected_project].copy() if "Project" in df_scores.columns else df_scores.copy()
else:
    project_df = pd.DataFrame()

vault = ContenderVault()
vault_count = len(df_scores) if df_scores is not None else 0
st.markdown(
    f"<div style='background:#131b28;border:1px solid #38bdf8;border-radius:10px;padding:12px 18px;margin-bottom:14px;display:flex;justify-content:space-between;'>"
    f"<span><strong>Vault Telemetry:</strong> {vault_count} evaluated records | <strong>Target:</strong> {selected_project}</span>"
    f"<span style='color:#38bdf8;'><strong>Daemon:</strong> {sb_d['badge']}</span></div>",
    unsafe_allow_html=True,
)

tab_cmd, tab1, tab_popper, tab7, tab5, tab2, tab3, tab6, tab4 = st.tabs([
    "Live Command & Sequence Lab",
    "Target Monitoring",
    "Karl Popper Falsification",
    "Foundry Strategy",
    "Expansion Status",
    "Leaderboard",
    "3D Structure Viewer",
    "Target Reference",
    "Manual",
])

with tab_cmd:
    st.header("Live Foundry Command & Custom Sequence Lab")
    c_ctl = st.columns(4)
    actions = [
        ("Start/Resume", fm.start_or_resume_daemon),
        ("Pause", fm.pause_daemon),
        ("Restart", fm.restart_daemon),
        ("Stop", fm.stop_daemon),
    ]
    for col, (lbl, fn) in zip(c_ctl, actions):
        if col.button(lbl, key=f"tab_btn_{lbl}"):
            ok, msg = fn()
            st.success(msg) if ok else st.error(msg)

    st.divider()
    st.subheader("Manual Sequence Input & Pre-Check")
    manual_seq = st.text_input("Cyclic sequence (C...C)", value="CAHWRPWHC", key="manual_seq_input")
    if manual_seq:
        clean_seq = manual_seq.strip().upper()
        pre = fm.precheck_sequence(clean_seq)
        st.json(pre)
        if not pre.get("valid", True):
            st.warning(pre.get("error", "Invalid sequence."))
        elif st.button("Queue Sequence", key="queue_seq_btn"):
            ok, qmsg, _ = fm.enqueue_sequence_for_docking(clean_seq)
            st.success(qmsg) if ok else st.warning(qmsg)

    pq = vault.get_priority_queue(limit=10)
    if pq:
        st.dataframe(pd.DataFrame(pq), use_container_width=True, hide_index=True)

with tab1:
    st.header(f"Target Monitoring: {selected_project}")
    if not project_df.empty:
        st.dataframe(apply_lab_styling(project_df.head(50)), use_container_width=True, hide_index=True)
    else:
        st.info("No rows loaded for this project.")

with tab_popper:
    st.header("Karl Popper Biophysical Falsification Suite")
    st.markdown(
        "Evaluates 12 disproof angles using **AutoDock Vina v1.2.7**, **Vinardo**, "
        "**RDKit (MMFF94 attempted, outcome unrecorded)**, and **OpenMM Amber14/GBn2**."
    )
    disproof_path = DATA_DIR / "exhaustive_disproof_report.json"
    if disproof_path.exists():
        disproof_data = json.loads(disproof_path.read_text(encoding="utf-8"))
        st.caption(
            "Historical pre-audit snapshot (`data/exhaustive_disproof_report.json`); "
            "stale labels on Angles 2, 5, and 12 (five seeds before excluding one byte-identical duplicate, "
            "raw proportion `0.5897`, and Angle 12 literal pass) are superseded by the corrected post-audit verdict "
            "below and live `scripts/run_exhaustive_disproof.py`."
        )
        matrix_rows = [
            {
                "Angle": f"#{a.get('angle')}",
                "Evaluation Angle": a.get("name"),
                "Classification": a.get("classification"),
                "Summary": a.get("scientific_summary"),
            }
            for a in disproof_data.get("angles", [])
        ]
        st.dataframe(pd.DataFrame(matrix_rows), use_container_width=True, hide_index=True)

    col_lead, col_naive = st.columns(2)
    with col_lead:
        st.info("### Evaluated Reference: `CAHWRPWHC` (P2A Variant)")
        st.markdown("""
        * **Angle 1 (3AIC Redocking):** -7.915 kcal/mol, RMSD 4.51 A vs 2.0 A standard (`CALIBRATION_FAILED`).
        * **Angle 2 (Multi-Seed, 4 independent seeds):** Score -8.08 +/- 0.41 kcal/mol (population SD), mean pairwise pose RMSD 9.11 A over 84 heavy atoms (`SCORE_REPRODUCIBLE_POSE_NOT`). Seed 42 is excluded as byte-identical duplicate.
        * **Angle 4 (1SMD Selectivity):** DDG = -0.85 kcal/mol within Vina's 2.85 kcal/mol SE (`INCONCLUSIVE_WITHIN_NOISE`).
        * **Angle 5 (Null Permutation, N=39):** Z = +0.32, p = 0.600 (23/39 scrambles equal or beat the lead; `INCONCLUSIVE_WITHIN_NOISE`).
        * **Angle 6 (Alanine Scan):** no hotspot above +0.70 kcal/mol (largest loss W7A +0.257 kcal/mol; `NO_HOTSPOT_IDENTIFIED`).
        * **Angle 8 (Oral Protease):** Trypsin shielded by Pro6; Trp4/Trp7 exposed (`AT_RISK`).
        * **Angle 9 (1LZ1 Lysozyme):** -6.67 kcal/mol (DDG -1.52 kcal/mol; 0.53 of the 2.85 benchmark error Angle 4 is judged against; `INCONCLUSIVE_WITHIN_NOISE`).
        * **Angle 11 (OpenMM Relaxation):** Not computed without openmm/pdbfixer/rdkit (`NOT_COMPUTED`).
        * **Angle 12 (Chitosan & Stephan):** Net charge +2.05 <= +4.0, DQ = +1.618 (`COMPOSITION_ARITHMETIC_ONLY`).
        * **Honest Verdict:** **no passes**, 6 Inconclusive within Noise, 1 At Risk, 1 Calibration Failed, 1 Score Reproducible but Pose Not, 1 No Hotspot Identified, 1 Composition Arithmetic Only, 1 Not Computed.
        """)
    with col_naive:
        st.error("### Falsified Naive Baseline: `CRRRWWRRRRC`")
        st.markdown("""
        * **3AIC Affinity / 1SMD Selectivity:** -7.586 vs -7.580 kcal/mol (DDG -0.006 kcal/mol; no selectivity).
        * **Oral Protease:** 7 cleavage sites (rapid salivary hydrolysis).
        * **Donnan Charge / Stephan:** Net charge +7.00 > +4.0 (exceeds chitosan ceiling); DQ = 0.00.
        * **Verdict:** **FALSIFIED (Oral Barrier & Selectivity).**
        """)

with tab7:
    st.header("Foundry Strategy: Physical Progression Model")
    tiers = [
        ("#38bdf8", "Tier 1: Target Cleft Engagement (RCSB 3AIC)", "Vina DG <= -7.50 kcal/mol targeting Asp477, Glu515, Asp588."),
        ("#4ade80", "Tier 2: Host Amylase Exclusion (RCSB 1SMD)", "Selectivity DDG <= -0.80 kcal/mol vs human salivary alpha-amylase."),
        ("#facc15", "Tier 3: Stephan Acid Activation", "OpenMM Amber14/GBn2 energy minimisation (no dynamics, no temperature sampled); Stephan DQ >= +1.00."),
        ("#c084fc", "Tier 4: Protease Shielding & Delivery", "Donnan net charge Q(pH 6.0) <= +4.0 and 0 trypsin cleavage sites via Pro steric block."),
    ]
    c1, c2 = st.columns(2)
    for idx, (color, title, body) in enumerate(tiers):
        target_col = c1 if idx < 2 else c2
        target_col.markdown(
            f"<div class='workflow-card' style='border-left-color:{color};'><h4>{title}</h4><p>{body}</p></div>",
            unsafe_allow_html=True,
        )

with tab5:
    st.header("Expansion Status & Contenders Vault")
    st.metric("Total Evaluated Contenders", vault_count)
    if df_scores is not None and not df_scores.empty and "falsification_status" in df_scores.columns:
        st.bar_chart(df_scores["falsification_status"].value_counts())

with tab2:
    st.header(f"Contenders Leaderboard: {selected_project}")
    if not project_df.empty:
        cols = [c for c in ("sequence", "vina_3aic_kcal", "vina_1smd_kcal", "selectivity_ddg", "delta_q_stephan", "protease_sites", "falsification_status") if c in project_df.columns]
        st.dataframe(apply_lab_styling(project_df[cols].head(30)), use_container_width=True, hide_index=True)

with tab3:
    st.header("3D Macromolecular Structure Viewer")
    if not project_df.empty:
        seq_opts = project_df["Peptide_Sequence"].dropna().unique().tolist()
        sel_pep = st.selectbox("Select Candidate Sequence:", seq_opts, key="viewer_pep_sel")
        sel_job = re.sub(r"[^A-Za-z0-9_]", "_", str(sel_pep))
        pdb_path = DEMO_RESULTS / f"3AIC_docked_complex_{sel_pep}.pdb"
        if not pdb_path.exists():
            pdb_path = DEMO_RESULTS / "3AIC_docked_complex_CAHWRPWHC.pdb"
        if pdb_path.exists():
            safe_pdb = json.dumps(pdb_path.read_text(encoding="utf-8"))
            v1, v2, v3 = st.columns(3)
            _render_3dmol_panel(v1, "Interaction Complex", "3AIC Pocket + Cyclic Peptide", f"vc_{sel_job}", "v1", safe_pdb, "v.setStyle({chain:'A'},{cartoon:{color:'#38bdf8'}}); v.setStyle({chain:'B'},{stick:{color:'#facc15',radius:0.25},sphere:{color:'#facc15',radius:0.75}});")
            _render_3dmol_panel(v2, "Isolated Target Pocket", "GTF-SI Catalytic Cleft", f"vt_{sel_job}", "v2", safe_pdb, "v.setStyle({chain:'A'},{cartoon:{color:'spectrum',ribbon:true}}); v.setStyle({chain:'B'},{});", "v.zoomTo({chain:'A'});")
            _render_3dmol_panel(v3, "Isolated Cyclic Macrocycle", f"Cyclic {sel_pep}", f"vb_{sel_job}", "v3", safe_pdb, "v.setStyle({chain:'A'},{}); v.setStyle({chain:'B'},{stick:{colorscheme:'greenCarbon',radius:0.2},sphere:{color:'#4ade80',radius:0.8}});", "v.zoomTo({chain:'B'});")
            st.markdown(f"<div class='seq-box'>{colorize_sequence(sel_pep)}</div>", unsafe_allow_html=True)

with tab6:
    st.header("Target Protein Reference Library")
    ref_rows = [
        {"Target ID": tid, "Name": info.get("name", tid), "UniProt": info.get("uniprot", "N/A"), "Len": len(info.get("sequence", ""))}
        for tid, info in targets_data.items()
    ]
    if ref_rows:
        st.dataframe(pd.DataFrame(ref_rows), hide_index=True, use_container_width=True)

with tab4:
    st.header("Dr. Nemo Pipeline Guide")
    steps = [
        ("STEP 1: Target Definition (RCSB 3AIC)", "28 A grid centered on catalytic triad (Asp477, Glu515, Asp588)."),
        ("STEP 2: Cyclic Macrocycle Generation (C...C)", "RDKit ETKDGv3 embedding and Meeko PDBQT macrocycle conversion."),
        ("STEP 3: AutoDock Vina v1.2.7 & Vinardo", "Uncompressed 28 A grid docking across 3AIC, 1SMD, and 1LZ1."),
        ("STEP 4: Popperian Negative Controls", "Acrobatics-free co-crystal RMSD, 4-seed reproducibility, N=39 scrambled null, and alanine scan."),
    ]
    for title, desc in steps:
        st.markdown(f"**{title}:** {desc}")
