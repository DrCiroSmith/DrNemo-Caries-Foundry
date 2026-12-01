"""Section 7 reports an incomplete retarget check. These guards keep it that way.

Section 7 once reported the lead CAHWRPWHC against null A and concluded that the
3AIC negative result was a property of the protocol rather than of the target.
Three things were wrong with that at once, and each has its own test here.

Null A permutes the wild-type residues, so pairing it with the lead is the
comparison Section 3.3 of this same paper calls disqualifying. The pre-registered
primary test, the lead against null B, had not been run and the section did not
say so. And both the 3AIC and 8FJC arms fail their redocking controls, so neither
licenses a causal claim about the target.

These assert on the prose because the retarget data lives on its own branch and
is not available to a test on main. A prose guard is weaker than a derivation.
It is here because the failure mode was a sentence, not a number: every figure in
the old section 7 reproduced from the data exactly.
"""
import re
from pathlib import Path

PAPER = Path(__file__).resolve().parent.parent / "paper" / "negative_result_GTF-SI.md"


def _section_7() -> str:
    text = PAPER.read_text(encoding="utf-8")
    heads = [m.start() for m in re.finditer(r"^# ", text, re.M)]
    for i, start in enumerate(heads):
        if text[start:start + 5] == "# 7. ":
            end = heads[i + 1] if i + 1 < len(heads) else len(text)
            return text[start:end]
    raise AssertionError("the paper has no section 7")


def test_section_7_states_that_the_pre_registered_primary_test_has_not_been_run():
    body = _section_7().lower()
    assert "not been run" in body or "not run" in body, (
        "section 7 reports a retarget check whose pre-registered primary test, the "
        "lead against null B, has zero null members. The section has to say so, or a "
        "reader takes the secondary arm for the registered result"
    )
    assert "null b" in body, "the unrun primary test is the one against null B; name it"


def test_section_7_does_not_present_null_a_as_composition_matched_to_the_lead():
    body = _section_7()
    if "null A" in body and "CAHWRPWHC" in body:
        low = body.lower()
        assert "not composition-matched" in low or "no more composition-matched" in low, (
            "null A permutes the wild-type residues and the lead differs from the wild "
            "type by one substitution, so any lead-versus-null-A figure in section 7 "
            "must carry that caveat. Section 3.3 refuses the same comparison"
        )


def test_a_lead_versus_null_a_p_value_is_never_given_without_the_like_for_like_figure():
    body = _section_7()
    if "0.625" in body:
        assert "0.969" in body, (
            "0.625 comes from a three-seed mean for the lead against single-seed nulls. "
            "At the one seed both arms share the lead is -7.665 and 30 of 31 nulls are "
            "at least as good, p = 0.969. Giving the kinder figure alone understates the "
            "result"
        )


def test_section_7_claims_no_cause_while_both_arms_fail_their_redocking_control():
    body = _section_7().lower()
    for forbidden in (
        "rather than a gtfc-versus-gtfb target artefact",
        "rather than a target artefact",
        "show that the 3aic negative result is a property",
    ):
        assert forbidden not in body, (
            "both the 3AIC arm (4.507 A) and the 8FJC arm (3.828 A) fail their redocking "
            "controls, so neither is in a state to attribute the failure to the protocol "
            "rather than to the target. Section 7 may report both failures and must leave "
            "the attribution open"
        )
    assert "remains open" in body or "stays open" in body, (
        "section 7 has to leave the target question open, not settle it"
    )


def test_section_7_reports_the_failed_calibration_it_rests_on():
    body = _section_7()
    assert "3.828" in body, "the 8FJC redocking mean is the number that disqualifies pose claims"
    assert "2.0 A" in body or "2.0 Angstrom" in body, "name the criterion it fails"


def test_section_7_no_longer_duplicates_the_discussion_and_limitations_headings():
    text = PAPER.read_text(encoding="utf-8")
    seven = [l for l in text.splitlines() if l.startswith("# 7. ")]
    assert len(seven) == 1, "exactly one section 7 heading"
    low = seven[0].lower()
    assert "discussion" not in low and "limitation" not in low, (
        "sections 4 and 5 are Discussion and Limitations. Section 7 is the retarget "
        "check and its heading should not claim their subjects as well"
    )


def test_section_7_does_not_blame_an_unrun_tier_for_the_missing_primary_test():
    """The reason null B has no runs is a truncated tier, not an untouched one.

    An earlier draft of this section said null B "is docked in a tier that has not
    been run". It is docked in tier 2, which was run: build_jobs in
    retarget_gtfb/run_docking.py queues all 39 null A runs before the first null B
    run, and the committed results stop at the 31st null A member. The distinction
    decides what the author does next. An unrun tier reads as another campaign to
    schedule; a truncated one reads as a resumable run that already contains the
    registered test, which is what the protocol's resume path is for.
    """
    body = _section_7().lower()
    assert "a tier that has not been run" not in body, (
        "null B sits in tier 2, which was run and stopped inside null A. Saying its "
        "tier was never run sends the reader after a campaign that is already half "
        "finished"
    )
    assert "tier 2" in body, (
        "name the tier that holds null B, so the reader can see it is the one with "
        "the 31 committed runs in it"
    )
    assert "both null arms" in body or "the same tier as null a" in body, (
        "tier 2 holds null A and null B together. A reader who takes it for the null "
        "A arm alone concludes the primary test needs a tier of its own"
    )


def test_section_7_never_gives_the_seed_asymmetric_secondary_figures_alone():
    """0.281 and 0.750 compare a multi-seed candidate against a one-seed null.

    retarget_gtfb/out/analysis.json declares that both arms are restricted to the
    seeds they share and names seeds 1, 2 and 3, but all 31 null A runs in
    out/results.jsonl are at seed 1. So -8.644 is the wild type's best over three
    seeds and -8.118 its mean over three, each set against null values drawn once.
    Recomputed at the one shared seed the wild type is -7.775 with 30 of 31 at least
    as good, p = 0.969. Both estimators fail to reject, so the conclusion does not
    turn on this, but a reader given only 0.281 takes the near miss for the result.
    """
    body = _section_7()
    for seed_asymmetric in ("0.281", "0.750"):
        if seed_asymmetric in body:
            assert "0.969" in body, (
                f"section 7 gives p = {seed_asymmetric} for the secondary test. That "
                "figure pairs a three-seed candidate statistic with a null arm run at "
                "one seed. Give the like-for-like p = 0.969 beside it or drop both"
            )
    if "0.281" in body or "0.750" in body:
        assert "seed-asymmetric" in body or "seed asymmetric" in body, (
            "name the defect in the estimator, not only the alternative figure"
        )
        assert "-7.775" in body, (
            "give the wild type's own score at the shared seed, so the like-for-like "
            "p can be checked against the ledger of runs rather than taken on trust"
        )
