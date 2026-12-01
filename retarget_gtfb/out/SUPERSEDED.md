# out/analysis.json is superseded and must be regenerated before it is read

Written 2026-12-01. This file exists because the committed `out/analysis.json`
was produced by code that has since been corrected, and the artifact was never
regenerated. The numbers in it are not the numbers `analyze.py` now computes.
A test in `test_provenance.py` requires this file to exist for exactly as long
as that is true, so that the discrepancy cannot pass unnoticed.

## What is wrong with the committed analysis

`out/analysis.json` has been byte identical since the run was committed:
sha256 `baf14f340593d3f1680ce37f9c460009148e4fd857dcddd591966d1d8395f6c2`.
It publishes the secondary null test as observed -8.644 kcal/mol with 8 of 31
null members at least as good and an empirical p of 0.2812. Those figures came
from the seed-matching defect: the candidate was taken as its best over the
planned null seed set [1, 2, 3] while every null A member exists only at seed 1,
so a best of three was compared against a best of one.

Recomputed from `out/results.jsonl` with the corrected code, on the seeds both
sides actually hold, which is seed 1 alone: the wild type scores -7.775, 30 of
31 null members are at least as good, and the empirical p is 31/32 = 0.9688.
The same recomputation gives the lead -7.665 with 30 of 31 and the same p.

The committed file also declares `seeds_used_on_both_sides` as [1, 2, 3], which
names seeds the null arm does not have. That field was the defect, not the fix.

## What has to happen

On the machine that holds `out/poses/`:

    git pull
    cd retarget_gtfb
    python3 analyze.py

That rewrites `out/analysis.json` with the corrected statistics and stamps
`analyzer_sha256` into it. The regeneration has to run where the pose files are,
because the redocking r.m.s.d. and the cross-seed pose spreads are computed from
them and cannot be recovered from `results.jsonl` alone. Running it anywhere
else would replace real redocking numbers with "could not be evaluated".

Then delete this file. The test that requires it will pass on the fingerprint
instead, and will fail again the next time the analyser changes without the
artifact being regenerated.

## The fingerprint this file was written against

`analyze.py` sha256 at the time of writing: `b51c9547227f8cbbf12d6e1abff96a2aec9b052bb559b03790f496c05487c701`

## Added 2026-12-01, after the 2 A bar was traced to its source

The redocking section's own interpretation text now says what the 2 A bar is and
what it is not. Trott and Olson do not set that cutoff: they pass it on, as a
cutoff that "is often used as a criterion of the correct bound structure
prediction", citing it to someone else. And they define the r.m.s.d. they report
on a measure that "takes into account symmetry, partial symmetry (e.g. symmetry
within a rotatable branch) and near-symmetry". The figure this repository
measures is an assignment r.m.s.d., which minimises over every element
preserving pairing, so it is at most the symmetry-aware value and never above
it.

Decision rule 1 as registered names the **symmetry-corrected** r.m.s.d. What this
package measures is the assignment r.m.s.d., which is a lower bound on it. So the
measured figures understate the registered quantity, and the gate's failure is
certain rather than marginal.

The gate fails on every reading of the five calibration seeds. Worst 3.905 A,
mean 3.828 A, best 3.803 A, and all five above 2.0 A. `passes_2A_standard` is
computed as `max(rmsd) < 2.0`, which is the criterion that fails most easily, and
the protocol does not say which summary of five seeds rule 1 is evaluated on. That
silence is a gap in the pre-registration and it is recorded rather than patched. It
changes nothing here, because the best single seed misses the bar as well.

So the shortfall is **at least 1.803 A**, from the best seed and from a metric that
is a lower bound. Quote it that way, not as 1.828 A and not as an exact margin.

One caveat on the atom coverage. In redocking the same molecule is matched against
itself, so the element multisets are identical and every atom pairs; that is an
argument from construction. The committed artifact does not record `atoms_matched`
or `whole_molecule_matched`, since it predates the fix that added them, so the
coverage is not measured from this data. A regenerated report will carry it.

Nothing about the failure changes. Only the way the shortfall may be quoted does.
