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

`analyze.py` sha256 at the time of writing: `207e58c195f166ee6001cfaae715d39e2842ca8641fbde2c0af5be0b817ca5c9`
