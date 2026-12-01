# How to run this, and what it does to your machine

Plain language first, because you should not have to read the code to know what you
are about to run.

---

## What this is

The existing campaign docked the peptide series against PDB 3AIC, which the
repository calls GtfB. 3AIC is GtfC. An experimental GtfB structure does exist:
PDB 8FJC, the GtfB catalytic domain with acarbose bound at 2.50 A. This package
re-runs the campaign against it, with the controls the original run was missing,
and tries to break whatever answer comes out.

`PROTOCOL.md` is the scientific version, written before any result existed, with
every threshold fixed in advance. Read it when you want to know why a number means
what it means. This file is only about operating the thing.

## What it does to your computer

- **It writes only inside this one folder,** `retarget_gtfb/`. Specifically
  `retarget_gtfb/receptor/` for the downloaded structure and the two prepared
  receptor files, and `retarget_gtfb/out/` for everything else. Nothing is written
  to your home directory, nothing to any other part of the repository, nothing to
  any system location.
- **It changes no file that already exists in the repository.** It reads
  `biophysics_engine.py`, `data/contenders_ledger.csv` and two prepared receptors in
  `demo_data/receptors/`, and writes to none of them.
- **It makes exactly one network request,** in `fetch_receptor.sh`: it downloads
  8FJC from the RCSB PDB, or from the PDBe mirror if RCSB does not answer. Nothing
  else in the package touches the network. Nothing is uploaded anywhere.
- **It installs nothing** and modifies no Python environment.
- **It runs AutoDock Vina many times,** which will use eight CPU cores for several
  hours. That is the whole cost. Your machine will be busy and warm.
- **It can be stopped at any moment.** Press Ctrl+C. Every finished docking run is
  already written to `out/results.jsonl`, and re-running resumes from where it
  stopped instead of starting over.

## What you need installed

AutoDock Vina 1.2.7 (both `vina` and `vina_split`), Open Babel (`obabel`), and
Python with rdkit, meeko and numpy. These are the same prerequisites your existing
pipeline lists, so if `biophysics_engine.py` runs on your machine, this will too.

The run refuses to start if any of them is missing or if `vina --version` does not
report 1.2.7. That is deliberate. A silent fallback to a different version would
make the new numbers incomparable with the old ones, and you would not find out.

## The commands

```bash
cd retarget_gtfb

bash fetch_receptor.sh          # downloads 8FJC.pdb, about 1 MB, a few seconds
python3 validate_receptor.py    # checks it really is GtfB, instant
python3 prepare_receptor.py     # builds the docking receptor and the boxes, seconds
python3 run_docking.py --check-naming     # 18 naming checks, no Vina, no pytest, 1 second
python3 analyze.py --self-test  # checks the statistics code, seconds
python3 run_docking.py          # the long one
python3 analyze.py              # writes out/analysis.json
```

Or just `bash RUN_ME.sh`, which runs those in order and stops at the first failure.
The naming checks are part of that sequence, before anything is docked.

## How long the docking takes

545 docking runs in total, in six tiers that run in this order:

| Tier | What it is | Runs |
|---|---|---|
| 1 | The four named contenders plus acarbose redocking, 5 seeds each | 25 |
| 2 | Both 39-member null distributions, 3 seeds each | 234 |
| 3 | A smaller box. **See PROTOCOL.md 4.1c before running this:** the box your own run built is `[23.0, 19.5, 21.0]`, and 936 of the 972 committed conformers are longer than its 19.5 A short edge, so this arm is expected to refuse almost every run rather than produce data | 87 |
| 6 | The same thing against a receptor that keeps the structural Ca2+ | 87 |
| 4 | Four more starting conformers, to test whether conformer luck drove it | 88 |
| 5 | Amylase and lysozyme counter-screens | 24 |

Tier 6 is the calcium control. Preparation strips every heteroatom from the main
receptor, which is what the original campaign did, but GtfB carries a conserved
structural calcium next to the catalytic triad and one of the residues holding it also
hydrogen bonds acarbose. So the package builds the receptor both ways and docks against
both. If your Vina build will not accept a receptor with a metal in it, or Open Babel
drops the ion during conversion, the preparation step finds that out in seconds, writes
the reason into `out/boxes.json`, and tier 6 skips itself. The run does not fail and the
remaining tiers are unaffected.

At roughly a minute per run on eight cores that is about nine hours, so it is an
overnight job. The script prints its own estimate after the third run, based on your
actual timings rather than my guess, so you will know within a few minutes whether
to leave it running.

**Tier 1 is the important one and it finishes in under half an hour.** If you want
the answer before committing a whole night:

```bash
python3 run_docking.py --tiers 1,2
python3 analyze.py
```

Tiers 1 and 2 together give the redocking calibration and both null tests, which is
the result. Tiers 3 to 6 are the attempts to break it. Send me whatever you have and
I will analyse it; partial output is genuinely useful.

If you want the calcium check in the same sitting, `--tiers 1,2,6` adds about another
hour and a half. It is the one stress test that could change the answer rather than
merely qualify it, because it changes the receptor rather than the search.

Other switches: `--cpu 16` if you have more cores, `--dry-run` to list the jobs
without running anything. The dry run works before Vina is installed, and it
prints every check it had to skip. A clean dry run means the plan is readable,
not that the run can start.

## Why you cannot end up with one result under three names

Of the 1244 pose files in your `data/poses/`, 1239 hold distinct content. Two docked
results sit under five filenames: your 3AIC result at -8.191 kcal/mol under three
names, and your 1SMD result at -7.343 under two. The -8.191 is your headline number.
None of those files records a seed, a command line or a time, so there is no way to
tell from them whether each was one run saved several times or several runs that
collapsed onto one. In your repository it took the version history to answer that, and
the answer is that no independent docking output was ever written to the duplicate
paths: one result stands under three names. How that came about is not recorded
anywhere, so it is unexplained rather than attributable, and nothing here says anyone
copied anything.

A third content in that folder also appears under three names, but it is the input
ligand conformer rather than a docked pose, and one builder at one seed giving one
file is expected. That one is untidy, not wrong. The point is that you cannot tell
the two cases apart without opening the files, and nothing in them helps you.

Nothing in this package can do that, and the reason is worth a paragraph because it is
the part you cannot check by reading the output.

Every file a run writes is named from the run's own parameters: the tier, what kind of
run it is, the ligand, the receptor, the protonation state, the box, the docking seed,
the conformer seed, the exhaustiveness, and a short content hash of both the receptor
file and the ligand file. Nothing is labelled by hand. Change any one of those and the
filename changes with it. Use a different receptor file under the same name and the
filename still changes, because the hash is of the contents.

Every line in `out/results.jsonl` carries the full Vina command line that produced it,
the seed, the exhaustiveness, the box, the Vina version string, the MD5 and SHA-256 of
both input files, a run identifier unique to that invocation, start and finish times,
and the hash of the pose file. That matters because the two files you send back are
all I will have. A number I cannot trace to a command line is not evidence.

If a pose file already exists at a path and no recorded result claims it, the run
stops rather than overwriting it, and tells you which file. That is an orphan from an
interrupted or edited run, and overwriting it silently is exactly how one result comes
to stand in for another. `--overwrite` is there if you ever genuinely want it.

Finally, `analyze.py` checks for the failure itself: if one pose content turns up under
more than one run, or one path was written with more than one content, or a run
identifier is reused, it writes the report and then exits non-zero with a banner you
cannot miss. `python3 run_docking.py --check-naming` proves the scheme works:
eighteen checks, about a second, no Vina and no pytest, and its last line reports what
the duplicate-content check finds in your existing `data/poses/`. The full provenance suite is `python3 -m pytest test_provenance.py -q`, which additionally takes
the duplicated files out of `data/poses/` and shows the check catching them; it needs
pytest, so `RUN_ME.sh` runs it only if you have it and never blocks the docking on it.
Either way the gate runs before the overnight job, not after.

## What to send back

`out/analysis.json` and `out/results.jsonl`. Between them they hold every number I
need. If `results.jsonl` is awkwardly large, `analysis.json` alone is enough to
start on.

## What will stop the run, and why each check is there

The package is built to fail loudly rather than produce a number that looks fine.
It stops if:

- the downloaded file is under 200 kB, which means a truncated download or an error
  page rather than coordinates;
- the title does not name GtfB, acarbose and space group P4322, or does name GtfC or
  3AIC;
- the resolution in the file is not 2.50 A;
- any of the eleven catalytic and acarbose-contact residues is the wrong amino acid
  at its GtfB residue number. This is the check that cannot be fooled: at those
  numbers a GtfC structure holds different residues, so a mislabelled file fails
  here even if everything else looks right;
- the receptor file's SHA-256 differs from the one recorded on the first run, which
  would mean two different receptors mixed into one result set;
- the bound acarbose centroid and the catalytic triad centroid disagree by more than
  4 A, which would mean the active site has been located wrongly;
- fewer than 5000 protein atoms survive filtering, which would mean a partial model;
- `vina --version` does not contain 1.2.7, or `vina`, `vina_split` or `obabel` is
  missing;
- the ligand builder imported from `biophysics_engine.py` and the local copy in
  `run_docking.py` do not produce byte-identical output for the same sequence and
  seed, which would mean the conformer test was measuring a difference between two
  builders instead of between two seeds.

One thing deliberately does **not** stop the run: a missing or unusable calcium
receptor. That is recorded as a limitation and tier 6 is skipped, because an absent
control is worth knowing about and is not worth losing a night's docking over.

## One thing I could not do from here, so you are doing it

I had no network access to the RCSB or PDBe download endpoints while preparing this,
so I have never seen the 8FJC coordinate file. Two consequences, both stated plainly
rather than papered over:

1. **There is no pre-computed checksum of the correct file to compare against.** I
   could have written a plausible-looking hash into the code. It would have been
   fabricated, and it would have passed silent review forever. Instead
   `validate_receptor.py` validates the file's contents against facts published in
   Schormann et al. 2023, and records the hash of whatever you actually download so
   that every later result is traceable to those exact bytes. A checksum you cannot
   verify is not provenance, it is decoration.
2. **I did not reconstruct the coordinates from any other source.** A coordinate
   file produced by a model is not a structure. You download it from the PDB, and
   the validator tells you whether what arrived is what the package expects.

If a check fails, send me the error. Do not edit the thresholds to get past it.

## Reaching the primary test without running all of tier 2

Every score in this folder is against receptor 8FJC. The primary pre-registered test is
the reference scaffold against null B, and null B is docked in tier 2. Tier 2 as
registered is three docking seeds over 78 null members, so 234 runs, of which the
November run completed 31: all of them null A at seed 1, none of them null B.

Two scopes are open, and they differ in whether the test rests on one draw or on the
three seeds that were pre-registered.

### Three seeds on the primary test, and the seed 1 gap in null A closed

Null A at seed 1 holds 31 of its registered 39 members, so the secondary test as
published rests on an arm 8 members short at one of its three seeds. This command fills
null B at all three registered seeds and the missing null A members at the same time:

    git pull
    cd retarget_gtfb
    python3 run_docking.py --tiers 2 --only-kinds null_b --cpu 16
    python3 run_docking.py --tiers 2 --only-kinds null_a --only-dock-seeds 1 --cpu 16
    python3 analyze.py

That is 125 runs: 117 null B across seeds 1, 2 and 3, then the 8 null A members missing
at seed 1. It is not the registered scope of tier 2, and an earlier heading here called
it that, which was wrong. Tier 2 as registered is 234 runs, 203 of them still pending,
and this leaves 78 of those unrun: null A at seeds 2 and 3. What the 125 buys is the
primary test at all three registered seeds, plus the seed 1 shortfall in the secondary
closed. The secondary's own three-seed registration is still met at one seed only, so
say that rather than "pre-registered scope" when you write the methods up. The two invocations select nothing in common and select none of the 31 rows
already in `out/results.jsonl`, because resume keys on scientific identity and runs
before narrowing. Confirm that for yourself with `--dry-run`, which lists what would be
docked and docks nothing.

Docking all of pending tier 2 instead, with plain `--tiers 2`, is 203 runs: the 125
above plus 78 more null A at seeds 2 and 3. Those 78 complete the registered scope of
null A but add nothing the matched-seed analysis uses, so they are the part to leave for
later if you want the test sooner.

### The narrow scope: null B at seed 1 only

    git pull
    cd retarget_gtfb
    python3 run_docking.py --tiers 2 --only-kinds null_b --only-dock-seeds 1 --cpu 16
    python3 analyze.py

That is 39 runs. It gives the primary test on the footing the corrected secondary test
uses, because the analysis restricts every null test to the seeds both sides actually
hold. It leaves both arms short of their registered scope, and one seed is one draw.

### What each one costs

The November run averaged 585.8 s per run over all 56 rows, but that average includes
acarbose at 47 s. The 31 null peptides averaged 516.9 s, median 469.7 s, and the null
members are peptides of the same size, so that is the estimator to use. The spread is
wide, 47 s to 1915 s, so read these as central estimates and not as promises.

| Scope | Runs | At 516.9 s | At 585.8 s |
| --- | --- | --- | --- |
| Null B, seed 1 only | 39 | 5.6 h | 6.3 h |
| Null B, three seeds | 117 | 16.8 h | 19.0 h |
| Null B three seeds plus the 8 missing null A | 125 | 17.9 h | 20.3 h |
| All of tier 2 that is pending | 203 | 29.1 h | 33.0 h |

### In every case, run analyze.py afterwards

The committed `out/analysis.json` predates the analysis fixes: it publishes p = 0.2812
where 0.9688 is right. Only your machine holds the pose files, so only you can
regenerate it, which is why `python3 analyze.py` is the second line of both commands
above. `out/SUPERSEDED.md` records what is wrong with the committed copy and the hash of
the analyzer that should replace it.

### What the narrowing flags do not change

The tiers are built exactly as before and narrowing happens afterwards, so every run
keeps the identity, key and output path it would have had, and every run left out stays
pending under that same identity. Re-run without the flags to dock the remainder.

One thing will stop the run rather than guess: if the receptor file named in
`out/boxes.json` cannot be read, the runner refuses to dock instead of falling back to a
placeholder receptor tag. That tag is part of a run's identity, so docking under it
would treat all 31 completed runs as pending, redock them, and record the new rows under
a tag none of the existing rows share. Fix the path or rebuild the receptor and run
again.

## What a green check on the pull request does and does not mean

Until 2026-12-01 continuous integration ran `pytest tests/ -v` and nothing else, so
every green check on this branch said nothing whatever about the 92 tests in
`test_provenance.py`. They only ever ran where somebody ran pytest by hand. The
workflow now runs this suite, `analyze.py --self-test` and
`run_docking.py --check-naming` as well, so a green check covers them.

Two of those tests cannot say anything in a bare checkout and will skip rather than
pass loudly: one needs a git work tree to check that the files it reads are tracked,
and one needs `out/poses`, which exists only on the machine that ran the docking.
A skip is not a pass and the output names which.

A green check tests the merge of this branch into `main`, not this branch. That is not
the same thing, and on 2026-12-01 it caught a test of mine that passed on the branch and
failed on the merge: `main` had rewritten a file the test read, and the test pinned one
literal way of writing a line rather than the property the line had to have. Running the
suite on the branch, even in a clean checkout of the pushed ref, cannot see that. The
check is to merge `main` in and run it there.

Two of these tests read files outside `retarget_gtfb`, both owned by `main` rather than
by this branch, because the pre-registered argument in 4.1b rests on what they do. They
test the property through the syntax tree and not the wording, so `main` is free to
rewrite the line.
