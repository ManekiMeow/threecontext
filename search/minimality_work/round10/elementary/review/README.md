# Unfinished review of the (10,10,10) exclusion

Status 28 December 2026: interrupted, to be continued. Nothing here is a result yet.

* Nine parts were planned (`parts.txt`, common brief `BRIEF.md`, used code lines `used_lines.json`).
* Seven parts have a report: `angles`, `base`, `energies`, `incidence`, `paths`, `types`, `words`. Each says that all its
  lines are valid. The reports have not been cross-checked.
* Two parts are in progress: `facts` (exact checks done, text missing) and `checker`.
* A separate audit on branch `research/ghz31-32` (`search/audit30/`, commit `1a039a9`) covers all parts, confirms the
  exclusion, and lists points to correct: the checks in `checkE.py`/`verify.py` vanish under `python -O`, the
  helper `elem.py caps` tests too little, and some wording in `conditions.txt` is inaccurate.
* The scripts use absolute paths of a temporary directory. They need `search/degree30` at commit `7f81bfb`.
  `bench.py write` rebuilds the stored rows (about 90 s, 2.5 GB of memory), which are not kept here.
