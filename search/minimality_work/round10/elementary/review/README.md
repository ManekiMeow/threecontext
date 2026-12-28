# Review of the (10,10,10) exclusion

Status 28 December 2026: all parts have reports; no invalid step was found. The final judgement and the write-up follow.

* Nine parts (`parts.txt`, common brief `BRIEF.md`, used code lines `used_lines.json`), each with `REPORT.md`:
  `facts` (graph facts), `base`, `angles`, `energies`, `types`, `incidence`, `words`, `paths` (140 code lines), `checker`
  (certificate check, with an independent second program `checker/myverify.py`).
* Two critics tried to refute these reports: `critic1` (base, angles, energies), `critic2` (types, incidence, words, paths).
* A separate audit on branch `research/ghz31-32` (`search/audit30/`, commit `1a039a9`) covers all parts and confirms the
  exclusion. `replay_astra/` has the logs of its programs run here.
* The scripts use absolute paths of a temporary directory. They need `search/degree30` at commit `7f81bfb`.
  `bench.py write` rebuilds the stored rows (about 90 s, 2.5 GB of memory), which are not kept here.
