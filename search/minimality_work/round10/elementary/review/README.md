# Review of the (10,10,10) exclusion

Status 28 December 2026: finished. No invalid step was found. The result is Theorem 1.16, proof in
[`exclusions/14-ten-ten-ten.md`](../../../../../exclusions/14-ten-ten-ten.md).

* Nine parts (`parts.txt`, common brief `BRIEF.md`, used program lines `used_lines.json`). Their reports are now the appendices in
  `exclusions/14-ten-ten-ten/`; the directories `facts`, `base`, `angles`, `energies`, `types`, `incidence`, `words`, `paths`, `checker` here hold the
  scripts and logs.
* Two critics tried to refute these reports: `critic1` (base, angles, energies), `critic2` (types, incidence, words, paths).
* After that every report was read once more, line by line, by the author of the final text.
* A separate audit on branch `research/ghz31-32` (`search/audit30/`, commit `1a039a9`) covers all parts and confirms the
  exclusion. `replay_astra/` has the logs of its programs run here.
* The programs under review are now in `search/ten_ten_ten/`. The scripts here use absolute paths of a temporary directory and the old
  places of the programs. They need `search/degree30` at commit `7f81bfb`. `bench.py write` rebuilds the stored rows (about
  90 s, 2.5 GB of memory), which are not kept here; `search/ten_ten_ten/second/rows.py` writes the same rows in another format.
