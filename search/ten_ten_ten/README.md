# Exclusion of three contexts of ten events

Programs, certificates and logs for Theorem 1.16. Proof: [`exclusions/14-ten-ten-ten.md`](../../exclusions/14-ten-ten-ten.md).
Everything runs from this directory without other branches. Commands are in section 6 of the proof.

* `verify.py`: **first verification**, `python3 verify.py noleaf` and `python3 verify.py leaf`; logs `verify_noleaf.log`, `verify_leaf.log`
* `checkE.py`: exact check of a certificate; `filt.py`: conditions on the pair types; `elem.py`, `refine.py`, `model/`: the model
* `cert_noleaf.json.gz`, `cert_leaf.json.gz`: the certificates (integers)
* `lines.txt`: all program lines that make rows, with the place of the proof; both verifications refuse other rows
* `definitions.py`: definition of the variables, as a program that computes them from thirty vectors and a graph
* `second/`: **second verification**, `python3 second/rows.py` and `python3 second/verify2.py`; logs `second/rows.log`, `verify2.log`; `pairtypes.py` lists the pair types, log `pairtypes.log`
* `facts/`: exact calculations for the appendices `facts.md` and `incidence.md`; logs beside them

`model/` holds 23 modules of the branch `research/ghz-pair-reflection` (commit `7f81bfb`, `search/degree30`), unchanged. The appendices cite
`elem.py`, `refine.py` and `model/` by line number, so lines must not be inserted or removed there.
