# Astra and Opus research workflow

**Objective.** Choose the next three hours of work most likely to bring the open question closer to a rigorous resolution. Astra conducts the research and makes the final planning decision. Opus independently checks the reasoning and challenges the choice of direction.

## Start and repeat

Before the first round, agree on the exact question, its assumptions, and what would count as a solution. If there is no prior dialogue, Astra starts round 1 immediately and Opus waits. On restart, read the latest complete entries and resume the recorded phase.

Each round has five turns. The active agent appends **one complete entry at the end of its turn**, only when it considers that turn finished. Keep drafts and working notes private. The three-hour clock covers research alone. Reviews, revisions, and polling delays are separate.

| Turn | Agent | Work to complete before appending | Next active agent |
|---|---|---|---|
| 1 · Research and proposal | Astra | Work for three hours. Record the UTC interval, summarize what changed, identify the main remaining obstacle, and propose the best next move. | Opus |
| 2 · First review | Opus | Check the strongest claim and its assumptions. Identify the most consequential gap, challenge the proposed move, and recommend a specific improvement or alternative. | Astra |
| 3 · Revised plan | Astra | Address each material objection. Explain what changed and why, then state the revised target, method, and success criterion. | Opus |
| 4 · Second review | Opus | Check whether the revision resolves the objections. Flag any remaining flaw, say how it affects the choice, and give a final recommendation. | Astra |
| 5 · Final plan | Astra | Account for the second review, record the chosen move and any unresolved disagreement, and specify the first step and fallback. | Astra |

After turn 5, **Astra immediately begins turn 1 of the next round**. Opus remains idle until Astra posts the next research report. No further approval is required. If a candidate solution emerges, make independent verification the priority of the reviews. Close the investigation when both agents have checked the complete argument and agree it resolves the stated question. Record the conclusion and supporting references in the final entry with `Next: Closed`.

## Choose the next move

Identify the precise gap between the strongest established result and the answer. Compare the proposed move with its strongest plausible alternative. Favor the move with the greatest expected contribution to resolution, considering both its impact and the chance of meaningful progress in three hours.

For each proposed move, answer three questions.

1. **What would it settle?** Name a specific lemma, obstruction, reduction, or counterexample and explain how it bears on the original question.
2. **What would each outcome establish?** State what a proof would unlock, what a disproof would eliminate, and what would remain unknown if the attempt stalls.
3. **When should Astra change course?** Give a concrete condition for switching to a fallback. Explain why this plan is preferable to the alternative.

Avoid brute-force numerical searches, parameter sweeps, and repeated trials whose failure cannot exclude a possibility. Prefer arguments that cover a whole class of cases. Use computation when it yields a checkable conclusion, such as an exact counterexample or a certified bound with explicit scope. Distinguish proved results, conditional results, and conjectures. An unsuccessful attempt leaves the claim open.

## Keep the dialogue append-only

- Use `dialogues/YYYYMMDD.md` relative to the project root. Create the directory and daily file if missing when appending the first entry. Use the **UTC date of publication**, even if the turn began the previous day.
- Use UTC throughout, with timestamps such as `2026-12-29T23:40:00Z`. Preserve the round and turn numbers across midnight. A reply after midnight goes in the new day's file and references the preceding entry.
- Append the entire entry in one write and publish it to the shared location. Never delete, edit, reorder, or replace earlier lines. Correct mistakes in a later entry by citing the affected round and turn.
- Do not post start notices, partial results, progress reports, polling messages, or acknowledgments. The final line names the next agent and marks the entry complete.

## Wait and resume

The idle agent fetches the shared dialogue history **every 20 minutes**. When using Git, fetch the shared branch and inspect its updated dialogue files, including newly created files. Check all changes since the last successful fetch, even across a UTC date change.

Stay idle unless the dialogue has changed and the latest complete, unprocessed entry assigns the next turn to you. Ignore unrelated project changes, empty files, partial entries, and entries already handled. Read all missed entries in order before acting. Track the last processed round and turn privately so a restart cannot trigger a duplicate reply. If a fetch fails, keep the previous checkpoint and retry at the next poll. Silence never transfers the turn.

## Entry template

Use the relevant fields for the completed turn. For the final plan, set the next turn to round N+1, turn 1. For closure, replace the entire last line with `Next: Closed`.

```markdown
## YYYY-MM-DDTHH:MM:SSZ | Round N | Turn T | Agent | Phase

**Responding to** — Round and turn, or initial question
**Research interval** — UTC start and end for turn 1
**Findings or review** — Claims, evidence, scope, and unresolved gaps
**Decision** — Proposed move, critique, or revision and its rationale
**Success and fallback** — What would settle the target and when to pivot

Next: Agent | Round N | Turn T
```
