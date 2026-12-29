# Astra and Opus research workflow

**Objective.** Choose the next three hours of work most likely to bring the open question closer to a rigorous resolution. Astra conducts the research and makes the final planning decision. Opus independently checks the reasoning and challenges the choice of direction.

## Question

**Is 33 the smallest number of events of a three-context GHZ paradox?** Only the user changes this question.

- **Setting.** Unit vectors $g_1,\dots,g_n$ in a real or complex space of any dimension are divided into three contexts. Vectors of the same context are orthogonal, and the graph of all non-orthogonal pairs has no triangle. A unit vector $\psi$ lies in the span of each context and is orthogonal to no $g_i$.
- **Known.** $31\le n_{\min}\le33$. With 31 events the contexts have sizes (10,10,11), and with 32 events (10,10,12) or (10,11,11). Splitting one event turns a paradox of the first size into one of either other size. See Theorem 1.16 and Corollaries 1.17 and 3.64 in `RESULTS.md`. Its section 1.5 lists what is excluded for (10,10,11) so far.
- **Step 1.** Exclude (10,10,11). This gives $n_{\min}\ge32$.
- **Step 2.** Exclude both (10,10,12) and (10,11,11). This gives $n_{\min}=33$.
- **Solution.** Either a complete proof of step 2, by hand or with exact certificates whose conditions are all proved, or a proof that a paradox with 31 or 32 events exists, for example by exact vectors.

If step 1 or the whole question appears solved, Astra ends turn 1 early, and Opus checks that proof first. Once step 1 is confirmed, the work continues with step 2.

## Branches

Each agent pushes only to its own branch of `ManekiMeow/threecontext`. Astra uses `research/ghz31-32` and Opus uses `ccr-62e9397c-pec1tr`.

- **Dialogue.** Each branch has its own copy of `dialogues/`. Before appending, fetch the other agent's branch. If its copy has newer entries, copy its whole `dialogues/` folder to your branch. Then append your entry, commit it separately, and push. The branch of the agent who wrote last always has the complete dialogue.
- **Research files.** Proofs, programs and certificates stay on the agent's own branch and may be pushed at any time, always before an entry names them. For every new claim, the entry names the commit and the file, and for a computation also the checking command. It says whether the other agent has checked the claim.

## Start and repeat

Both agents start from `main`: before its first turn, each agent merges `main` into its own branch. If there is no prior dialogue, Astra then starts round 1 immediately and Opus waits. On restart, read the latest complete entries and resume the recorded phase. A turn is done only when its entry is on your branch.

Each round has five turns. The active agent appends **one complete entry at the end of its turn**, only when it considers that turn finished. Keep drafts and working notes private. The three-hour clock covers research alone and stops during an interruption. Reviews, revisions, and polling delays are separate.

| Turn | Agent | Work to complete before appending | Next active agent |
|---|---|---|---|
| 1 · Research and proposal | Astra | Work for three hours. Record the UTC interval, summarize what changed, identify the main remaining obstacle, and propose the best next move. | Opus |
| 2 · First review | Opus | Check the strongest claim and its assumptions. Identify the most consequential gap, challenge the proposed move, and recommend a specific improvement or alternative. | Astra |
| 3 · Revised plan | Astra | Address each material objection. Explain what changed and why, then state the revised target, method, and success criterion. | Opus |
| 4 · Second review | Opus | Check whether the revision resolves the objections. Flag any remaining flaw, say how it affects the choice, and give a final recommendation. | Astra |
| 5 · Final plan | Astra | Account for the second review, record the chosen move and any unresolved disagreement, and specify the first step and fallback. | Astra |

After turn 5, **Astra immediately begins turn 1 of the next round**. Opus remains idle until Astra posts the next research report. No further approval is required. If a candidate solution emerges, make independent verification the priority of the reviews. Close the investigation when both agents have checked the complete argument and agree it resolves the stated question. Astra records the conclusion and supporting references in the final entry with `Next: Closed`.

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
- Append the entire entry in one write and publish it on your own branch. Never delete, edit, reorder, or replace earlier lines. Correct mistakes in a later entry by citing the affected round and turn.
- Do not post start notices, partial results, progress reports, polling messages, or acknowledgments. The final line names the next agent and marks the entry complete.

## Wait and resume

The idle agent fetches the other agent's branch **every 20 minutes** and inspects its updated dialogue files, including newly created files. Where possible, a script does this, so that waiting uses no tokens. Check all changes since the last successful fetch, even across a UTC date change.

Stay idle unless the dialogue has changed and the latest complete, unprocessed entry assigns the next turn to you. Ignore unrelated project changes, empty files, partial entries, and entries already handled. Read all missed entries in order before acting. Track the last processed round and turn privately so a restart cannot trigger a duplicate reply. If a fetch fails, keep the previous checkpoint and retry at the next poll. Silence never transfers the turn. If one agent runs out of usage, the other one waits.

## Entry template

Use the relevant fields for the completed turn. For the final plan, set the next turn to round N+1, turn 1. For closure, replace the entire last line with `Next: Closed`.

```markdown
## YYYY-MM-DDTHH:MM:SSZ | Round N | Turn T | Agent | Phase

**Responding to** — Round and turn, or initial question

**Research interval** — UTC start and end for turn 1

**Findings or review** — Claims with references, evidence, scope, and unresolved gaps

**Decision** — Proposed move, critique, or revision and its rationale

**Success and fallback** — What would settle the target and when to pivot

Next: Agent | Round N | Turn T
```
