# Lessons on Building a Reliable Agentic Science Pipeline

Notes from building `solver.py` (originally developed as the notebook `solver.ipynb`): a
LangGraph pipeline of 11 Claude agents, 2 code-execution nodes and 2 human review gates
that formulates, solves, verifies, plots, and writes up a numerical PDE (a coupled
Stefan-problem-like solidification model). This document captures what actually broke,
why, and what general principle each failure points to — plus a closing section on
important lessons that weren't learned from this project but matter for building
reliable agentic systems more broadly.

Intentionally omitted: trivially obvious advice like "prompts must be clear and
consistent." The points below are the ones that weren't obvious in advance.

## Lessons learned from this project

### A reviewer must never trust another stage's self-report of success

`verify_results_node` originally read a test's own `"passed": True/False` field as
sufficient evidence. But that boolean was computed by other LLM-generated code, which
can itself be buggy — a wrong tolerance, an off-by-one in indexing the data, a
mis-implemented comparison. We only caught this class of error once the reviewer was
required to inspect the raw `"data"` behind each check and judge it independently,
treating `"passed"` as a hint, not a verdict. Generalizes past testing: any agent
reporting "I succeeded" is making a claim, not stating a fact, if the thing making the
claim is itself unverified.

### Grounding beats description whenever one agent talks about another agent's artifact

`report_writer_node` confidently wrote "the fitted exponent is close to 0.5" for a plot
that was completely empty, because it was text-only and had never actually seen the
image — it inferred a plausible result from context instead of observing reality. The
fix wasn't better wording; it was giving the node vision, plus machine-computed
companion notes for anything with a specific numeric claim attached (a fitted exponent,
a point count). General rule: if agent B is going to describe agent A's output, B needs
to either *observe* that output directly or receive *unambiguous computed facts* about
it — never infer-from-context, or it will confabulate something plausible-sounding.

### "Runs without crashing" and "is scientifically adequate" are different properties, and need different checks

The interface-position plot went through three distinct failure modes on the way to
being useful: crashing outright, running but producing an empty plot, and finally
running and producing *some* data that was scientifically inadequate (a narrow sliver
of points clustered right at the edge of validity, too little dynamic range for a
trustworthy fit). Each needed a different kind of check to catch — a crash handler
doesn't catch an empty result, and an empty-result check doesn't catch a technically
non-empty but useless one. A pipeline that only checks "did it error" will confidently
ship garbage that happens to run cleanly.

### Adaptive/iterative algorithms need every failure direction enumerated explicitly

The plot code's `t_final` search only knew how to shrink an over-long simulation window,
because that was the only failure direction described in the prompt. It took a live run
producing an all-empty plot to notice the missing "grow it if the front hasn't formed
yet" branch. An LLM will faithfully implement exactly what's specified, gaps included —
symmetric failure modes need symmetric instructions, not just the one you happened to
think of first.

### LLMs default to the full ecosystem they were trained on, not the restricted subset your runtime actually supports

A matplotlib `mathtext` crash (`\le` isn't recognized; only `\leq` is) is the textbook
case: the model wrote valid LaTeX, just not valid *matplotlib's-mathtext-subset* LaTeX,
and had no way to know that distinction unless told. Wherever your environment
implements only a fragment of some larger standard the model knows well, say so
explicitly in the prompt — don't assume the model will discover the limitation itself.

### Bundle independent generative sub-tasks with per-item fault isolation, from the start

`run_tests` had this from day one — each verification check wrapped in its own
try/except. `make_plots` didn't, and a single bad plot silently discarded two
already-successfully-saved plots until a live crash forced the same pattern onto it. If
N independent things get generated in one function call, one failure shouldn't cost you
the other N-1 that already worked.

### The deterministic glue code you write is exactly as bug-prone as the LLM-generated code, and deserves the same skepticism

A one-character routing bug (`>=` instead of `>` in a retry-cap check) silently defeated
an entire feature — plain Python, not an LLM mistake, and it went unnoticed until a real
end-to-end run exposed it. Once cheap pre-flight checks became standard practice —
syntax-check the exported script, execute everything short of the actual API call, and
unit-test pure routing functions against synthetic state — they caught two real bugs for
free before any money was spent on a live run. That discipline should be the default
from the first line of orchestration code, not something backed into after a failure.

### New infrastructure can retroactively expose latent bugs that were always there

A stray `numpy.float64` sitting inside test-result data had probably been present since
the very first test-generation run. It never mattered until checkpointing's stricter
serializer touched that data and refused to serialize it. "It's worked fine so far" only
means nothing strict has looked closely yet — it doesn't mean the data was actually
correct.

### Keep independent review loops in independent memory/state channels

Solver-correctness feedback and plot-quality feedback are different judgments about
different things. Giving them separate state fields (`feedback`/`feedback_history` vs.
`plot_feedback`/`plot_feedback_history`) rather than one shared field kept each retry
targeted and stopped the two concerns from bleeding into each other's prompts.

### Underspecified "obvious" domain concepts produce inconsistent behavior across independent LLM calls

"Find the interface" sounds unambiguous to anyone who knows what a solidification front
is. It took pinning down an exact, mechanical algorithm (scan left-to-right, require
`phi[0] >= 0.99` before trusting the reading at all) before every node that needed "the
interface position" computed the same thing the same way. Anything that feels
self-evident to a domain expert is usually underspecified for an LLM to implement
identically, twice, independently.

### Verify under the settings the results will actually be produced with

In the 2026-12-08 run, the judge passed the solver and explicitly flagged one "dormant"
bug: when the Picard iteration fails to converge, the solver halves its time step but
still labels the step as a full `dt`. The judge showed it never fired during testing, and
that was true: the tests ran high-λ cases with the default `max_picard=50`. The plotting
stage then called the solver with `max_picard=5`, the value Agent 6 had chosen as a test
parameter, and the bug fired for every λ ≥ 5, corrupting three of the five plots. A
passing verification only covers the settings it was run with. A latent bug that a
reviewer flags should be fixed, not waived because it did not trigger this time, and any
later stage that changes solver settings is running unverified code.

### "Defensive" generated code that guesses at an interface can be worse than code that trusts it

The first plotting code in that run looked up the solver's output columns
case-insensitively, to be robust to naming. The columns were `x, t, T, phi`, so
lowercase `t` (time) and uppercase `T` (temperature) collided, and time and temperature
were swapped in every plot. Nothing crashed; four plots were simply empty. The fix was to
state the exact output contract (column names, case-sensitive) and have the code use it
directly. When the interface is known, tell the model what it is rather than leaving it
to write heuristics that guess.

### A review loop can only fix what it can route back to

Plot review can only send work back to the plotting agent. When the human reviewer
spotted that the solver itself was wrong at high λ, the only option inside the run was a
workaround in the plotting code (force `max_picard=50`); the solver bug stayed in place.
Each review gate needs a path back to every stage whose errors it is able to see, or it
needs to stop the run and say so, rather than quietly working around the problem.

### The final writer needs to be told what was a workaround

The report writer described the clock bug as "fixed" and claimed the plots used a
sufficiently large domain. Neither was true: the bug was only avoided, and the plots used
the short `L=5` domain the tests had flagged as too small. The writer saw the feedback
history and summarized it optimistically. Whatever produces the final write-up needs an
explicit, structured list of open issues and workarounds, and its claims about the
process need the same human check as its claims about the science.

### Net takeaway

No single safeguard here was sufficient by itself. Reliability came from layering
several partially-redundant checks — raw-data grounding, vision grounding, per-item
fault isolation, symmetric adaptive search, honest self-reporting of limitations,
cheap pre-flight validation, and human review gates — because each one only catches a
specific failure mode.

## Other important lessons for reliable agentic systems, not learned from this project

This project never got large enough, ran long enough, or handled untrusted-enough input
to surface most of these — but they matter for taking an agentic system like this from a
personal notebook to something shared or production-grade.

- **Sandbox untrusted code execution.** Every solver/test/plot node here runs
  LLM-generated Python via a raw `exec()` in the same process, trusting that the problem
  statement (and therefore the generated code) is benign. That's fine for a single
  trusted user solving their own PDE. It stops being fine the moment problem statements
  or any other input could come from someone else — at that point generated code needs
  to run in an isolated sandbox (container, subprocess with resource limits, or a
  dedicated code-execution service), not inline in the orchestrator's process.

- **Track and cap cumulative cost, not just retry counts.** This pipeline caps *retries
  per stage* but has no running token/dollar budget or wall-clock ceiling for an entire
  run. A pathological problem statement could in principle bounce between a handful of
  expensive Opus calls for a long time without ever exceeding any single stage's retry
  cap. A production system needs a global cost/time budget the whole run is checked
  against, independent of any per-node logic.

- **Build an eval suite, not just a few end-to-end runs.** Everything here was validated
  by running the *same* problem repeatedly and reading the output closely. That's
  necessary but not sufficient — it says nothing about how the pipeline behaves on a
  different PDE, a different free-parameter structure, or a genuinely pathological edge
  case. A real reliability story needs a fixed suite of varied problem instances run
  regularly, with automated pass/fail criteria, so a prompt change's effect on the whole
  distribution is visible before it ships.

- **Pin and monitor model versions deliberately.** Prompts here were tuned against one
  model's specific behavior. Silent model upgrades can shift output distributions in
  ways that break carefully-tuned instructions (a stricter or looser mathtext-avoidance
  compliance, a different tendency to hallucinate, different default verbosity) without
  any code changing. Reliable systems pin model versions explicitly and re-validate
  before moving to a new one, rather than floating on "whatever the API currently
  serves."

- **Handle transient infrastructure failures separately from logical/content failures.**
  This project's error handling is entirely about *content* failures (bad code, bad
  data, bad plots). It has no retry-with-backoff for transient API failures — rate
  limits, timeouts, momentary 5xx errors — which are a different failure class needing a
  different, generic remedy (exponential backoff, jitter, idempotent retries) rather than
  the content-specific feedback loops built here.

- **Give nodes typed, validated contracts instead of duck-typed dicts.** State here is a
  `TypedDict`, which documents intent but enforces nothing at runtime — a node can return
  a slightly-wrong shape and nothing will complain until something downstream breaks in a
  confusing way. A stricter schema layer (e.g. Pydantic models validated at each node
  boundary) turns "wrong shape" into an immediate, precise error instead of a delayed,
  hard-to-trace one.

- **Version and diff prompts like code, with the ability to roll back.** Every prompt in
  this notebook was hand-edited in place across many rounds, with no structured history
  of what each revision changed or why beyond the surrounding chat. A system meant to
  last needs prompts under real version control with changelog discipline, so a
  regression can be bisected the same way a code regression would be.

- **Invest in structured observability, not just print statements.** Progress
  visibility used to be `print("=== ENTER: node_name ===")` piped to a log file, plus an
  end-of-run dump of each field's final value, which lost every earlier attempt. Each run
  now writes two files under `runs/<thread_id>/`: `history.md`, every node's full output
  (agents, code runs and human reviews) appended as each node finishes, so retries and
  crashes stay visible; and `calls.jsonl`, the time, tokens, stop reason and errors of
  every Claude call, summarized per node at the end of the run. That is enough to
  reconstruct how a single run went wrong and how it was fixed. It still doesn't scale to
  monitoring many concurrent runs or alerting on stuck/expensive runs. A production
  system needs structured tracing (e.g. something like LangSmith or an equivalent) with
  per-node latency/cost/outcome metrics across runs.

- **Keep a human in the loop for consequential scientific claims.** The pipeline now has
  two human gates, one after the solver is judged correct and one after the plots are
  made, and in the 2026-12-08 run the plot gate caught a solver bug that every automated
  check had passed. The final report is still not gated, though, and it contained
  overstated claims that had to be corrected by hand. Agentic self-verification raises
  confidence; it doesn't replace expert sign-off on the final conclusions before they
  are trusted for anything that matters.
