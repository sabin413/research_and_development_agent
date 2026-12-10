# How correctness is verified

This document describes how the pipeline in `src/research_and_development_agent/solver.py` decides whether a generated numerical solver is correct before it is used for plots and the final report.

Verification is done in four layers: an agent designs the tests, another agent implements them, the code is executed, and a judge agent (followed by a human) gives the verdict. No test is hard-coded: the checks and their tolerances are designed for each problem.

```
choose_test_parameters_node  ->  devise_test_strategy_node  ->  generate_test_code_node
        (Agent 6)                        (Agent 7)                      (Agent 8)
                                                                            |
human_review_node  <-  verify_results_node  <-  execute_tests_node  <-------+
    (human)                (Agent 9)              (runs code)
```

## 1. Choosing test parameters (Agent 6, `choose_test_parameters_node`)

Agent 6 identifies the free parameters of the problem and recommends one value for each. The values must be representative and non-degenerate: not so trivial that they decouple the equations, and not so extreme that they stress numerical stability. They are returned on a final line as `PARAMETERS = {...}` and parsed with `ast.literal_eval`. If parsing fails, the error is recorded in `test_parameters_error` so the judge can blame the parameters rather than the solver.

## 2. Designing the checks (Agent 7, `devise_test_strategy_node`)

Agent 7 acts as a senior numerical analyst and proposes several independent checks. Each check must state what it tests, why it would catch a real bug, exactly how to compute it from calls to `solve`, and a pass/fail criterion with a numerical or scientific justification for the tolerance.

**A. Numerical checks (2 to 4).** The first must be a **residual check**: the computed solution is substituted back into the equations and the left-hand side is compared with the right-hand side. Time derivatives are estimated from pairs of consecutive saved steps (for example steps 50/51 and 10000/10001). The remaining checks are chosen from:

- grid convergence (comparing two or more resolutions),
- a limiting or degenerate parameter case,
- a conserved quantity or balance law,
- boundary and initial condition residuals,
- physical bounds on the state variables,
- comparison with an analytical solution for a special case, if Agent 2 found one.

**B. Plot checks (2 to 3).** Each specifies what to plot, at which times or parameter values, and what a correct versus a visibly wrong plot looks like. If an analytical solution exists for a special case, one plot must overlay the numerical solution on it.

## 3. Implementing and running the checks (Agent 8 and `execute_tests_node`)

Agent 8 writes a function `run_tests(solve, params)`. For every check it returns:

- `passed`: the check's own verdict against its tolerance,
- `detail`: a short description of the outcome, such as the measured error against the tolerance,
- `data`: the raw arrays the check was computed from (rounded to 6 significant figures, at most 500 points), so the reviewer can inspect the numbers instead of trusting `passed`,
- `image_paths`: for plot checks, the PNGs saved to `test_plots/`.

Each check is wrapped in its own `try/except`, so one crash does not stop the others.

`execute_tests_node` is not an LLM. It runs the solver code and the test code as two separate `exec` steps, so a crash in the solver (`code_execution_error`) is reported separately from a crash in the test harness (`test_execution_error`).

## 4. The verdict (Agent 9, `verify_results_node`)

Agent 9 is a senior-researcher judge that sees the formulation, strategy, discretization, solver code, test plan, raw test results and the verification plot images. It is instructed to:

- treat each check's `passed` flag only as a hint, since the test code may itself be buggy, and recheck the raw `data` against the stated tolerances;
- judge plot checks from the images, because for those `passed` only means the figure was produced;
- weigh how serious each failure is rather than counting passes;
- if the solver is wrong, name the single most likely stage at fault: `FORMULATION`, `STRATEGY`, `DISCRETIZATION`, `CODE`, `TEST_PARAMETERS`, `TEST_STRATEGY` or `TEST_CODE`;
- take its own earlier verdicts into account and reconsider before blaming the same stage again.

It ends with `VERDICT = CORRECT | INCORRECT` and `REVISIT = <stage>`. On `INCORRECT` the graph loops back to that stage, with the critique passed along in `feedback` and `feedback_history`. After 3 failed attempts the run ends without a report. If the `REVISIT` line cannot be parsed, it defaults to `CODE`.

On `CORRECT`, `human_review_node` shows the verdict and asks a person to approve. A rejection sends the work back to a stage the person chooses, with no retry limit.

## Example: the Stefan-type problem

In an earlier run, the checks Agent 7 designed were (a run's own checks are recorded in `runs/<thread_id>/history.md`):

| Check | What it verifies | Criterion |
|---|---|---|
| A1 | Residual of the discrete update equations at steps 50 and 400 | max\|R_T\| ≤ 1e-8, max\|R_φ\| ≤ 1e-10, boundary and initial residuals exactly 0 |
| A2 | Discrete enthalpy and wall-flux balance with H = T − λφ | per step ≤ 1e-11, cumulative ≤ 1e-9 |
| A3 | λ = 0 against the exact finite-domain solution, plus order of accuracy | error ≤ 1.5e-2 |
| A4 | Coupled-case self-convergence, physical invariants, front sanity | convergence ratio ≈ 4, bounds, monotone front |
| B1 | Plot: λ = 0 numerical vs analytical overlay | visual agreement |
| B2 | Plot: latent-heat signature, λ = 1 vs λ = 0 | expected qualitative difference |
| B3 | Plot: front position x_f(t) vs √t for λ = 0, 1, 5, 10 | ordering and √t behaviour |

Measured A1 residuals were about 2.6e-12 for T and 2.8e-15 for φ, at round-off level. The run passed on its third verification attempt. The judge found that the two earlier failures came from the tests rather than the solver. Between them, the tests used the wrong conserved quantity (T + λφ instead of T − λφ), set a tolerance tighter than the time-stepping error a correct scheme legitimately has, and tracked the front with a buggy extractor. The test plan was revised each time.

## Notes on the residual tolerance

The tolerance is chosen by Agent 7, not fixed in code. The residual is usually expressed as how much the right-hand side differs from the left-hand side, relative to their size. Two points determine whether a value such as 1e-6 is appropriate:

- **Discrete vs continuous equations.** Against the discretized update equations, a correct solver agrees to round-off (about 1e-12 relative for a direct solve), so 1e-6 is a safe threshold. Against the continuous PDE, the two sides differ by the truncation error, O(Δt) + O(Δx²), which is about 1e-2 for the example grid; there a convergence-rate test is the right check instead.
- **Normalization.** Dividing point by point by |LHS| fails wherever the time derivative is near zero (far field, late times, or where the source term vanishes). Normalizing by the largest term magnitude avoids this:
  `max|LHS − RHS| / max(max|LHS|, max|RHS|)`.

## Known limitations

- **Every test is written by an LLM.** There is no fixed reference solution or hand-written test, so a mistake in the formulation can be shared by the solver and the tests that check it.
- **Verification only covers the settings it ran with.** In the 2026-12-08 run the solver passed every check, but the tests ran the high-λ cases with the default `max_picard=50`. The plotting stage later called the solver with `max_picard=5`, which triggered a bug the judge had flagged as dormant: when the Picard iteration does not converge, the solver halves its time step but still labels it a full `dt`. Three of the five plots were wrong until the plots were regenerated with `max_picard=50`. The bug itself is still in that run's generated solver.
- **Only one baseline parameter set is chosen**, apart from the limiting cases and sweeps the test plan adds.
- **The verdict is parsed with a regular expression.** If the judge's `REVISIT` line cannot be parsed, the stage defaults to `CODE`.

The human review after the judge's verdict is the final check on the solver. See [`RUNNING.md`](RUNNING.md) for how to answer it and how to choose a stage when rejecting.

## How the plots are verified

The pipeline produces two kinds of plots, and they are checked differently. The **verification plots** (the B checks above, saved to `test_plots/`) are part of the correctness check itself: they are attached as images to Agent 9, which compares each one against the expected and "visibly wrong" appearance described in the test plan, together with the raw arrays that were plotted. The **diagnostic plots** made after the solver is approved (`generate_plot_code_node`, saved to `plots/`) are checked for scientific adequacy rather than solver correctness, since the solver has already passed. Their code is constrained to reduce errors: a fixed algorithm for locating the interface (skip snapshots where φ(0) < 0.99, then take the first grid point with φ ≤ 0.5), a prescribed λ sweep, a log-log `np.polyfit` for the √t scaling fit, and a separate `try/except` per plot. Plots that make numerical claims (the interface-position plot, the λ = 10 scaling fit and any optional extra plot) are written with a companion `.txt` note containing the numbers computed at run time, so later reviewers rely on real values rather than reading them off the image. The plots then pass two reviews. First, `human_plot_review_node` asks a person to open the files and approve or reject them; a rejection, with the person's comments, goes back to the plot code agent with no retry limit. Second, `report_writer_node` (Agent 11) looks at every image with its note and returns `PLOTS_VERDICT = OK` or `REPLOT` with a specific critique, for example too few valid snapshots, empty panels, or a range too narrow to support a trend or a fit. One automated replot is allowed (`PLOT_RETRY_CAP = 1`); on the final attempt the agent must write the report and state any remaining plot weaknesses in the Results section. The √t fit is reported as a sanity check, not a pass/fail test: an exponent far from 0.5 is shown and discussed, not hidden.
