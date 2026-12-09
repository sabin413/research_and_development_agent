#!/usr/bin/env python
# coding: utf-8

"""Agentic pipeline for solving, verifying, and reporting on a numerical PDE problem.

Built with LangGraph as a directed graph of ~13 Claude-agent "nodes" plus a few plain
Python "execution" nodes, wired into three nested loops:

  1. SOLVER-CORRECTNESS LOOP (formulate_problem_node -> ... -> verify_results_node).
     Formulates the problem, researches prior knowledge, devises a numerical strategy,
     discretizes it, generates solver code, then independently devises and implements
     verification checks (numeric and plotting-based), executes them, and has a
     senior-researcher agent (verify_results_node) judge correctness from the raw
     evidence -- never from a check's own self-reported pass/fail. If judged incorrect,
     it diagnoses which single upstream stage is the likely root cause (see
     REVISIT_TARGETS) and loops back to just that stage, up to 3 retries
     (route_after_verification).

  2. PLOT-QUALITY LOOP (generate_plot_code_node -> execute_plot_code_node ->
     report_writer_node). Once the solver is verified, this produces diagnostic plots
     via an adaptive, two-directional search for a physically meaningful time window,
     then has report_writer_node -- which has vision, not just text -- actually look at
     each plot before either requesting a targeted replot (route_after_report_review,
     capped at PLOT_RETRY_CAP attempts) or writing the final Markdown report.

  3. CHECKPOINT/RESUME. Every node's completion is checkpointed to CHECKPOINT_DB_PATH
     via LangGraph's SqliteSaver, keyed by a thread_id derived from problem_statement's
     hash, so an interrupted run (crash, API outage, killed process) resumes from the
     last completed node instead of restarting from scratch -- see the
     resume/reuse/fresh-start branch in "5. Run it" at the bottom of this file.

State is a single SimulationState TypedDict threaded through every node (see its
per-field comments for what each piece of information is and who produces/consumes it).
Two design choices worth knowing before reading further:

  - Every stage's LLM output gets its own dedicated review before being trusted: raw
    "data" behind each verification check (not just its "passed" boolean), actual plot
    images (not just filenames) for both the correctness reviewer and the report writer,
    and machine-computed companion .txt notes for anything with a specific numeric claim
    attached. Nothing here is trusted from a self-report alone.
  - Different kinds of critique live in separate state channels on purpose --
    feedback/feedback_history for solver correctness vs.
    plot_feedback/plot_feedback_history for plot adequacy -- so retries stay targeted
    instead of the two concerns bleeding into each other's prompts.

Run this file directly (`python solver.py`) to execute the pipeline end-to-end for
`problem_statement` below. Outputs land in simulation_code.py, plot_code.py, report.md,
pipeline_log.md, and the plots/ and test_plots/ directories.
"""

# In[1]:


import os
from dotenv import load_dotenv
from anthropic import Anthropic

load_dotenv()
# All agents go through NASA's AskSage proxy instead of Anthropic's API directly.
NASA_CHAT_BASE_URL = "https://api.asksage.ai.nasa.gov/server/anthropic"
api_key = os.getenv("NASA_CHAT_API_KEY")

if not api_key:
    raise RuntimeError("NASA_CHAT_API_KEY is missing")

client = Anthropic(api_key=api_key, base_url=NASA_CHAT_BASE_URL)

def extract_text(response) -> str:
    """Return the first text block's content from a Messages API response.

    Sonnet 5 runs adaptive thinking by default, so response.content[0] may be a
    ThinkingBlock rather than a TextBlock -- always find the text block explicitly."""
    for block in response.content:
        if block.type == "text":
            return block.text
    raise RuntimeError(
        f"No text block in response (stop_reason={response.stop_reason!r}); "
        f"content block types: {[b.type for b in response.content]}"
    )


import json
import time
from datetime import datetime, timezone
from pathlib import Path

# Where call_claude appends one JSON line per Claude call. Repointed to
# runs/<THREAD_ID>/calls.jsonl in "5. Run it" once THREAD_ID is known, so a resumed run
# keeps appending to the same file as the run it continues.
CALL_LOG_PATH = Path("runs") / "calls.jsonl"


def call_claude(state, node: str, *, stream: bool = False, **request):
    """Make one Claude request and log what it cost, how long it took, and why it stopped.

    `request` is passed through unchanged to client.messages.create (or .stream when
    stream=True, required for high max_tokens), so call sites keep their model,
    max_tokens and messages exactly as before. The log line is written even if the call
    raises, so failed calls show up too."""
    started = time.monotonic()
    response, error = None, None
    try:
        if stream:
            with client.messages.stream(**request) as s:
                response = s.get_final_message()
        else:
            response = client.messages.create(**request)
        return response
    except Exception as e:
        error = f"{type(e).__name__}: {e}"
        raise
    finally:
        usage = getattr(response, "usage", None)
        record = {
            "ts": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "node": node,
            "model": request.get("model"),
            "max_tokens": request.get("max_tokens"),
            "retry_count": state.get("retry_count", 0),
            "plot_retry_count": state.get("plot_retry_count", 0),
            "seconds": round(time.monotonic() - started, 2),
            "stop_reason": getattr(response, "stop_reason", None),
            "input_tokens": getattr(usage, "input_tokens", None),
            "output_tokens": getattr(usage, "output_tokens", None),
            "cache_creation_input_tokens": getattr(usage, "cache_creation_input_tokens", None),
            "cache_read_input_tokens": getattr(usage, "cache_read_input_tokens", None),
            # None if the AskSage proxy doesn't pass the request-id header through.
            "request_id": getattr(response, "_request_id", None),
            "error": error,
        }
        CALL_LOG_PATH.parent.mkdir(parents=True, exist_ok=True)
        with open(CALL_LOG_PATH, "a") as f:
            f.write(json.dumps(record) + "\n")
        # The failure in formulate_problem_node's comment (thinking using the whole budget)
        # otherwise surfaces only as a crash in extract_text -- flag it here first.
        if record["stop_reason"] == "max_tokens":
            print(
                f"!!! {node}: hit max_tokens={record['max_tokens']} "
                f"(output_tokens={record['output_tokens']}) -- output may be cut off",
                flush=True,
            )


# In[ ]:


from langgraph.graph import StateGraph, END
from langgraph.checkpoint.sqlite import SqliteSaver
from typing import TypedDict, Annotated
import operator
import pandas as pd
import numpy as np
import traceback
import base64
import sqlite3
import hashlib


# In[ ]:


# initial state
problem_statement = r"""
Solve the following coupled system of differential equations.

Governing equations:

    ∂T/∂t = ∂²T/∂x² + λ ∂φ/∂t

    ∂φ/∂t =
        -(1 - φ) T,    if T < 0
         0,             if T ≥ 0

Spatial domain:

    0 ≤ x ≤ 1. Right hand diomain can extend beyond 1 if needed.

Boundary conditions for T:

    T(0, t) = -1
    ∂T/∂x (1, t) = 0

Initial conditions at t = 0:

    T(x, 0) = 0
    φ(x, 0) = 0

Here, T = T(x,t) is the temperature field, φ = φ(x,t) is the
degree of solidification/crystallization variable, and λ is a model parameter.

Provide a numerical solution to this coupled
system, explaining the numerical method. Explore solutions for different values of lambda ranging from 0 to 20.
"""

initial_state = {
    "problem": problem_statement,
    "formulation": "",
    "prior_knowledge": "",
    "strategy": "",
    "discritized": "",
    "code": "",
    "parameter_reasoning": "",
    "test_parameters": {},
    "test_parameters_error": "",
    "test_strategy": "",
    "test_code": "",
    "test_results": {},
    "test_plot_paths": [],
    "code_execution_error": "",
    "test_execution_error": "",
    "is_correct": False,
    "feedback": "",
    "feedback_history": [],
    "revisit_node": "",
    "retry_count": 0,
    "plot_code": "",
    "plot_paths": [],
    "plot_feedback": "",
    "plot_feedback_history": [],
    "plot_retry_count": 0,
    "report": "",
    "report_path": "",
    "messages": [], # conversation history
}


# In[ ]:


# 1. State defination
class SimulationState(TypedDict):
    problem: str # problem description from the user
    formulation: str # detailed and clear description and formulation
    prior_knowledge: str # what is known about this problem? search
    strategy: str # what is your strategy to solve this problem
    discritized: str # descritized version of differential equations
    code: str # generated numerical solution code
    parameter_reasoning: str # reasoning behind the chosen test parameter value(s)
    test_parameters: dict # reasonable parameter values (name -> value) used for the correctness check
    test_parameters_error: str # non-empty if Agent 6's PARAMETERS line could not be parsed (test_parameters then defaults to {})
    test_strategy: str # proposed independent verification strategies (numeric + plotting checks)
    test_code: str # generated code implementing the verification strategies
    test_results: dict # results (pass/fail + detail, and image_paths for plotting checks) of running the verification tests
    test_plot_paths: list # file paths of verification-plot images generated by run_tests, collected from test_results
    code_execution_error: str # traceback text if the main solver code (state["code"]) itself raised while executing, else ""
    test_execution_error: str # traceback text if the verification-test code raised while running (solver code ran fine), else ""
    is_correct: bool # is the numerical solution correct
    feedback: str # reviewer's latest assessment; explains what to fix when not correct
    feedback_history: Annotated[list, operator.add] # every past verification round's {"retry_count", "revisit_node", "feedback"}, oldest first
    revisit_node: str # name of the node to loop back to when not correct
    retry_count: int # number of correction attempts made so far
    plot_code: str # generated code for producing diagnostic plots of the verified solution
    plot_paths: list # file paths of the saved diagnostic plots
    plot_feedback: str # report_writer_node's latest plot-quality critique; explains what's inadequate when a replot is requested
    plot_feedback_history: Annotated[list, operator.add] # every past plot-review round's {"retry_count", "feedback"}, oldest first
    plot_retry_count: int # number of replot attempts made so far
    report: str # Markdown text of the final technical report
    report_path: str # file path of the saved report
    messages: Annotated[list, operator.add] # conversation history (appended across nodes, not overwritten)


# In[ ]:


# 2. Nodes - each agents's function

def formulate_problem_node(state: SimulationState) -> dict:
    """Agent 1: Formulate the problem clearly"""

    print("\n=== ENTER: formulate_problem_node ===", flush=True)

    # max_tokens tiering below (16000 here vs 64000 for code-generation/heavy-reasoning
    # nodes further down) reflects a real failure we hit: Sonnet 5's extended thinking
    # can silently consume the entire token budget before emitting any visible text,
    # crashing the node with no text block to extract (see extract_text above). Nodes
    # that only produce a page or two of prose are safe at 16000; nodes generating code,
    # doing multi-part structured analysis, or reviewing images need the 64000 headroom.
    # Separately, the Anthropic SDK requires streaming once max_tokens is high enough
    # that a request could plausibly run past 10 minutes -- that's why every node using
    # max_tokens=64000 passes stream=True to call_claude (which then uses
    # `client.messages.stream(...)` instead of `.create(...)`).
    response = call_claude(state, "formulate_problem_node",
        model="claude-sonnet-5",
        max_tokens=16000,
        messages=[
            {
                "role": "user",
                "content": f"""Given this problem description, formulate it clearly for 
                numerical simulation: {state["problem"]}

                Provide:
                1. Governing differential equations and mathematical formulation
                2. Boundary conditions
                3. Initial conditions
                4. Parameter space
                5. Any assumptions or ambiguities

                Be precise.{feedback_block(state)}"""

            }
        ]
    )

    formulated = extract_text(response)

    return {
        "formulation" : formulated,
        "messages" : [formulated],
    }



# In[ ]:


def explore_prior_knowledge(state: SimulationState) -> dict:
    """Agent 2: explore already existing relavent knowledge"""

    print("\n=== ENTER: explore_prior_knowledge ===", flush=True)

    response = call_claude(state, "explore_prior_knowledge",
        model="claude-sonnet-5",
        max_tokens=16000,
        messages=[
            {
                "role": "user",
                "content": f"""Generate a concise, approximately one-page report on what is
                            known about the following problem.
                Problem: {state["problem"]} 

                Formulation from Agent 1: {state["formulation"]}

                Address the following:

                1. What is known about this mathematical/physical problem?
                2. Are analytical or exact solutions known?
                3. What numerical methods are commonly used?
                4. If a known solution exists, describe it and state under what
                   assumptions it applies.
                5. Identify relevant papers, books, or other authoritative sources.
                6. Provide complete references, including DOI or URL when known.

                Be precise and distinguish established results from uncertainty.
                Do not invent references. If you cannot verify a reference, say so.
                """
            }
        ]
    )

    report = extract_text(response)

    return {
            "prior_knowledge" : report,
            "messages": [report],
    }


# In[ ]:


def feedback_block(state: SimulationState) -> str:
    """Format prior-attempt feedback (if any) for inclusion in a retry prompt.

    Returns an empty string on a first pass (no feedback yet). If more than one
    verification attempt has already happened, also includes the earlier attempts'
    feedback (not just the latest), so a node that gets revisited more than once across
    the run doesn't repeat or contradict a fix it -- or a different node -- already tried."""

    feedback = state.get("feedback", "")
    if not feedback:
        return ""

    history = state.get("feedback_history", [])
    earlier_attempts = history[:-1]  # the latest entry is already `feedback` above

    prior_block = ""
    if earlier_attempts:
        entries = "\n\n".join(
            f"--- Attempt {entry['retry_count']} (fix was sent to {entry['revisit_node']}) ---\n"
            f"{entry['feedback']}"
            for entry in earlier_attempts
        )
        prior_block = f"""

                Earlier attempt(s) at this problem were ALSO reviewed and judged INCORRECT,
                before the most recent attempt below. Those earlier diagnoses and fixes did
                not fully resolve the problem -- take them into account so you don't repeat
                or contradict something already tried:
                {entries}"""

    return f"""{prior_block}

                A previous attempt at this problem was reviewed by a senior researcher and
                judged INCORRECT. Take this critique into account and address it directly
                rather than repeating the same mistake:
                {feedback}"""


# In[ ]:


def plot_feedback_block(state: SimulationState) -> str:
    """Format prior plot-quality feedback (if any) for inclusion in a replot retry prompt.

    Mirrors feedback_block(), but deliberately kept separate: this is report_writer_node's
    judgment of PLOT ADEQUACY (empty/insufficient data, degenerate fit, etc.), a different
    concern from verify_results_node's judgment of SOLVER CORRECTNESS -- keeping them in
    dedicated state fields avoids the two kinds of critique bleeding into unrelated prompts.

    Returns an empty string when there is no plot feedback yet (first pass)."""

    plot_feedback = state.get("plot_feedback", "")
    if not plot_feedback:
        return ""

    previous_code = state.get("plot_code", "")
    previous_code_block = (
        f"""

                Your own previous attempt's plotting code is shown below for reference. Keep
                the same approach for every plot NOT specifically flagged in the critique
                below -- do not rewrite parts that were already working -- and make a
                targeted fix only for the plot(s) the critique identifies as inadequate:
                {previous_code}"""
        if previous_code
        else ""
    )

    return f"""{previous_code_block}

                A senior reviewer looked at the actual plot images from a previous attempt
                and judged one or more of them scientifically inadequate (e.g. too little
                data, an empty or unreliable fit, an insufficient time/parameter range).
                Address this critique directly:
                {plot_feedback}"""


# In[ ]:


def devise_strategy_node(state: SimulationState) -> dict:
    """Agent 3: decide on a numerical strategy for solving the problem"""

    print("\n=== ENTER: devise_strategy_node ===", flush=True)

    # Bumped from 16000 to 64000 (and switched to streaming, required by the SDK once
    # max_tokens is this high) after this node twice in a row exhausted a 16000 token
    # budget on extended thinking alone before producing any visible text, for this
    # specific run's formulation/prior-knowledge content -- see extract_text's
    # docstring and the max_tokens-tiering comment in formulate_problem_node above.
    response = call_claude(state, "devise_strategy_node", stream=True,
        model="claude-sonnet-5",
        max_tokens=64000,
        messages=[
            {
                "role": "user",
                "content": f"""Given the problem formulation and prior knowledge below, propose
                a numerical strategy to solve this problem. Always start with the simplest method, for example
                the Finite Difference method. Use complex methods only when they are absolutely necessary.

                Formulation: {state["formulation"]}

                Prior knowledge: {state["prior_knowledge"]}

                Provide:
                1. Choice of numerical method (e.g. finite difference scheme, time stepping)
                   and justification
                2. Grid/mesh design (spatial and temporal resolution considerations).
                3. Analyze the different time scaled involved, such as one for local solidification and
                   the other for heat dissipation. This will help to "guess" for how long the simulation
                   should be run to capture the essential dynamics of the problem. Also, for a total run-time,
                   the total numerical of grids should be large enough so that ther still remain both domains,
                   solid and liquid, even after the simulation completes. You can take the right hand boundary at
                   x > 1 for this.
                4. Stability and convergence considerations

                Be precise and concrete.{feedback_block(state)}"""
            }
        ]
    )

    strategy = extract_text(response)

    return {
        "strategy": strategy,
        "messages": [strategy],
    }


# In[ ]:


def discretize_node(state: SimulationState) -> dict:
    """Agent 4: write out the explicit discretized equations from the chosen strategy"""

    print("\n=== ENTER: discretize_node ===", flush=True)

    response = call_claude(state, "discretize_node",
        model="claude-sonnet-5",
        max_tokens=16000,
        messages=[
            {
                "role": "user",
                "content": f"""Given the formulation and numerical strategy below, write out the
                explicit discretized form of the governing equations.

                Formulation: {state["formulation"]}

                Strategy: {state["strategy"]}

                Provide:
                1. Discrete notation (grid indices i for space, n for time; Δx, Δt)
                2. The discretized update equation(s) for T at interior points
                3. The discretized update equation(s) for φ, including how the
                   T < 0 / T ≥ 0 branch is applied at the discrete level
                4. Discretized boundary conditions at x=0 and x=1 (including the
                   ghost-point or one-sided treatment for the Neumann condition)
                5. Discretized initial conditions

                Use explicit mathematical notation. Be precise enough that the equations
                could be implemented directly in code without further interpretation.{feedback_block(state)}"""
            }
        ]
    )

    discretized = extract_text(response)

    return {
        "discritized": discretized,
        "messages": [discretized],
    }


# In[ ]:


import re

def generate_code_node(state: SimulationState) -> dict:
    """Agent 5: generate numerical solution code from the discretized equations"""

    print("\n=== ENTER: generate_code_node ===", flush=True)

    response = call_claude(state, "generate_code_node", stream=True,
        model="claude-sonnet-5",
        max_tokens=64000,
        messages=[
            {
                "role": "user",
                "content": f"""Given the formulation and discretized equations below, write
                Python code (using numpy and pandas) that implements the numerical solution.

                Formulation: {state["formulation"]}

                Discretized equations: {state["discritized"]}

                Requirements:
                1. Define a function named `solve` that implements the discretized scheme.
                   Its keyword arguments must be exactly the free parameter(s) identified in
                   the formulation (using the same names), so that it can be called as
                   `solve(**params)` with a dict of those parameter names to values. Give the
                   parameters no default values, since they must always be supplied. In
                   addition, accept keyword arguments for grid/time resolution and final time
                   (e.g. number of grid points, number of time steps, final time) with
                   sensible defaults, named appropriately for the independent variable(s) in
                   the formulation.
                2. The function must return a pandas DataFrame in long format (one row per
                   grid point per saved snapshot), with one column per independent variable
                   (e.g. space, time) and one column per dependent/state variable, using the
                   variable names from the formulation.
                3. Use numpy arrays and vectorized operations for the interior-point update.
                4. Implement the boundary conditions and initial conditions exactly as given
                   in the discretization.
                5. Implement any piecewise/conditional update rules exactly as given in the
                   discretization.
                6. Do not save every single time step to the DataFrame — save at a reasonable
                   number of snapshots (e.g. ~50) to keep the output small.
                7. The function must be self-contained: only use numpy and pandas, no other
                   external dependencies, and no plotting.
                {feedback_block(state)}
                Respond with ONLY a single fenced Python code block (```python ... ```)
                containing the complete code. Do not include any explanation before or
                after the code block."""
            }
        ]
    )

    text = extract_text(response)

    match = re.search(r"```python\s*\n(.*?)```", text, re.DOTALL)
    code = match.group(1).strip() if match else text.strip()

    return {
        "code": code,
        "messages": [code],
    }


# In[ ]:


import ast

def choose_test_parameters_node(state: SimulationState) -> dict:
    """Agent 6: reason about reasonable parameter values for a correctness/sanity-check run"""

    print("\n=== ENTER: choose_test_parameters_node ===", flush=True)

    response = call_claude(state, "choose_test_parameters_node",
        model="claude-sonnet-5",
        max_tokens=16000,
        messages=[
            {
                "role": "user",
                "content": f"""Given the problem formulation and prior knowledge below, identify
                the free parameter(s) of this problem and reason about what values would be
                reasonable for a first correctness/sanity-check run of the numerical solver.

                Formulation: {state["formulation"]}

                Prior knowledge: {state["prior_knowledge"]}

                Generated solver code (the PARAMETERS dict below is passed directly as
                solve(**PARAMETERS), so it must match this function's signature):
                {state["code"]}

                For each free parameter:
                1. Explain its physical or mathematical meaning within this problem.
                2. State the range of values that would be reasonable given that meaning.
                3. Recommend ONE specific numeric value to use for the test run, and justify
                   why it is representative and non-degenerate (avoid trivial values that
                   decouple the equations or trivialize the dynamics, and avoid extreme values
                   that stress numerical stability).

                On the very last line, report the recommended values in exactly this format,
                with no other text on that line, using valid Python dict syntax:
                PARAMETERS = {{"name": value, ...}}

                Rules for that dict:
                - Every key must be a keyword argument of `solve()` in the code above, spelled
                  exactly as in its signature (for example, if the signature says `lam`, write
                  "lam", not "lambda" or "λ"). Before writing the line, compare each key against
                  the signature. Write "PARAMETERS =" only once, on that final line -- no
                  drafts or earlier versions of it in your reasoning, since the first one found
                  is the one used.
                - Include only arguments `solve()` actually accepts. Descriptive choices that are
                  not arguments (a relaxation factor the code hard-codes, a scheme name) belong in
                  your reasoning above, not in the dict.
                - Give values for the physical parameter(s) and for any numerical arguments
                  (grid size, time step, end time, tolerances) that a sanity-check run needs.
                - Values are plain numeric literals (e.g. 3.14159, NOT an expression like np.pi):
                  no function calls, no arithmetic, no numpy/math references.{feedback_block(state)}"""
            }
        ]
    )

    text = extract_text(response)
    match = re.search(r"PARAMETERS\s*=\s*(\{.*\})", text)

    test_parameters = {}
    test_parameters_error = ""
    if not match:
        test_parameters_error = (
            "Could not find a 'PARAMETERS = {...}' line in Agent 6's response. Full "
            f"response was:\n{text}"
        )
    else:
        try:
            test_parameters = ast.literal_eval(match.group(1))
        except (ValueError, SyntaxError):
            test_parameters_error = (
                f"Found a 'PARAMETERS = {{...}}' line but could not parse it as a plain "
                f"Python dict literal: {match.group(1)!r}\n{traceback.format_exc()}"
            )

    return {
        "parameter_reasoning": text,
        "test_parameters": test_parameters,
        "test_parameters_error": test_parameters_error,
        "messages": [text],
    }


# In[ ]:


def devise_test_strategy_node(state: SimulationState) -> dict:
    """Agent 7: propose multiple independent correctness-verification strategies, as a senior
    numerical analyst would, tailored to this specific problem -- including plotting-based
    visual checks that will later be shown as images to the reviewer"""

    print("\n=== ENTER: devise_test_strategy_node ===", flush=True)

    response = call_claude(state, "devise_test_strategy_node", stream=True,
        model="claude-opus-5",
        max_tokens=64000,
        messages=[
            {
                "role": "user",
                "content": f"""You are a senior numerical analyst reviewing a solver before
                trusting its results. Given the problem below, propose several independent
                verification strategies to check the correctness of the numerical solution.
                Do not rely on a single check -- a senior researcher cross-checks a solver
                from multiple angles before trusting it.

                Formulation: {state["formulation"]}

                Prior knowledge: {state["prior_knowledge"]}

                Discretized equations: {state["discritized"]}

                Generated solver code:
                {state["code"]}

                Baseline test parameters chosen for verification (use these concrete values,
                and the reasoning behind them, whenever a strategy calls `solve`):
                {state["test_parameters"]}

                Parameter reasoning: {state["parameter_reasoning"]}

                Propose a set of independent, concrete verification strategies appropriate to
                THIS problem, made up of:

                A. Numerical checks (2 to 4 of them). The first MUST be a residue check, where
                   you just check if the left hand side is practically equal to the right hand
                   side. For finding a time derivative you will need a few pairs of profiles,
                   such as at time_step = 50, 51 and time_step = 10000, 10001. Include other
                   checks such as: comparing two resolutions, evaluating a limiting/degenerate
                   parameter case, checking a conservation quantity, checking boundary/initial
                   residuals, checking physical bounds on the state variables, or comparing
                   against an analytical solution for a special case if one is available (per
                   the prior knowledge above).

                B. Plotting-based visual checks (exactly 2 to 3 of them), all using the
                   baseline test parameters above so the resulting plots are directly
                   comparable to each other. These plots will be shown as actual images (not
                   summarized as text) to the senior researcher who makes the final
                   correctness call, so specify precisely:
                   - What to plot (which variables on which axes, at which time snapshots or
                     parameter values)
                   - What a reviewer should see if the solver is correct, and what a visibly
                     wrong plot would look like (e.g. monotonicity of a front position, a
                     profile staying within physical bounds, boundary conditions visibly
                     satisfied at the domain edges, expected qualitative shape)
                   Additionally, if an analytical solution exists for any special/limiting case
                   (per the prior knowledge above), exactly one of these plotting checks MUST
                   overlay/compare the numerical solution against that analytical solution for
                   that case. If no such analytical solution exists, say so explicitly and
                   replace it with another informative visual check instead (e.g. a resolution
                   comparison plot).

                For each strategy (numerical or plotting), specify:
                1. Name of the check
                2. What it tests and why it would catch a real bug in this specific solver
                3. Exactly how to compute/produce it from calls to the `solve` function (for
                   numerical checks: the exact computation; for plotting checks: exactly what
                   to plot and how to produce the figure)
                4. A concrete pass/fail tolerance or criterion (for numerical checks: a
                   numerical tolerance, justified by a concrete numerical/scientific argument,
                   e.g. if the tolerance = 1e-5, explain why; for plotting checks: the concrete
                   qualitative criterion the reviewer should judge the image against)

                Be precise and concrete -- this will be handed to another engineer to implement
                directly as code.{feedback_block(state)}"""
            }
        ]
    )

    strategy_text = extract_text(response)

    return {
        "test_strategy": strategy_text,
        "messages": [strategy_text],
    }


# In[ ]:


def generate_test_code_node(state: SimulationState) -> dict:
    """Agent 8: implement the proposed verification strategies (numeric + plotting) as
    executable code"""

    print("\n=== ENTER: generate_test_code_node ===", flush=True)

    response = call_claude(state, "generate_test_code_node", stream=True,
        model="claude-sonnet-5",
        max_tokens=64000,
        messages=[
            {
                "role": "user",
                "content": f"""Implement the verification strategies below as Python code.

                Solver code:
                {state["code"]}

                Verification strategies:
                {state["test_strategy"]}

                Requirements:
                1. Define a function `run_tests(solve, params)` where `solve` is the solver
                   function (already defined, do not redefine it) and `params` is a dict of
                   the baseline parameter values to use as the test case. Before calling
                   `solve`, check that every key of `params` is an argument of `solve`'s
                   signature; if a key is spelled differently (e.g. "lambda" vs `lam`), map it
                   to the signature's name explicitly rather than passing the dict through
                   unchanged.
                2. The function must run each verification strategy above, calling `solve`
                   as needed (e.g. at different resolutions, or with modified parameters for
                   limiting cases), and return a dict mapping each check's name to a dict with
                   keys:
                   - "passed" (bool): the check's own pass/fail against the tolerance/criterion
                     stated in its strategy.
                   - "detail" (str): a short description of the outcome (e.g. the computed
                     error/residual value and how it compares to the tolerance).
                   - "data": the actual raw numeric data the check was computed from -- e.g.
                     the LHS/RHS arrays and their difference for a residual check, the two
                     solution arrays being compared for a resolution or analytical-vs-numerical
                     check, the boundary values extracted at each checked time step -- as
                     native Python types (use `.tolist()` on numpy arrays), with floats rounded
                     to 6 significant figures. Do NOT reduce this to a single summary number --
                     a downstream reviewer must be able to inspect the actual numbers rather
                     than just trust "passed". If any array would have more than 500 elements,
                     downsample it evenly to at most 500 points and say so in "detail".
                3. For the plotting-based checks specifically: use matplotlib
                   (matplotlib.pyplot with the "Agg" backend so it works without a display, no
                   interactive plt.show() calls). Save each figure as a PNG file inside a
                   directory named "test_plots" (create it if it does not exist), using a
                   descriptive filename, and close each figure after saving. For these checks,
                   include a key "image_paths": a list of the file path(s) saved for that
                   check, and also include "data" (the raw arrays that were plotted, following
                   the same rules as above) alongside "passed" and "detail". Here "passed"
                   should reflect only whether the plot was generated successfully (no
                   exception) -- the actual visual correctness judgment will be made later by
                   a reviewer looking at the image and the data, not by this code.
                4. Wrap each individual check in its own try/except so that one failing check
                   does not prevent the others from running; a check that raises should be
                   recorded with "passed": False and the exception message in "detail" (and no
                   "data"/"image_paths" key if none could be produced).
                5. Use only numpy, pandas, and matplotlib. No other external dependencies, and
                   no file I/O other than saving the PNG figures described above.

                Respond with ONLY a single fenced Python code block (```python ... ```)
                containing the complete `run_tests` function. Do not include any explanation
                before or after the code block, and do not redefine `solve`."""
            }
        ]
    )

    text = extract_text(response)
    match = re.search(r"```python\s*\n(.*?)```", text, re.DOTALL)
    test_code = match.group(1).strip() if match else text.strip()

    return {
        "test_code": test_code,
        "messages": [test_code],
    }


# In[ ]:


def execute_tests_node(state: SimulationState) -> dict:
    """Run the generated verification-test code against the solver.

    Not an LLM agent -- this node executes the solver code (from generate_code_node) and the
    verification-test code (from generate_test_code_node) as two SEPARATE steps, so a crash in
    the solver itself is reported distinctly (code_execution_error) from a crash in the test
    harness (test_execution_error). Both `exec` the code as "<string>", so without separating
    them the traceback alone cannot tell you which one actually failed."""

    print("\n=== ENTER: execute_tests_node ===", flush=True)

    namespace = {"np": np, "pd": pd}

    try:
        exec(state["code"], namespace)
        solve = namespace["solve"]
    except Exception:
        code_execution_error = traceback.format_exc()
        print("--- execute_tests_node: solver code failed to execute ---", flush=True)
        print(code_execution_error, flush=True)
        return {
            "test_results": {},
            "test_plot_paths": [],
            "code_execution_error": code_execution_error,
            "test_execution_error": "",
            "messages": ["Solver code failed to execute:\n" + code_execution_error],
        }

    try:
        exec(state["test_code"], namespace)
        run_tests = namespace["run_tests"]

        test_results = _to_jsonable(run_tests(solve, state["test_parameters"]))
        test_execution_error = ""
        note = f"Verification tests executed: {list(test_results.keys())}"

    except Exception:
        test_results = {}
        test_execution_error = traceback.format_exc()
        note = "Test execution failed:\n" + test_execution_error

    test_plot_paths = []
    for result in test_results.values():
        if isinstance(result, dict):
            test_plot_paths.extend(result.get("image_paths", []) or [])

    print(f"--- execute_tests_node: {note} ---", flush=True)

    return {
        "test_results": test_results,
        "test_plot_paths": test_plot_paths,
        "code_execution_error": "",
        "test_execution_error": test_execution_error,
        "messages": [note],
    }


# In[ ]:


def _to_jsonable(obj):
    """Recursively convert numpy scalar/array types to native Python types.

    LangGraph's checkpoint serializer (msgpack) cannot serialize numpy types (e.g.
    numpy.float64), and generated test/plot code only reliably converts numpy ARRAYS via
    `.tolist()` per the prompt instructions -- a bare numpy scalar (e.g. from np.max(...))
    can slip through uncaught. Applying this once, deterministically, right after executing
    LLM-generated code closes that gap regardless of what the generated code actually did."""

    if isinstance(obj, dict):
        return {k: _to_jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_to_jsonable(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return _to_jsonable(obj.tolist())
    if isinstance(obj, np.generic):
        return obj.item()
    return obj


# In[ ]:


REVISIT_TARGETS = {
    "FORMULATION": "formulate_problem_node",
    "STRATEGY": "devise_strategy_node",
    "DISCRETIZATION": "discretize_node",
    "CODE": "generate_code_node",
    "TEST_PARAMETERS": "choose_test_parameters_node",
    "TEST_STRATEGY": "devise_test_strategy_node",
    "TEST_CODE": "generate_test_code_node",
}

def verify_results_node(state: SimulationState) -> dict:
    """Agent 9 (senior researcher): weigh all verification evidence -- numeric test results
    AND the verification plot images -- judge correctness, and if incorrect diagnose which
    upstream stage is the likely root cause. Also has memory of its own prior verdicts on
    this same run, so it can notice a repeated diagnosis instead of judging from scratch
    every time."""

    print("\n=== ENTER: verify_results_node ===", flush=True)

    history = state.get("feedback_history", [])

    content = []

    if history:
        entries = "\n\n".join(
            f"--- Attempt {entry['retry_count']} (fix was sent to {entry['revisit_node']}) ---\n"
            f"{entry['feedback']}"
            for entry in history
        )
        content.append(
            {
                "type": "text",
                "text": f"""Earlier verification attempt(s) on this same problem, and what you
                (or a prior instance of you) concluded each time, are given below for context.
                Check whether the current attempt (assessed further below) still shows the
                same problem, shows a new problem despite the earlier fix, or is now actually
                correct. If you are about to reach the same REVISIT conclusion again, explicitly
                consider whether that stage is really still the most likely root cause, or
                whether the true root cause lies elsewhere and the earlier fix(es) simply didn't
                address it:
                {entries}""",
            }
        )

    content.append(
        {
            "type": "text",
            "text": f"""You are a senior researcher deciding whether to trust this
                numerical solver, based on the verification test results and the attached
                verification plots below. Do not simply defer to a majority vote -- weigh how
                serious each failure is and whether the passing checks are actually strong
                evidence of correctness.

                Formulation: {state["formulation"]}

                Strategy: {state["strategy"]}

                Discretized equations: {state["discritized"]}

                Solver code:
                {state["code"]}

                Baseline test parameters used throughout verification: {state["test_parameters"]}

                Test parameter extraction error (non-empty ONLY if Agent 6's recommended
                parameter values could not be parsed from its response -- when non-empty, the
                baseline test parameters above defaulted to {{}} and every downstream check ran
                against incomplete/missing parameters, which is a strong signal that the
                correct fix is REVISIT = TEST_PARAMETERS rather than blaming the solver code):
                {state["test_parameters_error"] or "(none -- parameters parsed successfully)"}

                Verification strategies that were run: {state["test_strategy"]}

                Solver code execution error (non-empty ONLY if state["code"] itself raised
                while executing, i.e. the solver did not even run -- when non-empty, no test
                results or plots below could be produced at all, and this is the strongest
                possible evidence that the solver code itself is broken; read the traceback to
                see exactly what failed):
                {state["code_execution_error"] or "(none -- solver code ran without raising)"}

                Test harness execution error (non-empty only if the solver ran successfully but
                the verification-test code itself raised while running the checks -- this
                usually points to a bug in how the test code was IMPLEMENTED (REVISIT =
                TEST_CODE) rather than the solver or the conceptual strategy, unless the
                traceback shows the failure originating inside a call to `solve`, in which case
                it is evidence about the solver instead):
                {state["test_execution_error"] or "(none -- test code ran without raising)"}

                Test results, including each check's raw underlying "data" (the actual
                numeric arrays it was computed from). Do NOT simply defer to each check's own
                "passed" boolean -- it is only a hint, and the test-writing code could itself
                be buggy (wrong tolerance, wrong comparison, off-by-one in indexing the data).
                Inspect the raw "data" yourself and independently judge whether it actually
                satisfies the tolerance/criterion stated in the verification strategies above.
                For plotting-based checks, "passed" only reflects whether the figure was
                generated successfully -- judge those checks' actual correctness from the
                attached images below together with their "data": {state["test_results"]}""",
        }
    )

    for name, result in state["test_results"].items():
        image_paths = result.get("image_paths") if isinstance(result, dict) else None
        if not image_paths:
            continue
        content.append(
            {"type": "text", "text": f"Verification plot(s) for check '{name}':"}
        )
        for path in image_paths:
            try:
                with open(path, "rb") as f:
                    image_data = base64.standard_b64encode(f.read()).decode("utf-8")
            except OSError as exc:
                content.append(
                    {"type": "text", "text": f"(could not read image {path}: {exc})"}
                )
                continue
            content.append(
                {
                    "type": "image",
                    "source": {
                        "type": "base64",
                        "media_type": "image/png",
                        "data": image_data,
                    },
                }
            )

    content.append(
        {
            "type": "text",
            "text": """1. Assess each test result individually, weighing the raw "data" (and,
                for plotting-based checks, the attached images) against the criteria specified
                in the verification strategies -- not the check's own "passed" boolean: does
                each support or undermine confidence in correctness? If the solver code execution
                error above is non-empty, there are no test results or plots to assess at all --
                say so and move straight to diagnosing the root cause from the traceback.
                2. Give an overall verdict.
                3. If the solution is NOT correct, diagnose the single most likely root
                cause. Distinguish carefully between six possible stages:
                   - FORMULATION: the physical/mathematical formulation itself is wrong.
                   - STRATEGY: the chosen numerical strategy is inappropriate for this problem.
                   - DISCRETIZATION: the discretization scheme itself is flawed.
                   - CODE: the solver code is under-resolved or otherwise buggy (e.g. time step
                     or grid too coarse, a boundary condition mis-implemented, an off-by-one
                     error, or -- if the solver code execution error is non-empty -- whatever
                     that traceback points to, such as a wrong function signature, undefined
                     name, or shape mismatch).
                   - TEST_PARAMETERS: the baseline test parameters themselves were degenerate,
                     unreasonable, or (per the test parameter extraction error above) could not
                     even be parsed, making the verification evidence unreliable regardless of
                     whether the solver is actually correct.
                   - TEST_STRATEGY: the verification strategies themselves are conceptually
                     inadequate or wrong (e.g. a check that would not actually catch a real
                     bug, or an incorrect tolerance/criterion).
                   - TEST_CODE: the strategies were conceptually fine, but the test harness code
                     that implements them is buggy (e.g. the test harness execution error above
                     is non-empty and does NOT originate inside a call to `solve`, or a check's
                     "data" shows it is not actually computing what the strategy described).
                   If earlier verification attempts are shown above, use them: a stage that was
                   already revisited without resolving the problem is weaker evidence that the
                   SAME stage is still the right answer -- consider whether a different stage is
                   now more likely. Explain your reasoning for picking that stage over the others.
                4. On the last two lines, report your verdict and, if incorrect, which single
                stage to revisit, in exactly this format and nothing else on those lines:
                VERDICT = CORRECT or INCORRECT
                REVISIT = NONE, FORMULATION, STRATEGY, DISCRETIZATION, CODE, TEST_PARAMETERS,
                TEST_STRATEGY, or TEST_CODE

                (REVISIT must be NONE when VERDICT is CORRECT, and must be exactly one of
                FORMULATION, STRATEGY, DISCRETIZATION, CODE, TEST_PARAMETERS, TEST_STRATEGY,
                TEST_CODE when INCORRECT.)""",
        }
    )

    response = call_claude(state, "verify_results_node", stream=True,
        model="claude-opus-5",
        max_tokens=64000,
        messages=[{"role": "user", "content": content}],
    )

    text = extract_text(response)
    is_correct = bool(re.search(r"VERDICT\s*=\s*CORRECT\b", text))

    revisit_match = re.search(
        r"REVISIT\s*=\s*(FORMULATION|STRATEGY|DISCRETIZATION|CODE|TEST_PARAMETERS|"
        r"TEST_STRATEGY|TEST_CODE|NONE)",
        text,
    )
    # Defensive fallback if the model doesn't follow the exact REVISIT= format above:
    # default to blaming CODE (the most common real root cause) rather than crashing on
    # a KeyError or silently doing nothing.
    revisit_key = revisit_match.group(1) if revisit_match else ("NONE" if is_correct else "CODE")
    revisit_node = "" if is_correct else REVISIT_TARGETS.get(revisit_key, "generate_code_node")

    new_retry_count = state.get("retry_count", 0) + (0 if is_correct else 1)

    print(
        f"--- verify_results_node verdict: is_correct={is_correct}, "
        f"revisit_node={revisit_node!r}, retry_count={new_retry_count} ---",
        flush=True,
    )

    return {
        "is_correct": is_correct,
        "feedback": text,
        "feedback_history": [
            {"retry_count": new_retry_count, "revisit_node": revisit_node, "feedback": text}
        ],
        "revisit_node": revisit_node,
        "messages": [text],
        "retry_count": new_retry_count,
    }


# In[ ]:


def generate_plot_code_node(state: SimulationState) -> dict:
    """Agent 10: create scientist-style diagnostic plots for the verified solution"""

    print("\n=== ENTER: generate_plot_code_node ===", flush=True)

    response = call_claude(state, "generate_plot_code_node", stream=True,
        model="claude-sonnet-5",
        max_tokens=64000,
        messages=[
            {
                "role": "user",
                "content": f"""The numerical solver below has been verified as correct. Write
                Python code (using matplotlib, numpy, and pandas only) that produces a small
                set of diagnostic plots the way a scientist would when first presenting a
                verified numerical solution.

                Formulation: {state["formulation"]}

                Prior knowledge about this problem (may identify a known analytical or
                limiting-case solution worth comparing against): {state["prior_knowledge"]}

                Strategy / time-scale analysis (use this to pick a physically sensible final
                simulation time, and -- only if the solver supports it -- a domain length):
                {state["strategy"]}

                Solver code:
                {state["code"]}

                Baseline test parameters used for verification: {state["test_parameters"]}

                Parameter reasoning (includes the physically reasonable range for each free
                parameter): {state["parameter_reasoning"]}

                Verification strategies that were used to check this solver (may already
                identify meaningful snapshot times, parameter values, or analytical
                comparisons worth reusing here for consistency): {state["test_strategy"]}

                Senior researcher's final verification verdict (the most digested summary of
                how this solution actually behaves -- use it to inform which qualitative
                features are worth highlighting): {state["feedback"]}

                IMPORTANT -- discover names, don't hardcode:
                - Inspect the solver code above to determine the exact keyword argument
                  name(s) it uses for the free parameter (likely "lambda" or "lam"), for any
                  grid/time-resolution kwargs, and for the final-time kwarg. Also determine
                  the exact DataFrame column names for the independent variables (space,
                  time) and dependent variables (temperature, phase fraction) -- do not
                  assume "x","t","T","phi" if the code uses different names.

                Choosing the final simulation time (and, only if supported, domain length) --
                this MUST be done adaptively by actually calling solve(), not guessed once:
                - Do NOT use any time-related key (e.g. "t_max") that might happen to already
                  be present in the baseline `params` dict as your starting point -- `params`
                  only contains the free parameter value(s) (e.g. lambda), not grid/time
                  settings, so any such key found there is coincidental and not meaningful.
                - Instead derive a STARTING candidate t_final from the strategy/time-scale
                  analysis above (or, if that gives no usable number, the solver's own default
                  final-time kwarg value).
                - Then refine it with this bounded, two-directional search (at most ~8
                  iterations) for the BASELINE lambda:
                  1. Call solve() at the candidate t_final.
                  2. Look at phi at x=0 (left-most grid point) at the LAST available
                     snapshot:
                     - If phi[x=0] < 0.99, the front has not matured yet -- the run was too
                       SHORT: increase t_final (e.g. double it) and re-solve.
                     - Else, look at phi at the right-most grid point at the last snapshot:
                       - If phi[x=L] >= 0.5, the whole domain has effectively solidified --
                         the run was too LONG: decrease t_final (e.g. halve it) and re-solve.
                       - Otherwise (phi[x=0] >= 0.99 AND phi[x=L] < 0.5): a good t_final has
                         been found -- stop.
                  3. If the iteration budget is exhausted without satisfying both conditions,
                     use the best candidate found (closest to satisfying phi[x=0]>=0.99, with
                     some liquid remaining if at all possible) and proceed -- do not raise an
                     exception; a difficult parameter regime is better handled with the best
                     available run than by crashing.
                - The domain is physically fixed to x in [0, 1] by the boundary conditions
                  (T(0,t)=-1, insulated at x=1); t_final is your primary lever. Only if the
                  solver exposes an explicit domain-length/x-max kwarg (check its signature)
                  may you optionally extend it past 1 as a secondary lever.
                - Use this SAME baseline-lambda t_final consistently for the profile plots,
                  interface-vs-time plot, and the lambda sweep. For the lambda=10
                  Stefan-scaling plot specifically, REPEAT this exact same two-directional
                  search independently for lambda=10 (its natural timescale may differ
                  substantially from the baseline lambda), since that plot needs enough valid
                  (phi[x=0]>=0.99) snapshots spanning a wide enough time range for a
                  reliable log-log fit.
                - IMPORTANT: stopping the search the moment phi[x=0] first reaches 0.99 tends
                  to leave only a narrow, late-time sliver of valid (phi[x=0]>=0.99)
                  snapshots, which is not enough dynamic range for a trustworthy
                  interface-vs-time plot or log-log power-law fit. Once you find a t_final
                  where phi[x=0]>=0.99 and phi[x=L]<0.5, do NOT stop immediately -- continue
                  extending t_final further (still checking phi[x=L]<0.5 each time) so that
                  the valid-snapshot window spans a substantially wider range of t (not just
                  the few snapshots right at the edge of validity), giving both the
                  interface-vs-time plot and the lambda=10 fit a real trajectory to show
                  rather than a narrow cluster of points near t_final.

                Locating the solid-liquid interface (use this EXACT algorithm, for any single
                time snapshot's phi(x) profile, with x sorted ascending):
                1. Check the left-most grid point (x = 0). If phi there is < 0.99, the domain
                   is not yet essentially fully solid at x=0 for this snapshot -- skip/omit
                   this snapshot from interface tracking entirely (record NaN or drop it; do
                   not report a misleading interface position for it).
                2. Otherwise, scan grid points from left (x=0) to right in order and return
                   the x-coordinate of the FIRST grid point where phi <= 0.5. That is the
                   interface position for this snapshot.
                Use this exact algorithm everywhere an interface position is needed below.

                Requirements:
                1. Define a function `make_plots(solve, params, output_dir="plots")` where
                   `solve` is the solver function (already defined, do not redefine it) and
                   `params` is the baseline parameter dict.
                2. Produce the following plots. IMPORTANT: implement EACH of (a) through (e)
                   below as an independent block, wrapped in its OWN try/except inside
                   make_plots. If one plot's block raises an exception, catch it, print a
                   short message, and continue on to the next plot -- do NOT let an exception
                   in one plot prevent the others (already produced or still to come) from
                   being generated and saved. The function's returned list must contain
                   exactly the files that were actually successfully saved, whatever subset
                   that turns out to be.
                   a. Profile plots of each dependent/state variable versus the independent
                      spatial variable. Choose snapshot times deliberately, spanning the
                      qualitatively distinct regimes of the evolution (an early transient
                      near t=0, one or two intermediate times showing steady front advance,
                      and a time near your chosen t_final) rather than mechanically even
                      spacing, so the plots tell a clear physical story.
                   b. A comparison plot showing how the solution changes across a sweep of
                      the free parameter: if the free parameter is literally lambda (as it is
                      for this problem's formulation -- the coefficient of d(phi)/dt in the T
                      equation), use EXACTLY these five values: [0, 5, 10, 15, 20] (this
                      spans the full range the original problem asks to explore), holding
                      all other parameters at baseline. If, unexpectedly, the free parameter
                      is NOT lambda, instead fall back to a sweep of 3-5 values spanning the
                      physically reasonable range described in the parameter reasoning
                      above.
                   c. An interface-position-vs-time plot for the baseline parameters: using
                      the interface-locating algorithm above, compute the interface position
                      at each available time snapshot from t=0 to t_final and plot position
                      (y) vs time (x). Omit/skip snapshots per the algorithm's step 1 rule
                      rather than plotting a misleading value. ALSO write a short (2-4
                      sentence) companion .txt file (same basename as the PNG, e.g.
                      "{{output_dir}}/interface_position_vs_time.png" and
                      "{{output_dir}}/interface_position_vs_time_notes.txt") stating, from
                      the actual computed data: how many valid (non-skipped) snapshots were
                      found, the time range they span, and the qualitative behavior observed
                      (e.g. monotonic advance, apparent slowdown) -- or, if zero/very few
                      valid snapshots were found even after the t_final search above, say so
                      explicitly and state what phi[x=0] actually reached. Include this .txt
                      path in the list this function returns.
                   d. A Stefan-problem t^(1/2) scaling verification plot, specifically for
                      lambda = 10 (this fixed value, regardless of the baseline/test
                      parameters passed into make_plots -- using the lambda=10-specific
                      t_final search described above; if that search's resulting t_final
                      happens to coincide with the sweep's lambda=10 run, reuse that result
                      instead of calling solve() again):
                      - Using the interface-locating algorithm above, compute the interface
                        position at each available time snapshot for lambda=10.
                      - Filter out snapshots that are invalid for a log-log fit: drop any
                        snapshot with t <= 0, any snapshot with a NaN/omitted interface
                        position (from algorithm step 1), and any snapshot with interface
                        position <= 0 (interface has not yet moved away from x=0). Keep only
                        the remaining snapshots.
                      - If fewer than 2 valid snapshots remain after filtering, DO NOT call
                        np.polyfit -- instead plot just the raw available points with a text
                        note on the figure that insufficient data was available for a
                        reliable power-law fit, and skip the annotation step below.
                      - Otherwise fit a power law interface_position = a * t^b by linear
                        regression in log-log space:
                            log_t = np.log(t_filtered)
                            log_pos = np.log(interface_position_filtered)
                            b, log_a = np.polyfit(log_t, log_pos, 1)
                            a = np.exp(log_a)
                        (np.polyfit(x, y, 1) returns [slope, intercept]; slope is b, and
                        a = exp(intercept) since log(pos) = b*log(t) + log(a).)
                      - Plot the raw numerical interface_position vs t (e.g. as points or a
                        line) for lambda=10, AND overlay the fitted curve a * t_filtered**b
                        over the same t range.
                      - Annotate the plot with the fitted exponent b and coefficient a (e.g.
                        via a legend label like
                        f"fit: a*t^b, a={{a:.3f}}, b={{b:.3f}}", or via plt.text/
                        plt.annotate). b should come out near 0.5 if the solver behaves like
                        the classical Stefan problem; this plot is a sanity/interest check,
                        not a pass/fail test -- do not raise an error if b is far from 0.5,
                        just plot and annotate what you compute. ALSO write a short (2-4
                        sentence) companion .txt file (same basename as the PNG) stating,
                        from the actual computed data: whether a fit was performed, and if so
                        the fitted a and b values and how many points were used; if not
                        (fewer than 2 valid points), state that explicitly and explain why
                        (e.g. "only N valid snapshots found because phi[x=0] did not reach
                        0.99 until t=X even after the adaptive t_final search"). Include this
                        .txt path in the list this function returns.
                   e. OPTIONAL: after reviewing all the context above (formulation, prior
                      knowledge, strategy, verification strategy, and the final verdict), if
                      you identify ONE additional scientifically meaningful plot beyond (a)-(d)
                      that would reveal something genuinely interesting about this solution
                      (e.g. a conserved/balance quantity's behavior over time, a different
                      emergent scaling relationship, a comparison to another special/limiting
                      case, a sensitivity trend) -- produce it. This is optional: only include
                      it if you genuinely have something substantive to show; do not force a
                      contrived plot just to include one. If you DO produce this extra plot,
                      you must ALSO write a short (2-4 sentence) plain-text interpretation of
                      what the actual computed/observed numbers show, grounded in the real
                      values computed at runtime inside this function (not speculation), and
                      save that interpretation as a companion .txt file with the SAME basename
                      as the PNG (e.g. if the plot is saved as
                      "{{output_dir}}/some_plot.png", save the note as
                      "{{output_dir}}/some_plot_notes.txt"). Include BOTH the .png and the
                      .txt paths in the list this function returns.
                3. Use clear axis labels, titles, and legends with the variable/parameter
                   names taken from the formulation. Use plain Unicode characters directly in
                   ALL matplotlib text (titles, axis labels, legend entries, annotations) for
                   mathematical symbols -- e.g. write "phi" or the actual Unicode glyph, and
                   "<=" or "≤", NOT LaTeX math markup. Do NOT wrap any text in "$...$" and
                   do NOT use raw LaTeX macros such as \\phi, \\lambda, \\le, \\leq, \\Delta,
                   etc. anywhere. matplotlib's default mathtext renderer only supports a
                   limited LaTeX subset and can raise a parsing exception (e.g. "Unknown
                   symbol: \\le") even for ordinary-looking LaTeX syntax, so avoid mathtext
                   entirely and stick to plain text/Unicode.
                4. Create `output_dir` if it does not exist, and save each figure as a PNG
                   file inside it with a descriptive filename (including the
                   interface-vs-time plot and the lambda=10 scaling-verification plot).
                   Close each figure after saving.
                5. The function must return a list of the file paths it actually saved: the
                   PNGs among (a)-(e) that succeeded, plus the companion .txt notes for 2c,
                   2d, and (if produced and successful) 2e.
                6. Use only numpy, pandas, and matplotlib (matplotlib.pyplot with the "Agg"
                   backend so it works without a display, and NO scipy -- the power-law fit
                   must be done with np.polyfit as shown above, not scipy.optimize.curve_fit).
                   No interactive plt.show() calls.
                7. Avoid redundant solve() calls where convenient (e.g. reuse a t_final search
                   result across plots when the same lambda/t_final combination is needed
                   more than once), but correctness matters more than avoiding one extra
                   solve() call -- if in doubt, call solve() again.
                {plot_feedback_block(state)}
                Respond with ONLY a single fenced Python code block (```python ... ```)
                containing the complete code. Do not include any explanation before or
                after the code block."""
            }
        ]
    )

    text = extract_text(response)
    match = re.search(r"```python\s*\n(.*?)```", text, re.DOTALL)
    plot_code = match.group(1).strip() if match else text.strip()

    return {
        "plot_code": plot_code,
        "messages": [plot_code],
    }


# In[ ]:


def execute_plot_code_node(state: SimulationState) -> dict:
    """Run the generated plotting code for the verified solution.

    Not an LLM agent -- executes the solver code together with the generated plotting
    code and saves the resulting figures to disk."""

    print("\n=== ENTER: execute_plot_code_node ===", flush=True)

    namespace = {"np": np, "pd": pd}

    try:
        exec(state["code"], namespace)
        exec(state["plot_code"], namespace)
        make_plots = namespace["make_plots"]
        solve = namespace["solve"]

        plot_paths = make_plots(solve, state["test_parameters"])
        note = f"Saved plots: {plot_paths}"

    except Exception:
        plot_paths = []
        note = "Plot generation failed:\n" + traceback.format_exc()

    print(f"--- execute_plot_code_node: {note} ---", flush=True)

    return {
        "plot_paths": plot_paths,
        "messages": [note],
    }


# In[ ]:


def human_plot_review_node(state: SimulationState) -> dict:
    """Human-in-the-loop gate: after execute_plot_code_node saves the diagnostic plots
    to disk, a person looks at the actual image files and approves or rejects them
    before report_writer_node spends a (vision + long-generation) API call on them.

    Reuses plot_feedback/plot_feedback_history -- the same channel
    generate_plot_code_node already reads via plot_feedback_block() -- so a human's
    rejection reaches the next replot attempt exactly like an AI-diagnosed one, with no
    new state field or prompt-plumbing needed. Deliberately does NOT touch
    plot_retry_count: that counter/cap belongs to report_writer_node's own automated
    plot review (PLOT_RETRY_CAP, defined just below) and stays unaffected by human
    intervention, the same reason human_review_node's rejections don't compete with
    verify_results_node's retry budget. Uses a plain blocking input() -- see
    human_review_node's docstring for why, and the same interactive-terminal
    requirement applies here."""

    print("\n=== ENTER: human_plot_review_node ===", flush=True)
    print("\nPlots saved for review:")
    for path in state["plot_paths"]:
        print(f"  {path}")
    print("\nOpen these files and review them before deciding.")

    approved = input(
        "\nApprove these plots and continue to the report? [y/N]: "
    ).strip().lower() in ("y", "yes")

    if approved:
        print("--- human_plot_review_node: approved ---", flush=True)
        # Explicitly clear plot_feedback (rather than leaving it untouched) so a stale
        # rejection comment from an earlier round of this same loop can't be mistaken,
        # by route_after_human_plot_review below, for a rejection that just happened.
        return {"plot_feedback": "", "messages": ["Human reviewer approved the plots."]}

    comment = input("Feedback for the replot (why, what to fix): ").strip()
    human_feedback = (
        f"Human reviewer rejected these plots: {comment}"
        if comment
        else "Human reviewer rejected these plots but did not provide written feedback."
    )

    print("--- human_plot_review_node: rejected, requesting a replot ---", flush=True)

    return {
        "plot_feedback": human_feedback,
        "plot_feedback_history": [
            {"retry_count": state.get("plot_retry_count", 0), "feedback": human_feedback}
        ],
        "messages": [human_feedback],
    }


def route_after_human_plot_review(state: SimulationState) -> str:
    """Decide where to go after human_plot_review_node: a rejection (plot_feedback
    non-empty -- the node clears it to "" on approval, so a non-empty value here can
    only mean THIS round's rejection) loops back to generate_plot_code_node for a
    replot; an approval continues to report_writer_node. No retry cap here either, for
    the same reason route_after_human_review has none."""

    if state["plot_feedback"]:
        return "generate_plot_code_node"
    return "report_writer_node"


# In[ ]:


PLOT_RETRY_CAP = 1

def report_writer_node(state: SimulationState) -> dict:
    """Agent 11: review the actual plot images for scientific adequacy (vision) and either
    request a replot with a specific critique, or write the Markdown technical report.

    Emits a verdict FIRST (PLOTS_VERDICT = OK or REPLOT). If REPLOT, it stops immediately
    without writing a report -- no point spending tokens on a report we're about to discard.
    If OK, it continues with the full report, grounded in the real images/companion notes it
    just reviewed (never guessed)."""

    print("\n=== ENTER: report_writer_node ===", flush=True)

    # plot_paths is a mixed list: generate_plot_code_node's PNGs plus, for any plot with
    # a specific numeric claim attached (a fitted exponent, a point count), a companion
    # .txt file with the real runtime-computed numbers, paired to its plot by matching
    # basename. Split them apart here: images get attached below for the model to
    # actually see; notes get read and inlined as grounding text next to their image.
    image_paths = [p for p in state["plot_paths"] if p.lower().endswith(".png")]
    note_paths = [p for p in state["plot_paths"] if p.lower().endswith(".txt")]

    def _basename_no_ext(path):
        return os.path.splitext(os.path.basename(path))[0]

    notes_by_stem = {}
    for note_path in note_paths:
        try:
            with open(note_path, "r") as f:
                notes_by_stem[_basename_no_ext(note_path)] = f.read()
        except OSError:
            pass

    test_plot_sample = state.get("test_plot_paths", [])[:2]

    is_final_attempt = state.get("plot_retry_count", 0) >= PLOT_RETRY_CAP
    plot_history = state.get("plot_feedback_history", [])

    content = []

    if plot_history:
        entries = "\n\n".join(
            f"--- Plot-review attempt {entry['retry_count']} ---\n{entry['feedback']}"
            for entry in plot_history
        )
        content.append(
            {
                "type": "text",
                "text": f"""A previous plot-review attempt on this same run already asked for
                a replot, with this critique (check below whether the current plots actually
                address it):
                {entries}""",
            }
        )

    content.append(
        {
            "type": "text",
            "text": f"""You are reviewing a set of diagnostic plots from a verified numerical
                PDE solver, and then -- if they are scientifically adequate -- writing a
                technical report about the results. Write it the way a postdoctoral
                researcher would write up these results for their research group or as a
                manuscript draft: precise, quantitative, connecting findings to established
                theory, and critically assessing where the numerics deviate from idealized
                theory and why (finite domain, finite time, discretization error) rather than
                glossing over it. Justify methodological choices, don't just describe them.
                Avoid vague or hand-wavy language.

                Problem statement (as originally posed): {state["problem"]}

                Formulation (equations, boundary/initial conditions, free parameters):
                {state["formulation"]}

                Prior knowledge about this problem (known analytical/limiting-case results):
                {state["prior_knowledge"]}

                Strategy (time-scale analysis and overall numerical approach chosen):
                {state["strategy"]}

                Discretization scheme: {state["discritized"]}

                Solver implementation, for reference only -- describe and justify it in
                prose, do NOT reproduce it verbatim or as a code block:
                {state["code"]}

                Baseline/test parameters used for verification: {state["test_parameters"]}

                Parameter reasoning (physically reasonable ranges): {state["parameter_reasoning"]}

                Test strategy used to verify the solver: {state["test_strategy"]}

                Final verification verdict/feedback: {state["feedback"]}

                Below, each diagnostic plot is attached as an actual image, immediately
                preceded by a text label giving the EXACT file path to use for that image's
                Markdown embed syntax, and -- where available -- a companion note containing
                the real numbers computed at runtime for that plot. You MUST actually look at
                each attached image: judge whether it is scientifically adequate (has enough
                data points to show a real trend, a fit that could plausibly be trusted or is
                honestly reported as inconclusive with a stated reason, no empty/near-empty
                panels) -- not merely "did it render".""",
        }
    )

    for path in image_paths:
        stem = _basename_no_ext(path)
        label = f"Diagnostic plot. Exact path for Markdown embedding: {path}"
        note = notes_by_stem.get(stem)
        if note:
            label += (
                "\nRuntime-computed note for this plot (ground your discussion in these "
                f"exact numbers):\n{note}"
            )
        content.append({"type": "text", "text": label})
        try:
            with open(path, "rb") as f:
                image_data = base64.standard_b64encode(f.read()).decode("utf-8")
        except OSError as exc:
            content.append({"type": "text", "text": f"(could not read image {path}: {exc})"})
            continue
        content.append(
            {
                "type": "image",
                "source": {"type": "base64", "media_type": "image/png", "data": image_data},
            }
        )

    for path in test_plot_sample:
        content.append(
            {
                "type": "text",
                "text": (
                    "Verification/test plot (optional, cite at most 1-2 of these in the "
                    f"Verification Summary section only, IF you proceed to write the "
                    f"report). Exact path for Markdown embedding: {path}"
                ),
            }
        )
        try:
            with open(path, "rb") as f:
                image_data = base64.standard_b64encode(f.read()).decode("utf-8")
        except OSError as exc:
            content.append({"type": "text", "text": f"(could not read image {path}: {exc})"})
            continue
        content.append(
            {
                "type": "image",
                "source": {"type": "base64", "media_type": "image/png", "data": image_data},
            }
        )

    final_attempt_note = (
        """This is the FINAL allowed review -- no further replotting will happen no matter
                what you decide. So: you MUST set PLOTS_VERDICT = OK and write the full
                report regardless of plot quality. If any plot is still inadequate, say so
                honestly within the Results section (per requirement 8 below) rather than
                requesting a replot that will not happen."""
        if is_final_attempt
        else """If one or more plots are genuinely inadequate (not just imperfect -- e.g.
                empty, near-empty, or too narrow a range to show a real trend/trustworthy
                fit), you may request a replot instead of writing the report this round."""
    )

    content.append(
        {
            "type": "text",
            "text": f"""First, decide on the plots. Respond in EXACTLY this structure:

                Line 1: PLOTS_VERDICT = OK or REPLOT
                Line 2 (ONLY if REPLOT; omit entirely if OK): PLOTS_CRITIQUE = <a concise,
                specific critique naming which plot file(s) (by their exact path) are
                inadequate and exactly what is needed to fix them -- e.g. "a wider time range
                with more valid interface snapshots, not just a narrow window near t_final",
                or "a larger domain so the sweep doesn't fully solidify". Be specific enough
                that another engineer could act on it without seeing the images themselves.>

                {final_attempt_note}

                If PLOTS_VERDICT = REPLOT: STOP immediately after those line(s) -- do not
                write anything else, no report.

                If PLOTS_VERDICT = OK: after line 1, write the separator line on its own line:
                ===REPORT BELOW===
                and then immediately continue with the complete Markdown report, following
                ALL of these requirements:
                1. Output Markdown with these top-level sections, in this exact order:
                   - A single H1 title
                   - ## Problem Description
                   - ## Numerical Method
                   - ## Verification Summary
                   - ## Results
                2. Target length: roughly 1500-2500 words of prose (excluding image markup
                   and captions) -- i.e. a report of up to about 5 pages. Do not pad
                   artificially, but be thorough.
                3. Problem Description: go beyond restating the equations -- explain the
                   physical motivation, what the free parameter(s) represent physically, and
                   any relevant limiting regimes (e.g. what happens as the parameter goes to
                   zero or grows large), and note any modeling assumptions/idealizations.
                4. Numerical Method: describe AND justify the discretization and solution
                   strategy in prose (do not reproduce source code) -- explain why this
                   scheme and these resolution/stability choices were appropriate, not just
                   what they are.
                5. Verification Summary: summarize how correctness was established (test
                   strategy and outcome/feedback), optionally illustrated with at most 1-2 of
                   the verification plot images above.
                6. Results: embed and discuss EVERY diagnostic plot image listed above, each
                   with a short caption, using Markdown image syntax with the EXACT given
                   paths, e.g. `![caption](exact/path/from/list.png)`. Do not merely describe
                   each figure in isolation -- synthesize across figures into a coherent
                   scientific narrative about how the free parameter controls the dynamics,
                   and explicitly connect the lambda=10 scaling plot's outcome (state the
                   fitted exponent if one was found, or explain plainly if the fit failed) to
                   the classical Stefan problem's sqrt(t) front-propagation result, discussing
                   how closely (or not) the numerics match that idealized theory and why.
                7. Do NOT refer to any plot as a "note", "bonus", "extra", or "interesting"
                   plot anywhere in the report -- discuss every plot as a normal, integrated
                   part of the Results section.
                8. If any plot is still imperfect (e.g. a fit that isn't as clean as ideal),
                   report that honestly in the Results section as a genuine scientific
                   observation/limitation rather than describing a result that isn't
                   actually there.
                9. Write ONLY the Markdown report after the separator -- no preamble, no
                   explanation, and no fenced code block wrapper around the report.""",
        }
    )

    response = call_claude(state, "report_writer_node", stream=True,
        model="claude-sonnet-5",
        max_tokens=64000,
        messages=[{"role": "user", "content": content}],
    )

    text = extract_text(response)
    verdict_match = re.search(r"PLOTS_VERDICT\s*=\s*(OK|REPLOT)", text)
    plots_ok = bool(verdict_match and verdict_match.group(1) == "OK")

    new_plot_retry_count = state.get("plot_retry_count", 0) + (0 if plots_ok else 1)

    if plots_ok:
        # The prompt instructs the model to emit this literal marker right before the
        # report body when (and only when) PLOTS_VERDICT=OK, so the verdict lines
        # themselves never leak into report.md -- falls back to the whole response if
        # the model omits the marker, rather than losing the report entirely.
        sep_idx = text.find("===REPORT BELOW===")
        report_text = (
            text[sep_idx + len("===REPORT BELOW===") :].strip() if sep_idx != -1 else text.strip()
        )

        with open("report.md", "w") as f:
            f.write(report_text)

        print("--- report_writer_node: plots OK, wrote report.md ---", flush=True)

        return {
            "report": report_text,
            "report_path": "report.md",
            "plot_retry_count": new_plot_retry_count,
            "messages": [text],
        }

    critique_match = re.search(r"PLOTS_CRITIQUE\s*=\s*(.*)", text, re.DOTALL)
    plot_critique = critique_match.group(1).strip() if critique_match else text.strip()

    print(f"--- report_writer_node: REPLOT requested -- {plot_critique[:200]} ---", flush=True)

    return {
        "report": "",
        "report_path": "",
        "plot_feedback": plot_critique,
        "plot_feedback_history": [
            {"retry_count": new_plot_retry_count, "feedback": plot_critique}
        ],
        "plot_retry_count": new_plot_retry_count,
        "messages": [text],
    }


# In[ ]:


def human_review_node(state: SimulationState) -> dict:
    """Human-in-the-loop gate: after verify_results_node judges the solver CORRECT, a
    person reads the verdict and the solver code and gives the final pass/fail before
    the pipeline spends any more time (plotting, the report) on it.

    Deliberately reuses the exact state shape verify_results_node itself produces
    (is_correct/feedback/feedback_history/revisit_node/retry_count) instead of a new
    "approved" field -- so on rejection, feedback_block() and every existing retry
    prompt pick up the human's critique exactly as they would an AI reviewer's, with no
    new plumbing. Uses a plain blocking input() (not LangGraph's interrupt()/
    Command(resume=...)) since this pipeline runs as one script in one process, not a
    server resumed by a separate later request -- requires an interactive terminal;
    running this via a backgrounded/piped command (stdin redirected from /dev/null,
    e.g. `python -u solver.py > log.txt 2>&1 &`) will raise EOFError here instead of
    pausing."""

    print("\n=== ENTER: human_review_node ===", flush=True)
    print("\nverify_results_node judged this solver CORRECT. Senior researcher's feedback:\n")
    print(state["feedback"])
    print("\n--- solver code ---\n")
    print(state["code"])

    approved = input(
        "\nApprove this solver and continue to plotting/report? [y/N]: "
    ).strip().lower() in ("y", "yes")

    if approved:
        print("--- human_review_node: approved ---", flush=True)
        return {"messages": ["Human reviewer approved the solver."]}

    print("\nStages available to revisit:", ", ".join(REVISIT_TARGETS.keys()))
    stage = input("Which stage should be revisited? (blank = CODE): ").strip().upper() or "CODE"
    revisit_node = REVISIT_TARGETS.get(stage, "generate_code_node")

    comment = input("Feedback for the next attempt (why, what to fix): ").strip()
    human_feedback = (
        f"Human reviewer rejected this solver: {comment}"
        if comment
        else "Human reviewer rejected this solver but did not provide written feedback."
    )

    new_retry_count = state.get("retry_count", 0) + 1
    print(f"--- human_review_node: rejected, revisiting {revisit_node} ---", flush=True)

    return {
        "is_correct": False,
        "feedback": human_feedback,
        "feedback_history": [
            {"retry_count": new_retry_count, "revisit_node": revisit_node, "feedback": human_feedback}
        ],
        "revisit_node": revisit_node,
        "retry_count": new_retry_count,
        "messages": [human_feedback],
    }


# In[ ]:


# 3. Routing after verification

def route_after_verification(state: SimulationState) -> str:
    """Decide where to go after verify_results_node: produce diagnostic plots on success,
    stop after exhausting retries, otherwise loop back to whichever stage the senior
    researcher diagnosed as the likely root cause."""

    if state["is_correct"]:
        return "PLOT"
    if state["retry_count"] >= 3:
        return "END"
    return state["revisit_node"]


def route_after_human_review(state: SimulationState) -> str:
    """Decide where to go after human_review_node: produce diagnostic plots if approved,
    otherwise loop back to whichever stage the human chose to revisit.

    Deliberately does NOT check the retry_count cap the way route_after_verification
    does: that cap exists to bound an unattended AI loop's runaway cost. A human
    rejection is a rare, deliberate decision about where to send a fix -- it should
    always be honored, not silently discarded because an earlier, unrelated AI retry
    budget happened to already be exhausted. retry_count is still incremented by
    human_review_node for an accurate log, it just isn't used to cap this path."""

    if state["is_correct"]:
        return "PLOT"
    return state["revisit_node"]


def route_after_report_review(state: SimulationState) -> str:
    """Decide where to go after report_writer_node: if it wrote a report, we're done;
    otherwise (it requested a replot) loop back to generate_plot_code_node, unless the
    replot budget is already used up.

    NOTE: plot_retry_count has already been incremented (by report_writer_node) to reflect
    THIS replot request by the time this function runs. So "we still have this retry to
    use" is plot_retry_count <= PLOT_RETRY_CAP, and only plot_retry_count > PLOT_RETRY_CAP
    means the budget is actually exhausted -- using >= here would consume the request
    without ever spending it (off-by-one: it would stop right when the cap is first
    reached, instead of after it's exceeded). The > branch below should be a defensive
    fallback only, since report_writer_node is told to always write a report on its own
    final allowed attempt."""

    if state["report"]:
        return "END"
    if state["plot_retry_count"] > PLOT_RETRY_CAP:
        return "END"
    return "generate_plot_code_node"


# In[ ]:


# 4. Build and compile the graph

CHECKPOINT_DB_PATH = "checkpoints.sqlite"
_checkpoint_conn = sqlite3.connect(CHECKPOINT_DB_PATH, check_same_thread=False)
checkpointer = SqliteSaver(_checkpoint_conn)
# LangGraph checkpoints the full state after every node completes (not just a few
# hand-picked "major steps" -- that's a superset of what was asked for, and cheaper to
# restart from since ANY completed node becomes a valid resume point, not just 3-4 of
# them). See the thread_id / resume logic in "5. Run it" below.

graph = StateGraph(SimulationState)

graph.add_node("formulate_problem_node", formulate_problem_node)
graph.add_node("explore_prior_knowledge", explore_prior_knowledge)
graph.add_node("devise_strategy_node", devise_strategy_node)
graph.add_node("discretize_node", discretize_node)
graph.add_node("generate_code_node", generate_code_node)
graph.add_node("choose_test_parameters_node", choose_test_parameters_node)
graph.add_node("devise_test_strategy_node", devise_test_strategy_node)
graph.add_node("generate_test_code_node", generate_test_code_node)
graph.add_node("execute_tests_node", execute_tests_node)
graph.add_node("verify_results_node", verify_results_node)
graph.add_node("human_review_node", human_review_node)
graph.add_node("generate_plot_code_node", generate_plot_code_node)
graph.add_node("execute_plot_code_node", execute_plot_code_node)
graph.add_node("human_plot_review_node", human_plot_review_node)
graph.add_node("report_writer_node", report_writer_node)

graph.set_entry_point("formulate_problem_node")

graph.add_edge("formulate_problem_node", "explore_prior_knowledge")
graph.add_edge("explore_prior_knowledge", "devise_strategy_node")
graph.add_edge("devise_strategy_node", "discretize_node")
graph.add_edge("discretize_node", "generate_code_node")
graph.add_edge("generate_code_node", "choose_test_parameters_node")
graph.add_edge("choose_test_parameters_node", "devise_test_strategy_node")
graph.add_edge("devise_test_strategy_node", "generate_test_code_node")
graph.add_edge("generate_test_code_node", "execute_tests_node")
graph.add_edge("execute_tests_node", "verify_results_node")
graph.add_edge("generate_plot_code_node", "execute_plot_code_node")
graph.add_edge("execute_plot_code_node", "human_plot_review_node")

graph.add_conditional_edges(
    "human_plot_review_node",
    route_after_human_plot_review,
    {
        "generate_plot_code_node": "generate_plot_code_node",
        "report_writer_node": "report_writer_node",
    },
)

graph.add_conditional_edges(
    "verify_results_node",
    route_after_verification,
    {
        "formulate_problem_node": "formulate_problem_node",
        "devise_strategy_node": "devise_strategy_node",
        "discretize_node": "discretize_node",
        "generate_code_node": "generate_code_node",
        "choose_test_parameters_node": "choose_test_parameters_node",
        "devise_test_strategy_node": "devise_test_strategy_node",
        "generate_test_code_node": "generate_test_code_node",
        "PLOT": "human_review_node",
        "END": END,
    },
)

graph.add_conditional_edges(
    "human_review_node",
    route_after_human_review,
    {
        "formulate_problem_node": "formulate_problem_node",
        "devise_strategy_node": "devise_strategy_node",
        "discretize_node": "discretize_node",
        "generate_code_node": "generate_code_node",
        "choose_test_parameters_node": "choose_test_parameters_node",
        "devise_test_strategy_node": "devise_test_strategy_node",
        "generate_test_code_node": "generate_test_code_node",
        "PLOT": "generate_plot_code_node",
    },
)

graph.add_conditional_edges(
    "report_writer_node",
    route_after_report_review,
    {
        "generate_plot_code_node": "generate_plot_code_node",
        "END": END,
    },
)

app = graph.compile(checkpointer=checkpointer)

# run route_after_node, and its output will tell what node to go -- see verify_results_node which does the decision


# In[ ]:


# 5. Run it

THREAD_ID = hashlib.sha256(problem_statement.encode("utf-8")).hexdigest()[:16]
config = {"configurable": {"thread_id": THREAD_ID}}
CALL_LOG_PATH = Path("runs") / THREAD_ID / "calls.jsonl"
print(f"Logging every Claude call to {CALL_LOG_PATH}")

existing = app.get_state(config)

# Three-way branch on the checkpoint for this thread_id (LangGraph checkpoints at node
# boundaries, not mid-node, so "resuming" always means "re-run the pending node's full
# body", never a partial retry within it):
#   existing.next non-empty   -> an earlier run got partway through and stopped (crash,
#                                 killed process, API outage) -- resume via invoke(None, ...)
#                                 and every already-completed node is skipped entirely.
#   existing.next empty but
#   existing.values present   -> this exact problem_statement already ran to completion --
#                                 reuse that result with zero new API calls.
#   neither                   -> genuinely new thread_id (new/changed problem_statement) --
#                                 start a fresh run from initial_state.
if existing.next:
    print(
        f"Resuming checkpointed run (thread {THREAD_ID}); "
        f"pending node(s): {existing.next} -- skipping already-completed nodes."
    )
    result = app.invoke(None, config=config)
elif existing.values:
    print(
        f"Found a COMPLETED checkpointed run for this exact problem text (thread "
        f"{THREAD_ID}); reusing it with zero new API calls. To force a fresh run, "
        f"either change problem_statement or delete {CHECKPOINT_DB_PATH}."
    )
    result = existing.values
else:
    print(f"No checkpoint found for this problem; starting a fresh run (thread {THREAD_ID}).")
    # Same problem text after deleting the checkpoint DB -> same THREAD_ID -> same call log.
    # Set the old log aside so the run summary below covers only this run's calls.
    if CALL_LOG_PATH.exists():
        stamp = datetime.now().strftime("%Y%m%d-%H%M%S")
        archived = CALL_LOG_PATH.with_name(f"calls.{stamp}.jsonl")
        CALL_LOG_PATH.rename(archived)
        print(f"Moved the previous run's call log to {archived}")
    result = app.invoke(initial_state, config=config)

_log_entries = []

def print_step(title, content):
    print("\n" + "=" * 70)
    print(title)
    print("=" * 70)
    print(content)
    _log_entries.append((title, content))

print_step("PROBLEM STATEMENT", result["problem"])
print_step("STEP 1 - FORMULATION", result["formulation"])
print_step("STEP 2 - PRIOR KNOWLEDGE", result["prior_knowledge"])
print_step("STEP 3 - STRATEGY", result["strategy"])
print_step("STEP 4 - DISCRETIZATION", result["discritized"])
print_step("STEP 5 - SOLVER CODE", result["code"])
print_step("STEP 6 - PARAMETER REASONING", result["parameter_reasoning"])
print_step("STEP 6b - TEST PARAMETERS (chosen)", result["test_parameters"])
print_step("STEP 6c - TEST PARAMETERS ERROR (if any)", result["test_parameters_error"] or "(none)")
print_step("STEP 7 - TEST STRATEGY", result["test_strategy"])
print_step("STEP 8 - TEST CODE", result["test_code"])
print_step("STEP 9 - TEST RESULTS", result["test_results"])
print_step("STEP 9a - SOLVER CODE EXECUTION ERROR (if any)", result["code_execution_error"] or "(none)")
print_step("STEP 9b - TEST EXECUTION ERROR (if any)", result["test_execution_error"] or "(none)")
print_step("STEP 9c - VERIFICATION PLOT PATHS", result["test_plot_paths"])
print_step("STEP 10 - VERIFICATION FEEDBACK (senior researcher)", result["feedback"])
print_step("RETRY COUNT", result["retry_count"])
print_step("IS CORRECT", result["is_correct"])

if result["is_correct"]:
    print_step("STEP 11 - PLOT CODE", result["plot_code"])
    print_step("STEP 12 - PLOTS SAVED", result["plot_paths"])
    print_step("STEP 12b - PLOT RETRY COUNT", result["plot_retry_count"])
    print_step("STEP 12c - PLOT FEEDBACK (if a replot was requested)", result["plot_feedback"] or "(none)")
    print_step("STEP 14 - REPORT", result["report"])
    print_step("STEP 15 - REPORT PATH", result["report_path"])

    with open("simulation_code.py", "w") as f:
        f.write(result["code"])
    with open("plot_code.py", "w") as f:
        f.write(result["plot_code"])
    print_step("STEP 13 - SAVED FILES", "Wrote simulation_code.py and plot_code.py")
else:
    print_step(
        "NOT VERIFIED",
        "Solver was not verified as correct within the retry budget. See feedback above.",
    )


def build_run_summary(call_log_path, feedback_history) -> str:
    """Markdown summary of this run: one row per node from the call log (in the order
    nodes first ran), a totals row, and the verifier's verdict for each round."""
    calls = []
    if Path(call_log_path).exists():
        with open(call_log_path) as f:
            calls = [json.loads(line) for line in f if line.strip()]

    lines = [f"Source: `{call_log_path}` ({len(calls)} Claude calls)", ""]
    if calls:
        rows = {}  # dicts keep insertion order -> nodes appear in the order they first ran
        for c in calls:
            r = rows.setdefault(c["node"], {"models": [], "calls": 0, "secs": 0.0, "in": 0,
                                            "out": 0, "peak": 0, "limit": 0, "hits": 0,
                                            "errors": 0})
            if c["model"] not in r["models"]:
                r["models"].append(c["model"])
            r["calls"] += 1
            r["secs"] += c["seconds"] or 0
            r["in"] += c["input_tokens"] or 0
            r["out"] += c["output_tokens"] or 0
            r["peak"] = max(r["peak"], c["output_tokens"] or 0)
            r["limit"] = max(r["limit"], c["max_tokens"] or 0)
            r["hits"] += c["stop_reason"] == "max_tokens"
            r["errors"] += c["error"] is not None

        lines += [
            "| Node | Model | Calls | Time (s) | Input tokens | Output tokens "
            "| Largest output / limit | Hit limit | Errors |",
            "|---|---|---:|---:|---:|---:|---:|---:|---:|",
        ]
        for node, r in rows.items():
            lines.append(
                f"| {node} | {', '.join(r['models'])} | {r['calls']} | {r['secs']:,.0f} "
                f"| {r['in']:,} | {r['out']:,} | {r['peak']:,} / {r['limit']:,} "
                f"| {r['hits']} | {r['errors']} |"
            )
        t = {k: sum(r[k] for r in rows.values()) for k in ("calls", "secs", "in", "out", "hits", "errors")}
        lines.append(
            f"| **Total** | | **{t['calls']}** | **{t['secs']:,.0f}** | **{t['in']:,}** "
            f"| **{t['out']:,}** | | **{t['hits']}** | **{t['errors']}** |"
        )
        lines += ["", "Time is time spent waiting on Claude, not including running "
                  "generated code or human review."]

    lines += ["", "**Verification rounds:**", ""]
    if feedback_history:
        for i, entry in enumerate(feedback_history, start=1):
            target = entry.get("revisit_node")
            # human_review_node writes into the same history as the verifier; tell them apart.
            who = (" (human reviewer)"
                   if str(entry.get("feedback", "")).startswith("Human reviewer") else "")
            lines.append(f"{i}. " + (f"INCORRECT{who}, sent back to `{target}`" if target else "CORRECT"))
    else:
        lines.append("(no verification rounds recorded)")
    return "\n".join(lines)


# Your decisions at the two review prompts. Read from `messages`, which accumulates across
# nodes: plot_feedback is cleared when plots are approved, and approvals are stored nowhere
# else, so the per-field steps above can't show the review history.
_human_reviews = [m for m in result.get("messages", []) if str(m).startswith("Human reviewer")]
print_step(
    "HUMAN REVIEWS",
    "\n".join(f"{i}. {m}" for i, m in enumerate(_human_reviews, start=1))
    or "(no human reviews recorded)",
)

print_step("RUN SUMMARY", build_run_summary(CALL_LOG_PATH, result.get("feedback_history", [])))

# Consolidated, human-readable record of every step's output -- written unconditionally
# (including when the run was never verified), so the full reasoning trail is available
# without having to re-run the pipeline just to see what happened.
with open("pipeline_log.md", "w") as f:
    f.write(f"# Pipeline run log\n\nThread ID: {THREAD_ID}\n\n")
    for title, content in _log_entries:
        f.write(f"## {title}\n\n{content}\n\n")
print("\nWrote pipeline_log.md (consolidated log of every step's output).")


# In[ ]:





# In[ ]:




