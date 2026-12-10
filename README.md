# research-and-development-agent

An agentic LangGraph pipeline that formulates, researches, discretizes, solves, verifies, plots and reports on a numerical PDE problem end to end. It has 15 nodes with 2 loops for iterative correction: 11 Claude agents, 2 nodes that run the generated code, and 2 human review steps where you approve or reject the work.

See `examples/` for a full finished run (solver code, plots and the generated report).

## Documentation

| File | Contents |
|---|---|
| [`RUNNING.md`](RUNNING.md) | How to run the pipeline, resume from a checkpoint, and answer the human review prompts |
| [`VERIFICATION.md`](VERIFICATION.md) | How the correctness of the generated solver and of the plots is checked |
| [`LESSONS.md`](LESSONS.md) | Design notes: what broke while building the pipeline, and why |
| [`REFLECTION.md`](REFLECTION.md) | A short account of where Sonnet and Opus did well, where they struggled, and how the issues were fixed |

## Requirements

- Python 3.11+
- An API key for NASA's AskSage proxy (`NASA_CHAT_API_KEY`). `solver.py` sends every agent's request through this proxy. To use Anthropic's API directly instead, see [Using Anthropic's API directly](#using-anthropics-api-directly).

## Installation

1. Clone the repo and `cd` into it:

   ```bash
   git clone <this-repo-url>
   cd research-and-development-agent
   ```

2. Create and activate a virtual environment:

   ```bash
   python3 -m venv .venv
   source .venv/bin/activate
   ```

3. Install the package and its dependencies into that environment:

   ```bash
   pip install -e .
   ```

4. Add your API key:

   ```bash
   cp .env.example .env
   # then edit .env and set NASA_CHAT_API_KEY=...
   ```

   `.env` can be in the repo root or in any folder above it.

## How to run it

From the repo root, with the virtual environment activated:

```bash
python -u -m research_and_development_agent.solver
```

Run it in an interactive terminal: the pipeline stops twice and waits for you to type an answer, once to approve the solver and once to approve the plots. A full run takes about an hour. [`RUNNING.md`](RUNNING.md) explains what to answer at each prompt and how to resume a run that stopped partway through.

The problem being solved is the `problem_statement` string near the top of `src/research_and_development_agent/solver.py`. Edit that string to point the pipeline at a different problem.

A run writes `simulation_code.py`, `plot_code.py`, `report.md`, `checkpoints.sqlite`, and the `plots/`, `test_plots/` and `runs/` folders into the current folder. `runs/<thread_id>/history.md` is the step-by-step log: every agent's output and every human review comment, written as each step finishes, ending with a summary table of time and tokens per agent. `runs/<thread_id>/calls.jsonl` records every Claude call (node, model, time taken, tokens, why it stopped). Progress is saved to `checkpoints.sqlite` after every step, so if a run is interrupted (crash, API outage, killed process), running the same command again resumes from the last completed step instead of starting over.

## Using Anthropic's API directly

The API client is set up near the top of `src/research_and_development_agent/solver.py`:

```python
NASA_CHAT_BASE_URL = "https://api.asksage.ai.nasa.gov/server/anthropic"
api_key = os.getenv("NASA_CHAT_API_KEY")
...
client = Anthropic(api_key=api_key, base_url=NASA_CHAT_BASE_URL)
```

To call Anthropic's API directly, read `ANTHROPIC_API_KEY` instead, create the client with `client = Anthropic()`, and set `ANTHROPIC_API_KEY=sk-ant-...` in `.env`.

`test_api_key.py` is a quick check that your NASA key works: it lists the models the proxy offers and sends two short prompts.
