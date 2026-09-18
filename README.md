# research-and-development-agent

An agentic LangGraph pipeline of ~13 Claude-agent nodes that formulates,
researches, discretizes, solves, verifies, and reports on a numerical PDE
problem end-to-end. See `LESSONS.md` for the design notes and `examples/`
for a full finished run (solver code, plots, and the generated report).

## Requirements

- Python 3.11+
- An [Anthropic API key](https://console.anthropic.com/settings/keys)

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

3. Install the package (and its dependencies) into that environment:

   ```bash
   pip install -e .
   ```

4. Add your API key:

   ```bash
   cp .env.example .env
   # then edit .env and set ANTHROPIC_API_KEY=sk-ant-...
   ```

## How to run it

With the virtual environment activated:

```bash
python -m research_and_development_agent.solver
```

This runs the full pipeline end-to-end against the PDE problem defined near
the top of `src/research_and_development_agent/solver.py`
(`problem_statement`) — edit that string to point the pipeline at a
different problem.

A run writes `simulation_code.py`, `plot_code.py`, `report.md`,
`pipeline_log.md`, `checkpoints.sqlite`, and the `plots/` / `test_plots/`
directories into your current working directory. Progress is checkpointed to
`checkpoints.sqlite` after every step, so if a run is interrupted (crash,
API outage, killed process), simply re-running the same command resumes from
the last completed step instead of starting over.
