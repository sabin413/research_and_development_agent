# Running the pipeline

This guide covers running the pipeline from your own terminal, resuming a run that stopped partway through, and answering the two human review prompts. For how the solver and plots are checked before they reach you, see [`VERIFICATION.md`](VERIFICATION.md).

## 1. One-time setup

From the repo root:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -e .
cp .env.example .env
```

Edit `.env` and set your key:

```
NASA_CHAT_API_KEY=your-key-here
```

`solver.py` currently sends every agent's request through NASA's AskSage proxy, so only `NASA_CHAT_API_KEY` is used. If you switch back to Anthropic's API directly, set `ANTHROPIC_API_KEY` instead.

The `.env` file can be in the repo root or in any folder above it: `load_dotenv()` searches upward from the code's location.

## 2. Running it

Open a normal terminal window (Terminal, iTerm, or a VS Code terminal) and run:

```bash
cd /path/to/research_and_development_agent
source .venv/bin/activate
caffeinate -i python -u -m research_and_development_agent.solver 2>&1 | tee run.log
```

Stay at that window: the run stops twice for you to type an answer (section 4).

To follow every step's full output live, open a second terminal window and run:

```bash
tail -f /path/to/research_and_development_agent/runs/<thread_id>/history.md
```

The run prints the exact path at startup (`Logging every step to runs/<thread_id>/history.md ...`).

What each part of the command does:

| Part | Purpose |
|---|---|
| `cd ...` | Run from the repo root. All outputs are written to the current folder, and `.gitignore` only covers them there |
| `source .venv/bin/activate` | Use the project's Python environment |
| `caffeinate -i` | Mac only. Stops the Mac from sleeping while the pipeline runs, then lets it sleep normally again. Leave it out on other systems |
| `python -u -m research_and_development_agent.solver` | The pipeline itself. `-u` prints output immediately instead of buffering it |
| `2>&1 \| tee run.log` | Shows the console output and also saves it to `run.log`. Every step is already saved in `history.md`, so this keeps only what appears on screen in addition, such as tracebacks and the `!!!` max_tokens warnings. **It overwrites `run.log`**: rename the old one first, or use another name, to keep it |

Things to know:

- **Use an interactive terminal.** The two review steps call `input()` and wait for you to type. Do not run it in the background (`&`, `nohup`), with input redirected from a file, or from a tool that cannot pass your typing to the program: the review step will stop with `EOFError`. Progress is saved, so running the same command again in a normal terminal resumes at that review.
- **A full run takes about an hour**, longer if the judge sends work back. To keep the run alive if you close the terminal window, run it inside `tmux` or `screen`.
- **To start over on the same problem, move `checkpoints.sqlite` aside first** (section 3). Otherwise the script finds the finished run and reuses it without making any API calls.
- **Models:** the Sonnet agents use `claude-sonnet-5-5-gov` and the two Opus agents (test strategy and verifier) use `claude-opus-5-5-gov` at high effort, through the AskSage proxy. Each call's model is recorded in `calls.jsonl`.

The problem being solved is the `problem_statement` string near the top of `src/research_and_development_agent/solver.py`.

### What a run produces

| Output | Contents |
|---|---|
| `report.md` | The final technical report |
| `plots/` | Diagnostic plots, with `*_notes.txt` files holding the numbers computed at run time |
| `test_plots/` | Plots made by the verification tests |
| `simulation_code.py`, `plot_code.py` | The generated solver and plotting code |
| `runs/<thread_id>/history.md` | **The step-by-step log.** Every node's output, written the moment it finishes: each agent's full reasoning, every version of the code, each verifier verdict, and your review decisions with your comments. Retries, crashes and resumes are all kept, in order. Ends with the **RUN SUMMARY** (see below) |
| `runs/<thread_id>/calls.jsonl` | One line per Claude call: node, model, time taken, tokens, why it stopped, and any error |
| `checkpoints.sqlite` | Saved progress, used for resuming |

### Step-by-step log

`runs/<thread_id>/history.md` is the full record of how a run went. Each node gets a heading with the time it finished, followed by everything it produced. Nothing is overwritten: if the judge sends work back, the rejected version and the judge's reasoning stay in the file above the new attempt. A run that stops (a crash, Ctrl+C, an API error) ends with a `Run stopped` line naming the error, and when you resume, a `Run resumed` heading marks where it picks up. Because each step is written as it finishes, you can follow a run live with `tail -f runs/<thread_id>/history.md`.

Your reviews appear in it like any other step: `human_review_node` and `human_plot_review_node` entries show `Human reviewer approved ...`, or your rejection with your full comment (and, for the solver, the stage you sent it back to).

### Run summary and call log

Every Claude call is recorded in `runs/<thread_id>/calls.jsonl`, one JSON record per line. The thread ID is printed at the start of the run (`Logging every step to ...`). Each record holds:

| Field | Meaning |
|---|---|
| `ts` | When the call finished (UTC) |
| `node`, `model` | Which agent made the call, and on which model |
| `retry_count`, `plot_retry_count` | Which solver and plot retry round it belonged to |
| `seconds` | How long the call took |
| `stop_reason` | Why the model stopped: `end_turn` is normal; `max_tokens` means it ran out of room and the output may be cut off |
| `input_tokens`, `output_tokens`, `cache_*_input_tokens` | Tokens used |
| `max_tokens` | The output limit set for that call |
| `request_id` | The API request ID, for reporting a problem. `null` if the proxy does not pass it through |
| `error` | The error message if the call failed, otherwise `null` |

If a call stops on `max_tokens`, the console also prints a line starting with `!!!` naming the node.

You rarely need to open the file yourself. At the end of each run, the **RUN SUMMARY**, printed to the console and added to the end of `history.md`, turns it into a table with one row per agent: calls, time spent waiting on Claude, input and output tokens, the largest output against its limit, limit hits and errors, plus a totals row. Below the table, it lists the judge's verdict for each verification round, for example:

```
1. INCORRECT, sent back to `generate_code_node`
2. CORRECT
```

If you rejected the solver at the review prompt, that round is marked `INCORRECT (human reviewer), sent back to ...`, so it is not mistaken for the judge's verdict.

To explore the raw log yourself, load it with pandas:

```python
import pandas as pd
df = pd.read_json("runs/<thread_id>/calls.jsonl", lines=True)
print(df.groupby("node")[["seconds", "input_tokens", "output_tokens"]].sum())
```

## 3. Restarting from a checkpoint

### How checkpoints work

After every node finishes, LangGraph saves the full state to `checkpoints.sqlite`. Each run is identified by a **thread ID**, which is a hash of `problem_statement`. When you start the script, it looks up that thread ID and does one of three things:

| What it finds | What it prints | What happens |
|---|---|---|
| A run that stopped partway through | `Resuming checkpointed run ... pending node(s): (...)` | Skips every finished node and continues from the one that was interrupted |
| A run that already finished | `Found a COMPLETED checkpointed run ...` | Reuses the saved result. No API calls are made |
| Nothing | `No checkpoint found ... starting a fresh run` | Starts from the beginning |

### If a run fails partway through

Run the same command again from the same folder:

```bash
python -u -m research_and_development_agent.solver
```

This covers API errors, network drops, crashes, a closed terminal or Ctrl+C. Two details:

- **The interrupted node runs again from its start.** Checkpoints are saved only between nodes, so any partial work inside that node is lost and its API call is repeated.
- **If you stopped at a review prompt, you will be asked again.** The review node is the pending node, so it runs again and shows you the same prompt.

The resumed run keeps adding to the same `history.md` and `calls.jsonl`, so both cover the whole run, including everything before the interruption.

Do not edit `problem_statement` before resuming. Any change, even a single space, produces a new thread ID, and the run starts over from the beginning.

### Starting fresh

Because a finished run is reused, running the script again after a completed run does nothing new. This also applies after you edit prompts or code in `solver.py`, since the thread ID depends only on `problem_statement`. To force a new run, move the checkpoint file aside:

```bash
mv checkpoints.sqlite checkpoints.sqlite.bak
```

Moving it rather than deleting it lets you go back to the old run if you need to. Changing `problem_statement` also starts a fresh run, under a new thread ID, without touching the old one.

A fresh run of the same `problem_statement` uses the same thread ID, and so the same `runs/<thread_id>/` folder. The script renames the previous logs to `history.<timestamp>.md` and `calls.<timestamp>.jsonl` before starting, so the new files cover only the new run and the old ones are kept.

Reusing a finished run makes no API calls and adds nothing to `history.md`; it only prints the summary again. A run that finished before the step log was added has no `history.md`.

### Limits of resuming

- **A run that hit the retry limit cannot be resumed.** If the judge rejects the solver 3 times, the run ends without a report, and that counts as finished. To try again, move `checkpoints.sqlite` aside and start fresh.
- **You cannot jump back to an earlier node from the command line.** Resuming always continues from where the run stopped. To redo an earlier stage, reject at a review prompt and choose that stage (section 4), or start fresh.

## 4. Human review

The pipeline stops for you at two points.

### Review 1: approving the solver

This happens only after the judge (Agent 9) has decided the solver is **correct**. The console shows the judge's full reasoning and the solver code, then asks:

```
Approve this solver and continue to plotting/report? [y/N]:
```

Before answering, open the plots in `test_plots/`. They are the images the judge based its decision on.

- **To approve**, type `y` and press Enter. The pipeline continues to plotting.
- **To reject**, type `n` or just press Enter (the default is No). You are then asked two more questions:

  ```
  Stages available to revisit: FORMULATION, STRATEGY, DISCRETIZATION, CODE, TEST_PARAMETERS, TEST_STRATEGY, TEST_CODE
  Which stage should be revisited? (blank = CODE):
  Feedback for the next attempt (why, what to fix):
  ```

**Yes, you choose where to go back to.** Type one of the stage names exactly as listed; upper or lower case both work. Pressing Enter without typing anything picks `CODE`. **A misspelled name also silently picks `CODE`**, so check the spelling.

The pipeline goes back to that stage and runs everything after it again: new code, new tests, a new verdict from the judge. If the judge decides the solver is correct again, you see this prompt again.

#### Which stage to choose

| What you noticed | Stage |
|---|---|
| The equations, boundary conditions or initial conditions are wrong | `FORMULATION` |
| The numerical method is unsuitable (unstable, wrong kind of scheme) | `STRATEGY` |
| The discretized equations are wrong (signs, coefficients, boundary rows) | `DISCRETIZATION` |
| The equations are right but the code has a bug (indexing, time stepping, a mishandled edge case) | `CODE` |
| The test parameter values are trivial, extreme or unrealistic | `TEST_PARAMETERS` |
| The tests would not catch a real bug, or a tolerance is unjustified | `TEST_STRATEGY` |
| The test plan is fine but the test code does not do what it says | `TEST_CODE` |

Pick the **earliest** stage that is actually wrong. Everything after it is regenerated anyway, so choosing too late leaves the real problem in place.

### Review 2: approving the plots

After the plots are made, the console lists the files and asks:

```
Approve these plots and continue to the report? [y/N]:
```

Open each PNG in `plots/` and read the `*_notes.txt` files next to them.

- **To approve**, type `y`. The report writer (Agent 11) then reviews the plots itself. It may ask for one more replot automatically before writing `report.md`.
- **To reject**, type `n`, then give feedback. There is **no stage to choose here**: the plotting code is always regenerated. The plotting agent sees its previous code and your feedback, and is told to change only what you flagged.

### Writing useful feedback

Your feedback goes straight into the next agent's prompt, so write it as instructions to an engineer who cannot see your screen:

- **Say what is wrong and how you know.** "φ at x=0 is 0.017 at t=2 for λ=20; the exact value is 1 − e⁻² = 0.865" works much better than "the λ=20 plot looks wrong".
- **Say what to do instead**, if you know. For example: "pass max_picard=50 to every solve() call".
- **Name the files or checks**, for example `plots/lambda_sweep_profiles.png` or check A4.
- **Keep it on one line.** `input()` reads a single line, and pressing Enter submits it. If you paste text containing line breaks, only the first line is used as feedback, and the remaining lines are fed into later prompts as answers.

If you give no feedback, the next attempt only knows the work was rejected, not why.

### If the problem is upstream of where you are

Plot review can only send work back to the plotting step. If the plots reveal a problem in the solver itself, you have two options:

1. **Work around it in the plotting code**, through your feedback. For example, if the solver is only correct with certain settings, tell the plotting agent to use those settings.
2. **Stop the run** with Ctrl+C and fix the cause. Either edit the relevant prompt in `solver.py` and start fresh, or fix the generated solver by hand.

### Retry limits

| Loop | Limit |
|---|---|
| Judge (Agent 9) sends the solver back | 3 attempts, then the run ends without a report |
| You reject the solver | No limit |
| You reject the plots | No limit |
| Report writer (Agent 11) asks for a replot | 1 replot, then it must write the report |

Each time you reject the solver, the retry counter that the judge's limit uses also goes up. After you reject the solver twice, a single further rejection by the judge ends the run. If you expect several rounds of changes, give detailed feedback early.

## 5. Quick reference

| I want to... | Do this |
|---|---|
| Run the pipeline | `python -u -m research_and_development_agent.solver` from the repo root |
| Run it on a Mac without it sleeping, and keep a console log | `caffeinate -i python -u -m research_and_development_agent.solver 2>&1 \| tee run.log` |
| Watch every step live, from a second terminal | `tail -f runs/<thread_id>/history.md` |
| See what each agent cost and how long it took | The **RUN SUMMARY** at the end of `runs/<thread_id>/history.md` |
| See exactly what every agent and reviewer said, in order | `runs/<thread_id>/history.md` |
| Continue after a crash or Ctrl+C | Run the same command again |
| Start over | `mv checkpoints.sqlite checkpoints.sqlite.bak`, then run |
| Solve a different problem | Edit `problem_statement` in `solver.py`, then run |
| Approve at a prompt | `y`, then Enter |
| Reject the solver and redo the code | `n`, Enter, Enter (blank = `CODE`), then one line of feedback |
| Reject the solver and redo an earlier stage | `n`, type the stage name (for example `STRATEGY`), then one line of feedback |
| Reject the plots | `n`, then one line of feedback |
