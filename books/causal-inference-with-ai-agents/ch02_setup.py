# %% [markdown]
# # Chapter 2. Setting Up: StatsPAI, Stata and a Coding Agent
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [Setting Up: StatsPAI, Stata and a Coding Agent](https://brycewang-stanford.github.io/statspai-book/chapters/02-setup.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/02-setup.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import pandas as pd
# import statspai as sp
#
# df = pd.DataFrame({"earnings": [21, 25, 26, 18, 20, 19],
#                    "trained": [1, 1, 1, 0, 0, 0]})
# fit = sp.regress("earnings ~ trained", df, robust="hc2")
# print("StatsPAI", sp.__version__)
# print(f"estimate {fit.params['trained']:.2f}, "
#       f"standard error {fit.std_errors['trained']:.2f}")
# ```

# %%
import json
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

BLUE, ORANGE, INK, MUTED = "#257de0", "#f47230", "#1c2333", "#666666"
plt.rcParams.update({
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "font.size": 10,
})

def dg_box(ax, x, y, w, h, text, edge=INK, face="white", size=8.5, style="-"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.12",
                                fc=face, ec=edge, lw=1.2, ls=style))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", color=INK, fontsize=size)

def dg_arrow(ax, p0, p1, text=None, colour=MUTED, both=False, dx=0.0, dy=0.12, ha="center"):
    ax.annotate("", xy=p1, xytext=p0,
                arrowprops=dict(arrowstyle="<|-|>" if both else "-|>", color=colour, lw=1.3,
                                shrinkA=2, shrinkB=2))
    if text:
        ax.text((p0[0] + p1[0]) / 2 + dx, (p0[1] + p1[1]) / 2 + dy, text,
                ha=ha, va="center", color=colour, fontsize=8)


# %%
# Figure: The pieces this chapter installs and what talks to what.
fig, ax = plt.subplots(figsize=(7.2, 3.9))
ax.set_xlim(0, 10); ax.set_ylim(0, 5.3); ax.axis("off")

dg_box(ax, 1.7, 0.15, 8.25, 3.9, "", edge="#bbbbbb", face="#f6f7f9", style="--")
ax.text(9.8, 3.92, "Your machine", color=MUTED, fontsize=8.5, va="top", ha="right")

dg_box(ax, 0.05, 1.95, 0.9, 0.8, "You")
dg_box(ax, 2.1, 1.85, 1.7, 1.0, "Coding agent\nClaude Code\nor Codex", face="#e4effc", edge=BLUE)
dg_box(ax, 1.8, 4.45, 2.3, 0.75, "Language model\nprovider's servers")
dg_box(ax, 4.9, 2.95, 1.9, 0.7, "StatsPAI\nMCP server", edge=BLUE)
dg_box(ax, 7.4, 2.95, 2.2, 0.7, "StatsPAI functions\nin .venv", edge=BLUE)
dg_box(ax, 4.9, 1.85, 1.9, 0.7, "stata-code\nMCP server", edge=BLUE)
dg_box(ax, 7.4, 1.85, 1.2, 0.7, "Stata", edge=BLUE)
dg_box(ax, 4.9, 0.45, 4.7, 0.8, "Project folder: data, code, output", edge=ORANGE, face="#fdeee6")

dg_arrow(ax, (0.95, 2.35), (2.1, 2.35), "prompt", dy=0.17)
dg_arrow(ax, (2.95, 2.85), (2.95, 4.45), "context,\nreplies", both=True, dx=0.12, dy=-0.2, ha="left")
dg_arrow(ax, (3.8, 2.6), (4.9, 3.3), "tool call", colour=BLUE, dx=-0.25, dy=0.2)
dg_arrow(ax, (3.8, 2.2), (4.9, 2.2), "tool call", colour=BLUE, dy=0.15)
dg_arrow(ax, (6.8, 3.3), (7.4, 3.3), colour=BLUE)
dg_arrow(ax, (6.8, 2.2), (7.4, 2.2), colour=BLUE)
dg_arrow(ax, (3.3, 1.85), (4.9, 0.85), "read, edit, run", colour=ORANGE, dx=-0.6, dy=-0.25)
dg_arrow(ax, (8.0, 1.85), (8.0, 1.25), colour=MUTED)
dg_arrow(ax, (9.1, 2.95), (9.1, 1.25), "read\ndata", colour=MUTED, dx=0.1, dy=0.0, ha="left")
plt.show()

# %% [markdown]
# ## A Python environment with StatsPAI

# %% [markdown]
# *Shell:*
#
# ```bash
# uv venv --python 3.12 .venv
# uv pip install --python .venv/bin/python "statspai==1.64.0" jupyter matplotlib
# ```

# %% [markdown]
# *Shell:*
#
# ```bash
# python3.12 -m venv .venv
# .venv/bin/python -m pip install "statspai==1.64.0" jupyter matplotlib
# ```

# %% [markdown]
# *Shell:*
#
# ```bash
# .venv/bin/statspai doctor
# ```

# %%
import statspai as sp

print(sp.__version__)

# %%
for f in sp.search_functions("regression discontinuity")[:5]:
    print(f"{f['name']:<12} {f['validation_status']:<10} {f['description'][:58]}")

# %%
print("\n".join(str(sp.help("regress")).splitlines()[:5]))

# %%
schema = sp.function_schema("regress")
print(schema["description"])
print(list(schema["parameters"]["properties"])[:8])

# %% [markdown]
# ## Stata and R beside Python: stata-code

# %% [markdown]
# *Shell:*
#
# ```bash
# uv pip install --python .venv/bin/python "stata-code[mcp,kernel]"
# ```

# %% [markdown]
# ### R beside Python

# %% [markdown]
# *R:*
#
# ```r
# install.packages(c("haven", "fixest"))
# ```

# %% [markdown]
# *R:*
#
# ```r
# install.packages(c(
#   "bacondecomp", "cmprsk", "did", "DIDmultiplegtDYN", "epiR", "estimatr", "EValue",
#   "gsDesign", "hdm", "HonestDiD", "ivreg", "marginaleffects", "MatchIt", "mediation",
#   "metafor", "plm", "rbounds", "rddensity", "rdlocrand", "rdrobust", "ri2", "robomit",
#   "sampleSelection", "sandwich", "sensemakr", "simex", "survival", "survRM2", "Synth",
#   "tmle", "WeightIt", "remotes"))
# ```

# %% [markdown]
# *R:*
#
# ```r
# # chapter 12
# remotes::install_version("eivtools", "0.1-8")
# # chapter 7
# remotes::install_github("s3alfisc/fwildclusterboot")
# # chapter 24
# install.packages("polars", repos = c("https://rpolars.r-universe.dev", getOption("repos")))
# # chapter 25
# remotes::install_github("synth-inference/synthdid")
# ```

# %% [markdown]
# ## Claude Code and Codex

# %% [markdown]
# *Shell:*
#
# ```bash
# claude --version
# codex --version
# ```

# %% [markdown]
# ### The loop an agent runs

# %%
# Figure: One round of the loop.
fig, ax = plt.subplots(figsize=(7.2, 3.9))
ax.set_xlim(0, 10); ax.set_ylim(0, 5.4); ax.axis("off")
dg_box(ax, 0.1, 2.55, 2.75, 2.1, "", edge=BLUE, face="#e4effc")
ax.text(0.28, 4.42, "1. Context", color=INK, fontsize=9.5, weight="bold", va="center")
for i, line in enumerate(["your request", "project instructions", "list of tools", "results so far"]):
    last = i == 3
    dg_box(ax, 0.3, 3.82 - 0.38 * i, 2.35, 0.32, line, edge=ORANGE if last else "#bbbbbb",
           face="#fdeee6" if last else "white", size=8)
dg_box(ax, 6.75, 3.05, 3.2, 1.2, "2. The model replies:\none action or an answer", edge=MUTED, face="#f1f2f4", size=9)
dg_box(ax, 5.1, 0.35, 2.7, 1.1, "3. The agent checks:\nis this allowed?", edge=BLUE, face="#e4effc", size=9)
dg_box(ax, 0.35, 0.35, 2.5, 1.1, "4. The agent acts:\nreads, runs, calls", edge=BLUE, face="#e4effc", size=9)
ax.plot([5.95, 5.95, 10], [5.35, 2.35, 2.35], color=MUTED, lw=1, ls=(0, (4, 3)))
ax.text(5.8, 5.2, "your machine", color=MUTED, fontsize=8, ha="right")
ax.text(6.1, 5.2, "the provider's servers", color=MUTED, fontsize=8, ha="left")
dg_arrow(ax, (2.85, 3.75), (6.75, 3.75), "everything, every round", dx=-0.5, dy=0.18)
dg_arrow(ax, (7.6, 3.05), (6.8, 1.45), "one action", dx=0.15, dy=-0.2, ha="left")
dg_arrow(ax, (5.1, 0.9), (2.85, 0.9), "yes", dy=0.17)
dg_arrow(ax, (1.6, 1.45), (1.6, 2.55), "the result", colour=ORANGE, dx=0.12, dy=0, ha="left")
dg_box(ax, 8.6, 0.35, 1.2, 1.1, "You")
dg_arrow(ax, (7.8, 0.9), (8.6, 0.9), "if not", both=True, dy=0.17)
dg_arrow(ax, (9.2, 3.05), (9.2, 1.45), "answer", dx=0.1, dy=-0.2, ha="left")
plt.show()

# %% [markdown]
# ### What the two agents share

# %% [markdown]
# ## The StatsPAI MCP server, skills and plugins

# %% [markdown]
# ### One tool call, step by step

# %%
from statspai.agent import mcp_server

tc_request = {
    "jsonrpc": "2.0", "id": 1, "method": "tools/call",
    "params": {
        "name": "regress",
        "arguments": {
            "formula": "earnings ~ trained",
            "robust": "hc2",
            "data_csv": "earnings,trained\n21,1\n25,1\n26,1\n18,0\n20,0\n19,0",
        },
    },
}
print(json.dumps(tc_request, indent=2))

# %%
tc_reply = json.loads(mcp_server.handle_request(json.dumps(tc_request)))
tc_out = tc_reply["result"]["structuredContent"]

print("fields:", ", ".join(list(tc_out)[:9]), "...")
print()
for key in ["estimand", "estimate", "se", "ci", "n_obs", "replay"]:
    print(f"{key:<9} {tc_out[key]}")
print(f"{'data':<9} {tc_out['data_provenance']['n_rows']} rows, "
      f"sha256 {tc_out['data_provenance']['sha256'][:12]}...")

# %%
tc_est, tc_se = tc_out["estimate"], tc_out["se"]
tc_lo, tc_hi = tc_out["ci"]
tc_call = tc_out["replay"].split("  #")[0]
tc_class = tc_out["result_card"]["provenance"]["result_class"].split(".")[-1]
tc_short = {k: tc_out[k] for k in ["estimand", "estimate", "se", "ci", "n_obs", "replay"]}

# %% [markdown]
# ### Connecting the server

# %% [markdown]
# *Shell:*
#
# ```bash
# .venv/bin/statspai mcp config --client claude-code
# ```

# %% [markdown]
# *Configuration:*
#
# ```toml
# [mcp_servers.statspai]
# command = "/path/to/project/.venv/bin/python"
# args = ["-m", "statspai.agent.mcp_server"]
# ```

# %% [markdown]
# *Shell:*
#
# ```bash
# claude mcp add --scope project statspai -- .venv/bin/python -m statspai.agent.mcp_server
# ```

# %% [markdown]
# *Shell:*
#
# ```bash
# .venv/bin/statspai mcp doctor
# ```

# %%
tc_profiles = {}
for tc_name in ["core", "curated", "full"]:
    _ = mcp_server.set_tool_profile(tc_name)
    tc_list = json.loads(mcp_server.handle_request(
        json.dumps({"jsonrpc": "2.0", "id": 3, "method": "tools/list"})))["result"]["tools"]
    tc_profiles[tc_name] = (len(tc_list), len(json.dumps(tc_list)))
    print(f"{tc_name:<8} {len(tc_list):>4} tools  {len(json.dumps(tc_list)):>9,} characters")
_ = mcp_server.set_tool_profile("curated")      # back to the default

# %%
# Figure: What each profile puts in the agent's context before any work starts: the number of tools and the length of their descriptions and schemas.
fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.5), sharey=True)
tc_names = ["full", "curated", "core"]
tc_cols = [MUTED, BLUE, MUTED]
tc_labels = ["full", "curated (default)", "core"]
for ax, idx, title, fmt in [
    (axes[0], 0, "Tools in the list", lambda v: f"{v:,.0f}"),
    (axes[1], 1, "Thousand characters in the list", lambda v: f"{v:,.0f}"),
]:
    vals = [tc_profiles[k][idx] / (1000 if idx else 1) for k in tc_names]
    ax.barh(tc_labels, vals, color=tc_cols, height=0.6)
    for yy, v in enumerate(vals):
        ax.text(v * 1.12, yy, fmt(v), va="center", color=INK)
    ax.set_xscale("log")
    ax.set_xlim(10, max(vals) * 4.5)
    ax.set_title(title, fontsize=10, loc="left", color=INK)
    ax.tick_params(axis="y", length=0)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### What a data file puts in the context

# %%
import tempfile
from pathlib import Path
import pandas as pd

def cx_call(tool, **arguments):
    message = {"jsonrpc": "2.0", "id": 4, "method": "tools/call",
               "params": {"name": tool, "arguments": arguments}}
    return json.loads(mcp_server.handle_request(json.dumps(message)))["result"]["structuredContent"]

cx_rng, cx_rows = np.random.default_rng(202), []
with tempfile.TemporaryDirectory() as cx_dir:
    for n in [100, 1_000, 10_000, 100_000]:
        w = pd.DataFrame({"worker": np.arange(n), "trained": cx_rng.binomial(1, 0.5, n),
                          "age": cx_rng.integers(20, 60, n)})
        w["earnings"] = (18 + 5 * w.trained + 0.1 * w.age + cx_rng.normal(0, 4, n)).round(2)
        cx_path = Path(cx_dir) / "workers.csv"
        w.to_csv(cx_path, index=False)
        loaded = cx_call("load_data", data_path=str(cx_path))
        fitted = cx_call("regress", data_id=loaded["data_id"], formula="earnings ~ trained + age", robust="hc2")
        cx_rows.append((n, len(cx_path.read_text()), len(json.dumps(loaded)) + len(json.dumps(fitted))))

cx = pd.DataFrame(cx_rows, columns=["rows", "reading the file", "two tool calls"]).set_index("rows")
print((cx / 1000).round(0).astype(int).to_string())         # thousand characters

# %%
# Figure: Characters added to the context by a file of four columns.
fig, ax = plt.subplots(figsize=(7, 3.2))
cx_k = cx / 1000
ax.axhline(tc_profiles["curated"][1] / 1000, color=MUTED, lw=1, ls=(0, (4, 3)))
ax.text(105, tc_profiles["curated"][1] / 1000 * 1.18, "default tool list", color=MUTED, fontsize=8.5)
for col, colour in [("reading the file", ORANGE), ("two tool calls", BLUE)]:
    ax.plot(cx_k.index, cx_k[col], color=colour, lw=2.2, marker="o", ms=5)
ax.text(17_000, 420, "the agent reads the file", color=ORANGE, fontsize=9, ha="right", va="bottom")
ax.text(100_000, 11.5, "load_data, then regress", color=BLUE, fontsize=9, ha="right", va="bottom")
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xticks([100, 1_000, 10_000, 100_000], ["100", "1,000", "10,000", "100,000"])
ax.set_yticks([1, 10, 100, 1000], ["1", "10", "100", "1,000"])
ax.minorticks_off()
ax.set_xlabel("rows in the file")
ax.set_ylabel("thousand characters")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Letting the agent run Stata

# %% [markdown]
# *Shell:*
#
# ```bash
# claude mcp add --scope user stata-code -- /path/to/project/.venv/bin/stata-code-mcp
# ```

# %% [markdown]
# ### The skill

# %% [markdown]
# *Shell:*
#
# ```bash
# .venv/bin/statspai skill install      # copies it to ~/.claude/skills
# .venv/bin/statspai skill status       # is the installed copy current?
# ```

# %%
import subprocess, sys
from pathlib import Path

sk_dir = Path(subprocess.run([sys.executable, "-m", "statspai", "skill", "path"],
                             capture_output=True, text=True).stdout.strip())
sk_main = (sk_dir / "SKILL.md").read_text().splitlines()
sk_refs = sorted(q.name for q in (sk_dir / "references").glob("*.md"))

print(f"SKILL.md       {len(sk_main)} lines")
print(f"references/    {len(sk_refs)} files: {', '.join(sk_refs[:4])}, ...")
print()
print(sk_main[1])
print(sk_main[2][:95] + " ...")

# %% [markdown]
# ### The plugin

# %% [markdown]
# ### Skills for the paper: AERS

# %% [markdown]
# ## A research project layout and project instructions

# %%
# Figure: The direction of data through the project.
fig, ax = plt.subplots(figsize=(7.2, 1.5))
ax.set_xlim(0, 10); ax.set_ylim(0, 1.5); ax.axis("off")
dg_items = [("data/raw\noriginal,\nread-only", True), ("code/\n01_build.py", False),
            ("data/derived\nrebuilt\nby code", True), ("code/\n02_estimate.py", False),
            ("output/\ntables,\nfigures", True), ("paper/", True)]
for dg_i, (dg_text, dg_folder) in enumerate(dg_items):
    dg_x = 0.03 + dg_i * 1.69
    dg_box(ax, dg_x, 0.2, 1.47, 1.1, dg_text, size=7.6,
           edge=ORANGE if dg_folder else BLUE, face="#fdeee6" if dg_folder else "#e4effc")
    if dg_i:
        dg_arrow(ax, (dg_x - 0.22, 0.75), (dg_x, 0.75))
plt.show()

# %% [markdown]
# ## Protecting raw data: permissions and version control

# %% [markdown]
# *Shell:*
#
# ```bash
# chmod -R a-w data/raw
# ```

# %%
import hashlib, os, tempfile

def checksum(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()[:12]

def careless_clean(path):
    rows = Path(path).read_text().splitlines()
    Path(path).write_text("\n".join(rows[:-1]) + "\n")     # drops the last row

with tempfile.TemporaryDirectory() as ro_tmp:
    ro_raw = Path(ro_tmp) / "data" / "raw"
    ro_raw.mkdir(parents=True)
    ro_file = ro_raw / "earnings.csv"
    ro_text = "earnings,trained\n21,1\n25,1\n26,1\n18,0\n20,0\n19,0\n"

    ro_file.write_text(ro_text)
    print("as received:        ", checksum(ro_file))
    careless_clean(ro_file)
    print("after cleaning:     ", checksum(ro_file), "  <- the original is gone")

    ro_file.write_text(ro_text)                  # start again, now protected
    os.chmod(ro_file, 0o444)
    os.chmod(ro_raw, 0o555)                      # what chmod -R a-w does
    for ro_label, ro_action in [("overwrite", lambda: careless_clean(ro_file)),
                                ("delete", lambda: ro_file.unlink())]:
        try:
            ro_action()
            print(f"{ro_label}: succeeded")
        except PermissionError:
            print(f"{ro_label}: PermissionError")
    print("after both attempts:", checksum(ro_file))
    os.chmod(ro_raw, 0o755)                      # so the scratch folder can be removed

# %% [markdown]
# *Configuration:*
#
# ```json
# {
#   "permissions": {
#     "deny": [
#       "Edit(/data/raw/**)",
#       "Bash(rm *)"
#     ]
#   }
# }
# ```

# %% [markdown]
# *Configuration:*
#
# ```json
# {
#   "permissions": {
#     "allow": ["mcp__statspai"],
#     "deny": [
#       "Edit(/data/raw/**)",
#       "Bash(rm *)"
#     ]
#   }
# }
# ```

# %% [markdown]
# *Shell:*
#
# ```bash
# codex --sandbox read-only          # may read, may not write
# codex --sandbox workspace-write    # may write inside the project folder
# ```

# %% [markdown]
# *Shell:*
#
# ```bash
# git init
# printf ".venv/\ndata/raw/\n" >> .gitignore
# git add -A
# git commit -m "Project skeleton"
# ```

# %% [markdown]
# ## Checklist

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### Compute: a check with a known answer
#
# `statspai doctor` says which StatsPAI is installed. It does not say that the
# installation computes the right thing. For that, give it a problem whose
# answer you already have. Take the six workers of this chapter and add a
# seventh, untrained, who earns 23.
#
# \(a\) By hand, compute the difference in mean earnings between trained and
# untrained workers and its standard error, with the formula used in the
# chapter: the square root of the sum, over the two groups, of the sample
# variance divided by the group size. (b) Write a check that stops with an
# error unless StatsPAI is the pinned version and `sp.regress` with
# `robust="hc2"` returns your two numbers. (c) Where would you put such a
# check, and what does it catch that the pin in the install command does not?

# %%
import pandas as pd

ka_pinned = "1.64.0"
ka_seven = pd.DataFrame({"earnings": [21, 25, 26, 18, 20, 19, 23],
                         "trained": [1, 1, 1, 0, 0, 0, 0]})
ka_fit = sp.regress("earnings ~ trained", ka_seven, robust="hc2")

assert sp.__version__ == ka_pinned, f"StatsPAI is {sp.__version__}, expected {ka_pinned}"
assert abs(ka_fit.params["trained"] - 4) < 1e-9, "difference in means is not 4"
assert abs(ka_fit.std_errors["trained"] - 3.5 ** 0.5) < 1e-9, "standard error is not sqrt(3.5)"

print(f"StatsPAI {sp.__version__}, in a virtual environment: {sys.prefix != sys.base_prefix}")
print(f"difference {ka_fit.params['trained']:.6f}, standard error {ka_fit.std_errors['trained']:.6f}")
print("all checks passed")

# %% [markdown]
# ### Compute: what the model sees
#
# A colleague works with patient records and says: "I give the agent the path
# of the file, never the data, so no row leaves my machine." Test the claim.
# Write a small file with six rows and a `name` column to a scratch folder.
# Playing the agent's part as in the chapter, call the tools `load_data`,
# `describe_data` and `regress` with the path of the file, and search each
# reply for the names. Then call `load_data` again with the argument
# `data_columns` set to the two numeric columns. What do you tell the
# colleague?

# %%
ws_names = ["Zofia", "Bashir", "Chidi", "Dmitri", "Eleni", "Farid"]
ws_earnings = [21, 25, 26, 18, 20, 19]

def ws_call(tool, **arguments):
    request = {"jsonrpc": "2.0", "id": 4, "method": "tools/call",
               "params": {"name": tool, "arguments": arguments}}
    return mcp_server.handle_request(json.dumps(request))       # the reply, as text

with tempfile.TemporaryDirectory() as ws_tmp:
    ws_path = str(Path(ws_tmp) / "patients.csv")
    Path(ws_path).write_text("earnings,trained,name\n" + "".join(
        f"{e},{int(i < 3)},{who}\n" for i, (e, who) in enumerate(zip(ws_earnings, ws_names))))
    ws_calls = [
        ("load_data", {}),
        ("describe_data", {}),
        ("regress", {"formula": "earnings ~ trained", "robust": "hc2"}),
        ("load_data", {"data_columns": ["earnings", "trained"]}),
    ]
    for ws_tool, ws_args in ws_calls:
        ws_reply = ws_call(ws_tool, data_path=ws_path, **ws_args)
        ws_out = json.loads(ws_reply)["result"]["structuredContent"]
        print(f"{ws_tool:<14} {', '.join(ws_args) or 'path only':<16} "
              f"names in the reply: {[w for w in ws_names if w in ws_reply]}; "
              f"rows shown: {len(ws_out.get('head', []))}")
    print("numeric summary of earnings:", ws_out["numeric_summary"]["earnings"])


# %% [markdown]
# ### Which layer stops it?
#
# A project has the three layers of this chapter: `chmod -R a-w data/raw`, the
# `deny` rules `Edit(/data/raw/**)` and `Bash(rm *)`, and a Git repository
# with `data/raw/` in `.gitignore`. For each event, say which layers stop it,
# which make it visible afterwards, and what is missing.
#
# (a) The agent runs `python code/01_build.py`, and a line it wrote in that
# script saves the cleaned table to `data/raw/survey.csv`.
#
# (b) The agent runs
# `python -c "import shutil; shutil.rmtree('output')"`.
#
# (c) The agent edits `.claude/settings.json` and takes out the rule
# `Edit(/data/raw/**)`.
#
# (d) The agent changes `robust="hc1"` to `cluster="county"` in
# `code/02_estimate.py`, reruns it and reports the new table.
#
# (e) A co-author clones the repository, copies the raw data into `data/raw`
# and starts an agent.

# %% [markdown]
# ### Compute: a read-only file in a writable folder
#
# Someone protects a raw file with `chmod a-w data/raw/earnings.csv`, without
# `-R` on the folder. In a scratch copy, as in the chapter, make the file
# read-only and leave its folder writable. Record a checksum of every file in
# the folder. Then (a) let `careless_clean` overwrite the file, and (b) let a
# tidier script write the cleaned table to a new file and move it over the
# old one with `os.replace`. Recompute the checksums. What happened, and what
# does the list of checksums add to the permissions?

# %%
def manifest(folder):
    return {q.name: checksum(q) for q in sorted(Path(folder).iterdir())}

with tempfile.TemporaryDirectory() as mf_tmp:
    mf_raw = Path(mf_tmp) / "data" / "raw"
    mf_raw.mkdir(parents=True)
    mf_file = mf_raw / "earnings.csv"
    mf_file.write_text(ro_text)
    (mf_raw / "regions.csv").write_text("region,south\nA,1\nB,0\n")
    os.chmod(mf_file, 0o444)                     # the file is read-only, its folder is not
    mf_before = manifest(mf_raw)

    try:
        careless_clean(mf_file)
        print("(a) overwrite: succeeded")
    except PermissionError:
        print("(a) overwrite: PermissionError")

    mf_new = mf_raw / "earnings.tmp"             # (b) write beside it, then move over it
    mf_new.write_text("".join(ro_text.splitlines(keepends=True)[:-1]))
    os.replace(mf_new, mf_file)
    print("(b) replace:   succeeded")

    for mf_name, mf_sum in manifest(mf_raw).items():
        print(f"{mf_name:<14} {mf_before[mf_name]} -> {mf_sum}  "
              f"{'same' if mf_sum == mf_before[mf_name] else 'CHANGED'}")

# %% [markdown]
# ### Agent: what is wrong with this CLAUDE.md?
#
# A project on a job training programme has this instruction file.
#
#
# Find at least six problems. Then rewrite the file.
