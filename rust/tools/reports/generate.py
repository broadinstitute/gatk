#!/usr/bin/env python3
"""Generate the per-tool validation report from what the repository commits.

`docs/STATUS.md` says which state a tool is in; this says what that state rests on, so that the 311
green suites become a claim somebody else can check: which inputs, how many records, how many files
compared byte for byte, how much of the argument surface, and what was left out and why.

Every number is read from a committed source, and a number that no source holds says so:

* suites and their tools, from the manifests (the siblings' through the summaries the dashboard
  vendors, which carry no goldens, so their records read `not vendored`);
* records and files, by counting the golden's lines. A golden that labels its rows by `argv` is
  counted per tool; one that does not is counted for the suite, and the column says `suite`;
* argument coverage and the `t` level, from each port's `measured.json`;
* inputs and held-out arguments, from `tools/coverage/fixtures.json`. An argument with no values is
  one no array varies, and the entry's `$why` says why;
* quarantined fields, from each suite's `compare` rules, less those `tools/reports/limits.json`
  proves the reference itself does not reproduce; its entries are the known limits;
* fuzzer coverage, from `tools/fuzz/measured.json`: the reference's JaCoCo probes the covering
  array's rows reach, how many more the fuzzer's mutants reach, and on how many kept cases the
  port diverged;
* the reference's own integration tests, from `tools/coverage/test_resources/measured.json` once a
  CI run has frozen it (#1478);
* whether the tool meets ROADMAP.md's "What 100% repro means", criterion by criterion.

    python3 tools/reports/generate.py            # writes docs/VALIDATION.md
    python3 tools/reports/generate.py --check    # fails if the committed file is stale
"""

import argparse
import gzip
import json
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
INVENTORY = REPO / "tools" / "inventory" / "generated" / "inventory.json"
MANIFEST = REPO / "tools" / "conformance" / "manifest.json"
MEASURED = REPO / "tools" / "coverage" / "measured.json"
FUZZED = REPO / "tools" / "fuzz" / "measured.json"
FIXTURES = REPO / "tools" / "coverage" / "fixtures.json"
REPLAYED = REPO / "tools" / "coverage" / "test_resources" / "measured.json"
# The critical path, which ROADMAP.md holds to t=3 rather than t=2 (#1454).
CRITICAL_PATH = {
    "MarkDuplicatesSpark", "BaseRecalibrator", "ApplyBQSR", "HaplotypeCaller", "GenotypeGVCFs",
    "Mutect2", "FilterMutectCalls", "SelectVariants", "VariantFiltration", "VariantRecalibrator",
    "ApplyVQSR",
}
PORTS = REPO / "tools" / "dashboard" / "ports"
LIMITS = REPO / "tools" / "reports" / "limits.json"
REPORT = REPO / "docs" / "VALIDATION.md"


def golden_rows(path):
    """Lines of a golden, or nothing when it is not there."""
    full = REPO / path
    if not full.is_file():
        return []
    opener = gzip.open if full.suffix == ".gz" else open
    with opener(full, "rt", encoding="utf-8", errors="replace") as handle:
        return [line for line in handle if line.strip() and not line.startswith("#")]


def count_suite(suite):
    """(records, files, {tool: (records, files)}) over a suite's goldens."""
    records = files = 0
    per_tool = {}
    labels = {}
    # A pending suite's golden, if it has one, predates what the suite now runs.
    if suite["status"] == "golden-pending":
        return 0, 0, per_tool
    for case in suite["cases"]:
        if not case.get("golden"):
            continue
        for row in golden_rows(case["golden"]):
            records += 1
            fields = row.split("\t", 3)
            is_file = fields[0] == "file"
            files += is_file
            if fields[0] == "argv" and len(fields) > 2:
                labels[fields[1]] = fields[2].split("\\t", 1)[0].strip()
            tool = labels.get(fields[1]) if len(fields) > 1 else None
            if tool:
                found = per_tool.setdefault(tool, [0, 0])
                found[0] += 1
                found[1] += is_file
    return records, files, per_tool


def quarantined(suite):
    """What a suite's comparison sets aside, by rule."""
    return [rule["rule"] for rule in suite.get("compare", {}).get("rules", [])]


def gather():
    inventory = json.loads(INVENTORY.read_text())
    manifest = json.loads(MANIFEST.read_text())
    measured_file = json.loads(MEASURED.read_text())
    measured = measured_file.get("tools", {})
    t3 = measured_file.get("t3", {})
    replayed = json.loads(REPLAYED.read_text()).get("tools", {}) if REPLAYED.exists() else None
    # The stronger arrays, measured on the critical path only: `t3` beside the t=2 `tools`.
    stronger = {key: value for key, value in measured_file.items() if re.fullmatch(r"t\d+", key)}
    fixtures = json.loads(FIXTURES.read_text()).get("per_tool", {})
    fuzzed = json.loads(FUZZED.read_text()).get("tools", {}) if FUZZED.exists() else {}
    tools = {}
    for entry in inventory["tools"]:
        name = entry["name"] if isinstance(entry, dict) else entry
        tools[name] = {"name": name, "suites": [], "records": 0, "files": 0, "by_suite": False, "quarantine": set(),
                       "port": None, "coverage": None, "fuzz": fuzzed.get(name), "t3": t3.get(name),
                       # Absent from a frozen replay means no integration test names the tool.
                       "tests": None if replayed is None else replayed.get(name, {})}
    for suite in manifest["suites"]:
        records, files, per_tool = count_suite(suite)
        for name in suite.get("tools", []):
            tool = tools.get(name)
            if tool is None:
                continue
            tool["port"] = "gatk-rs"
            tool["suites"].append((suite["id"], suite["status"]))
            tool["quarantine"].update(quarantined(suite))
            if suite["status"] == "golden-pending":
                continue
            if name in per_tool:
                tool["records"] += per_tool[name][0]
                tool["files"] += per_tool[name][1]
            else:
                # Shared with the suite's other tools, or a golden with no per-run labels.
                tool["records"] += records
                tool["files"] += files
                tool["by_suite"] = True
    for path in sorted(PORTS.glob("*.json")):
        port = json.loads(path.read_text())
        for suite in port["suites"]:
            for name in suite.get("tools", []):
                tool = tools.get(name)
                if tool is None or tool["port"] == "gatk-rs":
                    continue
                tool["port"] = path.stem
                tool["suites"].append((suite["id"], suite["status"]))
        for name, value in port.get("coverage", {}).items():
            if name in tools and tools[name]["port"] == path.stem:
                tools[name]["coverage"] = value
    for name, value in measured.items():
        if name in tools and tools[name]["coverage"] is None:
            tools[name]["coverage"] = value
    for level in sorted(stronger, key=lambda key: int(key[1:])):
        for name, value in stronger[level].items():
            if name in tools:
                tools[name]["stronger"] = value
    limits = json.loads(LIMITS.read_text())["limits"]
    for limit in limits:
        for name in limit["tools"]:
            tool = tools[name]
            stale = set(limit.get("rules", [])) - tool["quarantine"]
            if stale:
                raise SystemExit(f"limits.json: {limit['id']} covers {sorted(stale)}, which no suite of {name} declares")
            tool["quarantine"] -= set(limit.get("rules", []))
            tool.setdefault("limits", []).append(limit["id"])
    return inventory, tools, fixtures, limits


def missing(tool, held):
    """The criteria of ROADMAP.md's 100% a tool does not meet yet, in the order the ROADMAP lists them.

    An unmeasured criterion is not met. A held-out argument counts against the tool until its reason
    is one the ROADMAP admits; no committed source classifies the reasons yet, so every one counts.
    """
    gaps = []
    tests = tool["tests"]
    if tests is None or tests and (tests["matched"] < tests["replayed"] or tests["unextracted"]):
        gaps.append("tests")
    coverage = tool["coverage"]
    if not coverage or coverage.get("matched") != coverage.get("rows"):
        gaps.append("t=2")
    if held:
        gaps.append("held-out")
    if tool["name"] in CRITICAL_PATH and not (tool["t3"] and tool["t3"]["matched"] == tool["t3"]["rows"]):
        gaps.append("t=3")
    fuzz = tool["fuzz"]
    if not fuzz or fuzz.get("diverged", 0):
        gaps.append("fuzzer")
    if tool["quarantine"]:
        gaps.append("quarantine")
    return gaps


def coverage_text(value, stronger=None):
    """Rows matched at t=2, and at the strongest level measured beyond it; `t` is that level."""
    if not value:
        return "not measured", "-"
    def rows_text(entry):
        share, rows, matched = entry.get("share"), entry.get("rows"), entry.get("matched")
        return f"{matched}/{rows} ({share:.1%})" if share is not None else f"{matched}/{rows}"
    if stronger:
        return f"{rows_text(value)}; t={stronger['t']}: {rows_text(stronger)}", str(stronger["t"])
    return rows_text(value), str(value.get("t", "-"))


def fuzz_text(value):
    if not value:
        return "not measured"
    gained = value["probes_total"] - value["probes_from_seeds"]
    text = f"{value['probes_total']} probes (+{gained})"
    if "diverged" in value:
        text += f", {value['diverged']}/{value['replayed']} diverge"
    return text


def fixture_summary(entry):
    """Distinct input files an array draws on, and the arguments no array varies."""
    if not entry:
        return [], []
    inputs = set()
    for key, values in entry.items():
        if key.startswith("$"):
            continue
        for value in values:
            if isinstance(value, str) and value.startswith("/work/fixtures/"):
                inputs.add(value.rsplit("/", 1)[1])
    held = sorted(k for k, values in entry.items() if not k.startswith("$") and not values)
    return sorted(inputs), held


def render(inventory, tools, fixtures, limits):
    reference = inventory.get("reference")
    lines = [
        "# Validation report",
        "",
        "Generated by `tools/reports/generate.py` from committed data. Do not edit by hand.",
        "",
        f"Reference: `{json.dumps(reference, sort_keys=True)}`",
        "",
        "How to read it: **records** and **files** count the lines of the goldens CI re-derives from "
        "the pinned container on every run, and the files among them, compared byte for byte. A "
        "count marked `suite` belongs to a suite the tool shares, or whose golden does not label "
        "its runs per tool. **Argument rows** are the rows of the tool's covering array whose "
        "outcome matched the reference, at the **t** level shown. **Fuzzer branches** are the reference's JaCoCo "
        "probes reached (a proxy for branches, not a percentage), how many of them only the "
        "fuzzer's mutants reached, and how many of the cases it kept the port answered "
        "differently, re-run out of process (`tools/fuzz/run_fuzz.py`). A sibling port's goldens are not vendored "
        "here, so its counts read `not vendored`; its own repository holds them.",
        "",
        "Each run's inputs, toolchain and container are in the `provenance` artefact CI keeps "
        "(`tools/provenance/record.py`).",
        "",
        "**Quarantined** lists the fields a suite's comparison sets aside that nothing below accounts "
        "for. A **limit** is one the reference itself does not hold still, or a decision that keeps "
        "it, written down with its proof under [Known limits](#known-limits), whose verdict says what is "
        "claimed; where a field the tool writes is set aside, the ROADMAP calls the tool bio-identical.",
        "",
        "**100%** is ROADMAP.md's \"What 100% repro means\": `yes`, or the criteria not met yet. "
        "`tests` is the reference's integration tests replayed on both sides, `t=2` and `t=3` the "
        "covering arrays (t=3 on the critical path only), `held-out` an argument no array varies, "
        "`fuzzer` the differential fuzzer, and `quarantine` a field set aside. A criterion nothing "
        "has measured is not met.",
        "",
        "HUNDRED",
        "",
        "| tool | port | state | records | files | argument rows | t | fuzzer branches | inputs | held-out arguments | quarantined | 100% |",
        "|---|---|---|---:|---:|---:|---:|---|---:|---:|---|---|",
    ]
    details = []
    complete = 0
    for name in sorted(tools):
        tool = tools[name]
        states = {status for _, status in tool["suites"]}
        state = (
            "not started" if not states
            else "oracle-backed" if "oracle-backed" in states
            else "golden-pending" if "golden-pending" in states
            else "unchecked"
        )
        if tool["port"] in (None, "gatk-rs"):
            mark = " suite" if tool["by_suite"] else ""
            known = state not in ("not started", "golden-pending")
            records = f"{tool['records']}{mark}" if known else "-"
            files = f"{tool['files']}{mark}" if known else "-"
        else:
            records = files = "not vendored"
        covered, level = coverage_text(tool["coverage"], tool.get("stronger"))
        inputs, held = fixture_summary(fixtures.get(name))
        quarantine = ", ".join(sorted(tool["quarantine"])) or "none"
        if tool.get("limits"):
            quarantine += "; limit " + ", ".join(f"[{i}](#{i})" for i in tool["limits"])
        gaps = missing(tool, held)
        complete += not gaps
        lines.append(
            f"| {name} | {tool['port'] or '-'} | {state} | {records} | {files} | {covered} | {level} "
            f"| {fuzz_text(tool['fuzz'])} | {len(inputs)} | {len(held)} | {quarantine} "
            f"| {', '.join(gaps) or 'yes'} |"
        )
        entry = fixtures.get(name)
        if entry:
            why = " ".join(entry.get("$why", []))
            why = re.sub(r"\s+", " ", why).strip()
            block = [f"### {name}", ""]
            block.append("Suites: " + (", ".join(f"`{i}`" for i, _ in tool["suites"]) or "none") + ".")
            block.append("")
            block.append("Inputs: " + (", ".join(f"`{i}`" for i in inputs) or "none") + ".")
            block.append("")
            block.append("Held out: " + (", ".join(f"`{h}`" for h in held) or "none") + ".")
            if why:
                block.extend(["", why])
            block.append("")
            details.extend(block)
    lines[lines.index("HUNDRED")] = f"**{complete} of {len(tools)} tools are at 100%.**"
    lines.extend(["", "## Known limits", "", "From `tools/reports/limits.json`.", ""])
    for limit in limits:
        lines.extend([f"### {limit['id']}", "", f"**{limit['title']}.** Tools: "
                      + (", ".join(limit["tools"]) or "none named") + "."])
        if limit.get("rules"):
            lines[-1] += " Rules: " + ", ".join(f"`{r}`" for r in limit["rules"]) + "."
        lines.extend(["", f"Verdict: {limit['verdict']}.", "", " ".join(limit["proof"]), ""])
    lines.extend(["", "## What each array draws on and leaves out", ""])
    lines.extend(details)
    return "\n".join(lines).rstrip() + "\n"


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args(argv)
    text = render(*gather())
    if args.check:
        if not REPORT.is_file() or REPORT.read_text() != text:
            print("docs/VALIDATION.md is stale: run python3 tools/reports/generate.py")
            return 1
        print("docs/VALIDATION.md is current")
        return 0
    REPORT.write_text(text)
    print(f"wrote {REPORT}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
