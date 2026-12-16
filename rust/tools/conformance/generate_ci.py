#!/usr/bin/env python3
"""Generate the oracle jobs of `.github/workflows/ci.yml` from `manifest.json`.

The workflow used to hold one hand-written pair of steps per suite: a `docker run` that
regenerated the golden and a thirty-line Python comparator inlined in YAML. At 39 suites that was
1556 lines, the comparators had already drifted from each other, and each new tool made the file
longer than the port it was testing. At 311 tools it would have been unreadable.

Now the suites are data. This script turns them into:

  * `oracle-image`, which builds the digest-pinned image once and caches it, and
  * `oracle`, a matrix with one entry per suite, so suites run in parallel and a broken suite no
    longer hides the ones after it in a single sequential job.

Usage:
    python3 tools/conformance/generate_ci.py            # write .github/workflows/ci.yml
    python3 tools/conformance/generate_ci.py --check    # fail if the committed file is stale
"""

import argparse
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import compare as comparator  # noqa: E402

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
TEMPLATE = HERE / "ci.template.yml"
WORKFLOW = REPO / ".github" / "workflows" / "ci.yml"
MARKER = "# {{ORACLE_JOBS}}"

# True outside a stack of pull requests and on its top layer: see the comment above `jobs:` in
# ci.template.yml, which repeats this expression on the jobs it owns.
TOP_OF_STACK = (
    "github.event.pull_request.stack == null"
    " || github.event.pull_request.stack.position == github.event.pull_request.stack.size"
)

CACHE_KEY = "gatk-rs-oracle-${{ hashFiles('tools/oracle/**') }}"
IMAGE_TAR = "/tmp/oracle-image.tar"


def wrap(text, indent, width=96):
    """Wrap a `why` into YAML comment lines, so the reason stays next to the job that needs it."""
    words = text.split()
    lines, current = [], indent + "#"
    for word in words:
        if len(current) + 1 + len(word) > width:
            lines.append(current)
            current = indent + "#"
        current += " " + word
    lines.append(current)
    return "\n".join(lines)


def oracle_jobs(manifest):
    # A suite naming an image of its own cannot run from the shared image's cache, so it has a job
    # of its own in ci.template.yml.
    suites = [s for s in manifest["suites"] if not s.get("oracle")]
    probes = manifest.get("probes", [])
    oracle = manifest["oracle"]
    out = []

    out.append(
        f"""  oracle-image:
    name: Build the pinned oracle image
    # Every job that needs this image is skipped with it.
    if: {TOP_OF_STACK}
    runs-on: ubuntu-latest
    steps:
      - uses: actions/checkout@v4

      - name: Record the host CPU
        run: grep -m1 'model name' /proc/cpuinfo; grep -m1 'vendor_id' /proc/cpuinfo

      - id: cache
        uses: actions/cache@v4
        with:
          path: {IMAGE_TAR}
          key: {CACHE_KEY}

      - name: Build the oracle image
        # The probe runs during the build, so a degraded environment cannot produce an image, let
        # alone a golden. The image is built once and shared with every suite below, because
        # rebuilding it per suite would multiply a five-minute build by the number of suites.
        if: steps.cache.outputs.cache-hit != 'true'
        run: |
          docker build --platform {oracle['platform']} -t {oracle['image']} {oracle['context']}
          docker save {oracle['image']} -o {IMAGE_TAR}
"""
    )

    per_job = manifest.get("ci", {}).get("suites_per_job", 5)
    rows = []
    # Grouped by status, so a green run never lets an `unchecked` suite read as the stronger
    # claim, and chunked, because every job pays the oracle image restore once: one job per suite
    # would download the image forty-odd times per run for no extra information.
    for status in ("oracle-backed", "unchecked", "golden-pending"):
        group = [s for s in suites if s["status"] == status]
        chunks = [group[i : i + per_job] for i in range(0, len(group), per_job)]
        for n, chunk in enumerate(chunks, 1):
            ids = " ".join(s["id"] for s in chunk)
            # The artefact is named after the suites in the job, not the job's position in the
            # matrix. Adding a suite renumbers the matrix, and a golden that took the previous
            # slice's name is a golden published under the wrong claim.
            rows.append(
                f"          - group: {status}\n"
                f"            index: \"{n}/{len(chunks)}\"\n"
                f"            slug: \"{'-'.join(s['id'] for s in chunk)}\"\n"
                f"            suites: \"{ids}\""
            )
    matrix = "\n".join(rows)
    # An image a suite names instead of the oracle's comes from its publisher, and only the job
    # with that suite pays for it.
    extra_pulls = "".join(
        f"""
      - name: Pull {s['image']} for {s['id']}
        if: contains(matrix.suites, '{s['id']}')
        run: docker pull --platform {oracle['platform']} {s['image']}
"""
        for s in suites
        if s.get("image")
    )

    out.append(
        f"""  oracle:
    name: "oracle ${{{{ matrix.group }}}} ${{{{ matrix.index }}}}"
    needs: oracle-image
    runs-on: ubuntu-latest
    strategy:
      # One suite's divergence must not cancel the others: the point of the run is to learn which
      # suites diverge, not to learn that at least one does.
      fail-fast: false
      matrix:
        include:
{matrix}
    steps:
      - uses: actions/checkout@v4

      - uses: actions/cache/restore@v4
        with:
          path: {IMAGE_TAR}
          key: {CACHE_KEY}

      - name: Load the oracle image
        # The cache holds 10 GiB for the whole repository, and a pull request that changes
        # tools/oracle keeps its own 881 MiB entry: when the queue is hours long that entry can be
        # evicted between the job that built it and this one. The image is then rebuilt here, from
        # the same pinned inputs, rather than failing the job.
        run: |
          if [ -f {IMAGE_TAR} ]; then
            docker load -i {IMAGE_TAR}
          else
            docker build --platform linux/amd64 -t gatk-rs-oracle:4.7.0.0 tools/oracle
          fi
{extra_pulls}
      - name: Regenerate and compare
        # Every rule that canonicalizes anything away is declared in tools/conformance/manifest.json
        # with the reason it is there; tools/conformance/compare.py is the only code that applies
        # them. Run the same thing locally with:
        #   python3 tools/conformance/run_suite.py --suites "${{{{ matrix.suites }}}}"
        run: python3 tools/conformance/run_suite.py --suites "${{{{ matrix.suites }}}}"

      - name: Publish what the container produced
        # Two cases, one artefact. A `golden-pending` suite has no golden to compare against and
        # one may not be committed from a developer machine (decision 0008). An `oracle-backed`
        # suite whose dump has grown a case needs its golden refreshed, and that refresh has to
        # come from here for the same reason. Both land in tools/conformance/pending/, and
        # committing the file is what makes the claim.
        if: always()
        uses: actions/upload-artifact@v4
        with:
          name: candidate-goldens-${{{{ matrix.slug }}}}
          path: tools/conformance/pending/
          if-no-files-found: ignore
"""
    )

    if probes:
        probe_rows = "\n".join(f"          - probe: {p['id']}" for p in probes)
        why_lines = "\n".join(wrap(p["why"], "        ") for p in probes)
        out.append(
            f"""  oracle-probes:
    name: "probe: ${{{{ matrix.probe }}}}"
    needs: oracle-image
    runs-on: ubuntu-latest
    strategy:
      fail-fast: false
      matrix:
        include:
{probe_rows}
    steps:
      - uses: actions/checkout@v4

      - uses: actions/cache/restore@v4
        with:
          path: {IMAGE_TAR}
          key: {CACHE_KEY}

      - name: Load the oracle image
        # The cache holds 10 GiB for the whole repository, and a pull request that changes
        # tools/oracle keeps its own 881 MiB entry: when the queue is hours long that entry can be
        # evicted between the job that built it and this one. The image is then rebuilt here, from
        # the same pinned inputs, rather than failing the job.
        run: |
          if [ -f {IMAGE_TAR} ]; then
            docker load -i {IMAGE_TAR}
          else
            docker build --platform linux/amd64 -t gatk-rs-oracle:4.7.0.0 tools/oracle
          fi

      - name: Run the probe
{why_lines}
        run: python3 tools/conformance/run_suite.py --probe ${{{{ matrix.probe }}}}
"""
        )

    return "\n".join(out)


# `uses: owner/action@ref`, over the two shapes the workflow writes: a step that is only a `uses`,
# and one that names itself first.
USES = re.compile(r"(?P<lead>uses: )(?P<action>[\w.-]+/[\w./-]+)@(?P<ref>\S+)")


def repin(rendered, current):
    """Take every action ref from the committed workflow rather than from the template.

    The generator owns the job matrix. It does not own which version of `actions/checkout` runs,
    because `.github/workflows/` is the only place Dependabot can write, and a ref hard-coded here
    would make every grouped actions bump fail this file's own `--check`.

    An action pinned to two different refs in the committed file is left alone, so that
    disagreement reaches the guard as a diff instead of being quietly resolved to one of them.
    """
    seen = {}
    for match in USES.finditer(current):
        seen.setdefault(match.group("action"), set()).add(match.group("ref"))
    pins = {action: refs.pop() for action, refs in seen.items() if len(refs) == 1}
    return USES.sub(
        lambda m: m.group("lead") + m.group("action") + "@"
        + pins.get(m.group("action"), m.group("ref")),
        rendered,
    )


GATE = "ci"

# A job id: two spaces, a name, a colon, nothing else on the line. Job keys sit at four spaces, so
# this cannot match one of them.
JOB_ID = re.compile(r"^  (?P<id>[a-z][\w-]*):$", re.M)


def gate_job(rendered):
    """Append the one check that stands for the whole run.

    The oracle matrix names a check per suite, so a required-checks list written by hand would go
    stale the moment a suite is added, and a branch rule built on it would be guarding a set of
    jobs that no longer exists. This job needs every other one and is generated alongside them,
    which is what keeps the list honest with nobody maintaining it.
    """
    body = rendered.split("\njobs:\n", 1)[1]
    ids = [match.group("id") for match in JOB_ID.finditer(body) if match.group("id") != GATE]
    needs = "\n".join(f"      - {job}" for job in ids)
    return rendered.rstrip("\n") + f"""

  {GATE}:
    name: CI complete
    # The single context main's ruleset requires, and the single context an automatic merge waits
    # on. It runs whatever the jobs above did, because a gate that is skipped when something fails
    # reports nothing and blocks nothing.
    needs:
{needs}
    if: always()
    runs-on: ubuntu-latest
    steps:
      - name: Every job above succeeded
        # A skipped job is not a failure. A cancelled one is: a cancelled run has proved nothing,
        # and `success` on an empty result is how a green tick comes to mean less than it looks.
        env:
          RESULTS: ${{{{ toJSON(needs) }}}}
          STACK: ${{{{ toJSON(github.event.pull_request.stack) }}}}
        run: |
          python3 - <<'PY'
          import json
          import os
          import sys

          results = json.loads(os.environ["RESULTS"])
          bad = sorted(
              name for name, job in results.items()
              if job["result"] not in ("success", "skipped")
          )
          for name in bad:
              print(f"{{name}}: {{results[name]['result']}}")
          print(f"{{len(results) - len(bad)}}/{{len(results)}} jobs green")
          # A green layer below the top has not been through the oracle, and must not read as if.
          stack = json.loads(os.environ["STACK"] or "null")
          if stack and stack["position"] != stack["size"]:
              print(
                  f"::notice::Layer {{stack['position']}} of {{stack['size']}} in stack "
                  f"{{stack['number']}}: the oracle jobs ran on the top layer, not on this one"
              )
          sys.exit(1 if bad else 0)
          PY
"""


def render(manifest):
    template = TEMPLATE.read_text()
    if MARKER not in template:
        raise SystemExit(f"{TEMPLATE} has lost its {MARKER} marker")
    banner = (
        "# The jobs below this line are generated from tools/conformance/manifest.json by\n"
        "# tools/conformance/generate_ci.py. Edit the manifest, not this file: the `guard` job\n"
        "# fails if the two disagree.\n"
    )
    return template.replace(MARKER, banner + oracle_jobs(manifest))


def main(argv):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true", help="fail if the committed workflow is stale")
    args = ap.parse_args(argv)

    manifest = comparator.load_manifest()
    current = WORKFLOW.read_text() if WORKFLOW.exists() else ""
    rendered = gate_job(repin(render(manifest), current))

    if args.check:
        if current != rendered:
            print("ci.yml is stale: regenerate with tools/conformance/generate_ci.py")
            import difflib

            diff = difflib.unified_diff(
                current.splitlines(), rendered.splitlines(), "committed", "generated", lineterm=""
            )
            for line in list(diff)[:60]:
                print(line)
            return 1
        print(
            f"ci.yml matches the manifest: {len(manifest['suites'])} suites, "
            f"{sum(len(s['cases']) for s in manifest['suites'])} cases, "
            f"{len(manifest.get('probes', []))} probe(s)"
        )
        return 0

    WORKFLOW.write_text(rendered)
    print(f"wrote {WORKFLOW} ({rendered.count(chr(10)) + 1} lines)")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
