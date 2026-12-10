---
name: gvs-docker-images
description: Use when building or verifying a Variants or GATK Docker image, bumping variants_docker or gatk_docker in GvsUtils.wdl, resolving a Docker tag conflict in a merge, or reading the "Detect missing Docker image tag updates" CI check.
---

# Verifying GVS Docker images

## Prove a rebuilt image carries the code, do not infer it

The Variants-image rebuild rule in AGENTS.md has a verification step that costs one
command, and whoever is reviewing or authoring should run it rather than
reasoning about dates. Pull the tag named in `GetToolVersions`, extract the
script, and diff it against the branch:

    CID=$(docker create --platform linux/amd64 <variants_docker_tag>)
    docker cp "${CID}":/app/<script>.py ./img.py && docker rm "${CID}"
    git show "<rev>":scripts/variantstore/scripts/<script>.py > ./pr.py
    diff img.py pr.py

This catches what nothing else does: a tag bumped but built from a different
tree, or built before the last edit to the script. The "Detect missing Docker
image tag updates" CI check proves only that the tag string changed when a
baked-in file changed — not that the image behind the new tag holds that file's
current contents. Comparing the image's build date against the script's last
commit date is circumstantial in the same way.

It matters most when a WDL starts passing a new argument to a baked-in script.
A stale image fails with argparse's `error: unrecognized arguments`, which
surfaces only at runtime inside a Cromwell task, long after review.

To check what a script can import or call inside the image, run it under
bash, as Cromwell does:
`docker run --rm --platform linux/amd64 --entrypoint bash <tag> -c '...'`.
The image's Python packages live in `/localvenv`, which is activated by
`/root/.bashrc` through `BASH_ENV`. `sh -c`, the image's default command,
never reads it, so `python3` there is the system interpreter and fails with
`ModuleNotFoundError: No module named 'google'`. That looks like a broken
image, but it is not: in VS-2022, both the new tag and the previous one failed
that way under `sh` and imported `google.cloud.bigquery` under bash.

A merge in which both sides bumped `variants_docker` needs a new image. Each
side's image was built from its own tree, so neither holds the other side's
scripts, and resolving the conflict by picking either tag ships a stale
script. In VS-2058 the branch's image lacked VS-2055's
`run_in_hail_cluster.py`, which would have broken Hail cluster creation at
its new n2d defaults. The `ah_var_store` image had no `process_vrs_alleles.py`
at all. The refresh check above passes with either tag, because the tag string
changed. So run `build_docker.sh` on the merged tree, before committing the
merge, and put the new tag in the merge commit. Then diff every baked-in
script against the merge, not just the ones your branch touched. The loop
covers what the Dockerfile copies into `/app/`, the top-level `*.py` and
`*.sql` files. The VAT schema JSON it copies into `/data/` is not covered:

    docker cp "${CID}":/app/. ./img/
    for f in $(git ls-files 'scripts/variantstore/scripts/*.py' 'scripts/variantstore/scripts/*.sql' | grep -v /test/ | awk -F/ 'NF==4'); do
      git show ":${f}" | cmp -s - "./img/$(basename "${f}")" || echo "stale: ${f}"
    done

Resolve the tag conflict by editing the conflict markers in `GvsUtils.wdl`,
never with `git checkout --ours` or `--theirs`. Those take one side's whole
file, not just the conflicting hunk, so every non-conflicting change the other
side made to the file is silently discarded. Nothing marks the loss: git
records the file as resolved, and the diff against your own side shows only
the tag. In VS-1826, `--ours` dropped all 120 lines that `ah_var_store` had
added to `GvsUtils.wdl`, including the `ResolveEnableVrsIds` task, and reverted
its `gatk_docker` bump. `GvsJointVariantCalling` then failed `womtool validate`,
and that went unnoticed for days, because only the workflows the branch touched
had been validated. After resolving, check that the merged file differs from
the other side only where you meant it to, and validate every WDL, not just
your own:

    git diff MERGE_HEAD -- scripts/variantstore/wdl/GvsUtils.wdl   # expect the tag lines and your own side's changes
    for w in $(git ls-files 'scripts/variantstore/**/*.wdl'); do echo "$w: $(womtool validate "$w" 2>&1 | head -1)"; done

The loop names each file, so a line that is not `Success!` says which WDL failed,
and a short list shows that the glob missed files. It covers every WDL under
`scripts/variantstore`, including those outside `wdl/`, such as
`variant-annotations-table/`.

## Run the Docker refresh check locally, and read its output, not its exit status

The "Detect missing Docker image tag updates" CI check is a wrapper around
`scripts/ci/check_docker_refresh.sh`. Running it locally saves a push-and-wait
cycle:

    bash scripts/ci/check_docker_refresh.sh origin/ah_var_store HEAD

Two things about it are easy to misread.

It always exits 0. The verdict is the summary line it prints, and in CI the
`status` it writes to `GITHUB_OUTPUT`. "Possible missing Docker tag updates
detected" is a failure; "required Docker tag updates are present" and "no
image-affecting changes" are passes. A script that tests `$?` passes every
time.

It diffs two commits (`base...head`), so it cannot see the working tree. A tag
bump that is edited but not yet committed reports as missing. To check one
before committing, run it against a commit object that no branch points to,
built from a scratch index so the real index is untouched:

    IDX=$(mktemp)
    cp "$(git rev-parse --git-path index)" "${IDX}"
    GIT_INDEX_FILE="${IDX}" git add scripts/variantstore/wdl/GvsUtils.wdl
    C=$(git commit-tree "$(GIT_INDEX_FILE="${IDX}" git write-tree)" -p HEAD -m tmp)
    bash scripts/ci/check_docker_refresh.sh origin/ah_var_store "${C}"

Nothing references the commit, so git eventually garbage-collects it.

## Check a rebuilt GATK image pair's shape without pulling it

`building_gatk_docker_on_a_vm.md` gives the layer counts and compressed sizes
of a correct lite/heavy pair. Its first "Gotcha" describes the failure these
numbers catch: the lite image lost or overwritten because both builds share a
tag. The registry reports these figures in seconds, with no need to pull about
3.8 GB:

    docker manifest inspect -v us-central1-docker.pkg.dev/broad-dsde-methods/gvs/gatk:<tag> |
      python3 -c 'import json,sys; d=json.load(sys.stdin); d=d if isinstance(d,list) else [d]
    for e in d:
        m=e.get("OCIManifest") or e.get("SchemaV2Manifest")
        if m and e["Descriptor"].get("platform",{}).get("architecture")!="unknown":
            print(len(m["layers"]),"layers",round(sum(l["size"] for l in m["layers"])/1e9,2),"GB")'

The `unknown` filter skips the BuildKit attestation entry that images built
under the containerd store carry. Compare the result with the tags currently
in `GetToolVersions` as well as with the doc. In VS-2057 both pairs came out at
12 layers / 1.29 GB for lite and 13 layers / 2.49 GB for heavy. A matching
shape shows the right image was pushed under each tag. It does not show that
the image holds the branch's code.

To show that, run the workflow that exercises the change with `gatk_override`
unset, so the task takes the image from `GetToolVersions`. Confirm in the
run's metadata that `gatk_override` was unset and that `GetToolVersions`
returned the new tag. If an earlier run tested the same code from a
`gatk_override` jar, compare the two runs' outputs row for row, not just their
counts. In VS-2058 an ingest on the new image (`6c0a3090`, at `82154170e`)
produced exactly the VRS IDs of the jar run (`064fd7d1`): no ID in either
`vrs_allele` table was missing from the other, and no `vet` row, joined on
sample name, location, ref and alt, had different `vrs_allele_ids`.
