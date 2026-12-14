---
name: gvs-hail-dataproc
description: Use when writing or changing a GVS Hail script or the WDL that runs it through run_in_hail_cluster.py, choosing Dataproc machine types, local SSD counts or the Hail version, diagnosing a slow, stalled or preempted Hail cluster, or comparing cluster configurations by runtime or cost.
---

# Hail and Dataproc in GVS

## A Hail export from a wide table finishes on the master alone

A non-parallel `hl.export_vcf` (or `Table.export`) writes one part file per
partition, then merges them into a single file on the master. The merge is
serial and its cost tracks the part count, not the data size, so a tiny
output from a wide table can add hours of wall-clock time. An autoscaling
cluster sheds its secondary workers meanwhile, so the cost is mostly time,
plus scaling back up for the next step. In VS-2041 the genome-wide
participant mapping exported 14,459 keys from 119,189 partitions. Writing
them took a full pass over the VDS (7.4 hours at 200 workers). Merging
119,190 parts totaling 3.7 MB took another 37 minutes on the master, which
then ran for 1 hour 50 minutes with no log output while the cluster scaled
down to no secondary workers. On chr20, with 2,576 partitions, none of this
was visible.

So when the result is small, compute it in an aggregation you already run,
for example `hl.agg.filter(..., hl.agg.collect(...))` alongside the counts.
Then write it from a one-partition table built with `hl.Table.parallelize`.
`write_keys_to_normalize` in `hail_create_participant_mapping_inputs.py`
does this. On chr21 it halved the classify step (1,136 to 515 seconds) and
the merge dropped to 2 files, with identical outputs. Two actions on the
same table also mean two passes over the input, because Hail does not keep
results between actions. Before adding an export or a `take` after an
`aggregate`, check whether the aggregate can return what you need.

To tell a driver-bound phase from a worker-bound one, compare the Hail log
timestamps with the cluster's autoscaler log in Cloud Logging
(`logName="projects/<project>/logs/dataproc.googleapis.com%2Fautoscaler"`,
filtered on `resource.labels.cluster_name`). The log survives the cluster's
deletion for the 30-day retention period.

The autoscaler log does not reliably show Spot preemptions. Dataproc replaces
a preempted secondary worker, so the cluster size it records can stay at its
maximum while workers are being lost. Count preemptions from the Compute
Engine audit log instead:

    gcloud logging read 'protoPayload.methodName="compute.instances.preempted"
      AND protoPayload.resourceName:"<cluster name>"' \
      --project <project> --freshness=2d --format='value(timestamp)'

A preemption burst while the cluster is fully allocated looks like stalls:
allocation dips with nothing pending, then the backlog comes back as lost work
is recomputed.

## Why Hail is pinned at 0.2.134

Nothing in GVS itself needs 0.2.134. Each workflow installs whatever
`hail_version` names and starts its own cluster with `hailctl`, so it can run
any version. The pin matches Terra instead. As of November 2026, Terra's
Leonardo runtime ships Hail 0.2.134 on Dataproc 2.2.52
(`leo-dataproc-image-2-2-52-debian12-...`). A VDS written with that version
opens in a Terra notebook as Terra ships it, and an ad-hoc check there runs
the same Hail as the workflows. So the limit falls on what readers can open,
not on what GVS can run.

Each Hail release fixes its Dataproc image in `IMAGE_VERSION` in
`hailtop/hailctl/dataproc/start.py`:

| Hail            | Dataproc image  | Spark |
|-----------------|-----------------|-------|
| 0.2.131–0.2.135 | 2.2.5-debian12  | 3.5.0 |
| 0.2.136         | 2.2.60-debian12 | 3.5.0 |
| 0.2.137–0.2.139 | 2.3.17-debian12 | 3.5.3 |
| 0.2.140         | 3.0.1-debian13  | 4.1.2 |

The change log does not mention the image changes in 0.2.136 and 0.2.137, so
read the source at the release tag rather than relying on the log.

Ad-hoc work in a Terra runtime therefore stops at the 2.2 line. That means
0.2.135, or 0.2.136 if it is tested first. Beyond that, the newer version
has to run on a cluster you start with `hailctl` yourself. Start it from the
Terra terminal, which runs as the workspace's pet service account, with the
`--service-account` and `--subnet` flags that `run_in_hail_cluster.py`
passes. From your own account it cannot work, because you can neither act as
the pet service account nor impersonate it. In VS-2067, a cluster create in a
Terra workspace project as the pet account failed with
`iam.serviceAccounts.getAccessToken` denied. Once the cluster is up, your own
account can submit jobs to it, because that needs only `dataproc.jobs.create`.

### Hail's version numbers do not signal breaking changes

Every Hail release is numbered `0.2.N`, so the version number never says
whether a release breaks anything. Breaking changes do arrive under these
increments:

- **0.2.139 changed the on-disk index format, in one direction only.**
  hail#15445 writes each index as a single flat `partname.idx` file instead of
  a `partname.idx/` directory. Newer Hail still reads the old layout, but older
  Hail cannot read the new one, and there is no option to keep writing the old
  format. A VDS contains row indexes, so a VDS written by 0.2.139 or later
  cannot be read by anyone on an older Hail. For an AoU deliverable that means
  any researcher whose Workbench environment is older.
- **0.2.140 changed the whole runtime.** It moves to Spark 4.1, Scala 2.13,
  Java 17 or later, Dataproc 3.0 images, and Python 3.12 or later.

So before proposing a `hail_version` bump, read the changelog
(`hail/python/hail/docs/change_log.md` at the target tag) for every release
between the pinned version and the target, not only the target's entry, and
read `start.py` at the target tag for its Dataproc image, which the changelog
may not mention. Then check two things. First, that researchers' Hail can
read a VDS written by the new version. Because of the 0.2.139 index change, no
release from 0.2.139 on passes this for readers on an older Hail, so raise it
with AoU before a GVS VDS is written with one. For any other candidate, write
a small VDS with it and read it with the readers' version. Second, if the new
version needs a newer Dataproc image than Terra's, ad-hoc work moves to
clusters launched with `hailctl`. VS-2066 tracks the upgrade.

## Changing a Dataproc machine type is more than a name swap

`run_in_hail_cluster.py` starts clusters through `hailctl dataproc start`, and
three constraints apply to any machine type passed to it. All pass `womtool
validate` and fail only when the cluster is created.

1. **hailctl only knows the families in its `MACHINE_MEM` table.** It looks the
   type up there to size Spark memory, so an unlisted type fails with a
   `KeyError`. Through Hail 0.2.139 the table covers n1, n2, n2d, e2, c2, m1
   and m2, but not C3, C3D, N4 or any C4 family. The pinned version
   (`hail_version` in `GvsUtils.wdl`) is 0.2.134. Hail 0.2.140 removes the
   table and asks `gcloud compute machine-types list` for the vCPUs and memory
   instead, so it accepts any type that gcloud knows. Upgrading to get that is
   not a small change, though: see "Why Hail is pinned at 0.2.134" above. To
   try a newer family on the pinned version, add entries to the table before
   hailctl starts, since memory sizing is the only thing it uses the table
   for. For secondary workers alone there is a second route that needs no
   table entry: `--secondary-worker-machine-types`, described in "Newer
   families as Spot secondaries" below. Read the pinned version's `start.py`
   before proposing a type.
2. **Valid local SSD counts depend on the machine family and vCPU count.** n1
   accepts one SSD at any size, but N2 and N2D raise the minimum as vCPUs
   grow. N2D machines with 32 or 48 vCPUs reject 1 and accept 2, 4, 8, 16 or
   24; an N2 machine with 32 vCPUs needs at least 4. So an n2d-highmem-32
   master fails to create alongside n2d-highmem-8 workers, which accept 1:
   `Number of local SSDs for an instance of type n2d-highmem-32 should be one
   of [0, 2, 4, 8, 16, 24], while [1] is requested`. The master therefore has
   its own count, `--num-master-local-ssds` (`num_master_local_ssds` on every
   GVS workflow that takes machine types). Left unset it follows the workers'
   count, except that 1 becomes 2, so the default n2d-highmem-32 master is
   valid (VS-2055). That rule covers no other N2 or N2D master: an
   n2-highmem-32 or an n2d-highmem-64 still fails with it. Look up the allowed
   counts for both shapes in the Compute Engine local SSD documentation before
   changing either one, and set the master's count explicitly.
3. **Newer families fix the local SSD count in the machine type.** C3, C3D, C4
   and C4D get local SSD only through `-lssd` shapes, with a fixed number of
   disks: one each for `c4-highmem-8-lssd` and `c4d-highmem-8-lssd`, five for
   `c4-highmem-32-lssd`. C3 has no highmem `-lssd` shape at all, and N4, N4D
   and C4A support no local SSD. For the master and primary workers,
   `run_in_hail_cluster.py` always passes `--num-worker-local-ssds` and
   `--num-master-local-ssds`, and its "1 becomes 2" master rule is wrong for
   these shapes. Secondary workers are handled: `--secondary-worker-machine-types`
   requests 0 for an `-lssd` shape, and Dataproc still mounts the built-in SSD
   and gives it to YARN (see "Newer families as Spot secondaries" below).
   Dataproc's supported machine types page lists C3, C4, N4 and N4D, but not
   C3D or C4D (checked November 2026). C4D nonetheless ran as Spot secondaries
   in VS-2067.

An error message describes one machine shape, not its family or its
neighbors. In VS-2055 the n2d-highmem-32 error above was taken to mean that N2
and N2D with 32 vCPUs both accept 2. They do not: N2 at 32 vCPUs needs 4. That
claim went into seven WDL help strings, the script and the PR description
before review caught it. So before writing down a Compute Engine limit, look
it up in Google's table for every family and size the text names, not just
the one that failed.

n2d-highmem-8 workers and an n2d-highmem-32 master have been the default
since VS-2055, replacing n1, in the script and in every WDL that runs
`run_in_hail_cluster.py`, each of which takes its own machine types. A WDL's
own default overrides the script's, so changing the default family means
editing both.

The memory per vCPU differs too: an n2d-highmem-8 has 64 GB against an
n1-highmem-8's 52 GB. So a run on a new family is not a like-for-like
comparison of Spark settings tuned on n1.

### Newer families as Spot secondaries, and the per-family local SSD quota

Families that hailctl does not know, such as C4 and C4D, can still run as
secondary workers. `--secondary-worker-machine-types` in
`run_in_hail_cluster.py` (`secondary_worker_machine_types` in
`GvsCreateVDS.wdl`) passes them to Dataproc as ranked flexible VMs. hailctl
sizes Spark from the primary worker type, so a secondary type needs at least
that type's YARN memory. Three constraints apply:

1. C4, C4D, N4 and N4D boot only from `hyperdisk-balanced`. Their `-lssd`
   shapes carry a built-in 375 GB local SSD, so the requested local SSD count
   must be 0.
2. Dataproc gives every secondary worker the same disk configuration, so the
   listed types must agree on it. N2D cannot be the fallback for C4D, but C4
   can.
3. The `-lssd` disks count against
   `LOCAL-SSD-TOTAL-GB-PER-VM-FAMILY-per-project-region`, which defaults to
   30,000 GB per family per region. That allows 80 VMs per family. N2D's
   attached SSDs did not count against it in VS-2067: N2D clusters held 200.

So a cluster of newer families that stops short of its maximum size is not
necessarily stocked out. Before concluding that it is, check the creation
errors for `QUOTA_EXCEEDED`. In VS-2067, a C4/C4D cluster peaked at 160
secondaries, 80 of each family. 360 creates failed on the quota and only 58
on stockout. Spot CPUs come out of `PREEMPTIBLE_CPUS`, not the per-family CPU
quotas, so the CPU quotas are not the limit.

N4 and N4D are in `HYPERDISK_ONLY_FAMILIES` only so that they get the right
boot disk. They have no local SSD in any form, neither attached nor as an
`-lssd` shape, so the script gives them none, and Spark's shuffle and spill
data then lands on the Hyperdisk boot disk. VS-2067 benchmarked C4 and C4D
rather than these cheaper families for that reason: a comparison against n2d
would have changed the I/O path as well as the CPU. So do not propose N4 or
N4D as a drop-in replacement for an SSD-backed type. Treat them as untested
until a benchmark has sized the boot disk and its Hyperdisk throughput for
shuffle.

## Compare cluster configurations over repeated runs

Two identical runs of the same Hail job can differ by more than the
configuration change being measured. In VS-2055, two n1 runs of AnVIL 3K VDS
creation took 2h46m and 3h14m, and two n2d runs took 1h47m and 2h00m. Most of
the n1 spread was Spot preemption: the slower run lost 106 workers while all
200 were busy, against 2 in the faster one. The rest came from straggler
stages at the end of the job.

So a single run of each configuration does not settle a comparison. When
asked to evaluate one, ask for at least two runs per configuration and count
the preemptions in each, as described in "A Hail export from a wide table
finishes on the master alone". Compare the phase where the cluster is fully
allocated with a backlog pending, as well as the total. That phase isolates
per-core speed, while the tail mostly reflects the autoscaling policy. Treat a
difference as real when the worst run of one configuration still beats the
best run of the other.

When costing the runs, price everything a secondary worker carries at Spot
rates, including its local SSD. Spot local SSD is a separate SKU, "SSD backed
Local Storage attached to Spot Preemptible VMs", at about 60% of the on-demand
rate. Pricing it on demand overstated the SSD's share of the VS-2055 costs by
about 80%. Rates change, so look them up in the Cloud Billing Catalog API
rather than reusing figures from an earlier write-up.

## A Hail script's own imports must be shipped to the cluster

`run_in_hail_cluster.py` submits one script to Dataproc. Any GVS module that script
imports, such as `hail_gvs_util` or `vds_validation`, reaches the cluster only if the
WDL also passes it with `--secondary-script-path-list`, which becomes `--py-files`.
Leave one out and the job fails on the cluster with `ModuleNotFoundError: No module
named '<module>'`, after the cluster has been created. Every local check passes: the
module is in the Variants image and in `GetHailScripts`'s outputs, the unit tests
import it from the scripts directory, and `womtool validate` sees only a command
string.

So moving code into a shared module means updating every WDL whose script now
imports it, not just the scripts. In VS-1949 (#9381), `remove_samples_from_vds.py`
started importing `hail_gvs_util`, but `GvsRemoveSamplesFromVDS.wdl` was not changed.
No integration test runs that workflow, so it stayed broken for five months, until
VS-2023 ran it (fixed in VS-2062). To check, list each Hail script's imports of GVS
modules and compare them with the `--secondary-script-path-list` arguments in the
WDL that runs it:

    cd scripts/variantstore/scripts
    grep -nE '^\s*(from|import) (hail_gvs_util|vds_validation|import_gvs|import_gvs_ploidy|hail_gvs_import)\b' *.py

Allow for leading whitespace, as above: `hail_gvs_import.py` imports `import_gvs`
inside a function. The list is transitive, so `GvsCreateVDS` ships `import_gvs_ploidy`
because `import_gvs` imports it. `GvsCreateVDS` and `GvsMergeAndRescoreVDSes` ship
their modules correctly and are the examples to copy.
