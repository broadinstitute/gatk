import argparse
import ijson
import os
import subprocess
import sys
import tempfile
import time
from google.cloud import dataproc_v1 as dataproc
from logging import info


TINY_NUM_WORKERS = 2
TINY_MAX_SECONDARY = 5
DEFAULT_NUM_WORKERS = 2
DEFAULT_MAX_SECONDARY = 200

# Substrings identifying a Compute Engine capacity shortage. These are properties of a
# single zone, not of the region: the same request commonly succeeds in a sibling zone. By
# default Dataproc places a cluster with Auto Zone placement, which picks one zone and
# fails outright rather than moving on, so a stockout there is a hard workflow failure.
# Deliberately narrow -- the enclosing error code is UNAVAILABLE, which also covers
# transient conditions that retrying in a different zone would not help.
STOCKOUT_MARKERS = (
    'STOCKOUT',
    'does not have enough resources',
    'ZONE_RESOURCE_POOL_EXHAUSTED',
)

# gcloud failing on the client side, as distinct from the submitted job failing. The
# metadata server on the Cromwell VM occasionally returns 503 while refreshing
# credentials; gcloud then crashes and exits non-zero even though the Dataproc job it is
# streaming is still running perfectly well server-side. Treating that as job failure threw
# away a scan that was 47% of the way through a 119,189-partition aggregation, because the
# cluster was torn down immediately afterwards.
JOB_CLIENT_CRASH_MARKERS = (
    'gcloud crashed',
    'MetadataServerException',
    'Unable to fetch access token',
    'ServiceUnavailable',
    'HTTP Error 500',
    'HTTP Error 502',
    'HTTP Error 503',
    'HTTP Error 504',
    'Connection reset by peer',
    'Remote end closed connection',
)

# A client-side crash is recoverable by reattaching to the running job rather than
# resubmitting it. Metadata blips last seconds, so a handful of spaced attempts is ample.
JOB_REATTACH_ATTEMPTS = 5
JOB_REATTACH_DELAY_SECONDS = 30

# pip packages installed on every node at cluster creation. python-snappy is for Hail's
# compressed reads. google-cloud-storage is so that a script moving bulk bytes can do so
# directly: `hl.hadoop_open` reads 8 KB per JVM round trip and that buffer cannot be
# enlarged, which put a 1.3 GB copy at nearly two hours. See `_binary_openers` in
# vds_dropout_scan.py.
CLUSTER_PIP_PACKAGES = "python-snappy,google-cloud-storage"

# Tearing down a wide autoscaling cluster takes a while, and gcloud's default operation
# timeout is short enough that a large cluster can outlast it even when the delete succeeds.
CLUSTER_DELETE_TIMEOUT = '45m'

# Creates to attempt at each placement before moving to the next zone. More than one
# because the failures worth retrying are not all per-zone: an incomplete cluster can come
# from a node that lost a startup race rather than from a shortage, and rotating zones does
# nothing for that while simply trying again does. Two rather than more because a create
# that fails takes its full timeout to do so -- roughly 38 minutes for the race above -- so
# each extra attempt is expensive, and the second attempt is where nearly all of the value
# is.
CREATE_ATTEMPTS_PER_ZONE = 2

# Nodes that never joined the cluster. Named for what the message witnesses rather than
# for a cause, because it has been seen with two unrelated ones and the text is identical:
#
#   - a zone providing some but not all of the requested workers. Observed in us-central1-b
#     immediately after a genuine STOCKOUT in us-central1-a, with 1 of 4 workers up. Another
#     zone fixes this.
#   - a startup race with no capacity component at all. On 2026-09-24, cluster
#     vds-cluster-62a5e713-f743 had all three VMs created successfully -- the Compute Engine
#     audit log records no error on any insert -- but worker 0 began resolving the master's
#     hostname five seconds before the master's instance insert completed, cached an
#     unresolved address, and spent 36 minutes logging 'Address change detected' without
#     ever registering. Worker 1 started two seconds later, resolved the name, and
#     registered normally. Another zone fixes nothing here; simply trying again does.
#
# Dataproc blames firewall rules in both cases, and in both cases that is wrong: the second
# worker reached the namenode over exactly the path a VM-to-VM block would have severed.
# So the marker is treated as retryable but the log does not assert why.
INCOMPLETE_CLUSTER_MARKERS = (
    'Timed out waiting for',
    'minimum required datanodes',
)

# `Cannot start master` is the opening phrase of that same message, but on its own it says
# only that the master never came up, which a failed init action or a bad --packages install
# produces just as readily -- and identically in every zone.
#
# It stays retryable all the same, because the asymmetry runs that way. Retrying a failure
# that placement cannot fix costs one create attempt per zone and then reports the real
# error; declining to retry a capacity failure costs the whole run, and the run is an
# overnight job. What it should not do is announce itself as a capacity shortage, because
# that is the part that sends someone looking in the wrong place. So it is classified
# separately and the log says the cause is unknown.
UNEXPLAINED_MASTER_FAILURE_MARKERS = (
    'Cannot start master',
)


def autoscaling_policy_name(num_workers, max_secondary):
    """Return a policy name that encodes its configuration, e.g. gvs-spark-autoscaling-w2-s200."""
    return f"gvs-spark-autoscaling-w{num_workers}-s{max_secondary}"


def build_autoscaling_config(num_workers, max_secondary):
    """Build an autoscaling policy YAML string for the given worker counts."""
    return f"""\
workerConfig:
    minInstances: {num_workers}
    maxInstances: {num_workers}
secondaryWorkerConfig:
    maxInstances: {max_secondary}
basicAlgorithm:
    cooldownPeriod: 120s
    yarnConfig:
        scaleUpFactor: 0.2
        scaleDownFactor: 0.5
        gracefulDecommissionTimeout: 1200s
"""


def configure_logging():
    import logging
    import sys
    # https://stackoverflow.com/a/14058475
    root = logging.getLogger()
    root.setLevel(logging.INFO)
    handler = logging.StreamHandler(sys.stderr)
    handler.setLevel(logging.INFO)
    formatter = logging.Formatter('%(asctime)s - %(name)s - %(levelname)s - %(message)s')
    handler.setFormatter(formatter)
    root.addHandler(handler)


def unwrap(string):
    return " ".join(string.split())


def _autoscaling_policy_exists(policy_name, workspace_project, region):
    """Return True if the named autoscaling policy already exists in Dataproc."""
    describe_cmd = unwrap(f"""
        gcloud dataproc autoscaling-policies describe {policy_name}
          --project={workspace_project}
          --region={region}
          --quiet
    """)
    wait_status = os.popen(f"{describe_cmd} > /dev/null 2>&1").close()
    return wait_status is None  # None means exit code 0 (policy found)


def create_autoscaling_policy(use_tiny_dataproc_cluster, workspace_project, region,
                               num_primary_workers=DEFAULT_NUM_WORKERS,
                               max_secondary_workers=DEFAULT_MAX_SECONDARY):
    """Create a GVS Spark autoscaling policy in Dataproc if it does not already exist.

    When use_tiny_dataproc_cluster is True the policy is fixed at
    TINY_NUM_WORKERS primary / TINY_MAX_SECONDARY secondary workers (suitable
    for integration tests).  Otherwise the caller-supplied num_primary_workers
    and max_secondary_workers values are used.

    Policy names encode their configuration (e.g. gvs-spark-autoscaling-w2-s200)
    so that a policy with a given name is written at most once and never
    overwritten with different content.

    Returns a tuple of (policy_name, num_workers).
    """
    if use_tiny_dataproc_cluster:
        num_workers = TINY_NUM_WORKERS
        max_secondary = TINY_MAX_SECONDARY
    else:
        num_workers = num_primary_workers
        max_secondary = max_secondary_workers

    policy_name = autoscaling_policy_name(num_workers, max_secondary)

    if _autoscaling_policy_exists(policy_name, workspace_project, region):
        info(f"Autoscaling policy '{policy_name}' already exists, skipping creation.")
        return policy_name, num_workers

    info(f"Creating autoscaling policy '{policy_name}' "
         f"(primary workers: {num_workers}, max secondary workers: {max_secondary})...")

    config = build_autoscaling_config(num_workers, max_secondary)

    with tempfile.NamedTemporaryFile(mode='w', suffix='.yaml', delete=False) as f:
        f.write(config)
        yaml_path = f.name

    try:
        import_cmd = unwrap(f"""
            gcloud dataproc autoscaling-policies import {policy_name}
              --project={workspace_project}
              --source={yaml_path}
              --region={region}
              --quiet
        """)
        info(import_cmd)
        pipe = os.popen(import_cmd)
        info(pipe.read())
        wait_status = pipe.close()
        if wait_status:
            exit_code = os.waitstatus_to_exitcode(wait_status)
            raise RuntimeError(f"Unexpected exit code importing autoscaling policy: {exit_code}")
    finally:
        os.unlink(yaml_path)

    return policy_name, num_workers


def looks_like_stockout(output):
    """Whether command output indicates a zone ran out of capacity."""
    return any(marker in output for marker in STOCKOUT_MARKERS)


def looks_like_client_crash(output):
    """Whether output indicates gcloud itself failed, rather than the submitted job."""
    return any(marker in output for marker in JOB_CLIENT_CRASH_MARKERS)


def run_streaming(command):
    """Run a shell command, streaming its output through while also capturing it.

    Both halves matter. Streaming keeps Hail's progress visible in the Cromwell log as it
    happens, which is how a long aggregation is monitored at all. Capturing is what allows
    the caller to tell a gcloud client-side crash apart from a genuine job failure. The
    previous implementation used os.popen and discarded stdout, so neither was true of the
    stream it actually needed to inspect.

    Returns (exit_code, combined_output).
    """
    process = subprocess.Popen(
        command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        text=True, bufsize=1,
    )
    captured = []
    for line in process.stdout:
        # Straight to stderr, unbuffered, so progress appears as it is produced.
        sys.stderr.write(line)
        sys.stderr.flush()
        captured.append(line)
    process.stdout.close()
    return process.wait(), ''.join(captured)


def looks_like_incomplete_cluster(output):
    """Whether output indicates some requested nodes never joined the cluster."""
    return any(marker in output for marker in INCOMPLETE_CLUSTER_MARKERS)


def looks_like_unexplained_master_failure(output):
    """Whether the master failed to start without the message saying a shortage caused it.

    Only when nothing corroborates a capacity reading: the real partial-capacity error names
    the master too, and that one should be reported as what it is.
    """
    return (not looks_like_incomplete_cluster(output)
            and any(marker in output for marker in UNEXPLAINED_MASTER_FAILURE_MARKERS))


def retry_reason(output):
    """Why this failure is worth retrying in another zone, or None to fail fast.

    Returned as text rather than a boolean so the log records which failure was seen. The
    three differ in what they imply about a run that fails the same way in every zone, and
    that is the moment the distinction is worth having.
    """
    if looks_like_stockout(output):
        return 'the zone is out of capacity'
    if looks_like_incomplete_cluster(output):
        return ('not all requested nodes joined the cluster; this is a zone shortage or a '
                'transient startup race, and retrying settles which (Dataproc blames '
                'firewall rules here and is usually wrong -- if every attempt in every '
                'zone fails this way, check VM-to-VM firewall rules for real)')
    if looks_like_unexplained_master_failure(output):
        return ('the master did not start, and the message does not say why; retrying in '
                'case it is capacity, but an init action or a bad --packages install fails '
                'this way too and no zone will fix either -- if every zone fails the same '
                'way, read the cluster creation output above rather than treating this as '
                'a shortage')
    return None


def attempt_placements(candidate_zones, create_attempts_per_zone):
    """Expand the zone list into the sequence of placements to attempt, in order.

    Each zone appears create_attempts_per_zone times consecutively, so a zone is exhausted
    before the next is tried. That ordering matters: the two failure modes behind an
    incomplete cluster want opposite things, and trying again where we are costs nothing
    extra for a shortage (the next attempt fails and we move on) while being the only thing
    that helps a startup race.

    Always at least one entry per zone, so a caller passing 0 or a negative gets today's
    single attempt rather than no attempt at all.
    """
    per_zone = max(1, create_attempts_per_zone)
    return [zone for zone in candidate_zones for _ in range(per_zone)]


def zones_for_region(region, workspace_project):
    """List the zones of a region, for `--zones auto`.

    Derived from the region rather than hardcoded so this stays correct outside
    us-central1. On failure the caller falls back to Dataproc's own zone placement, since
    an inability to enumerate zones is not a reason to fail the workflow.
    """
    # The format and filter expressions are quoted because this runs through /bin/sh, where
    # the parentheses in value(name) are metacharacters. Unquoted they produce
    # `Syntax error: "(" unexpected`, the command never runs, and the caller silently falls
    # back to Dataproc's single-zone placement -- which is exactly the behavior --zones
    # exists to avoid.
    list_cmd = unwrap(f"""
        gcloud compute zones list
         --project={workspace_project}
         --filter='region:{region}'
         --format='value(name)'
         --quiet
    """)
    # stderr is folded in rather than discarded so a failure here is visible in the log.
    pipe = os.popen(list_cmd + " 2>&1")
    output = pipe.read()
    if pipe.close():
        info(f"Could not list zones in {region}; falling back to automatic zone placement. "
             f"Output: {output.strip()}")
        return []
    if not output.strip():
        info(f"No zones reported for {region}; falling back to automatic zone placement.")
        return []
    return sorted(zone.strip() for zone in output.split() if zone.strip())


def resolve_zones(zones, region, workspace_project):
    """Turn the --zones argument into an ordered list of zones to try.

    Empty means today's behavior: no --zone flag, and Dataproc places the cluster itself.
    """
    if not zones:
        return []
    if zones.strip().lower() == 'auto':
        return zones_for_region(region, workspace_project)
    return [zone.strip() for zone in zones.split(',') if zone.strip()]


def cluster_exists(cluster_name, region, workspace_project, account):
    """Whether the cluster is still present.

    Used to tell a delete that genuinely failed from one that succeeded while gcloud gave
    up waiting on the operation -- a real distinction for a wide cluster, and the difference
    between an orphan that bills and a false alarm.
    """
    describe_cmd = unwrap(f"""
        gcloud dataproc clusters describe {cluster_name}
          --project {workspace_project}
          --region {region}
          --account {account}
          --format='value(status.state)'
          --quiet
    """)
    pipe = os.popen(describe_cmd + " 2>/dev/null")
    output = pipe.read()
    return pipe.close() is None and bool(output.strip())


def delete_failed_cluster(cluster_name, region, workspace_project):
    """Best-effort teardown so the cluster name is free for the next attempt.

    A create that fails on capacity usually leaves the cluster behind in ERROR state, and
    without this the retry would fail with ALREADY_EXISTS instead of surfacing the real
    problem.
    """
    delete_cmd = unwrap(f"""
        gcloud dataproc clusters delete {cluster_name}
         --region={region}
         --project={workspace_project}
         --quiet
    """)
    info(f"Removing failed cluster '{cluster_name}'.")
    pipe = os.popen(delete_cmd + " 2>&1")
    output = pipe.read()
    if pipe.close():
        info(f"Nothing to remove, or removal failed (continuing anyway): {output.strip()}")


# Families that boot only from Hyperdisk, so the pd-ssd boot disk used for every other node is
# rejected. None of them accepts attached local SSDs either: where they have local SSD at all it
# comes built into a fixed "-lssd" shape.
HYPERDISK_ONLY_FAMILIES = ('c4', 'c4d', 'n4', 'n4d')


def secondary_worker_args(secondary_worker_machine_types, num_local_ssds):
    """gcloud flags giving the secondary workers machine types of their own.

    Returns '' when no types are given, so the secondary workers keep the worker machine type.
    Otherwise the types use Dataproc's flexible VM option, ranked in the order given, so a
    stockout of the first falls back to the next rather than leaving the cluster short. hailctl
    passes these flags through to gcloud unexamined, and does not need the types in its
    MACHINE_MEM table: it sizes Spark executors from the worker machine type, so a secondary
    type must have at least the worker type's YARN memory. A c4-highmem-8-lssd (58,888 MB)
    against an n2d-highmem-8 worker (58,288 MB) does (VS-2067).

    All the types share one disk configuration, so they must agree on it:
      * Hyperdisk-only families (HYPERDISK_ONLY_FAMILIES) boot from hyperdisk-balanced, the rest
        from pd-ssd as elsewhere in this script.
      * An "-lssd" shape carries its own local SSD, which Dataproc mounts and gives to YARN
        without being asked. Requesting more attaches SCSI disks, which these shapes reject, so
        the count is 0. A Hyperdisk-only family without "-lssd" has no local SSD to give, so its
        count is 0 too. Any other type takes num_local_ssds, like the primary workers.
    """
    types = [t.strip() for t in (secondary_worker_machine_types or '').split(',') if t.strip()]
    if not types:
        return ''

    def disk_config(machine_type):
        hyperdisk_only = machine_type.split('-')[0] in HYPERDISK_ONLY_FAMILIES
        boot_disk_type = 'hyperdisk-balanced' if hyperdisk_only else 'pd-ssd'
        if machine_type.endswith('-lssd') or hyperdisk_only:
            local_ssds = 0
        else:
            local_ssds = num_local_ssds
        return boot_disk_type, local_ssds

    configs = {disk_config(t) for t in types}
    if len(configs) > 1:
        raise ValueError(
            f"Secondary worker machine types {', '.join(types)} need different disk "
            f"configurations (boot disk type, local SSD count), but Dataproc gives all secondary "
            f"workers one. List types from the same group: Hyperdisk-only families "
            f"({', '.join(HYPERDISK_ONLY_FAMILIES)}) with the same local SSD arrangement, or "
            f"other families only.")
    boot_disk_type, local_ssds = configs.pop()

    ranked = ' '.join(f'--secondary-worker-machine-types=type={t},rank={rank}'
                      for rank, t in enumerate(types))
    return (f'{ranked} --secondary-worker-boot-disk-type={boot_disk_type} '
            f'--num-secondary-worker-local-ssds={local_ssds}')


def run_in_cluster(cluster_name, account, worker_machine_type, master_machine_type, region, use_tiny_dataproc_cluster, workspace_project,
                   script_path, secondary_script_path_list, script_arguments_json_path, leave_cluster_running_at_end, cluster_max_idle_minutes, cluster_max_age_minutes, master_memory_fraction,
                   num_primary_workers=DEFAULT_NUM_WORKERS, max_secondary_workers=DEFAULT_MAX_SECONDARY,
                   zones=None, num_local_ssds=1, num_master_local_ssds=None,
                   create_attempts_per_zone=CREATE_ATTEMPTS_PER_ZONE,
                   secondary_worker_machine_types=None):

    # Before anything is created, so that a bad combination fails without leaving a policy behind.
    secondary_args = secondary_worker_args(secondary_worker_machine_types, num_local_ssds)

    # The master gets its own count because Compute Engine's valid local SSD counts depend on
    # machine family and vCPU count, so a count that suits the workers can be invalid for the
    # master. N2D machines with 32 or 48 vCPUs reject 1 (allowed: 0, 2, 4, 8, 16, 24), which
    # made an n2d-highmem-32 master fail to create alongside n2d-highmem-8 workers (VS-2055);
    # larger N2D machines, and N2 machines from 12 vCPUs, need more still.
    # Left unset, the master follows the workers except that 1 becomes 2: that makes the default
    # n2d-highmem-32 master valid, and n1-highmem-32 accepts 2 as well. Other N2 or N2D masters
    # (n2-highmem-32 needs at least 4) must set the count explicitly. An explicit 0 for the
    # workers still gives the master 0, so dropping SSDs to widen the usable zones keeps working.
    if num_master_local_ssds is not None:
        master_local_ssds = num_master_local_ssds
    else:
        master_local_ssds = 2 if num_local_ssds == 1 else num_local_ssds

    cluster_max_idle_arg = f"--max-idle {cluster_max_idle_minutes}m" if cluster_max_idle_minutes else ""
    cluster_max_age_arg = f"--max-age {cluster_max_age_minutes}m" if cluster_max_age_minutes else ""

    try:
        autoscaling_policy, num_workers = create_autoscaling_policy(use_tiny_dataproc_cluster, workspace_project, region,
                                                                     num_primary_workers=num_primary_workers,
                                                                     max_secondary_workers=max_secondary_workers)

        # An empty list means Dataproc's own placement, i.e. no --zone flag.
        candidate_zones = resolve_zones(zones, region, workspace_project) or [None]

        # Each zone is attempted create_attempts_per_zone times before the next is tried,
        # so the retry budget covers both axes: a shortage moves on once the zone is spent,
        # and a transient failure gets another go where it is. Without --zones this is what
        # makes a retry possible at all -- the list is then a single placement, and before
        # this it meant a single attempt.
        attempt_zones = attempt_placements(candidate_zones, create_attempts_per_zone)
        if len(attempt_zones) > 1:
            info(f"Will make up to {len(attempt_zones)} create attempt(s), "
                 f"{max(1, create_attempts_per_zone)} per zone, across "
                 f"{len(candidate_zones)} zone(s): "
                 f"{', '.join(str(zone) for zone in candidate_zones)}")

        for index, zone in enumerate(attempt_zones):
            zone_arg = f"--zone {zone}" if zone else ""
            placement = f"zone {zone}" if zone else "an automatically placed zone"

            cluster_start_cmd = unwrap(f"""

            hailctl dataproc start 
             --autoscaling-policy={autoscaling_policy}
             --num-workers {num_workers}
             --worker-machine-type {worker_machine_type}
             --master-machine-type {master_machine_type}
             --master-memory-fraction {master_memory_fraction}
             --enable-component-gateway
             --region {region}
             {zone_arg}
             --project {workspace_project}
             --service-account {account}
             {cluster_max_idle_arg}
             {cluster_max_age_arg}
             --num-master-local-ssds {master_local_ssds}
             --num-worker-local-ssds {num_local_ssds} 
             --master-boot-disk-type=pd-ssd
             --worker-boot-disk-type=pd-ssd
             {secondary_args}
             --subnet=projects/{workspace_project}/regions/{region}/subnetworks/subnetwork
             --properties=dataproc:dataproc.monitoring.stackdriver.enable=true,dataproc:dataproc.logging.stackdriver.enable=true,core:fs.gs.outputstream.sync.min.interval=5
             --packages={CLUSTER_PIP_PACKAGES}
             {cluster_name}
             
            """)

            info(f"Starting cluster '{cluster_name}' in {placement}...")
            info(cluster_start_cmd)
            # stderr is folded into stdout because gcloud reports capacity failures there,
            # and the retry decision depends on reading them.
            pipe = os.popen(cluster_start_cmd + " 2>&1")
            output = pipe.read()
            info(output)
            wait_status = pipe.close()
            if not wait_status:
                break

            exit_code = os.waitstatus_to_exitcode(wait_status)
            more_attempts_to_try = index + 1 < len(attempt_zones)
            reason = retry_reason(output)
            retrying = more_attempts_to_try and reason is not None

            # Always tear down after a failed create, whether or not another zone will be
            # tried. A cluster that fails to create is left behind in ERROR state with its
            # VMs running: it bills, and it holds regional CPU quota that the next attempt
            # -- or an unrelated cluster in the same project -- then cannot get.
            delete_failed_cluster(cluster_name, region, workspace_project)

            # Log the classification whenever there is one, not only when it leads to a
            # retry. Without --zones there is a single attempt, and that is exactly the
            # case where the reading is most needed: the raw gcloud output blames firewall
            # rules for a partial-provisioning timeout, and this line is what contradicts
            # it. Suppressing it on the no-retry path left the misleading message as the
            # only explanation on offer.
            if reason is not None:
                info(f"Cluster creation failed in {placement}: {reason}.")
            if retrying:
                next_zone = attempt_zones[index + 1]
                where = ('the same placement' if next_zone == zone
                         else f"{next_zone}")
                info(f"Retrying in {where} "
                     f"(attempt {index + 2} of {len(attempt_zones)}).")
                continue
            raise RuntimeError(f"Unexpected exit code from cluster creation: {exit_code}")

        run_in_existing_cluster(cluster_name, account, region, workspace_project,
                        script_path, secondary_script_path_list, script_arguments_json_path, leave_cluster_running_at_end)

    except Exception:
        raise

def run_in_existing_cluster(cluster_name, account, region, workspace_project,
                   script_path, secondary_script_path_list, script_arguments_json_path, leave_cluster_running_at_end):

    try:
        cluster_client = dataproc.ClusterControllerClient(
            client_options={"api_endpoint": f"{region}-dataproc.googleapis.com:443"}
        )

        # prepare custom arguments
        # the following says `--py-files` is supposed to be a comma separated list
        # https://fig.io/manual/gcloud/dataproc/jobs/submit/pyspark
        secondary_script_path_arg = f'--py-files {",".join(secondary_script_path_list)}' if secondary_script_path_list else ''
        with open(script_arguments_json_path, 'r') as input_file:
            items = ijson.items(input_file, '', use_float=True)
            arguments = items.__next__();
            custom_script_args = [f"--{key} {arguments.get(key)}" for key in arguments.keys()]

        found_cluster = False
        for cluster in cluster_client.list_clusters(request={"project_id": workspace_project, "region": region}):
            if cluster.cluster_name == cluster_name:
                found_cluster = True
                info("Found cluster: " + cluster_name)

                # An explicit id is what makes reattachment possible: without one, a
                # client-side gcloud crash leaves a running job we cannot name.
                job_id = f"{cluster_name}-job"

                submit_cmd = unwrap(f"""

                gcloud dataproc jobs submit pyspark {script_path}
                 {secondary_script_path_arg}
                 --id={job_id}
                 --cluster={cluster_name}
                 --project {workspace_project}
                 --region={region}
                 --account {account}
                 --driver-log-levels root=WARN
                 --
                 {' '.join(custom_script_args)}
                """)

                wait_cmd = unwrap(f"""

                gcloud dataproc jobs wait {job_id}
                 --project {workspace_project}
                 --region={region}
                 --account {account}
                """)

                info("Running: " + submit_cmd)
                info(f"Job id is {job_id}. If this workflow dies while the job is still "
                     f"running, reattach with: {wait_cmd}")

                for attempt in range(JOB_REATTACH_ATTEMPTS):
                    if attempt == 0:
                        exit_code, output = run_streaming(submit_cmd)
                    else:
                        info(f"Reattaching to job {job_id} "
                             f"(attempt {attempt + 1} of {JOB_REATTACH_ATTEMPTS})...")
                        exit_code, output = run_streaming(wait_cmd)

                    if exit_code == 0:
                        break

                    last_attempt = attempt + 1 >= JOB_REATTACH_ATTEMPTS
                    if not looks_like_client_crash(output):
                        raise RuntimeError(
                            f"Unexpected exit code running submitted job: {exit_code}")
                    if last_attempt:
                        raise RuntimeError(
                            f"gcloud kept failing on the client side after "
                            f"{JOB_REATTACH_ATTEMPTS} attempts. Job {job_id} may still be "
                            f"running; check with `gcloud dataproc jobs describe {job_id} "
                            f"--region={region} --project {workspace_project}` before "
                            f"resubmitting.")
                    # The job is almost certainly still running: gcloud failed to talk to
                    # the metadata server, not to Dataproc. Reattach rather than resubmit.
                    info(f"gcloud failed on the client side, not the job itself. Waiting "
                         f"{JOB_REATTACH_DELAY_SECONDS}s before reattaching to {job_id}.")
                    time.sleep(JOB_REATTACH_DELAY_SECONDS)
                break
        if not found_cluster:
            raise RuntimeError(f"Unable to find cluster: {cluster_name}")
    except Exception:
        raise

    finally:
        if leave_cluster_running_at_end:
            info(f"Leaving cluster {cluster_name} running as `leave_cluster_running_at_end` option is True.")
        else:
            info(f'Stopping cluster: {cluster_name}')
            delete_cmd = unwrap(f"""

                gcloud dataproc clusters delete
                  --project {workspace_project}
                  --region {region}
                  --account {account}
                  --timeout={CLUSTER_DELETE_TIMEOUT}
                  --quiet
                  {cluster_name}

            """)

            exit_code, _ = run_streaming(delete_cmd)
            if exit_code:
                # Never raise from here. Deleting the cluster is cleanup, not the
                # deliverable: raising failed workflows whose expensive work had already
                # succeeded, and because this is a finally block it would also replace any
                # exception from the try -- reporting a teardown timeout while discarding
                # the real reason the job failed.
                if cluster_exists(cluster_name, region, workspace_project, account):
                    info(f"ERROR: cluster {cluster_name} could not be deleted and is still "
                         f"present, so it is still billing. Delete it with:{delete_cmd}")
                else:
                    info(f"Cluster {cluster_name} is gone. The delete succeeded and gcloud "
                         f"merely stopped waiting on the operation (exit {exit_code}); "
                         f"tearing down a wide cluster can outlast its own timeout.")


if __name__ == "__main__":
    configure_logging()

    parser = argparse.ArgumentParser(allow_abbrev=False,
                                     description='Get workspace information')

    parser.add_argument('--cluster-name', type=str, required=True, help='Name of the Hail cluster')
    parser.add_argument('--account', type=str, help='GCP account name')
    # n2d replaced n1 as the default in VS-2055: on AnVIL 3K VDS creation it was about 37% faster
    # and 31% cheaper. hailctl must know the family (its MACHINE_MEM table), and the master's
    # local SSD count must be valid for its shape; see --num-master-local-ssds.
    parser.add_argument('--worker-machine-type', type=str, required=False, default="n2d-highmem-8",
                        help='Dataproc cluster worker machine type')
    parser.add_argument('--master-machine-type', type=str, required=False, default="n2d-highmem-32",
                        help='Dataproc cluster master machine type')
    parser.add_argument('--master-memory-fraction', type=float, default=0.8, help='Dataproc master memory fraction')
    parser.add_argument('--region', type=str, required=True, help='GCS region')
    parser.add_argument('--use-tiny-dataproc-cluster', action='store_true', default=False,
                        help='Use a small autoscaling configuration suited for integration tests rather than '
                             'the default large configuration suited for production callsets.')
    parser.add_argument('--workspace-project', type=str, required=True, help='GCP project for the Dataproc cluster')
    parser.add_argument('--script-path', type=str, required=True, help='Path to script to run in Hail cluster')
    parser.add_argument('--secondary-script-path-list', type=str, required=False, action="append", default=[],
                        help='List of paths to secondary scripts to run in Hail cluster')
    parser.add_argument('--script-arguments-json-path', type=str, required=True,
                        help='JSON file of arguments for script')
    parser.add_argument('--leave-cluster-running-at-end', action="store_true", default=False)
    parser.add_argument('--cluster-max-idle-minutes', type=int, help='Maximum idle time of cluster in minutes')
    parser.add_argument('--cluster-max-age-minutes', type=int, help='Maximum age of cluster in minutes')
    parser.add_argument('--num-primary-workers', type=int, default=DEFAULT_NUM_WORKERS,
                        help=f'Number of primary workers for the non-tiny autoscaling policy (default: {DEFAULT_NUM_WORKERS}). '
                             f'Ignored when --use-tiny-dataproc-cluster is set.')
    parser.add_argument('--max-secondary-workers', type=int, default=DEFAULT_MAX_SECONDARY,
                        help=f'Maximum number of secondary workers for the non-tiny autoscaling policy (default: {DEFAULT_MAX_SECONDARY}). '
                             f'Ignored when --use-tiny-dataproc-cluster is set.')
    parser.add_argument('--zones', type=str, required=False, default=None,
                        help='Comma-separated zones to try in order when creating the '
                             'cluster, or "auto" to use every zone in --region. A Compute '
                             'Engine stockout is a per-zone condition, so a create that '
                             'fails for capacity is retried in the next zone. Omit to keep '
                             "Dataproc's own placement, which picks one zone and does not "
                             'retry.')
    parser.add_argument('--create-attempts-per-zone', type=int,
                        default=CREATE_ATTEMPTS_PER_ZONE,
                        help='Create attempts to make at each placement before moving to '
                             'the next zone. Retries cover failures a different zone would '
                             'not fix, such as a node losing a startup race, so this is '
                             'useful even without --zones. Set to 1 to disable retrying at '
                             f'a placement. Default: {CREATE_ATTEMPTS_PER_ZONE}.')
    parser.add_argument('--num-local-ssds', type=int, required=False, default=1,
                        help='Local SSDs attached to the master and to each worker. Local '
                             'SSD availability is zone-specific and a common stockout '
                             'cause, so a workload that does not spill shuffle to disk can '
                             'set 0 to widen the usable zones. Defaults to 1.')
    parser.add_argument('--num-master-local-ssds', type=int, required=False, default=None,
                        help='Local SSDs attached to the master, overriding --num-local-ssds '
                             'for the master only. Needed when the master machine type does '
                             'not accept the worker count: N2D machines with 32 or 48 vCPUs '
                             'reject 1 and accept 0, 2, 4, 8, 16 or 24, and larger N2D and '
                             'most N2 shapes need more (n2-highmem-32 needs at least 4). '
                             'Defaults to the value of --num-local-ssds, except that 1 becomes '
                             '2 so that the default n2d-highmem-32 master is valid; any other '
                             'N2 or N2D master should set this explicitly.')
    parser.add_argument('--secondary-worker-machine-types', type=str, required=False, default=None,
                        help='Comma-separated machine types for the secondary workers, in order '
                             'of preference; Dataproc falls back to a later type when an '
                             'earlier one is stocked out. Omit to give secondary workers the '
                             'worker machine type. Secondary workers are Spot, and on-demand '
                             'capacity for newer families can be scarce while Spot is not: in '
                             'VS-2067 on-demand "-lssd" C4 and C4D were stocked out in '
                             'us-central1-c, the one zone tried, while Spot C4 secondaries '
                             'came up there every time. Use the '
                             '"-lssd" shape of a C4 or C4D type to get local SSD; N4 and N4D '
                             'have no local SSD in any shape. Each type needs at least the YARN memory of the worker '
                             'machine type, since Spark executors are sized from that.')

    args = parser.parse_args()

    run_in_cluster(cluster_name=args.cluster_name,
                   account=args.account,
                   master_machine_type=args.master_machine_type,
                   worker_machine_type=args.worker_machine_type,
                   region=args.region,
                   use_tiny_dataproc_cluster=args.use_tiny_dataproc_cluster,
                   workspace_project=args.workspace_project,
                   script_path=args.script_path,
                   secondary_script_path_list=args.secondary_script_path_list,
                   script_arguments_json_path=args.script_arguments_json_path,
                   leave_cluster_running_at_end=args.leave_cluster_running_at_end,
                   cluster_max_idle_minutes=args.cluster_max_idle_minutes,
                   cluster_max_age_minutes=args.cluster_max_age_minutes,
                   master_memory_fraction=args.master_memory_fraction,
                   num_primary_workers=args.num_primary_workers,
                   max_secondary_workers=args.max_secondary_workers,
                   zones=args.zones,
                   create_attempts_per_zone=args.create_attempts_per_zone,
                   num_local_ssds=args.num_local_ssds,
                   num_master_local_ssds=args.num_master_local_ssds,
                   secondary_worker_machine_types=args.secondary_worker_machine_types,
                   )
