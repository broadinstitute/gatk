---
name: gvs-code-review
description: Use when reviewing or re-reviewing a GVS branch, pull request or diff in this repository.
---

# Code review in GVS

## Do the review inline — do not use the `code-review` skill

When asked to review a branch, PR, or diff, read the diff and write the review
directly in the conversation, following the conventions in this section. Do not
invoke the `code-review` skill, and do not otherwise fork the review into a
subagent.

The skill is packaged to run forked, and what comes back does not follow the
conventions below: it leads with findings instead of an `## Action items`
section, and it does not produce the durable write-up under
`~/claude-artifacts/<project>/`. Restructuring its output afterwards costs more
than doing the review inline from the start.

A forked reviewer also cannot see the context already gathered in the
conversation — the established base ref, the diff, the surrounding files — so it
re-derives them, and its supporting claims still have to be checked against the
repo before they can be reported. A forked reviewer's findings can be sound
individually yet rest on a partial survey of the repo — correctly citing one
call site that does X while missing another that does the opposite and changes
the conclusion.

Whoever writes the review — inline or otherwise — verify each finding's
supporting claims against the repo, and reproduce a finding directly where that
is cheap, before reporting it.

## Lead with action items

A code review write-up opens with an `## Action items` section, before the scope
summary and before the findings themselves. It lists what should actually be
done, each entry pointing at the numbered finding that justifies it.

Order that list by what the PR's author can act on directly, not by strict
execution order. Their own work comes first, with the discretionary line closing
that group. Anything the branch merely runs into — pre-existing debt, a problem
in files the PR does not touch, something needing a team decision or
coordination with another branch — goes in a separate group afterward, under a
heading that says so, introduced by a sentence establishing provenance: that it
was not introduced by this branch and has not come up before, so it is something
for the team to discuss. Frame that as a shared next step, not as a limit on the
author's authority — "so we should discuss these as a team" rather than "this is
not the author's to decide".

Write those cross-cutting entries to be comprehensible cold. The author has not
been part of the conversation that produced them, so lead with the symptom and
arrive at the proposed remedy; an entry that opens with the remedy reads as an
unexplained directive. "The validation only runs on the non-Parquet ingest path,
which is not what production uses" works where "relocate the non-Parquet
coverage" does not.

When one action genuinely gates another, say so inline in the entries affected
rather than reordering the list to express it — ordering for the reader and
recording a dependency are separate jobs, and the dependency note costs a
clause.

Every finding must be accounted for in that list, including the ones needing no
work — group those into a short "discretionary" line rather than dropping them,
so nothing looks accidentally omitted.

The rationale, evidence, and reproduction detail stay in the numbered findings
below. Do not put a duplicate ordered list at the end of the document.

Both lists are numbered, so keep the two vocabularies distinct: the entries in
`## Action items` are "action N" and the write-ups below are "finding N". Never
call either one "item N" — a reference like "(item 4)" inside action item 1 is
ambiguous between the two sequences, and the reader has no way to tell which is
meant. Label the write-ups with a `## Findings` heading so the second sequence is
visibly its own list.

List only what the author needs to act on or decide. Do not add a "Not findings"
section for things that were checked and found sound.

## Development scaffolding is not a review finding

Do not report temporary "point this at my feature branch so I can test it"
changes as code review findings. The most common example is adding a feature
branch name to the `branches:` filters in `.dockstore.yml` — Dockstore will not
expose a workflow for a branch that is not registered, so this edit is a
prerequisite for testing any WDL change on a branch, not an oversight.
Developers are reliable about removing these before merge, and a leftover
registration is harmless: it makes a stale branch visible in Dockstore and
nothing more.

This exclusion covers branch- and tag-registration scaffolding only. It does
**not** extend to a reference that will actually break or mislead at runtime
once merged, which remains a legitimate (and usually serious) finding:

- a Docker image tag — `variants_docker`, `gatk_docker`, etc. in `GvsUtils.wdl`'s
  `GetToolVersions` — left pointing at a personal, unpublished, or stale image
  (see the Variants Docker Image section of AGENTS.md: a new or edited script under
  `scripts/variantstore/scripts/` does not reach a running workflow until the
  image is rebuilt and the tag is updated);
- a hardcoded project, dataset, or GCS path pointing at a developer's scratch
  resources in a code path that production runs;
- a `git_branch_or_tag` default left set to the feature branch.

The distinction is whether the leftover changes what a merged workflow does. If
it only affects what is visible or runnable on the developer's own branch, leave
it alone.

## Re-reviewing a branch starts with the previous rounds

A second or third review of the same branch is mostly triage, not fresh
reading. Before looking at the diff, read the earlier write-ups in
`~/claude-artifacts/<project>/` and classify every action item they raised as
resolved, partially resolved, or open — checking each against the current tree
rather than against what the PR body or the commit messages claim.

Most of a later round's value is in that classification. Fixes between rounds
are often partial: one of two related comments corrected, one recovery path
closed but not the other, a doc updated in one place but not where operators
actually read it. "Partially resolved" is frequently the accurate verdict.
Starting from the diff alone re-derives the open items as if they were new and
silently drops the half-done ones.

So say which earlier action each finding descends from, and add a
`## Resolved since round N` section crediting what landed. The author needs to
see their fixes were noticed, and the next round needs the running tally.

Re-check the findings an earlier round left standing, too: one may have become
moot rather than fixed — for example, a cost concern about code that turns out
to be gated off by a default nobody sets. Record a moot finding as moot, or the
next round raises it again.

Check that CI has run on the commits since the last round. GitHub runs no
`pull_request` workflow on a PR that conflicts with its base, and it shows no
failure for the skipped runs. The PR keeps the green checks of the last commit
that ran, and the only sign is that later commits have no runs. In VS-2058,
VS-2055 landed on `ah_var_store` mid-review, and nine commits, including the
Java changes that fixed round 1's findings, went untested in CI. So compare
`gh pr view <n> --json mergeable` and the head SHA of the latest
`gh run list --branch <branch>` run against the branch head before trusting
the checks.

Check, too, whether the earlier write-ups were ever posted to the PR. If a round
was not, its findings have not reached the author, so an unaddressed finding is
unseen rather than declined. The new write-up must then stand alone: carry each
finding's full rationale and evidence, do not refer to the unposted round, and
do not credit fixes made in response to other reviewers such as review bots
(VS-2022).

## Read a failing CI log before attributing the failure to the PR

The GATK CI service account no longer exists, so every CI job that uses it
to reach GCS now fails, whatever the PR changed. A red
check therefore says nothing about the change until its log has been read.
In PR #9614, which changed only Markdown, `cloud build and test` failed 110
tests this way.

`gh run view --log-failed` returns nothing until the whole run finishes. The
job endpoint returns one job's log as soon as that job is done. The job id is
the last part of the job URL in `gh pr checks`:

    gh api repos/broadinstitute/gatk/actions/jobs/<job id>/logs > job.log
    grep -c 'account not found' job.log
    grep ' FAILED$' job.log

Do not just grep the log for `error`. The checkout step lists every remote
branch, and enough branch names contain "error" or "failure" to bury the real
matches.

Counting `account not found` does not settle it either: every job matches,
clean ones included, because the step that uploads test reports to GCS
fails the same way. Read the build's own verdict first. A job that reports
`BUILD SUCCESSFUL` and then fails in the `gsutil cp ... build/reports/tests`
step ran every test green, and only the upload failed. In round 2 of the
PR #9614 review, five of seven failing jobs were that kind. Only a job that
reports `BUILD FAILED` has failed tests to classify.

Most failures read `invalid_grant: Invalid grant: account not found`. Some
GCS tests report the same cause in their own words: `CouldNotReadInputFile`
on a `storage.googleapis.com` URL (`PrintReadsIntegrationTest.testHttpPaths`),
or `UnableToCreateGenomicsDBWorkspace` on a `gs://` path, because GenomicsDB's
native code does its own GCS access. The account does not explain a failed
test that never touches cloud storage, so read that one as a real failure.
In the write-up, say in one sentence whether the account explains every
failure. Do not list the failures.
