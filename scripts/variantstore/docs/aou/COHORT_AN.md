# Computing AC, AN and AF for a cohort: usage guide

This guide is for developers who need allele count (AC), allele number (AN) and allele frequency (AF) for an arbitrary cohort of participants at a set of VIDs. The first section works through the main use case from start to finish: one cohort of any size, up to the whole callset, and up to 50 VIDs. The sections after it are reference material for other uses, such as much longer VID lists. Replace `<project>`, `<dataset>`, `<prefix>` and `<participant mapping>` below with the values given to you for the callset.

## AC, AN and AF for one cohort and up to 50 VIDs

### What you send

One query, with two named parameters:

| Parameter         | Type            | Value                                                              |
|-------------------|-----------------|--------------------------------------------------------------------|
| `@person_ids_csv` | `STRING`        | the cohort's person IDs, joined with commas: `1000001,1000002,...` |
| `@vids`           | `ARRAY<STRING>` | the VIDs, such as `1-668638-G-GA` or `X-50000123-C-T`              |

The cohort goes in as one comma-separated string, not as an array, because of its size. An array parameter of 267,831 IDs worked in our tests, but one of 535,662 IDs made the request too large for BigQuery to accept. As a string, 600,000 seven-digit IDs make a request of under 5 MB, which worked.

### The query

Send this text unchanged apart from the placeholders. It is a script of two statements, and the rows of the second are the result.

```sql
DECLARE locations ARRAY<INT64> DEFAULT `<project>.<dataset>.<prefix>_lookup_locations`(@vids);

WITH cohort AS (
    SELECT DISTINCT CAST(id AS INT64) AS person_id FROM UNNEST(SPLIT(@person_ids_csv)) AS id
),
cohort_ac AS (
    SELECT m.vid, SUM(z.alleles) AS ac
    FROM `<project>.<dataset>.<participant mapping>_base` AS m,
         UNNEST([STRUCT(m.het_ids AS ids, 1 AS alleles), STRUCT(m.hom_ids, 2), STRUCT(m.hemi_ids, 1)]) AS z,
         UNNEST(z.ids) AS person_id
    JOIN cohort USING (person_id)
    WHERE m.vid IN UNNEST(@vids)
    GROUP BY m.vid
)
SELECT a.vid, a.cohort_size, IFNULL(c.ac, 0) AS ac, a.an, SAFE_DIVIDE(IFNULL(c.ac, 0), a.an) AS af
FROM `<project>.<dataset>.<prefix>_cohort_an`(
    ARRAY(SELECT id FROM UNNEST(SPLIT(@person_ids_csv)) AS id), @vids, locations) AS a
LEFT JOIN cohort_ac AS c USING (vid);
```

### Running it

With the BigQuery Python client:

```python
from google.cloud import bigquery

client = bigquery.Client(project='<project to bill>')
job = client.query(QUERY, job_config=bigquery.QueryJobConfig(
    query_parameters=[
        bigquery.ScalarQueryParameter('person_ids_csv', 'STRING', ','.join(str(p) for p in person_ids)),
        bigquery.ArrayQueryParameter('vids', 'STRING', vids),
    ],
    maximum_bytes_billed=<byte limit>))
rows = [dict(row) for row in job.result()]
```

Other client libraries and the REST API take the same two named parameters. Set a byte limit on every request, at least until you know what the query costs on the real tables: see "What has been measured" below.

### What you get back

One row per distinct VID you sent, in no particular order:

| Column        | Meaning                                                                  |
|---------------|--------------------------------------------------------------------------|
| `vid`         | the VID                                                                  |
| `cohort_size` | how many of the IDs you sent are participants in the callset             |
| `ac`          | the number of copies of the VID's alternate allele carried by the cohort |
| `an`          | the number of called alleles in the cohort at the VID                    |
| `af`          | `ac / an`                                                                |

- **Check `cohort_size`.** An ID that is not in the callset is ignored without an error, so compare `cohort_size` with the number of IDs you sent. It is the same on every row.
- **`an` counts only participants with a call at the VID's site.** A participant with a no-call there adds nothing. A called participant adds 2, except on chrX and chrY outside the pseudoautosomal regions, where a participant adds 1 or 2 according to their ploidy there. For the whole callset as the cohort, `an` and `ac` equal `gvs_all_an` and `gvs_all_ac` in the VAT, with the exception in the last bullet.
- **`ac` is 0** when nobody in the cohort carries the allele.
- **`an` is 0, and `af` is NULL,** when nobody in the cohort has a call at the site.
- **`an` and `af` can be NULL** for a VID for which the callset has no AN. This is rare. It happens for an indel that was not left-aligned in the input data and whose left-aligned position is at a filtered site or has no data. `ac` can still be above 0 for such a VID.
- **A VID that is not in the VAT is not rejected.** A VID with a wrong allele at a real variant position comes back with that position's `an` and an `ac` of 0. So take your VIDs from the VAT.
- **For an indel that was not left-aligned in the input data,** `ac` and `an` count every representation of the variant. They are consistent with each other, but for the whole callset they can differ from the VAT's `gvs_all_ac` and `gvs_all_an`, which describe only one representation.

### Rules that keep it correct and cheap

1. **Keep the `DECLARE locations` statement and pass `locations` as written.** It is what lets BigQuery read only the parts of the AN table that the VIDs need. If you call `<prefix>_lookup_locations` inline as the third argument, or pass NULL, the answer is the same but the query reads the whole table.
2. **Pass the VIDs as the `@vids` parameter.** A parameter or a literal list lets BigQuery read only the matching parts of the participant mapping table. A subquery or a join in its place reads the whole table, and that table's columns are large.
3. **Use the same `@vids` in all three places.** `an` is NULL for any VID that was not in the list `locations` was computed from.
4. **Send only integer IDs, and at least one.** A value in `@person_ids_csv` that is not an integer, including the empty string, fails the query with a cast error.
5. **Use the tables you were given together.** The participant mapping table and the AN tables must come from the same version of the callset. Then everyone counted in `ac` is also counted in `an`, and `ac` cannot exceed `an`.

This query is fine as it stands for more than 50 VIDs, up to about 2,000. Beyond that, see "Longer VID lists" below.

## Reference

### Where the numbers come from

AN comes from two BigQuery functions that the `GvsCreateNoCallSetsFromVDS` workflow builds:

| Function                                                   | Returns                                                        |
|------------------------------------------------------------|----------------------------------------------------------------|
| `<prefix>_lookup_locations(vids)`                          | `ARRAY<INT64>`: the locations whose data the VIDs need, sorted |
| `<prefix>_cohort_an(sample_names, vids, lookup_locations)` | a table with one row per distinct VID: `vid, cohort_size, an`  |

`sample_names` is `ARRAY<STRING>`. In the callset a participant's sample name is their person ID as a string, which is why the query above passes the split string directly.

AC comes from `<participant mapping>_base`, which the `GvsCreateParticipantMappingFromVDS` workflow builds. It has one row per VID, with three `ARRAY<INT64>` columns of person IDs: `het_ids`, `hom_ids` and `hemi_ids`. A person is in at most one of the three for a VID. AC is the number of cohort members in `het_ids`, plus twice the number in `hom_ids`, plus the number in `hemi_ids`. A VID with no row in that table has no carriers. Do not use a participant mapping table from before that workflow: those list carriers whose genotypes fail the callset's filters.

### AN alone, from a SQL script

When the cohort and the VIDs are in tables, the functions can be called without parameters. The locations must still be in a variable:

```sql
DECLARE locations ARRAY<INT64> DEFAULT `<project>.<dataset>.<prefix>_lookup_locations`(
    (SELECT ARRAY_AGG(vid) FROM `<your vid table>` WHERE <one region>));

SELECT *
FROM `<project>.<dataset>.<prefix>_cohort_an`(
    (SELECT ARRAY_AGG(CAST(sample_name AS STRING)) FROM `<your cohort table>`),
    (SELECT ARRAY_AGG(vid) FROM `<your vid table>` WHERE <one region>),
    locations);
```

### Longer VID lists

1. **Keep the VIDs of one call close together.** A call with more than 2,000 locations reads everything between its first and last location. A list that spans a chromosome reads the chromosome.
2. **Up to 2,000 locations per call is best.** Then the call reads only the parts of the table that hold one of them.
3. **A script variable holds at most 1 MB.** That is 65,536 locations. A VID array in a variable reaches the limit at under 20,000 VIDs, and a cohort in a variable at between 10,000 and 20,000 IDs. Past the limit the script fails with `Script variable ... exceeded the size limit`. Parameters and subqueries are not subject to it.
4. **So batch by region.** For many VIDs, loop over regions, compute the locations for one region, and insert that region's results into a temporary table:

```sql
DECLARE locations ARRAY<INT64>;
CREATE TEMP TABLE results (vid STRING, cohort_size INT64, an INT64);

FOR region IN (SELECT DISTINCT region_id FROM `<your vid table>`) DO
    SET locations = `<project>.<dataset>.<prefix>_lookup_locations`(
        (SELECT ARRAY_AGG(vid) FROM `<your vid table>` WHERE region_id = region.region_id));
    INSERT INTO results
    SELECT * FROM `<project>.<dataset>.<prefix>_cohort_an`(
        (SELECT ARRAY_AGG(CAST(sample_name AS STRING)) FROM `<your cohort table>`),
        (SELECT ARRAY_AGG(vid) FROM `<your vid table>` WHERE region_id = region.region_id),
        locations);
END FOR;

SELECT * FROM results;
```

5. **Set a byte limit.** The console's cost estimate for these queries is an upper bound and does not reflect the skipping described above. From the command line, use `bq query --nouse_legacy_sql --maximum_bytes_billed=<bytes>`. On a script the limit is a budget for the whole script. In our tests the console's own byte-limit settings did not apply to these scripts, so do not rely on them.

## What has been measured

The query in the first section has been run mostly against synthetic tables: 535,662 participants, and AN and participant mapping tables of 240,000 sites each. Against a real callset it has been run once, for one chr21 VID and a cohort of four participants. That run used an AN table covering chr21 and chrX and a genome-wide participant mapping table, returned a consistent `cohort_size`, `ac` and `an`, and billed 805 MB.

- **Results.** For 50 VIDs and cohorts of 3, 10,000, 267,831 and 535,662 participants, every `ac` matched a value computed independently, and `cohort_size` was right, including for a list of 600,000 IDs of which 535,662 were in the callset.
- **Time.** About 4 seconds for a cohort of 10,000 and about 16 seconds for the whole callset, including sending the request.
- **Bytes.** Fifty VIDs close together billed about a fifth of what 50 VIDs spread over four chromosomes did, which shows that both tables are read selectively. The synthetic tables are far smaller than real ones, so the amounts themselves say nothing about real cost. Measure it on the real tables with a byte limit set, starting with one VID.

The AN functions have also been run against real data. On a table covering chr21 and chrX of a callset of about 535,000 samples, AN for a cohort of 267,831 samples at 77,021 chrX positions, in four regional batches, billed 1.45 GB and matched independently computed values at every position. Passing the same request without a locations variable billed 407.57 GB. Costs on a genome-wide table have not been measured yet.
