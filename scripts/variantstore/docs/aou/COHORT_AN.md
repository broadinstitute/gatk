# Computing AN for a cohort: usage guide

This guide is for developers who query allele number (AN) for an arbitrary set of samples at a set of variants. It covers how to call the two BigQuery functions that `GvsCreateNoCallSetsFromVDS` builds, what the results mean, and how to keep the queries cheap. Replace `<project>`, `<dataset>` and `<prefix>` below with the values given to you for the callset.

## The two functions

| Function                                                   | Returns                                                        |
|------------------------------------------------------------|----------------------------------------------------------------|
| `<prefix>_lookup_locations(vids)`                          | `ARRAY<INT64>`: the locations whose data the vids need, sorted |
| `<prefix>_cohort_an(sample_names, vids, lookup_locations)` | a table with one row per distinct vid: `vid, cohort_size, an`  |

- `sample_names` is `ARRAY<STRING>`. Sample names are strings even when they look like integers, so cast them.
- `vids` is `ARRAY<STRING>` of VAT vids, such as `1-668638-G-GA` or `X-50000123-C-T`.
- `lookup_locations` is the result of the first function for the same vids.

## How to call them

Always run the two functions as a script, with the locations in a variable:

```sql
DECLARE vids ARRAY<STRING> DEFAULT ['21-10001000-A-G', '21-10001234-C-T'];
DECLARE locations ARRAY<INT64> DEFAULT `<project>.<dataset>.<prefix>_lookup_locations`(vids);

SELECT *
FROM `<project>.<dataset>.<prefix>_cohort_an`(['<sample name>', '<sample name>'], vids, locations);
```

The variable is what keeps the query cheap. BigQuery skips the parts of the underlying table it does not need only when `lookup_locations` is a script variable or a literal. If you pass a subquery, call `<prefix>_lookup_locations` inline as the third argument, or pass NULL, the query returns the same answer but reads the whole table.

The cohort and the vids can be subqueries. Only the locations must be a variable:

```sql
DECLARE locations ARRAY<INT64> DEFAULT `<project>.<dataset>.<prefix>_lookup_locations`(
    (SELECT ARRAY_AGG(vid) FROM `<your vid table>` WHERE <one region>));

SELECT *
FROM `<project>.<dataset>.<prefix>_cohort_an`(
    (SELECT ARRAY_AGG(CAST(sample_name AS STRING)) FROM `<your cohort table>`),
    (SELECT ARRAY_AGG(vid) FROM `<your vid table>` WHERE <one region>),
    locations);
```

## Reading the results

- **`cohort_size`** is the number of the names you passed that are samples in the callset. Names that are not in the callset are ignored without an error, so compare `cohort_size` with the number you sent.
- **`an`** is the number of called alleles in the cohort at the vid, the same quantity as `gvs_all_an` in the VAT, restricted to your cohort. For the whole callset as the cohort it equals the VAT's value. On chrX outside the pseudoautosomal regions a sample counts 1 or 2 according to its ploidy there. Everywhere else a called sample counts 2.
- **`an` is NULL** in two cases. Either the vid's location was not in `lookup_locations` (the locations were computed from a different vid list), or the callset has no AN for the vid. The second case is rare. It happens for an indel that was not left-aligned in the input data and whose left-aligned position is at a filtered site or has no data.
- **`an` is 0** when no sample of the cohort is called at the vid. An empty cohort gives `cohort_size` 0 and `an` 0.
- Each distinct vid comes back once, however many times you passed it.
- The function does not check that a vid is in the VAT. A vid with a wrong allele at a real variant position still gets that position's AN, so take your vids from the VAT.

## Keeping it cheap

1. **Keep the vids of one call close together.** A call reads everything between its first and last location. A list that spans a chromosome reads the chromosome.
2. **Up to 2,000 locations per call is best.** Then the call reads only the parts of the table that hold one of them. Longer lists still work, and read the whole span between the ends.
3. **A variable holds at most 1 MB.** That is 65,536 locations. A vid array reaches the limit much sooner, at under 20,000 vids, which is why long vid lists go in as subqueries, as in the second example. Past the limit the script fails with `Script variable ... exceeded the size limit`.
4. **So batch by region.** For many vids, loop over regions, compute the locations for one region, and insert that region's results into a temporary table:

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

5. **Set a byte limit from the command line.** The console's cost estimate for these queries is an upper bound and does not reflect the skipping described above. To cap a query, run it with `bq query --nouse_legacy_sql --maximum_bytes_billed=<bytes>`. On a script the limit is a budget for the whole script. In our tests the console's own byte-limit settings did not apply to these scripts, so do not rely on them.

## What has been measured

On a table covering chr21 and chrX of a callset of about 535,000 samples, AN for a cohort of 267,831 samples at 77,021 chrX positions, in four regional batches, billed 1.45 GB and matched independently computed values at every position. Passing the same request without a locations variable billed 407.57 GB. Costs on a genome-wide table have not been measured yet.
