package org.broadinstitute.hellbender.tools.gvs.extract;

import org.apache.avro.Schema;
import org.apache.avro.SchemaBuilder;
import org.apache.avro.generic.GenericData;
import org.apache.avro.generic.GenericRecord;
import org.broadinstitute.hellbender.GATKBaseTest;
import org.broadinstitute.hellbender.tools.gvs.common.ChromosomeEnum;
import org.broadinstitute.hellbender.tools.gvs.common.GQStateEnum;
import org.broadinstitute.hellbender.tools.gvs.common.SchemaUtils;
import org.testng.Assert;
import org.testng.annotations.BeforeClass;
import org.testng.annotations.Test;

import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;
import java.util.Random;
import java.util.SortedSet;
import java.util.TreeSet;

/**
 * Drives {@link ReferenceRangeCache} the way {@link ExtractCohortEngine#createVariantsFromSortedRanges} does: locations in
 * increasing order, and at each one the samples in increasing order, skipping samples that have a variant there.
 */
public class ReferenceRangeCacheUnitTest extends GATKBaseTest {

    private static final Schema REF_SCHEMA = SchemaBuilder.record("ref_ranges").fields()
            .requiredLong(SchemaUtils.LOCATION_FIELD_NAME)
            .requiredLong(SchemaUtils.SAMPLE_ID_FIELD_NAME)
            .requiredLong(SchemaUtils.LENGTH_FIELD_NAME)
            .requiredString(SchemaUtils.STATE_FIELD_NAME)
            .endRecord();

    private static final GQStateEnum INFERRED_STATE = GQStateEnum.SIXTY;
    private static final ReferenceRecord INFERRED = new ExtractCohortEngine.InferredReferenceRecord(INFERRED_STATE);

    // ReferenceRecord keeps the chromosome of the first real record it ever sees in a static field, so the tests use
    // chr20, as the other extract tests in this JVM do.
    private static final String CONTIG = "chr20";

    private static final class Block {
        final long sampleId;
        final int start;
        final int length;
        final GQStateEnum state;

        Block(long sampleId, int start, int length, GQStateEnum state) {
            this.sampleId = sampleId;
            this.start = start;
            this.length = length;
            this.state = state;
        }

        boolean covers(int position) {
            return start <= position && position < start + length;
        }

        GenericRecord toAvro() {
            final GenericRecord r = new GenericData.Record(REF_SCHEMA);
            r.put(SchemaUtils.LOCATION_FIELD_NAME, SchemaUtils.encodeLocation(CONTIG, start));
            r.put(SchemaUtils.SAMPLE_ID_FIELD_NAME, sampleId);
            r.put(SchemaUtils.LENGTH_FIELD_NAME, (long) length);
            r.put(SchemaUtils.STATE_FIELD_NAME, state.getValue());
            return r;
        }
    }

    @BeforeClass
    public void setRefVersion() {
        // Location encoding and decoding by contig name need it; ExtractCohort sets it from --ref-version.
        ChromosomeEnum.setRefVersion("38");
    }

    private static ReferenceRangeCache cacheOver(final SortedSet<Long> samples, final List<Block> blocks) {
        final List<GenericRecord> sorted = new ArrayList<>();
        blocks.stream()
                .sorted(Comparator.<Block>comparingInt(b -> b.start).thenComparingLong(b -> b.sampleId))
                .forEach(b -> sorted.add(b.toAvro()));
        return new ReferenceRangeCache(samples, sorted.iterator(), INFERRED);
    }

    private static String expectedState(final List<Block> blocks, final long sampleId, final int position) {
        for (final Block b : blocks) {
            if (b.sampleId == sampleId && b.covers(position)) {
                return b.state.getValue();
            }
        }
        return INFERRED_STATE.getValue();
    }

    private static SortedSet<Long> samples(final int n) {
        final SortedSet<Long> samples = new TreeSet<>();
        for (long s = 1; s <= n; s++) {
            samples.add(s);
        }
        return samples;
    }

    /** Non-overlapping blocks per sample with random lengths, gaps and states; some samples have long stretches with none. */
    private static List<Block> randomBlocks(final Random rng, final SortedSet<Long> samples, final int regionLength) {
        final GQStateEnum[] states = {GQStateEnum.ZERO, GQStateEnum.TEN, GQStateEnum.TWENTY, GQStateEnum.THIRTY,
                GQStateEnum.FORTY, GQStateEnum.FIFTY, GQStateEnum.SIXTY};
        final List<Block> blocks = new ArrayList<>();
        for (final long s : samples) {
            final double gapChance = rng.nextDouble();
            int position = 1 + rng.nextInt(20);
            while (position <= regionLength) {
                final int length = 1 + rng.nextInt(30);
                blocks.add(new Block(s, position, length, states[rng.nextInt(states.length)]));
                position += length;
                if (rng.nextDouble() < gapChance) {
                    position += 1 + rng.nextInt(60);
                }
            }
        }
        return blocks;
    }

    @Test
    public void testAnswersMatchBruteForce() {
        final Random rng = new Random(1826);
        final SortedSet<Long> samples = samples(40);
        final int regionLength = 600;
        final List<Block> blocks = randomBlocks(rng, samples, regionLength);
        final ReferenceRangeCache cache = cacheOver(samples, blocks);

        final long base = SchemaUtils.encodeLocation(CONTIG, 0);
        for (int position = 1; position <= regionLength; position += 1 + rng.nextInt(4)) {
            for (final long s : samples) {
                // A sample with a variant here takes its vet row instead of a reference lookup.
                if (rng.nextDouble() < 0.1) {
                    continue;
                }
                Assert.assertEquals(cache.recordAt(base + position, s).getState(), expectedState(blocks, s, position),
                        "sample " + s + " at " + CONTIG + ":" + position);
            }
        }
    }

    @Test
    public void testCacheDoesNotRunAheadOfTheQueriedLocation() {
        // 10 samples with a 1 bp block at every position, and 90 with no blocks in the region at all. At each
        // position every one of the 90 finds its cache empty and goes to the stream.
        final SortedSet<Long> samples = samples(100);
        final int regionLength = 2_000;
        final List<Block> blocks = new ArrayList<>();
        for (long s = 1; s <= 10; s++) {
            for (int position = 1; position <= regionLength; position++) {
                blocks.add(new Block(s, position, 1, GQStateEnum.FORTY));
            }
        }
        final ReferenceRangeCache cache = cacheOver(samples, blocks);

        final long base = SchemaUtils.encodeLocation(CONTIG, 0);
        // Query the first half of the region: the second half's blocks are never needed while doing so.
        for (int position = 1; position <= regionLength / 2; position++) {
            for (final long s : samples) {
                cache.recordAt(base + position, s);
            }
        }

        // Only blocks covering the current position are needed, which is at most one per dense sample. Allow one more
        // per sample for a block read ahead of the current position.
        Assert.assertTrue(cache.getPeakCachedRecords() <= 2L * samples.size(),
                "the cache peaked at " + cache.getPeakCachedRecords() + " blocks for " + samples.size() +
                        " samples; " + cache.summary(base + regionLength / 2));
    }
}
