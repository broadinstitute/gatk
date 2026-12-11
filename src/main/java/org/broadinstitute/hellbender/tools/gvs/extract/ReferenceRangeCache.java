package org.broadinstitute.hellbender.tools.gvs.extract;

import org.apache.avro.generic.GenericRecord;
import org.broadinstitute.hellbender.exceptions.GATKException;
import org.broadinstitute.hellbender.tools.gvs.common.SchemaUtils;

import java.util.Collection;
import java.util.HashMap;
import java.util.Iterator;
import java.util.Map;
import java.util.Set;
import java.util.TreeSet;

/**
 * Answers "which reference block covers this sample at this location?" for
 * {@link ExtractCohortEngine#createVariantsFromSortedRanges}, reading one shared stream of reference blocks sorted by
 * {@code (location, sample_id)} and caching blocks per sample until they are needed.
 *
 * Queries must come in non-decreasing location order. The counters exist to measure how far the stream runs ahead of
 * the location being queried, and so how many blocks the cache holds: in an AoU-scale heap dump the cache held
 * roughly 230 blocks per sample.
 */
final class ReferenceRangeCache {
    private final Map<Long, Set<ReferenceRecord>> referenceCache;
    private final Iterator<GenericRecord> sortedReferenceRangeIterator;
    private final ReferenceRecord inferredReferenceRecord;

    private long rangeRecordsRead = 0;
    private long irrelevantRangeRecords = 0;
    private long cachedRecords = 0;
    private long peakCachedRecords = 0;
    private Long lastStreamLocation = null;

    ReferenceRangeCache(final Collection<Long> sampleIds,
                        final Iterator<GenericRecord> sortedReferenceRangeIterator,
                        final ReferenceRecord inferredReferenceRecord) {
        this.referenceCache = new HashMap<>(sampleIds.size());
        for (final Long sampleId : sampleIds) {
            referenceCache.put(sampleId, new TreeSet<>());
        }
        this.sortedReferenceRangeIterator = sortedReferenceRangeIterator;
        this.inferredReferenceRecord = inferredReferenceRecord;
    }

    /** Adds a block that did not come from the stream, such as a spanning deletion fabricated from a vet row. */
    void add(final ReferenceRecord record) {
        addToCache(record);
    }

    /** The block covering {@code sampleId} at {@code location}, or the inferred reference record if none does. */
    ReferenceRecord recordAt(final long location, final long sampleId) {
        final ReferenceRecord r = fromCache(location, sampleId);
        return r != null ? r : fromStream(location, sampleId);
    }

    long getRangeRecordsRead() { return rangeRecordsRead; }
    long getIrrelevantRangeRecords() { return irrelevantRangeRecords; }
    long getCachedRecords() { return cachedRecords; }
    long getPeakCachedRecords() { return peakCachedRecords; }

    /** How far, in bases, the last block read from the stream starts beyond {@code location}; null before any read. */
    Long getStreamLead(final long location) {
        return lastStreamLocation == null ? null : lastStreamLocation - location;
    }

    String summary(final long location) {
        final Long lead = getStreamLead(location);
        return String.format("Reference cache at %s:%d: %d blocks cached (%.2f per sample, peak %d); stream %s; %d range records read, %d skipped as irrelevant",
                SchemaUtils.decodeContig(location), SchemaUtils.decodePosition(location),
                cachedRecords, referenceCache.isEmpty() ? 0.0 : (double) cachedRecords / referenceCache.size(), peakCachedRecords,
                lead == null ? "not yet read" : lead >= 0 ? lead + " bp ahead" : -lead + " bp behind (stream exhausted)",
                rangeRecordsRead, irrelevantRangeRecords);
    }

    private void addToCache(final ReferenceRecord record) {
        if (referenceCache.get(record.getSampleId()).add(record)) {
            if (++cachedRecords > peakCachedRecords) {
                peakCachedRecords = cachedRecords;
            }
        }
    }

    private ReferenceRecord fromCache(final long location, final long sampleId) {
        final Set<ReferenceRecord> cached = referenceCache.get(sampleId);

        // PERF: bottleneck (iterator and remove) 6%
        final Iterator<ReferenceRecord> iter = cached.iterator();
        while (iter.hasNext()) {
            final ReferenceRecord row = iter.next();

            // if it ends before the current location, it's no longer relevant
            if (row.getEndLocation() < location) {
                iter.remove();
                --cachedRecords;
                continue;
            }

            // if it overlaps our location, use it!  Don't worry about removing it, if it
            // becomes irrelevant the next time we process it we will remove it
            if (row.getLocation() <= location && row.getEndLocation() >= location) {
                return row;
            }

            // completely after position, inferred state
            if (row.getLocation() > location) {
                return inferredReferenceRecord;
            }
        }

        // still here means QUEUE should be empty and we return a null state to indicate
        // no results were found.
        if (!cached.isEmpty()) {
            throw new GATKException("should have an empty queue: " + cached);
        }
        return null;
    }

    private ReferenceRecord fromStream(final long location, final long sampleId) {
        while (sortedReferenceRangeIterator.hasNext()) {
            final ReferenceRecord refRow = new ReferenceRecord(sortedReferenceRangeIterator.next());
            rangeRecordsRead++;
            lastStreamLocation = refRow.getLocation();

            // skip irrelevant entries
            if (refRow.getEndLocation() < location) {
                irrelevantRangeRecords++;
                continue;
            }

            // is overlapping
            if (refRow.getLocation() <= location) {

                // always add to the appropriate cache for use downstream
                addToCache(refRow);

                // if this is for the requested sample, return the value
                if (refRow.getSampleId() == sampleId) {
                    return refRow;
                }
            }

            // we are now past the position, put this one entry in the cache and return the inferred state
            if (refRow.getLocation() > location) {
                addToCache(refRow);
                return inferredReferenceRecord;
            }
        }

        // if we are still here... use the inferred state
        return inferredReferenceRecord;
    }
}
