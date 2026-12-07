package org.broadinstitute.hellbender.tools.gvs.extract.parquet;

import org.apache.avro.generic.GenericRecord;
import org.broadinstitute.hellbender.tools.gvs.common.SchemaUtils;

import java.util.*;

/**
 * Merges iterators that are each sorted by (location, sample_id) into one iterator in that order. Used to combine the
 * per-table Parquet streams: the tables hold disjoint sample ranges, so the result is the whole cohort in the order
 * ExtractCohortEngine's sorting collections would have produced, without a sort.
 */
public final class MergingSortedRecordIterator implements Iterator<GenericRecord> {

    /** The (location, sample_id) order that ExtractCohortEngine sorts vet and ref records into. */
    public static final Comparator<GenericRecord> LOCATION_SAMPLE_ORDER = (o1, o2) -> {
        final int byLocation = Long.compare((Long) o1.get(SchemaUtils.LOCATION_FIELD_NAME), (Long) o2.get(SchemaUtils.LOCATION_FIELD_NAME));
        if (byLocation != 0) {
            return byLocation;
        }
        return Long.compare((Long) o1.get(SchemaUtils.SAMPLE_ID_FIELD_NAME), (Long) o2.get(SchemaUtils.SAMPLE_ID_FIELD_NAME));
    };

    private static final class Head {
        final GenericRecord record;
        final Iterator<GenericRecord> source;

        Head(final GenericRecord record, final Iterator<GenericRecord> source) {
            this.record = record;
            this.source = source;
        }
    }

    private final PriorityQueue<Head> queue = new PriorityQueue<>((a, b) -> LOCATION_SAMPLE_ORDER.compare(a.record, b.record));
    private GenericRecord lastEmitted = null;

    public MergingSortedRecordIterator(final Collection<? extends Iterator<GenericRecord>> sources) {
        for (final Iterator<GenericRecord> source : sources) {
            if (source.hasNext()) {
                queue.add(new Head(source.next(), source));
            }
        }
    }

    @Override
    public boolean hasNext() {
        return !queue.isEmpty();
    }

    @Override
    public GenericRecord next() {
        final Head head = queue.poll();
        if (head == null) {
            throw new NoSuchElementException();
        }
        if (head.source.hasNext()) {
            queue.add(new Head(head.source.next(), head.source));
        }
        // The merge is only correct if every input is sorted; check it cheaply as records go by.
        if (lastEmitted != null && LOCATION_SAMPLE_ORDER.compare(lastEmitted, head.record) > 0) {
            throw new IllegalStateException("Parquet input is not sorted by (location, sample_id): " +
                    lastEmitted.get(SchemaUtils.LOCATION_FIELD_NAME) + "/" + lastEmitted.get(SchemaUtils.SAMPLE_ID_FIELD_NAME) + " precedes " +
                    head.record.get(SchemaUtils.LOCATION_FIELD_NAME) + "/" + head.record.get(SchemaUtils.SAMPLE_ID_FIELD_NAME));
        }
        lastEmitted = head.record;
        return head.record;
    }
}
