package org.broadinstitute.hellbender.tools.gvs.extract.parquet;

import org.apache.avro.generic.GenericRecord;
import org.apache.hadoop.conf.Configuration;
import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import org.apache.parquet.avro.AvroParquetReader;
import org.apache.parquet.filter2.compat.FilterCompat;
import org.apache.parquet.filter2.predicate.FilterApi;
import org.apache.parquet.hadoop.ParquetReader;
import org.broadinstitute.hellbender.exceptions.GATKException;
import org.broadinstitute.hellbender.tools.gvs.common.SchemaUtils;

import java.io.Closeable;
import java.io.IOException;
import java.util.Iterator;
import java.util.List;
import java.util.NoSuchElementException;

/**
 * Iterates the rows of one source table's sorted Parquet files, already in (location, sample_id) order, restricted
 * to [minLocation, maxLocation]. The files are read in the order given (manifest order), one open reader at a time.
 * The location predicate lets Parquet skip row groups whose statistics fall outside the range, and drops the rows at
 * the edges of the ones it reads.
 */
public final class SortedParquetTableIterator implements Iterator<GenericRecord>, Closeable {
    private static final Logger logger = LogManager.getLogger(SortedParquetTableIterator.class);

    private final String description;
    private final List<String> paths;
    private final FilterCompat.Filter filter;
    private int nextPathIndex = 0;
    private ParquetReader<GenericRecord> reader = null;
    private GenericRecord pending = null;
    private long rowsRead = 0;

    public SortedParquetTableIterator(final String description, final List<String> paths, final long minLocation, final long maxLocation) {
        this.description = description;
        this.paths = paths;
        this.filter = FilterCompat.get(FilterApi.and(
                FilterApi.gtEq(FilterApi.longColumn(SchemaUtils.LOCATION_FIELD_NAME), minLocation),
                FilterApi.ltEq(FilterApi.longColumn(SchemaUtils.LOCATION_FIELD_NAME), maxLocation)));
    }

    private void advance() {
        try {
            while (pending == null) {
                if (reader == null) {
                    if (nextPathIndex >= paths.size()) {
                        return;
                    }
                    final String path = paths.get(nextPathIndex++);
                    // builder(InputFile) leaves the Hadoop Configuration null, and build() then fails on it.
                    reader = AvroParquetReader.<GenericRecord>builder(new NioParquetInputFile(path))
                            .withConf(new Configuration())
                            .withFilter(filter)
                            .build();
                }
                pending = reader.read();
                if (pending == null) {
                    reader.close();
                    reader = null;
                } else {
                    rowsRead++;
                }
            }
        } catch (final IOException e) {
            throw new GATKException("Error reading Parquet for " + description, e);
        }
    }

    @Override
    public boolean hasNext() {
        advance();
        return pending != null;
    }

    @Override
    public GenericRecord next() {
        advance();
        if (pending == null) {
            throw new NoSuchElementException();
        }
        final GenericRecord result = pending;
        pending = null;
        return result;
    }

    public long getRowsRead() {
        return rowsRead;
    }

    @Override
    public void close() {
        if (reader != null) {
            try {
                reader.close();
            } catch (final IOException e) {
                logger.warn("Error closing Parquet reader for " + description, e);
            }
            reader = null;
        }
    }
}
