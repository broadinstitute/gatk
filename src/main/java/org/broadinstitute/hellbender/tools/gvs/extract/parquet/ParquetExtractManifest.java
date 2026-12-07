package org.broadinstitute.hellbender.tools.gvs.extract.parquet;

import org.broadinstitute.hellbender.exceptions.GATKException;
import org.broadinstitute.hellbender.exceptions.UserException;
import org.broadinstitute.hellbender.utils.io.IOUtils;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.Collectors;

/**
 * The file list for a sorted Parquet export of a cohort (as written by GvsPrepareRangesCallset with
 * parquet_extract = true): one row per Parquet file, recording which stream (vet or ref_ranges) and source table it
 * came from, its location range (from footer statistics) and row count.
 *
 * Prepare now writes each stream as a single export across all of the cohort's tables, recorded as table 0
 * (<stream>_000), so a shard reads one table per stream. Per-table exports (<stream>_001, ...) still work: the
 * extract merges their streams.
 *
 * Within one (stream, table) the export is a single sequence in (location, sample_id) order, cut into files by size.
 * Ordering files by (minLocation, path) reproduces that sequence: file names are numbered in write order, and the
 * path only breaks ties when one location is split across two files. A shard therefore selects, per table, the files
 * whose location range intersects its own, and reads them in that order with no sort.
 */
public final class ParquetExtractManifest {
    public static final String VET_STREAM = "vet";
    public static final String REF_STREAM = "ref_ranges";
    public static final String[] HEADER = {"stream", "table_index", "min_location", "max_location", "num_rows", "path"};

    public record Entry(String stream, int tableIndex, long minLocation, long maxLocation, long numRows, String path) {
        String toTsv() {
            return String.join("\t", stream, Integer.toString(tableIndex), Long.toString(minLocation),
                    Long.toString(maxLocation), Long.toString(numRows), path);
        }
    }

    private static final Comparator<Entry> FILE_ORDER =
            Comparator.comparingLong(Entry::minLocation).thenComparing(Entry::path);

    // stream -> table index -> files in key order
    private final Map<String, SortedMap<Integer, List<Entry>>> byStreamAndTable = new HashMap<>();

    public ParquetExtractManifest(final Collection<Entry> entries) {
        for (final Entry e : entries) {
            byStreamAndTable.computeIfAbsent(e.stream(), s -> new TreeMap<>())
                    .computeIfAbsent(e.tableIndex(), t -> new ArrayList<>())
                    .add(e);
        }
        byStreamAndTable.values().forEach(tables -> tables.values().forEach(files -> files.sort(FILE_ORDER)));
        validate();
    }

    /**
     * Fails if two files of one table overlap by more than a shared boundary location, which would mean the
     * per-table stream is not in key order (e.g. a leftover file from an earlier export in the same directory).
     */
    private void validate() {
        for (final Map.Entry<String, SortedMap<Integer, List<Entry>>> stream : byStreamAndTable.entrySet()) {
            for (final Map.Entry<Integer, List<Entry>> table : stream.getValue().entrySet()) {
                Entry previous = null;
                for (final Entry e : table.getValue()) {
                    if (e.minLocation() > e.maxLocation()) {
                        throw new GATKException("Manifest entry has min_location > max_location: " + e);
                    }
                    if (previous != null && e.minLocation() < previous.maxLocation()) {
                        throw new GATKException(String.format(
                                "Parquet files of %s table %d overlap, so the export is not one sorted stream: %s ends at %d but %s starts at %d",
                                stream.getKey(), table.getKey(), previous.path(), previous.maxLocation(), e.path(), e.minLocation()));
                    }
                    previous = e;
                }
            }
        }
    }

    /** Per table, in table order, the paths whose location range intersects [minLocation, maxLocation], in key order. */
    public SortedMap<Integer, List<String>> filesFor(final String stream, final long minLocation, final long maxLocation) {
        final SortedMap<Integer, List<String>> result = new TreeMap<>();
        final SortedMap<Integer, List<Entry>> tables = byStreamAndTable.getOrDefault(stream, Collections.emptySortedMap());
        for (final Map.Entry<Integer, List<Entry>> table : tables.entrySet()) {
            final List<String> paths = table.getValue().stream()
                    .filter(e -> e.maxLocation() >= minLocation && e.minLocation() <= maxLocation)
                    .map(Entry::path)
                    .collect(Collectors.toList());
            if (!paths.isEmpty()) {
                result.put(table.getKey(), paths);
            }
        }
        return result;
    }

    public static ParquetExtractManifest read(final String manifestPath) {
        final Path path = IOUtils.getPath(manifestPath);
        final List<Entry> entries = new ArrayList<>();
        try (BufferedReader reader = Files.newBufferedReader(path)) {
            final String header = reader.readLine();
            if (header == null || !header.equals(String.join("\t", HEADER))) {
                throw new UserException.MalformedFile(path, "Expected header line " + String.join("\t", HEADER) + " but found " + header);
            }
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.isEmpty()) {
                    continue;
                }
                final String[] f = line.split("\t", -1);
                if (f.length != HEADER.length) {
                    throw new UserException.MalformedFile(path, "Expected " + HEADER.length + " columns but found " + f.length + ": " + line);
                }
                entries.add(new Entry(f[0], Integer.parseInt(f[1]), Long.parseLong(f[2]), Long.parseLong(f[3]), Long.parseLong(f[4]), f[5]));
            }
        } catch (final IOException e) {
            throw new UserException.CouldNotReadInputFile(path, e);
        }
        return new ParquetExtractManifest(entries);
    }

    public static void write(final Collection<Entry> entries, final PrintWriter writer) {
        writer.println(String.join("\t", HEADER));
        entries.stream()
                .sorted(Comparator.comparing(Entry::stream).thenComparingInt(Entry::tableIndex).thenComparing(FILE_ORDER))
                .forEach(e -> writer.println(e.toTsv()));
    }
}
