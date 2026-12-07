package org.broadinstitute.hellbender.tools.gvs.extract;

import com.google.cloud.storage.Blob;
import com.google.cloud.storage.Storage;
import com.google.cloud.storage.StorageOptions;
import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import org.apache.parquet.column.statistics.Statistics;
import org.apache.parquet.hadoop.ParquetFileReader;
import org.apache.parquet.hadoop.metadata.BlockMetaData;
import org.apache.parquet.hadoop.metadata.ColumnChunkMetaData;
import org.broadinstitute.barclay.argparser.Argument;
import org.broadinstitute.barclay.argparser.CommandLineProgramProperties;
import org.broadinstitute.hellbender.cmdline.CommandLineProgram;
import org.broadinstitute.hellbender.cmdline.StandardArgumentDefinitions;
import org.broadinstitute.hellbender.cmdline.programgroups.ShortVariantDiscoveryProgramGroup;
import org.broadinstitute.hellbender.exceptions.GATKException;
import org.broadinstitute.hellbender.exceptions.UserException;
import org.broadinstitute.hellbender.tools.gvs.common.SchemaUtils;
import org.broadinstitute.hellbender.tools.gvs.extract.parquet.NioParquetInputFile;
import org.broadinstitute.hellbender.tools.gvs.extract.parquet.ParquetExtractManifest;
import org.broadinstitute.hellbender.utils.gcs.BucketUtils;

import java.io.File;
import java.io.IOException;
import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.*;
import java.util.concurrent.*;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.stream.Collectors;
import java.util.stream.Stream;

/**
 * Builds the manifest that ExtractCohortToVcf / ExtractCohortToPgen read with --parquet-manifest. Run once per export,
 * after GvsPrepareRangesCallset has written the cohort to Parquet. Each file's location range and row count come from
 * its footer, so no rows are read.
 */
@CommandLineProgramProperties(
        summary = "Build the manifest of a sorted Parquet cohort export for ExtractCohortToVcf --parquet-manifest",
        oneLineSummary = "Build the manifest of a sorted Parquet cohort export",
        programGroup = ShortVariantDiscoveryProgramGroup.class,
        omitFromCommandLine = true
)
public final class CreateParquetExtractManifest extends CommandLineProgram {
    private static final Logger logger = LogManager.getLogger(CreateParquetExtractManifest.class);

    // <prefix>/<stream>/<stream>_NNN/<file>.parquet, as written by create_ranges_cohort_extract_data_table.py
    private static final Pattern TABLE_DIR = Pattern.compile("^(vet|ref_ranges)_(\\d+)$");

    @Argument(fullName = "parquet-directory",
            doc = "The parquet_extract_directory given to GvsPrepareRangesCallset (gs:// or local)")
    private String parquetDirectory;

    @Argument(fullName = StandardArgumentDefinitions.OUTPUT_LONG_NAME,
            shortName = StandardArgumentDefinitions.OUTPUT_SHORT_NAME,
            doc = "Output manifest (TSV)")
    private File output;

    @Argument(fullName = "threads", doc = "Number of footers to read in parallel", optional = true)
    private int threads = 16;

    @Override
    protected Object doWork() {
        final List<String> paths = listParquetFiles(parquetDirectory);
        if (paths.isEmpty()) {
            throw new UserException.BadInput("No .parquet files found under " + parquetDirectory);
        }
        logger.info("Reading footers of " + paths.size() + " Parquet files with " + threads + " threads");

        final ExecutorService pool = Executors.newFixedThreadPool(threads);
        final List<ParquetExtractManifest.Entry> entries = new ArrayList<>();
        try {
            final List<Future<Optional<ParquetExtractManifest.Entry>>> futures = paths.stream()
                    .map(p -> pool.submit(() -> readEntry(p)))
                    .collect(Collectors.toList());
            int done = 0;
            for (final Future<Optional<ParquetExtractManifest.Entry>> f : futures) {
                f.get().ifPresent(entries::add);
                if (++done % 1000 == 0) {
                    logger.info("Read " + done + " of " + paths.size() + " footers");
                }
            }
        } catch (final InterruptedException | ExecutionException e) {
            throw new GATKException("Failed reading Parquet footers under " + parquetDirectory, e);
        } finally {
            pool.shutdownNow();
        }

        // Constructing the manifest validates that each table's files form one sorted stream.
        new ParquetExtractManifest(entries);

        try (PrintWriter writer = new PrintWriter(output)) {
            ParquetExtractManifest.write(entries, writer);
        } catch (final IOException e) {
            throw new UserException.CouldNotCreateOutputFile(output, e);
        }

        final Map<String, Long> rowsByStream = entries.stream().collect(
                Collectors.groupingBy(ParquetExtractManifest.Entry::stream, TreeMap::new, Collectors.summingLong(ParquetExtractManifest.Entry::numRows)));
        final Map<String, Long> tablesByStream = entries.stream().collect(
                Collectors.groupingBy(ParquetExtractManifest.Entry::stream, TreeMap::new,
                        Collectors.collectingAndThen(Collectors.mapping(ParquetExtractManifest.Entry::tableIndex, Collectors.toSet()), s -> (long) s.size())));
        logger.info("Wrote " + entries.size() + " non-empty files to " + output + "; tables " + tablesByStream + ", rows " + rowsByStream);
        return null;
    }

    private static List<String> listParquetFiles(final String directory) {
        final String dir = directory.endsWith("/") ? directory : directory + "/";
        if (BucketUtils.isGcsUrl(dir)) {
            final String bucket = BucketUtils.getBucket(dir);
            final String prefix = BucketUtils.getPathWithoutBucket(dir);
            final Storage storage = StorageOptions.getDefaultInstance().getService();
            final List<String> result = new ArrayList<>();
            for (final Blob blob : storage.list(bucket, Storage.BlobListOption.prefix(prefix)).iterateAll()) {
                if (blob.getName().endsWith(".parquet")) {
                    result.add(BucketUtils.GCS_PREFIX + bucket + "/" + blob.getName());
                }
            }
            return result;
        }
        try (Stream<Path> walk = Files.walk(Paths.get(dir))) {
            return walk.filter(p -> p.toString().endsWith(".parquet")).map(Path::toString).sorted().collect(Collectors.toList());
        } catch (final IOException e) {
            throw new UserException.CouldNotReadInputFile(dir, e);
        }
    }

    private static Optional<ParquetExtractManifest.Entry> readEntry(final String path) throws IOException {
        final String[] parts = path.split("/");
        if (parts.length < 2) {
            throw new UserException.BadInput("Unexpected Parquet path " + path);
        }
        final Matcher m = TABLE_DIR.matcher(parts[parts.length - 2]);
        if (!m.matches()) {
            throw new UserException.BadInput("Parquet file " + path + " is not in a <vet|ref_ranges>_NNN directory");
        }
        final String stream = m.group(1);
        final int tableIndex = Integer.parseInt(m.group(2));

        long numRows = 0;
        long minLocation = Long.MAX_VALUE;
        long maxLocation = Long.MIN_VALUE;
        try (ParquetFileReader reader = ParquetFileReader.open(new NioParquetInputFile(path))) {
            for (final BlockMetaData block : reader.getFooter().getBlocks()) {
                if (block.getRowCount() == 0) {
                    continue;
                }
                numRows += block.getRowCount();
                final ColumnChunkMetaData location = block.getColumns().stream()
                        .filter(c -> c.getPath().toDotString().equals(SchemaUtils.LOCATION_FIELD_NAME))
                        .findFirst()
                        .orElseThrow(() -> new UserException.BadInput("No location column in " + path));
                final Statistics<?> stats = location.getStatistics();
                if (stats == null || !stats.hasNonNullValue()) {
                    throw new UserException.BadInput("No location statistics in a row group of " + path);
                }
                minLocation = Math.min(minLocation, (Long) stats.genericGetMin());
                maxLocation = Math.max(maxLocation, (Long) stats.genericGetMax());
            }
        }
        // BigQuery can write a file with no rows (e.g. a table with no rows in range); it contributes nothing.
        if (numRows == 0) {
            return Optional.empty();
        }
        return Optional.of(new ParquetExtractManifest.Entry(stream, tableIndex, minLocation, maxLocation, numRows, path));
    }
}
