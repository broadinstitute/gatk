package org.broadinstitute.hellbender.tools.gvs.common;

import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SAMSequenceRecord;
import org.broadinstitute.barclay.argparser.Argument;
import org.broadinstitute.barclay.argparser.CommandLineProgramProperties;
import org.broadinstitute.hellbender.cmdline.StandardArgumentDefinitions;
import org.broadinstitute.hellbender.cmdline.programgroups.ShortVariantDiscoveryProgramGroup;
import org.broadinstitute.hellbender.engine.GATKPath;
import org.broadinstitute.hellbender.engine.GATKTool;
import org.broadinstitute.hellbender.engine.ReferenceContext;
import org.broadinstitute.hellbender.engine.ReferenceDataSource;
import org.broadinstitute.hellbender.exceptions.GATKException;
import org.broadinstitute.hellbender.exceptions.UserException;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.io.IOUtils;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.OutputStream;
import java.io.OutputStreamWriter;
import java.io.Writer;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import java.util.regex.Pattern;
import java.util.zip.GZIPOutputStream;

/**
 * Computes VRS allele IDs for alleles given as rows of {@code location, ref, alt}, without a gVCF.
 *
 * <p>Ingest computes VRS IDs from the gVCF ({@code CreateVariantIngestFiles --enable-vrs-ids}). This tool computes
 * the same IDs for alleles that are already in BigQuery, such as the distinct vet alleles of a dataset ingested
 * without VRS IDs (VS-2064), or the vids of a VAT. Both call {@link VrsAlleleRecorder}, and normalize
 * against the reference given with {@code -R}, so for the same allele and reference they give the same IDs.
 *
 * <p>Input is tab-separated, optionally gzipped, with a header line naming at least {@code location}, {@code ref}
 * and {@code alt}; other columns are ignored. {@code location} is the GVS encoding of contig and position (see
 * {@link SchemaUtils#encodeLocation}), and {@code ref} and {@code alt} are as in a vet row: {@code alt} is a
 * comma-separated list of ALTs, with {@code *} for a spanning deletion. Bases may be in either case. Rows sorted by
 * location read the reference sequentially; any order gives the same output.
 *
 * <p>Output is tab-separated, gzipped if its name ends in {@code .gz}, with a header line and one row per input row
 * and ALT. Each row has the input row's {@code location}, {@code ref} and {@code alt}, the ALT's 0-based
 * {@code alt_offset} in {@code alt}, and the {@code vrs_allele} columns. An ALT with no ID (a spanning deletion)
 * has every {@code vrs_allele} column empty. No literal state sequence is ever empty, so an empty field always
 * means null. A {@code vrs_allele_ids} array for a vet row is the {@code vrs_allele_id} values in
 * {@code alt_offset} order, with the empty string for an ALT with no ID.
 */
@CommandLineProgramProperties(
        summary = "Compute VRS allele IDs for alleles given as location, ref and alt rows, as GVS ingest would",
        oneLineSummary = "Compute GVS VRS allele IDs for alleles already in BigQuery",
        programGroup = ShortVariantDiscoveryProgramGroup.class,
        omitFromCommandLine = true
)
public final class CreateVrsAlleleIds extends GATKTool {

    public static final String ALLELES_LONG_NAME = "alleles";
    public static final String ALLOW_REF_MISMATCHES_LONG_NAME = "allow-ref-mismatches";

    public static final String LOCATION = "location";
    public static final String REF = "ref";
    public static final String ALT = "alt";
    public static final String ALT_OFFSET = "alt_offset";

    /** The vrs_allele columns, in the table's order. */
    public static final List<String> VRS_ALLELE_COLUMNS = List.of(
            "vrs_allele_id",
            "vrs_location_id",
            "refget_accession",
            "ref_genome_coord_start",
            "ref_genome_coord_end",
            "state_type",
            "state_sequence",
            "state_length",
            "state_repeat_subunit_length");

    /** Bases VRS can normalize, or the spanning deletion. Symbolic ALTs such as {@code <DEL>} are not. */
    private static final Pattern VALID_ALT = Pattern.compile("[ACGTNacgtn]+|\\*");
    private static final Pattern VALID_REF = Pattern.compile("[ACGTNacgtn]+");
    private static final int EXAMPLE_LIMIT = 10;
    private static final long PROGRESS_INTERVAL = 1_000_000L;

    @Argument(fullName = ALLELES_LONG_NAME,
            doc = "Tab-separated alleles, optionally gzipped, with a header naming location, ref and alt")
    public GATKPath alleles;

    @Argument(fullName = StandardArgumentDefinitions.OUTPUT_LONG_NAME,
            shortName = StandardArgumentDefinitions.OUTPUT_SHORT_NAME,
            doc = "Tab-separated output, gzipped if the name ends in .gz")
    public GATKPath output;

    @Argument(fullName = ALLOW_REF_MISMATCHES_LONG_NAME, optional = true,
            doc = "Report rows whose ref differs from the reference instead of failing on the first one. " +
                    "IDs come from the reference either way, as at ingest.")
    public boolean allowRefMismatches = false;

    private final VrsAlleleRecorder computer = new VrsAlleleRecorder();

    /** Rows whose ref differs from the reference; nonzero only with {@code --allow-ref-mismatches}. */
    private long refMismatches = 0;

    @Override
    public boolean requiresReference() {
        return true;
    }

    @Override
    public void onTraversalStart() {
        // Refget accessions, and so VRS IDs, are GRCh38 only, as is GVS.
        ChromosomeEnum.setRefVersion("38");
    }

    @Override
    public void traverse() {
        final ReferenceDataSource reference = directlyAccessEngineReferenceDataSource();
        final SAMSequenceDictionary dictionary = reference.getSequenceDictionary();

        long rows = 0;
        long outputRows = 0;
        long outOfOrder = 0;
        long lineNumber = 1; // the header
        final List<String> mismatchExamples = new ArrayList<>();
        long previousLocation = Long.MIN_VALUE;

        try (BufferedReader reader = new BufferedReader(IOUtils.makeReaderMaybeGzipped(alleles.toPath()));
             Writer writer = openOutput()) {
            final String headerLine = reader.readLine();
            if (headerLine == null) {
                throw new UserException.BadInput(alleles + " is empty; expected a header line naming " +
                        String.join(", ", LOCATION, REF, ALT));
            }
            final List<String> header = Arrays.asList(headerLine.split("\t", -1));
            final int locationIndex = columnIndex(header, LOCATION);
            final int refIndex = columnIndex(header, REF);
            final int altIndex = columnIndex(header, ALT);

            final List<String> outputHeader = new ArrayList<>(List.of(LOCATION, REF, ALT, ALT_OFFSET));
            outputHeader.addAll(VRS_ALLELE_COLUMNS);
            writeRow(writer, outputHeader);

            String line;
            while ((line = reader.readLine()) != null) {
                lineNumber++;
                if (line.isEmpty()) {
                    continue;
                }
                rows++;
                final String[] fields = line.split("\t", -1);
                if (fields.length != header.size()) {
                    throw new UserException.BadInput("Line " + lineNumber + " of " + alleles + " has " +
                            fields.length + " fields, but the header has " + header.size() + ": " + line);
                }
                final String locationField = fields[locationIndex];
                final String ref = fields[refIndex];
                final String alt = fields[altIndex];

                final long location = parseLocation(locationField, line);
                if (location < previousLocation) {
                    outOfOrder++;
                }
                previousLocation = location;

                final String contig = contigOf(location, line);
                final SAMSequenceRecord sequence = dictionary.getSequence(contig);
                if (sequence == null) {
                    throw new UserException.BadInput(contig + " is not in the reference's sequence dictionary: " + line);
                }
                final int position = SchemaUtils.decodePosition(location);
                if (!VALID_REF.matcher(ref).matches()) {
                    throw new UserException.BadInput("ref must be bases: " + line);
                }
                // Checked here so that a bad position fails with the row, not deep in the interval or reference code.
                if (position < 1 || (long) position + ref.length() - 1 > sequence.getSequenceLength()) {
                    throw new UserException.BadInput("Line " + lineNumber + " of " + alleles + ": ref " + ref +
                            " at position " + position + " is not within " + contig + ", which has " +
                            sequence.getSequenceLength() + " bases: " + line);
                }
                // VrsNormalizer uppercases the reference bases but not the ALT, so a lowercase ALT would not match
                // the reference and would get a wrong ID. The output still echoes alt as given.
                final List<String> alts = Arrays.asList(alt.toUpperCase().split(",", -1));
                for (final String a : alts) {
                    if (!VALID_ALT.matcher(a).matches()) {
                        throw new UserException.BadInput("Each ALT must be bases or *, not '" + a + "': " + line);
                    }
                }

                final SimpleInterval refInterval = new SimpleInterval(contig, position, position + ref.length() - 1);
                final ReferenceContext referenceContext = new ReferenceContext(reference, refInterval);
                final String referenceBases = new String(referenceContext.getBases(), StandardCharsets.US_ASCII);
                if (!referenceBases.equalsIgnoreCase(ref)) {
                    final String message = "ref " + ref + " at " + contig + ":" + position +
                            " differs from the reference, which has " + referenceBases;
                    if (!allowRefMismatches) {
                        throw new UserException.BadInput(message + ". Is -R the reference these alleles were " +
                                "called against? Use --" + ALLOW_REF_MISMATCHES_LONG_NAME +
                                " to compute IDs from the reference anyway, as ingest does.");
                    }
                    refMismatches++;
                    if (mismatchExamples.size() < EXAMPLE_LIMIT) {
                        mismatchExamples.add(message);
                    }
                }

                final List<VrsAlleleRecord> records =
                        computer.compute(contig, position, ref.length(), alts, referenceContext);
                if (records.size() != alts.size()) {
                    throw new GATKException("Got " + records.size() + " VRS records for " + alts.size() +
                            " ALTs: " + line);
                }
                for (int offset = 0; offset < alts.size(); offset++) {
                    final List<String> row = new ArrayList<>(List.of(locationField, ref, alt, Integer.toString(offset)));
                    row.addAll(vrsAlleleColumns(records.get(offset)));
                    writeRow(writer, row);
                    outputRows++;
                }
                if (rows % PROGRESS_INTERVAL == 0) {
                    logger.info("Processed " + rows + " rows, at " + contig + ":" + position);
                }
            }
        } catch (final IOException e) {
            throw new UserException.CouldNotReadInputFile("Could not read " + alleles + " or write " + output, e);
        }

        logger.info("Wrote " + outputRows + " rows for " + rows + " input rows to " + output);
        if (outOfOrder > 0) {
            logger.warn(outOfOrder + " rows had a smaller location than the row before. The output is the same, " +
                    "but sorting the input by location reads the reference sequentially and is faster.");
        }
        if (refMismatches > 0) {
            logger.warn(refMismatches + " rows had a ref that differs from the reference. Their IDs were computed " +
                    "from the reference. Up to " + EXAMPLE_LIMIT + " examples:\n  " +
                    String.join("\n  ", mismatchExamples));
        }
    }

    /** Returns the number of rows whose ref differed from the reference, so tests can check they were counted. */
    @Override
    public Object onTraversalSuccess() {
        return refMismatches;
    }

    private Writer openOutput() throws IOException {
        OutputStream out = output.getOutputStream();
        if (output.getURIString().endsWith(".gz")) {
            out = new GZIPOutputStream(out, 1 << 16);
        }
        return new BufferedWriter(new OutputStreamWriter(out, StandardCharsets.UTF_8), 1 << 16);
    }

    private int columnIndex(final List<String> header, final String column) {
        final int index = header.indexOf(column);
        if (index < 0) {
            throw new UserException.BadInput("The header of " + alleles + " has no " + column + " column: " +
                    String.join("\t", header));
        }
        return index;
    }

    private static long parseLocation(final String field, final String line) {
        try {
            return Long.parseLong(field);
        } catch (final NumberFormatException e) {
            throw new UserException.BadInput("location is not an integer: " + line);
        }
    }

    private static String contigOf(final long location, final String line) {
        final ChromosomeEnum chromosome = location < 0 ? null :
                ChromosomeEnum.valueOfIndex(SchemaUtils.decodeChromosomeIndex(location));
        if (chromosome == null) {
            throw new UserException.BadInput("location " + location + " does not encode a GVS contig: " + line);
        }
        return chromosome.getContigName();
    }

    /** The vrs_allele columns for one ALT, all empty where the ALT has no ID. */
    static List<String> vrsAlleleColumns(final VrsAlleleRecord record) {
        if (record == null) {
            return Collections.nCopies(VRS_ALLELE_COLUMNS.size(), "");
        }
        return List.of(
                record.vrsAlleleId,
                record.vrsLocationId,
                record.refgetAccession,
                Long.toString(record.start),
                Long.toString(record.end),
                record.stateType,
                nullToEmpty(record.stateSequence),
                record.stateLength == null ? "" : record.stateLength.toString(),
                record.stateRepeatSubunitLength == null ? "" : record.stateRepeatSubunitLength.toString());
    }

    private static String nullToEmpty(final String s) {
        return s == null ? "" : s;
    }

    private static void writeRow(final Writer writer, final List<String> row) throws IOException {
        writer.write(String.join("\t", row));
        writer.write('\n');
    }
}
