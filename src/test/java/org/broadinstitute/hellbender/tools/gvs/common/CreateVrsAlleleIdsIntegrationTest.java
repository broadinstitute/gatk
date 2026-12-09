package org.broadinstitute.hellbender.tools.gvs.common;

import org.apache.hadoop.conf.Configuration;
import org.apache.hadoop.fs.Path;
import org.apache.parquet.example.data.Group;
import org.apache.parquet.hadoop.ParquetReader;
import org.apache.parquet.hadoop.example.GroupReadSupport;
import org.broadinstitute.hellbender.CommandLineProgramTest;
import org.broadinstitute.hellbender.engine.ReferenceDataSource;
import org.broadinstitute.hellbender.exceptions.UserException;
import org.broadinstitute.hellbender.testutils.ArgumentsBuilder;
import org.testng.Assert;
import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;

import java.io.BufferedReader;
import java.io.File;
import java.io.IOException;
import java.io.InputStreamReader;
import java.io.OutputStreamWriter;
import java.io.Writer;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Set;
import java.util.TreeMap;
import java.util.stream.Collectors;
import java.util.zip.GZIPInputStream;
import java.util.zip.GZIPOutputStream;

/**
 * CreateVrsAlleleIds must give the IDs ingest gives. The first test runs ingest with VRS IDs on, feeds the tool the
 * vet rows ingest wrote, and requires the same vrs_allele_ids arrays and vrs_allele records: VS-2064's backfill
 * acceptance criterion, at the scale of one sample. The ingest gVCF has no spanning deletion, delins or long repeat,
 * so the second test runs the vrs-python concordance cases, which do, through the tool.
 */
public class CreateVrsAlleleIdsIntegrationTest extends CommandLineProgramTest {

    private static final String REFERENCE = largeFileTestDir + "Homo_sapiens_assembly38.20.21.fasta";
    private static final String INGEST_DIR =
            "src/test/resources/org/broadinstitute/hellbender/tools/gvs/ingest/CreateVariantIngestFiles/";
    private static final String CONCORDANCE_FIXTURE =
            "src/test/resources/org/broadinstitute/hellbender/tools/gvs/ingest/VrsPythonConcordance/expected.tsv";

    // chr20:1000000 is C in the GVS reference.
    private static final long CHR20_1000000 = 20_000_001_000_000L;

    // --- Ingest match ------------------------------------------------------------------------------------------

    private record VetRow(long location, String ref, String alt, List<String> vrsAlleleIds) {}

    @Test
    public void testMatchesIngest() throws IOException {
        final File ingestDir = createTempDir("vrs_ingest");
        final ArgumentsBuilder ingestArgs = new ArgumentsBuilder()
                .add("R", REFERENCE)
                .add("V", INGEST_DIR + "NA12878.haplotypeCalls.reblocked.chr20.100k.manual_nocall.vcf.gz")
                .add("L", INGEST_DIR + "wgs_calling_regions.hg38.chr20.100k.interval_list")
                .add("interval-set-rule", "INTERSECTION")
                .add("output-type", "PARQUET")
                .add("SNM", INGEST_DIR + "test_sample_map.tsv")
                .add("enable-reference-ranges", true)
                .add("enable-vrs-ids", true)
                .add("ref-version", "38")
                .add("output-directory", ingestDir);
        runCommandLine(ingestArgs, "CreateVariantIngestFiles");

        final List<VetRow> vetRows = readVetRows(onlyFile(ingestDir, "vet_"));
        final Set<List<String>> ingestRecords = readVrsAlleleRecords(onlyFile(ingestDir, "vrs_allele_scratch_"));

        // The tool must ignore columns it does not use, such as a vet row's sample_id.
        final File input = createTempFile("vrs_alleles", ".tsv");
        final List<String> inputLines = new ArrayList<>();
        inputLines.add("sample_id\tlocation\tref\talt");
        for (final VetRow row : vetRows) {
            inputLines.add("1\t" + row.location() + "\t" + row.ref() + "\t" + row.alt());
        }
        Files.write(input.toPath(), inputLines);

        final File output = createTempFile("vrs_alleles_out", ".tsv");
        runCommandLine(new ArgumentsBuilder()
                .add("R", REFERENCE)
                .add(CreateVrsAlleleIds.ALLELES_LONG_NAME, input)
                .add("O", output));
        final List<Map<String, String>> outputRows = readTsv(output);

        // vrs_allele_ids, rebuilt from the output in alt_offset order, must equal ingest's for every vet row.
        final Map<String, TreeMap<Integer, String>> idsByRow = new LinkedHashMap<>();
        for (final Map<String, String> row : outputRows) {
            idsByRow.computeIfAbsent(row.get("location") + "\t" + row.get("ref") + "\t" + row.get("alt"),
                    k -> new TreeMap<>()).put(Integer.parseInt(row.get("alt_offset")), row.get("vrs_allele_id"));
        }
        for (final VetRow row : vetRows) {
            final TreeMap<Integer, String> ids = idsByRow.get(row.location() + "\t" + row.ref() + "\t" + row.alt());
            Assert.assertNotNull(ids, "no output for vet row " + row);
            Assert.assertEquals(new ArrayList<>(ids.values()), row.vrsAlleleIds(), "vrs_allele_ids for " + row);
        }

        // The records must be exactly the ones ingest wrote to vrs_allele_scratch.
        final Set<List<String>> toolRecords = outputRows.stream()
                .filter(r -> !r.get("vrs_allele_id").isEmpty())
                .map(r -> CreateVrsAlleleIds.VRS_ALLELE_COLUMNS.stream().map(r::get).collect(Collectors.toList()))
                .collect(Collectors.toSet());
        Assert.assertEquals(toolRecords, ingestRecords, "vrs_allele records");

        // A match is evidence only for the allele classes the data has. Check it has the ones that matter.
        Assert.assertTrue(vetRows.stream().anyMatch(r -> r.alt().contains(",")), "no multi-allelic vet row");
        Assert.assertTrue(ingestRecords.stream().anyMatch(r -> r.get(5).equals(VrsAlleleRecord.STATE_REF_LEN)),
                "no ReferenceLengthExpression record");
        Assert.assertTrue(ingestRecords.stream().anyMatch(r -> r.get(5).equals(VrsAlleleRecord.STATE_LITERAL)
                && r.get(6).length() > 1), "no insertion or MNV literal record");
    }

    // --- vrs-python concordance cases ------------------------------------------------------------------------

    @Test
    public void testConcordanceCases() throws IOException {
        ChromosomeEnum.setRefVersion("38");
        final List<Map<String, String>> expected = readTsv(new File(CONCORDANCE_FIXTURE));

        // One input row per case: its REF and its ALTs in alt_index order.
        final Map<String, List<Map<String, String>>> byCase = new LinkedHashMap<>();
        for (final Map<String, String> row : expected) {
            byCase.computeIfAbsent(row.get("case"), k -> new ArrayList<>()).add(row);
        }
        final Map<String, String> inputKeyOfCase = new LinkedHashMap<>();
        final List<String> inputLines = new ArrayList<>(List.of("location\tref\talt"));
        for (final Map.Entry<String, List<Map<String, String>>> e : byCase.entrySet()) {
            final Map<String, String> first = e.getValue().get(0);
            final long location = SchemaUtils.encodeLocation(first.get("contig"), Integer.parseInt(first.get("pos")));
            final String alts = e.getValue().stream()
                    .sorted((a, b) -> Integer.compare(Integer.parseInt(a.get("alt_index")), Integer.parseInt(b.get("alt_index"))))
                    .map(r -> r.get("alt"))
                    .collect(Collectors.joining(","));
            final String key = location + "\t" + first.get("ref") + "\t" + alts;
            inputKeyOfCase.put(e.getKey(), key);
            inputLines.add(key);
        }
        final File input = createTempFile("vrs_concordance", ".tsv");
        Files.write(input.toPath(), inputLines);

        final File output = createTempFile("vrs_concordance_out", ".tsv");
        runCommandLine(new ArgumentsBuilder()
                .add("R", REFERENCE)
                .add(CreateVrsAlleleIds.ALLELES_LONG_NAME, input)
                .add("O", output));
        final Map<String, Map<String, String>> outputByKey = new LinkedHashMap<>();
        for (final Map<String, String> row : readTsv(output)) {
            outputByKey.put(row.get("location") + "\t" + row.get("ref") + "\t" + row.get("alt") + "\t" +
                    row.get("alt_offset"), row);
        }

        int compared = 0;
        int placeholders = 0;
        for (final Map<String, String> exp : expected) {
            final String label = exp.get("case") + " ALT " + exp.get("alt_index") + " " + exp.get("alt");
            final Map<String, String> actual =
                    outputByKey.get(inputKeyOfCase.get(exp.get("case")) + "\t" + exp.get("alt_index"));
            Assert.assertNotNull(actual, label + ": no output row");
            if (VrsAlleleRecorder.SPANNING_DELETION.equals(exp.get("alt"))) {
                for (final String column : CreateVrsAlleleIds.VRS_ALLELE_COLUMNS) {
                    Assert.assertEquals(actual.get(column), "", label + ": " + column + " for *");
                }
                placeholders++;
                continue;
            }
            if (!exp.get("gvs_differs").isEmpty()) {
                // VrsPythonConcordanceUnitTest pins what GVS returns for these.
                Assert.assertNotEquals(actual.get("vrs_allele_id"), exp.get("allele_id"), label);
                continue;
            }
            Assert.assertEquals(actual.get("vrs_allele_id"), exp.get("allele_id"), label);
            Assert.assertEquals(actual.get("vrs_location_id"), exp.get("location_id"), label);
            Assert.assertEquals(actual.get("ref_genome_coord_start"), exp.get("start"), label);
            Assert.assertEquals(actual.get("ref_genome_coord_end"), exp.get("end"), label);
            Assert.assertEquals(actual.get("state_type"), exp.get("state_type"), label);
            Assert.assertEquals(actual.get("state_sequence"), exp.get("state_sequence"), label);
            Assert.assertEquals(actual.get("state_length"), exp.get("state_length"), label);
            Assert.assertEquals(actual.get("state_repeat_subunit_length"), exp.get("state_repeat_subunit_length"), label);
            compared++;
        }
        Assert.assertTrue(compared > 0 && placeholders > 0,
                "compared " + compared + " ALTs and " + placeholders + " spanning deletions");
    }

    // --- Input handling -------------------------------------------------------------------------------------

    @Test
    public void testGzippedInputAndOutput() throws IOException {
        final File input = createTempFile("vrs_alleles", ".tsv.gz");
        try (Writer w = new OutputStreamWriter(new GZIPOutputStream(Files.newOutputStream(input.toPath())),
                StandardCharsets.UTF_8)) {
            w.write("location\tref\talt\n" + CHR20_1000000 + "\tC\t*,T\n");
        }
        final File output = createTempFile("vrs_alleles_out", ".tsv.gz");
        runCommandLine(new ArgumentsBuilder()
                .add("R", REFERENCE)
                .add(CreateVrsAlleleIds.ALLELES_LONG_NAME, input)
                .add("O", output));

        final List<Map<String, String>> rows = readTsv(output);
        Assert.assertEquals(rows.size(), 2);
        Assert.assertEquals(rows.get(0).get("alt_offset"), "0");
        Assert.assertEquals(rows.get(0).get("vrs_allele_id"), VrsAlleleRecorder.NO_VRS_ALLELE_ID);
        Assert.assertEquals(rows.get(1).get("alt_offset"), "1");
        Assert.assertTrue(rows.get(1).get("vrs_allele_id").startsWith("ga4gh:VA."), rows.get(1).toString());
    }

    @DataProvider(name = "badInput")
    public Object[][] badInput() {
        // Each case names the message it must fail with, so a case cannot pass by failing for another reason.
        return new Object[][]{
                {"symbolic ALT", CHR20_1000000 + "\tC\t<DEL>", "Each ALT must be bases or *, not '<DEL>'"},
                {"empty ALT", CHR20_1000000 + "\tC\tT,", "Each ALT must be bases or *, not ''"},
                {"ref mismatch", CHR20_1000000 + "\tA\tT", "differs from the reference, which has C"},
                {"contig not in reference", "1000000001000\tC\tT", "chr1 is not in the reference's sequence dictionary"},
                {"location encodes no contig", "26000000001000\tC\tT", "does not encode a GVS contig"},
                {"position 0", "20000000000000\tC\tT", "at position 0 is not within chr20"},
                // chr20 is 64,444,167 bases long, so a 2-base ref at its last base runs one base past the end.
                {"ref past contig end", "20000064444167\tCA\tC", "at position 64444167 is not within chr20"},
                {"short row", CHR20_1000000 + "\tC", "has 2 fields, but the header has 3"},
        };
    }

    @Test(dataProvider = "badInput")
    public void testBadInputFails(final String name, final String row, final String message) throws IOException {
        runExpectingBadInput("location\tref\talt\n" + row + "\n", message);
    }

    @Test
    public void testMissingColumnFails() throws IOException {
        runExpectingBadInput("location\tref\talts\n" + CHR20_1000000 + "\tC\tT\n", "has no alt column");
    }

    private void runExpectingBadInput(final String contents, final String message) throws IOException {
        final File input = createTempFile("vrs_bad", ".tsv");
        Files.writeString(input.toPath(), contents);
        final UserException.BadInput e = Assert.expectThrows(UserException.BadInput.class, () ->
                runCommandLine(new ArgumentsBuilder()
                        .add("R", REFERENCE)
                        .add(CreateVrsAlleleIds.ALLELES_LONG_NAME, input)
                        .add("O", createTempFile("vrs_bad_out", ".tsv"))));
        Assert.assertTrue(e.getMessage().contains(message), "expected '" + message + "' in: " + e.getMessage());
    }

    @Test
    public void testAllowRefMismatches() throws IOException {
        // The IDs come from the reference, as at ingest: the given ref contributes only its length. So a 2-base
        // ref that disagrees with the reference gets the ID of the reference's own 2 bases, not that of the
        // 1-base C at the same position.
        final String referenceBases;
        try (ReferenceDataSource reference = ReferenceDataSource.of(new File(REFERENCE).toPath())) {
            referenceBases = new String(reference.queryAndPrefetch("chr20", 1_000_000, 1_000_001).getBases(),
                    StandardCharsets.US_ASCII).toUpperCase();
        }
        Assert.assertNotEquals(referenceBases, "AA");

        final File mismatchedOut = createTempFile("vrs_mismatch_out", ".tsv");
        final Object mismatches = runTool(CHR20_1000000 + "\tAA\tT", mismatchedOut, true);
        final File matchedOut = createTempFile("vrs_match_out", ".tsv");
        final Object matches = runTool(CHR20_1000000 + "\t" + referenceBases + "\tT", matchedOut, false);
        final File shorterOut = createTempFile("vrs_shorter_out", ".tsv");
        runTool(CHR20_1000000 + "\tC\tT", shorterOut, false);

        Assert.assertEquals(mismatches, 1L, "the mismatched row must be counted");
        Assert.assertEquals(matches, 0L);
        final String mismatchedId = readTsv(mismatchedOut).get(0).get("vrs_allele_id");
        Assert.assertEquals(mismatchedId, readTsv(matchedOut).get(0).get("vrs_allele_id"));
        Assert.assertNotEquals(mismatchedId, readTsv(shorterOut).get(0).get("vrs_allele_id"));
    }

    @Test
    public void testLowercaseBasesGetTheUppercaseIds() throws IOException {
        // VrsNormalizer uppercases the reference but not the ALT, so without uppercasing, ct at a C would not
        // trim to an insertion of T, and a lowercase SNV would digest a lowercase sequence.
        final File lowerOut = createTempFile("vrs_lower_out", ".tsv");
        runTool(CHR20_1000000 + "\tc\tct,a", lowerOut, false);
        final File upperOut = createTempFile("vrs_upper_out", ".tsv");
        runTool(CHR20_1000000 + "\tC\tCT,A", upperOut, false);

        final List<Map<String, String>> lower = readTsv(lowerOut);
        final List<Map<String, String>> upper = readTsv(upperOut);
        Assert.assertEquals(lower.size(), 2);
        for (int i = 0; i < lower.size(); i++) {
            Assert.assertEquals(lower.get(i).get("alt"), "ct,a", "alt is echoed as given");
            for (final String column : CreateVrsAlleleIds.VRS_ALLELE_COLUMNS) {
                Assert.assertEquals(lower.get(i).get(column), upper.get(i).get(column), column + " of ALT " + i);
            }
        }
    }

    @Test
    public void testLineNumberCountsBlankLines() throws IOException {
        // The header is line 1, the blank line 2, the good row 3, so the short row is line 4.
        runExpectingBadInput("location\tref\talt\n\n" + CHR20_1000000 + "\tC\tT\n" + CHR20_1000000 + "\tC\n",
                "Line 4 of ");
    }

    private Object runTool(final String row, final File output, final boolean allowRefMismatches) throws IOException {
        final File input = createTempFile("vrs_alleles", ".tsv");
        Files.writeString(input.toPath(), "location\tref\talt\n" + row + "\n");
        return runCommandLine(new ArgumentsBuilder()
                .add("R", REFERENCE)
                .add(CreateVrsAlleleIds.ALLELES_LONG_NAME, input)
                .add("O", output)
                .add(CreateVrsAlleleIds.ALLOW_REF_MISMATCHES_LONG_NAME, allowRefMismatches));
    }

    // --- Helpers ----------------------------------------------------------------------------------------------

    private static File onlyFile(final File dir, final String prefix) {
        final List<File> files = Arrays.stream(Objects.requireNonNull(dir.listFiles()))
                .filter(f -> f.getName().startsWith(prefix) && f.getName().endsWith(".parquet"))
                .toList();
        Assert.assertEquals(files.size(), 1, "expected one " + prefix + "*.parquet in " + dir);
        return files.get(0);
    }

    private static List<VetRow> readVetRows(final File parquet) throws IOException {
        final List<VetRow> rows = new ArrayList<>();
        try (ParquetReader<Group> reader = ParquetReader.builder(new GroupReadSupport(), new Path(parquet.toURI()))
                .withConf(new Configuration()).build()) {
            Group g;
            while ((g = reader.read()) != null) {
                final List<String> ids = new ArrayList<>();
                for (int i = 0; i < g.getFieldRepetitionCount("vrs_allele_ids"); i++) {
                    ids.add(g.getString("vrs_allele_ids", i));
                }
                rows.add(new VetRow(g.getLong("location", 0), g.getString("ref", 0), g.getString("alt", 0), ids));
            }
        }
        Assert.assertFalse(rows.isEmpty(), "no vet rows in " + parquet);
        return rows;
    }

    /** vrs_allele_scratch rows as lists of the vrs_allele columns, with an absent optional column as "". */
    private static Set<List<String>> readVrsAlleleRecords(final File parquet) throws IOException {
        final Set<List<String>> records = new HashSet<>();
        try (ParquetReader<Group> reader = ParquetReader.builder(new GroupReadSupport(), new Path(parquet.toURI()))
                .withConf(new Configuration()).build()) {
            Group g;
            while ((g = reader.read()) != null) {
                final List<String> record = new ArrayList<>();
                for (final String column : CreateVrsAlleleIds.VRS_ALLELE_COLUMNS) {
                    if (g.getFieldRepetitionCount(column) == 0) {
                        record.add("");
                    } else {
                        record.add(g.getType().getType(column).asPrimitiveType().getPrimitiveTypeName()
                                == org.apache.parquet.schema.PrimitiveType.PrimitiveTypeName.INT64
                                ? Long.toString(g.getLong(column, 0)) : g.getString(column, 0));
                    }
                }
                records.add(record);
            }
        }
        Assert.assertFalse(records.isEmpty(), "no VRS records in " + parquet);
        return records;
    }

    /** Rows of a TSV, optionally gzipped, keyed by its header; lines starting with # are skipped. */
    private static List<Map<String, String>> readTsv(final File tsv) throws IOException {
        final List<Map<String, String>> rows = new ArrayList<>();
        try (BufferedReader reader = new BufferedReader(new InputStreamReader(tsv.getName().endsWith(".gz")
                ? new GZIPInputStream(Files.newInputStream(tsv.toPath()))
                : Files.newInputStream(tsv.toPath()), StandardCharsets.UTF_8))) {
            List<String> header = null;
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.startsWith("#")) {
                    continue;
                }
                final String[] fields = line.split("\t", -1);
                if (header == null) {
                    header = Arrays.asList(fields);
                    continue;
                }
                Assert.assertEquals(fields.length, header.size(), "malformed row in " + tsv + ": " + line);
                final Map<String, String> row = new LinkedHashMap<>();
                for (int i = 0; i < fields.length; i++) {
                    row.put(header.get(i), fields[i]);
                }
                rows.add(row);
            }
        }
        return rows;
    }
}
