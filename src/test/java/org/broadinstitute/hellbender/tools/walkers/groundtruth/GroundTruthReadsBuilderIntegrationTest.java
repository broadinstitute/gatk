package org.broadinstitute.hellbender.tools.walkers.groundtruth;

import org.broadinstitute.hellbender.CommandLineProgramTest;
import org.broadinstitute.hellbender.testutils.IntegrationTestSpec;
import org.broadinstitute.hellbender.tools.walkers.variantrecalling.FlowTestConstants;
import org.testng.Assert;
import org.testng.annotations.Test;

import java.io.File;
import java.io.IOException;
import java.util.Arrays;
import java.util.LinkedList;
import java.util.List;

public class GroundTruthReadsBuilderIntegrationTest extends CommandLineProgramTest {

    public static final boolean UPDATE_EXACT_MATCH_EXPECTED_OUTPUTS = false;

    private static String testDir = publicTestDir + FlowTestConstants.GROUND_TRUTH_DATA_DIR;

    @Test
    public void assertThatExpectedOutputUpdateToggleIsDisabled() {
        Assert.assertFalse(UPDATE_EXACT_MATCH_EXPECTED_OUTPUTS, "The toggle to update expected outputs should not be left enabled");
    }

    @Test
    public void testBasic() throws IOException {

        final File outputDir = createTempDir("testGroundTruthTest");
        final File expectedFile = new File(testDir + "/ground_truth_output.csv");
        final File outputFile = UPDATE_EXACT_MATCH_EXPECTED_OUTPUTS ? expectedFile : new File(outputDir + "/ground_truth_output.csv");

        final String[] args =buildCommonArgs(outputFile);

        runCommandLine(args);  // no assert, just make sure we don't throw

        // make sure we've generated the otuput file
        Assert.assertTrue(outputFile.exists());

        // walk the output and expected files, compare non-comment lines
        if ( !UPDATE_EXACT_MATCH_EXPECTED_OUTPUTS ) {
            IntegrationTestSpec.assertEqualTextFiles(outputFile, expectedFile);
        }
    }

    @Test
    public void testBasicLimitOutputSize() throws IOException {

        final File outputDir = createTempDir("testGroundTruthTest");
        final File expectedFile = new File(testDir + "/ground_truth_output_limited.csv");
        final File outputFile = UPDATE_EXACT_MATCH_EXPECTED_OUTPUTS ? expectedFile : new File(outputDir + "/ground_truth_output_limited.csv");

        final List<String> args = new LinkedList<>(Arrays.asList(buildCommonArgs(outputFile)));
        args.add("--max-output-reads");
        args.add("2");

        runCommandLine(args);  // no assert, just make sure we don't throw

        // make sure we've generated the otuput file
        Assert.assertTrue(outputFile.exists());

        // walk the output and expected files, compare non-comment lines
        if ( !UPDATE_EXACT_MATCH_EXPECTED_OUTPUTS ) {
            IntegrationTestSpec.assertEqualTextFiles(outputFile, expectedFile);
        }
    }

    @Test
    public void testSubsamplingIsReproducible() throws IOException {

        final File outputDir = createTempDir("testGroundTruthTest");
        final File outputFile1 = new File(outputDir + "/ground_truth_output_subsampled1.csv");
        final File outputFile2 = new File(outputDir + "/ground_truth_output_subsampled2.csv");

        for ( final File outputFile : Arrays.asList(outputFile1, outputFile2) ) {
            final List<String> args = new LinkedList<>(Arrays.asList(buildCommonArgs(outputFile)));
            args.set(args.indexOf("--subsampling-ratio") + 1, "0.5");
            args.set(args.indexOf("--intervals") + 1, "chr6:31172223-31272223");
            runCommandLine(args);
        }

        // two runs with the same arguments should select the same reads
        IntegrationTestSpec.assertEqualTextFiles(outputFile1, outputFile2);
    }

    private String[] buildCommonArgs(final File outputFile) {

        return new String[] {
                "-R", largeFileTestDir + "/Homo_sapiens_assembly38.fasta.gz",
                "-I", testDir + "/150548_1-UGAv3-2.highconf.q60.chr6_30000000_40000000.cram",
                "--maternal-ref", testDir + "/chr6_HG001_maternal.fa",
                "--paternal-ref", testDir + "/chr6_HG001_paternal.fa",
                "--ancestral-translators-base-path", testDir,
                "--output-csv", outputFile.getAbsolutePath(),
                "--subsampling-ratio", "1.0",
                "--intervals", "chr6:31172223-32980498",
                "--likelihood-calculation-engine", "FlowBased",
                "--gt-debug", "false",
                "--output-flow-length", "404",
                "--haplotype-output-padding-size", "0",
                "--fill-trimmed-reads", "false",
                "--fill-softclipped-reads", "false",
                "--false-snp-compensation", "true"
        };
    }
}
