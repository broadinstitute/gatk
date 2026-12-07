package org.broadinstitute.hellbender.tools.sv;

import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.util.Log;
import org.broadinstitute.hellbender.CommandLineProgramTest;
import org.broadinstitute.hellbender.cmdline.StandardArgumentDefinitions;
import org.broadinstitute.hellbender.testutils.ArgumentsBuilder;
import org.broadinstitute.hellbender.testutils.IntegrationTestSpec;
import org.testng.Assert;
import org.testng.annotations.Test;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.util.Collections;
import java.util.List;

public class CondenseDepthEvidenceIntegrationTest  extends CommandLineProgramTest {
    public static final String printEvidenceTestDir = toolsTestDir + "walkers/sv/printevidence/";
    public static final String sequenceDict = largeFileTestDir + "human_g1k_v37.20.21.dict";

    @Test
    public void positiveTest() throws IOException {
        final ArgumentsBuilder argsBuilder = new ArgumentsBuilder();
        argsBuilder.add(StandardArgumentDefinitions.VERBOSITY_NAME, Log.LogLevel.ERROR.name());
        argsBuilder.add(StandardArgumentDefinitions.SEQUENCE_DICTIONARY_NAME, sequenceDict);
        argsBuilder.add(CondenseDepthEvidence.MIN_INTERVAL_SIZE_ARGNAME, 101);
        argsBuilder.add(StandardArgumentDefinitions.FEATURE_SHORT_NAME, printEvidenceTestDir + "output.test_hg38.rd.txt");
        argsBuilder.add(StandardArgumentDefinitions.OUTPUT_SHORT_NAME, "%s");
        final IntegrationTestSpec testSpec =
                new IntegrationTestSpec(argsBuilder.getString(),
                        Collections.singletonList(printEvidenceTestDir + "merged.rd.txt"));
        testSpec.setOutputFileExtension("rd.txt");
        testSpec.executeTest("positive test", this);
    }

    @Test
    public void negativeTest() throws IOException {
        final ArgumentsBuilder argsBuilder = new ArgumentsBuilder();
        argsBuilder.add(StandardArgumentDefinitions.VERBOSITY_NAME, Log.LogLevel.ERROR.name());
        argsBuilder.add(StandardArgumentDefinitions.SEQUENCE_DICTIONARY_NAME, sequenceDict);
        argsBuilder.add(StandardArgumentDefinitions.FEATURE_SHORT_NAME, printEvidenceTestDir + "no_condense.rd.txt");
        argsBuilder.add(StandardArgumentDefinitions.OUTPUT_SHORT_NAME, "%s");

        // output equal to input, because this file contains rows that can't be merged for various reasons
        final IntegrationTestSpec testSpec =
                new IntegrationTestSpec(argsBuilder.getString(),
                        Collections.singletonList(printEvidenceTestDir + "no_condense.rd.txt"));
        testSpec.setOutputFileExtension("rd.txt");
        testSpec.executeTest("negative test", this);
    }

    @Test
    public void testMaxIntervalSizeIsNotExceeded() throws IOException {
        // the input has 100-base bins, so no two of them fit within 150 bases
        final File output = createTempFile("condensed", ".rd.txt");
        final ArgumentsBuilder argsBuilder = new ArgumentsBuilder();
        argsBuilder.add(StandardArgumentDefinitions.VERBOSITY_NAME, Log.LogLevel.ERROR.name());
        argsBuilder.add(StandardArgumentDefinitions.SEQUENCE_DICTIONARY_NAME, sequenceDict);
        argsBuilder.add(CondenseDepthEvidence.MAX_INTERVAL_SIZE_ARGNAME, 150);
        argsBuilder.add(StandardArgumentDefinitions.FEATURE_SHORT_NAME, printEvidenceTestDir + "output.test_hg38.rd.txt");
        argsBuilder.add(StandardArgumentDefinitions.OUTPUT_SHORT_NAME, output.getAbsolutePath());
        runCommandLine(argsBuilder);

        final List<String> lines = Files.readAllLines(output.toPath());
        Assert.assertTrue(lines.size() > 1);
        for ( final String line : lines.subList(1, lines.size()) ) {
            final String[] fields = line.split("\t");
            Assert.assertTrue(Integer.parseInt(fields[2]) - Integer.parseInt(fields[1]) <= 150, line);
        }
    }
}
