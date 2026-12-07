package org.broadinstitute.hellbender.tools.walkers.qc;

import org.broadinstitute.hellbender.CommandLineProgramTest;
import org.broadinstitute.hellbender.engine.ReadsPathDataSource;
import org.broadinstitute.hellbender.testutils.ArgumentsBuilder;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.testng.Assert;
import org.testng.annotations.Test;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Iterator;
import java.util.List;

public class PostProcessReadsForRSEMIntegrationTest extends CommandLineProgramTest {
    @Test
    public void test(){
        final ArgumentsBuilder args = new ArgumentsBuilder();
        final String testTranscriptomeSam = publicTestDir + "transcriptome_query_sorted_abbr_header.bam";
        final File output = createTempFile("output", "bam");

        args.addInput(testTranscriptomeSam);
        args.addOutput(output.getAbsolutePath());
        args.add("XL", publicTestDir + "gencode_v19_MT_transcriptome_abbr_header.interval_list");
        runCommandLine(args, PostProcessReadsForRSEM.class.getSimpleName());

        final ReadsPathDataSource outputReadSource = new ReadsPathDataSource(output.toPath());
        final Iterator<GATKRead> outputSamIterator = outputReadSource.iterator();

        final List<String> inputReadNames = Arrays.asList("SL-NVZ:HNJ2HDRXY211220:HNJ2HDRXY:2:2101:10004:11804",
                "SL-NVZ:HNJ2HDRXY211220:HNJ2HDRXY:2:2101:10004:27367",
                "SL-NVZ:HNJ2HDRXY211220:HNJ2HDRXY:2:2101:10004:30906",
                "SL-NVZ:HNJ2HDRXY211220:HNJ2HDRXY:2:2101:10004:36761",
                "SL-NVZ:HNJ2HDRXY211220:HNJ2HDRXY:2:2101:10004:9079",
                "SL-NVZ:HNJ2HDRXY211220:HNJ2HDRXY:2:2101:10276:1689"); // aligns to a transcript in MT
        final int[] expectedReadPairCount = new int[] { 4, 5, 2, 1, 7, 0 };
        String currentReadName = inputReadNames.get(0);
        int i = 0;
        int j = 0;
        int count = 0;

        while (outputSamIterator.hasNext()){
            final GATKRead outputRead = outputSamIterator.next();
            // Check that read1 and read2 alternate
            Assert.assertTrue(i % 2 == 0 ? outputRead.isFirstOfPair() : ! outputRead.isFirstOfPair());
            if (! outputRead.getName().equals(currentReadName)){
                Assert.assertEquals(count, 2*expectedReadPairCount[j++]);
                currentReadName = outputRead.getName();
                count = 1;
                i++;
                continue;
            }

            count++;
            i++;
        }

    }

    @Test
    public void testIncompletePairsAreSkipped() throws IOException {
        // "lone" has only a second-of-pair primary alignment; "pair" has a primary pair plus a
        // first-of-pair secondary alignment whose mate is absent. Neither should cause an exception.
        final File input = createTempFile("incomplete_pairs", ".sam");
        Files.write(input.toPath(), Arrays.asList(
                "@HD\tVN:1.6\tSO:queryname",
                "@SQ\tSN:t1\tLN:1000",
                "lone\t131\tt1\t100\t60\t10M\t=\t200\t110\tACGTACGTAC\tIIIIIIIIII",
                "pair\t67\tt1\t100\t60\t10M\t=\t200\t110\tACGTACGTAC\tIIIIIIIIII",
                "pair\t131\tt1\t200\t60\t10M\t=\t100\t-110\tACGTACGTAC\tIIIIIIIIII",
                "pair\t323\tt1\t500\t60\t10M\t=\t600\t110\tACGTACGTAC\tIIIIIIIIII"));
        final File output = createTempFile("output", ".bam");

        final ArgumentsBuilder args = new ArgumentsBuilder();
        args.addInput(input);
        args.addOutput(output);
        runCommandLine(args, PostProcessReadsForRSEM.class.getSimpleName());

        final List<String> outputReads = new ArrayList<>();
        try (final ReadsPathDataSource outputReadSource = new ReadsPathDataSource(output.toPath())) {
            outputReadSource.forEach(r -> outputReads.add(r.getName() + ":" + r.getStart()));
        }
        Assert.assertEquals(outputReads, Arrays.asList("pair:100", "pair:200"));
    }
}
