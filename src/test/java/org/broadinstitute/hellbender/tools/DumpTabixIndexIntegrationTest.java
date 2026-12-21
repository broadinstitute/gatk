package org.broadinstitute.hellbender.tools;

import htsjdk.samtools.util.Log;
import org.broadinstitute.hellbender.CommandLineProgramTest;
import org.broadinstitute.hellbender.cmdline.StandardArgumentDefinitions;
import org.broadinstitute.hellbender.testutils.ArgumentsBuilder;
import org.broadinstitute.hellbender.testutils.IntegrationTestSpec;
import org.broadinstitute.hellbender.tools.sv.SiteDepthtoBAF;
import org.testng.Assert;
import org.testng.annotations.Test;

import java.io.ByteArrayInputStream;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.io.PushbackInputStream;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.util.Collections;

public class DumpTabixIndexIntegrationTest extends CommandLineProgramTest {
    @Test
    public void trivialDumpTabixTest() throws IOException {
        final ArgumentsBuilder argsBuilder = new ArgumentsBuilder();
        argsBuilder.add(StandardArgumentDefinitions.INPUT_SHORT_NAME, toolsTestDir + "test.tbi");
        argsBuilder.add(StandardArgumentDefinitions.OUTPUT_SHORT_NAME, "%s");
        final IntegrationTestSpec testSpec =
                new IntegrationTestSpec(argsBuilder.getString(),
                        Collections.singletonList(toolsTestDir + "test.tbi.expected.txt"));
        testSpec.executeTest("dump tabix index", this);
    }

    @Test
    public void pseudobinSummaryEndOffsetTest() throws IOException {
        // uncompressed tabix index: one contig with only the pseudobin, whose chunk start and end
        // virtual offsets have different within-block offsets
        final ByteBuffer buf = ByteBuffer.allocate(128).order(ByteOrder.LITTLE_ENDIAN);
        buf.put(new byte[]{'T', 'B', 'I', 1});
        buf.putInt(1).putInt(2).putInt(1).putInt(2).putInt(3).putInt('#').putInt(0); // nTigs, format, cols, meta, skip
        buf.putInt(5).put(new byte[]{'c', 'h', 'r', '1', 0}); // names
        buf.putInt(1); // nBins
        buf.putInt(37450).putInt(2); // pseudobin, nChunks
        buf.putLong((0x10L << 16) | 0x2).putLong((0x20L << 16) | 0x7); // chunk start, chunk end
        buf.putLong(3).putLong(0); // mapped, unmapped
        buf.putInt(0); // nIntervals
        final ByteArrayOutputStream baos = new ByteArrayOutputStream();
        DumpTabixIndex.dumpTabixIndex(
                new PushbackInputStream(new ByteArrayInputStream(buf.array(), 0, buf.position())),
                new PrintStream(baos));
        Assert.assertTrue(baos.toString().contains("chr1 summary: mapped=3\tplaced=0\tstart=10:2\tend=20:7\n"),
                baos.toString());
    }
}
