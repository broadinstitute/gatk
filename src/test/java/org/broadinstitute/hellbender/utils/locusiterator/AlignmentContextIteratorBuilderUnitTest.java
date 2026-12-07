package org.broadinstitute.hellbender.utils.locusiterator;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMReadGroupRecord;
import org.broadinstitute.hellbender.GATKBaseTest;
import org.broadinstitute.hellbender.engine.AlignmentContext;
import org.broadinstitute.hellbender.utils.read.ArtificialReadUtils;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.testng.Assert;
import org.testng.annotations.Test;

import java.util.Arrays;
import java.util.Iterator;
import java.util.List;
import java.util.stream.Collectors;

public final class AlignmentContextIteratorBuilderUnitTest extends GATKBaseTest {

    @Test
    public void testPileupSamplesFollowHeaderOrder() {
        // header order (B, A) is the reverse of the hash order of the sample names
        final SAMFileHeader header = ArtificialReadUtils.createArtificialSamHeader(1, 1, 1000);
        final List<String> samples = Arrays.asList("B", "A");
        for (final String sample : samples) {
            final SAMReadGroupRecord readGroup = new SAMReadGroupRecord("rg" + sample);
            readGroup.setSample(sample);
            header.addReadGroup(readGroup);
        }

        final GATKRead readA = ArtificialReadUtils.createArtificialRead(header, "readA", 0, 10, 10);
        readA.setReadGroup("rgA");
        final GATKRead readB = ArtificialReadUtils.createArtificialRead(header, "readB", 0, 10, 10);
        readB.setReadGroup("rgB");

        final Iterator<AlignmentContext> iterator = new AlignmentContextIteratorBuilder()
                .build(Arrays.asList(readA, readB).iterator(), header, null, null, false);
        final AlignmentContext context = iterator.next();
        final List<String> readNames = context.getBasePileup().getReads().stream()
                .map(GATKRead::getName).collect(Collectors.toList());
        Assert.assertEquals(readNames, Arrays.asList("readB", "readA"));
    }
}
