package org.broadinstitute.hellbender.tools.walkers.readorientation;

import htsjdk.samtools.util.Histogram;
import org.broadinstitute.hellbender.GATKBaseTest;
import org.broadinstitute.hellbender.utils.Nucleotide;
import org.testng.Assert;
import org.testng.annotations.Test;

import java.util.ArrayList;
import java.util.List;
import java.util.stream.Collectors;

public class DepthOneHistogramsUnitTest extends GATKBaseTest {

    // the order of the histograms (the columns of the alt histogram file) must not depend on hash codes
    @Test
    public void testHistogramsInContextAltAndOrientationOrder() {
        final List<String> expected = new ArrayList<>();
        for (final String context : F1R2FilterConstants.ALL_KMERS) {
            for (final Nucleotide altAllele : Nucleotide.STANDARD_BASES) {
                if (altAllele == F1R2FilterUtils.getMiddleBase(context)) {
                    continue;
                }
                for (final ReadOrientation orientation : ReadOrientation.values()) {
                    expected.add(F1R2FilterUtils.tripletToLabel(context, altAllele, orientation));
                }
            }
        }

        final List<String> labels = new DepthOneHistograms(10).getHistograms().stream()
                .map(Histogram::getValueLabel).collect(Collectors.toList());
        Assert.assertEquals(labels, expected);
    }
}
