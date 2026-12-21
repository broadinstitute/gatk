package org.broadinstitute.hellbender.tools.walkers.mutect.filtering;

import htsjdk.variant.variantcontext.Allele;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.VariantContextBuilder;
import org.broadinstitute.hellbender.GATKBaseTest;
import org.broadinstitute.hellbender.utils.variant.GATKVCFConstants;
import org.testng.Assert;
import org.testng.annotations.Test;

import java.util.Arrays;
import java.util.Collections;

public class MappingQualityFilterUnitTest extends GATKBaseTest {

    // long insertions and long deletions alike are judged by the reference median mapping quality
    @Test
    public void testLongInsertionAndDeletionUseReferenceMappingQuality() {
        final MappingQualityFilter filter = new MappingQualityFilter(30, 5);
        final VariantContext insertion = makeVariant("A", "AGGGGGGG");
        final VariantContext deletion = makeVariant("AGGGGGGG", "A");

        Assert.assertEquals(filter.areAllelesArtifacts(insertion, null, null), Collections.singletonList(false));
        Assert.assertEquals(filter.areAllelesArtifacts(deletion, null, null), Collections.singletonList(false));
    }

    private static VariantContext makeVariant(final String ref, final String alt) {
        return new VariantContextBuilder("source", "1", 100, 100 + ref.length() - 1,
                Arrays.asList(Allele.create(ref, true), Allele.create(alt)))
                .attribute(GATKVCFConstants.MEDIAN_MAPPING_QUALITY_KEY, Arrays.asList(60, 20))
                .make();
    }
}
