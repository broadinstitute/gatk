package org.broadinstitute.hellbender.tools.walkers.mutect.filtering;

import htsjdk.variant.variantcontext.Allele;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.VariantContextBuilder;
import org.broadinstitute.hellbender.GATKBaseTest;
import org.broadinstitute.hellbender.utils.variant.GATKVCFConstants;
import org.testng.Assert;
import org.testng.annotations.Test;

import java.util.Arrays;

public class AlleleFilterUtilsUnitTest extends GATKBaseTest {

    // e.g. NuMTFilterTool run on a vcf that was not produced by FilterMutectCalls
    @Test
    public void testGetMergedASFilterStringWithoutExistingASFilterStatus() {
        final VariantContext vc = new VariantContextBuilder("source", "chrM", 100, 100,
                Arrays.asList(Allele.create("A", true), Allele.create("C"), Allele.create("G"))).make();
        Assert.assertFalse(vc.hasAttribute(GATKVCFConstants.AS_FILTER_STATUS_KEY));

        final String merged = AlleleFilterUtils.getMergedASFilterString(vc, Arrays.asList(true, false), GATKVCFConstants.POSSIBLE_NUMT_FILTER_NAME);
        Assert.assertEquals(merged, GATKVCFConstants.POSSIBLE_NUMT_FILTER_NAME + "|" + GATKVCFConstants.SITE_LEVEL_FILTERS);
    }
}
