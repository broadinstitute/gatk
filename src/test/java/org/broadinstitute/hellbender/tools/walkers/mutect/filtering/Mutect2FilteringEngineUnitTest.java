package org.broadinstitute.hellbender.tools.walkers.mutect.filtering;

import com.google.common.primitives.Doubles;
import htsjdk.variant.variantcontext.Allele;
import htsjdk.variant.variantcontext.GenotypeBuilder;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.VariantContextBuilder;
import htsjdk.variant.vcf.VCFHeader;
import org.broadinstitute.hellbender.tools.walkers.mutect.Mutect2;
import org.testng.Assert;
import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;

import java.io.File;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;

public class Mutect2FilteringEngineUnitTest {
    @DataProvider(name = "falsePositiveRateData")
    public Object[][] makeFalsePositiveRateData() {
        return new Object[][]{
                {new double[]{0.01, 0.01, 0.05, 0.01, 0.3, 0.4}, 0.1, 0.3},
                // If there are ties e.g. 0.9's below, set the threshold such that the expected false positive rate does not exceed the requested max false positive rate
                // Filtering variants with p > 0.9 gives you the expected false positive rate of 0.076 > 0.5, so the threshold must be 0.01
                {new double[]{0.01, 0.01, 0.9, 0.9, 0.9}, 0.05, 0.01},
                {new double[]{0.01, 0.01, 0.01, 0.01, 0.01}, 0.05, 1.0}, // The FPR never exceeds the max FPR so do not filter
                {new double[]{0.99, 0.99, 0.99, 1.0, 1.0}, 0.05, 0.0}, // Impossible to meet the FPR with this data so filter everything
                {new double[]{0.01, 0.01, 0.05, 0.01, 0.3, 0.4}, 0.0, 0.0},
        };
    }

    @Test(dataProvider = "falsePositiveRateData")
    public void testCalculateThreshold(final double[] posteriors,
                                       final double maxErrorRate,
                                       final double expectedThreshold) {
        final double threshold = ThresholdCalculator.calculateThresholdBasedOnFalseDiscoveryRate(Doubles.asList(posteriors), maxErrorRate);
        Assert.assertEquals(threshold, expectedThreshold);
    }

    @DataProvider(name = "symbolicAlleleOrder")
    public Object[][] makeSymbolicAlleleOrderData() {
        final Allele ref = Allele.create("A", true);
        final Allele alt = Allele.create("C");
        return new Object[][]{
                {Arrays.asList(ref, alt, Allele.NON_REF_ALLELE)},
                {Arrays.asList(ref, Allele.NON_REF_ALLELE, alt)},
        };
    }

    // a site whose only real alt allele passes every filter must not be failed, wherever the symbolic allele is
    @Test(dataProvider = "symbolicAlleleOrder")
    public void testSymbolicAltAlleleDoesNotFailPassingSite(final List<Allele> alleles) {
        final Mutect2FilteringEngine engine = new Mutect2FilteringEngine(new M2FiltersArgumentCollection(),
                new VCFHeader(Collections.emptySet(), Collections.singletonList("tumor")), new File("nonexistent.stats"));
        final VariantContext vc = new VariantContextBuilder("source", "1", 100, 100, alleles)
                .genotypes(new GenotypeBuilder("tumor", alleles.subList(0, 2)).make())
                .make();
        final VariantContext filtered = engine.applyFiltersAndAccumulateOutputStats(vc, null);
        Assert.assertFalse(filtered.isFiltered(), "unexpected site filters " + filtered.getFilters());
    }
}
