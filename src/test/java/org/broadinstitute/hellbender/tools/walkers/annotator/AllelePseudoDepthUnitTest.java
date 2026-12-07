package org.broadinstitute.hellbender.tools.walkers.annotator;

import htsjdk.variant.variantcontext.*;
import org.broadinstitute.hellbender.GATKBaseTest;
import org.broadinstitute.hellbender.testutils.ArtificialAnnotationUtils;
import org.broadinstitute.hellbender.utils.genotyper.AlleleLikelihoods;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.variant.GATKVCFConstants;
import org.testng.Assert;
import org.testng.annotations.Test;

import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import java.util.stream.Collectors;
import java.util.stream.IntStream;

public final class AllelePseudoDepthUnitTest extends GATKBaseTest {

    private static final Allele REF = Allele.create("A", true);
    private static final Allele ALT = Allele.create("C");
    private static final List<Allele> ALLELES = Arrays.asList(REF, ALT);
    private static final String SAMPLE = "sample1";

    private static Genotype annotate(final AllelePseudoDepth annotation, final int refDepth, final int altDepth) {
        final List<GATKRead> refReads = IntStream.range(0, refDepth).mapToObj(i -> ArtificialAnnotationUtils.makeRead(30, 50)).collect(Collectors.toList());
        final List<GATKRead> altReads = IntStream.range(0, altDepth).mapToObj(i -> ArtificialAnnotationUtils.makeRead(30, 50)).collect(Collectors.toList());
        final AlleleLikelihoods<GATKRead, Allele> likelihoods =
                ArtificialAnnotationUtils.makeLikelihoods(SAMPLE, refReads, altReads, -100.0, -100.0, REF, ALT);
        final Genotype g = new GenotypeBuilder(SAMPLE, ALLELES).make();
        final VariantContext vc = new VariantContextBuilder("test", "20", 10, 10, ALLELES).genotypes(Collections.singletonList(g)).make();
        final GenotypeBuilder gb = new GenotypeBuilder(g);
        annotation.annotate(null, vc, g, gb, likelihoods);
        return gb.make();
    }

    @Test
    public void testSampleWithoutEvidenceDoesNotAffectLaterSamples() {
        final AllelePseudoDepth reused = new AllelePseudoDepth();
        final Genotype firstEmpty = annotate(reused, 0, 0);
        final Genotype secondEmpty = annotate(reused, 0, 0);
        final Genotype withEvidence = annotate(reused, 5, 3);
        final Genotype expectedWithEvidence = annotate(new AllelePseudoDepth(), 5, 3);

        for (final String key : Arrays.asList(GATKVCFConstants.PSEUDO_DEPTH_KEY, GATKVCFConstants.PSEUDO_FRACTION_KEY)) {
            Assert.assertEquals(secondEmpty.getExtendedAttribute(key), firstEmpty.getExtendedAttribute(key), key);
            Assert.assertEquals(withEvidence.getExtendedAttribute(key), expectedWithEvidence.getExtendedAttribute(key), key);
        }
    }
}
