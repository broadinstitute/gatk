package org.broadinstitute.hellbender.tools.walkers.mutect;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.variant.variantcontext.Allele;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.VariantContextBuilder;
import org.broadinstitute.hellbender.GATKBaseTest;
import org.broadinstitute.hellbender.utils.Utils;
import org.broadinstitute.hellbender.utils.genotyper.AlleleLikelihoods;
import org.broadinstitute.hellbender.utils.genotyper.IndexedAlleleList;
import org.broadinstitute.hellbender.utils.genotyper.IndexedSampleList;
import org.broadinstitute.hellbender.utils.genotyper.LikelihoodMatrix;
import org.broadinstitute.hellbender.utils.haplotype.Haplotype;
import org.broadinstitute.hellbender.utils.read.ArtificialReadUtils;
import org.broadinstitute.hellbender.utils.read.Fragment;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.testng.Assert;
import org.testng.annotations.Test;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

public class FeaturizedReadSetsUnitTest extends GATKBaseTest {

    // downsampling reads must use the GATK random generator so that the output is reproducible
    @Test
    public void testDownsamplingIsReproducible() {
        final SAMFileHeader header = ArtificialReadUtils.createArtificialSamHeader(1, 1, 1000);
        final String sample = "SAMPLE";
        final List<Allele> alleles = Arrays.asList(Allele.create("A", true), Allele.create("C"));
        final VariantContext vc = new VariantContextBuilder("source", "1", 120, 120, alleles).make();

        // each read gets its own read group, whose index is the first entry of the read's feature vector
        final int numReads = 20;
        final List<GATKRead> reads = new ArrayList<>();
        final Map<String, Integer> readGroupIndices = new HashMap<>();
        for (int n = 0; n < numReads; n++) {
            final GATKRead read = ArtificialReadUtils.createArtificialRead(header, "read" + n, 0, 100, 50);
            read.setIsPaired(true);
            read.setIsFirstOfPair();
            read.setMatePosition("1", 200);
            read.setFragmentLength(150);
            read.setReadGroup("rg" + n);
            readGroupIndices.put("rg" + n, n);
            reads.add(read);
        }

        final AlleleLikelihoods<GATKRead, Allele> likelihoods = new AlleleLikelihoods<>(new IndexedSampleList(sample),
                new IndexedAlleleList<>(alleles), Collections.singletonMap(sample, reads));
        final LikelihoodMatrix<GATKRead, Allele> matrix = likelihoods.sampleMatrix(0);
        for (int n = 0; n < numReads; n++) {
            matrix.set(0, n, 0);
            matrix.set(1, n, -10);
        }
        final AlleleLikelihoods<Fragment, Haplotype> haplotypeLikelihoods = new AlleleLikelihoods<>(new IndexedSampleList(sample),
                new IndexedAlleleList<>(new Haplotype("A".getBytes(), true)), Collections.singletonMap(sample, Collections.<Fragment>emptyList()));

        final int downsample = 5;
        Utils.resetRandomGenerator();
        final List<List<List<Integer>>> firstRun = FeaturizedReadSets.getReadVectors(vc, Collections.singletonList(sample),
                likelihoods, haplotypeLikelihoods, downsample, downsample, M2ArgumentCollection.PermutectDatasetMode.ILLUMINA, readGroupIndices);
        Utils.resetRandomGenerator();
        final List<List<List<Integer>>> secondRun = FeaturizedReadSets.getReadVectors(vc, Collections.singletonList(sample),
                likelihoods, haplotypeLikelihoods, downsample, downsample, M2ArgumentCollection.PermutectDatasetMode.ILLUMINA, readGroupIndices);

        Assert.assertEquals(firstRun.get(0).size(), downsample);
        // with an unseeded shuffle the chance of drawing the same 5 of 20 reads in the same order twice is ~5e-7
        Assert.assertEquals(secondRun, firstRun);
    }
}
