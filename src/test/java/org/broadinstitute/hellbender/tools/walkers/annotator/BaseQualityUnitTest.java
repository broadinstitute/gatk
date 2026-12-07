package org.broadinstitute.hellbender.tools.walkers.annotator;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.variant.variantcontext.*;
import org.broadinstitute.hellbender.utils.genotyper.*;
import org.broadinstitute.hellbender.utils.read.ArtificialReadUtils;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.variant.GATKVCFConstants;
import org.testng.Assert;
import org.testng.annotations.Test;

import java.util.*;

import static org.testng.Assert.*;

/**
 * Created by davidben on 3/24/17.
 */
public class BaseQualityUnitTest {
    final static private String SAMPLE = "SAMPLE";
    final static private Genotype DUMMY_GENOTYPE = new GenotypeBuilder(SAMPLE).make();

    @Test
    public void test() {
        final SAMFileHeader SAM_HEADER = ArtificialReadUtils.createArtificialSamHeader(10, 0, 1000);

        final List<Allele> alleles = Arrays.asList(Allele.create((byte) 'A', true), Allele.create((byte) 'C', false));
        final AlleleList<Allele> alleleList = new IndexedAlleleList<>(alleles);

        // variant is a SNP at position 20
        final int chromosomeIndex = 5;
        final int variantSite = 20;
        final VariantContext vc = new VariantContextBuilder("source", Integer.toString(chromosomeIndex), variantSite, variantSite, alleles).make();
        final org.broadinstitute.hellbender.utils.genotyper.SampleList sampleList = new IndexedSampleList("SAMPLE");

        //7 reads of length = 3 -- the middle base is at the variant position
        final Map<String, List<GATKRead>> readMap = new LinkedHashMap<>();
        final List<GATKRead> reads = new ArrayList<>();
        final byte[] quals = new byte[]{30, 30, 30, 30, 25, 25, 25};
        for (int r = 0; r < quals.length; r++) {
            final GATKRead read = ArtificialReadUtils.createArtificialRead(SAM_HEADER,
                    "RRR00" + r, chromosomeIndex, 19, "ACG".getBytes(), new byte[]{4, quals[r], 55}, "3M");
            read.setMappingQuality(60);
            reads.add(read);
        }
        readMap.put("SAMPLE", reads);

        final AlleleLikelihoods<GATKRead, Allele> likelihoods = new AlleleLikelihoods<>(sampleList, alleleList, readMap);

        //we will make the first four reads ref (median position = 2) and the last three alt (median position 10, hence
        // median distance from end = 1)
        final LikelihoodMatrix<GATKRead, Allele> matrix = likelihoods.sampleMatrix(0);

        // log likelihoods are initialized to 0, so we can "turn on" a read for a particular allele by setting the
        // (allele, read) entry to 10
        matrix.set(0, 0, 10);
        matrix.set(0, 1, 10);
        matrix.set(0, 2, 10);
        matrix.set(0, 3, 10);
        matrix.set(1, 4, 10);
        matrix.set(1, 5, 10);
        matrix.set(1, 6, 10);

        final BaseQuality bq = new BaseQuality();
        final GenotypeBuilder gb = new GenotypeBuilder(DUMMY_GENOTYPE);

        final Map<String, Object> annotation = bq.annotate(null, vc, likelihoods);
        final Genotype g = gb.make();

        final int[] medianAltQuals = (int[]) annotation.get(GATKVCFConstants.MEDIAN_BASE_QUALITY_KEY);

        Assert.assertEquals(medianAltQuals[1], 25);
    }

    @Test
    public void testVariantAlleleMissingFromLikelihoods() {
        final SAMFileHeader SAM_HEADER = ArtificialReadUtils.createArtificialSamHeader(10, 0, 1000);
        final Allele refAllele = Allele.create((byte) 'A', true);
        final Allele altAllele = Allele.create((byte) 'C', false);
        final Allele altAlleleWithoutLikelihoods = Allele.create((byte) 'G', false);

        // the variant has an alt allele that the likelihoods do not
        final VariantContext vc = new VariantContextBuilder("source", "5", 20, 20, Arrays.asList(refAllele, altAllele, altAlleleWithoutLikelihoods)).make();
        final AlleleList<Allele> alleleList = new IndexedAlleleList<>(Arrays.asList(refAllele, altAllele));

        final GATKRead read = ArtificialReadUtils.createArtificialRead(SAM_HEADER, "read", 5, 19, "ACG".getBytes(), new byte[]{4, 30, 55}, "3M");
        read.setMappingQuality(60);
        final Map<String, List<GATKRead>> readMap = Collections.singletonMap(SAMPLE, Collections.singletonList(read));
        final AlleleLikelihoods<GATKRead, Allele> likelihoods = new AlleleLikelihoods<>(new IndexedSampleList(SAMPLE), alleleList, readMap);
        likelihoods.sampleMatrix(0).set(1, 0, 10);

        final int[] medianQuals = (int[]) new BaseQuality().annotate(null, vc, likelihoods).get(GATKVCFConstants.MEDIAN_BASE_QUALITY_KEY);
        Assert.assertEquals(medianQuals, new int[]{0, 30, 0});
    }
}