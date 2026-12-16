package org.broadinstitute.hellbender.tools.walkers.validation;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.variant.variantcontext.Allele;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.VariantContextBuilder;
import htsjdk.variant.variantcontext.writer.Options;
import htsjdk.variant.variantcontext.writer.VariantContextWriter;
import htsjdk.variant.variantcontext.writer.VariantContextWriterBuilder;
import htsjdk.variant.vcf.VCFHeader;
import org.broadinstitute.hellbender.CommandLineProgramTest;
import org.broadinstitute.hellbender.cmdline.StandardArgumentDefinitions;
import org.broadinstitute.hellbender.testutils.ArgumentsBuilder;
import org.broadinstitute.hellbender.testutils.VariantContextTestUtils;
import org.broadinstitute.hellbender.tools.walkers.mutect.M2TestingUtils;
import org.broadinstitute.hellbender.utils.read.ArtificialReadUtils;
import org.broadinstitute.hellbender.utils.read.SAMFileGATKReadWriter;
import org.testng.Assert;
import org.testng.annotations.Test;

import java.io.File;
import java.util.Arrays;
import java.util.List;
import java.util.stream.Collectors;

/**
 * Created by davidben on 1/31/17.
 */
public class AnnotateVcfWithBamDepthIntegrationTest extends CommandLineProgramTest {
    private static final String DREAM_BAMS_DIR = largeFileTestDir + "mutect/dream_synthetic_bams/";
    private static final String DREAM_VCFS_DIR = toolsTestDir + "mutect/dream/vcfs/";

    // test on the DREAM bam 1 and accompanying variants
    // depths verified manually in IGV
    @Test
    public void test() {
        final File bam = new File(DREAM_BAMS_DIR, "tumor_1.bam");
        final File vcf = new File(DREAM_VCFS_DIR, "sample_1.vcf");
        final File outputVcf = createTempFile("annotated", ".vcf");

        final String[] arguments = {
                "-" + StandardArgumentDefinitions.VARIANT_SHORT_NAME, vcf.getAbsolutePath(),
                "-" + StandardArgumentDefinitions.INPUT_SHORT_NAME, bam.getAbsolutePath(),
                "-" + StandardArgumentDefinitions.OUTPUT_SHORT_NAME, outputVcf.getAbsolutePath()
        };

        runCommandLine(arguments);

        final List<VariantContext> input = VariantContextTestUtils.streamVcf(vcf)
                .collect(Collectors.toList());
        final List<VariantContext> output = VariantContextTestUtils.streamVcf(outputVcf).collect(Collectors.toList());

        Assert.assertEquals(input.size(), output.size());

        final List<String> inputKeys = input.stream().map(vc -> keyForVariant(vc)).collect(Collectors.toList());
        final List<String> outputKeys = output.stream().map(vc -> keyForVariant(vc)).collect(Collectors.toList());

        Assert.assertEquals(inputKeys, outputKeys);

        final List<Integer> bamDepths = output.stream()
                .map(vc -> vc.getAttributeAsInt(AnnotateVcfWithBamDepth.POOLED_BAM_DEPTH_ANNOTATION_NAME, -1))
                .collect(Collectors.toList());

        final List<Integer> firstSeveralDepthsFromIGV = Arrays.asList(33, 39, 19, 35, 25, 27);

        Assert.assertEquals(bamDepths.subList(0, firstSeveralDepthsFromIGV.size()), firstSeveralDepthsFromIGV);
    }

    // a read with a single aligned base on the variant covers it
    @Test
    public void testSingleBaseReadIsCounted() {
        final SAMFileHeader samHeader = M2TestingUtils.createSamHeader("sample");
        final File bam = createTempFile("reads", ".bam");
        try (final SAMFileGATKReadWriter writer = M2TestingUtils.getBareBonesSamWriter(bam, samHeader)) {
            writer.addRead(ArtificialReadUtils.createArtificialRead(samHeader, "tenBases", 0, 95, "AAAAAAAAAA".getBytes(), new byte[]{30, 30, 30, 30, 30, 30, 30, 30, 30, 30}, "10M"));
            writer.addRead(ArtificialReadUtils.createArtificialRead(samHeader, "oneBase", 0, 100, "A".getBytes(), new byte[]{30}, "1M"));
        }

        final File vcf = createTempFile("variants", ".vcf");
        final VCFHeader vcfHeader = new VCFHeader();
        vcfHeader.setSequenceDictionary(samHeader.getSequenceDictionary());
        try (final VariantContextWriter writer = new VariantContextWriterBuilder().setOutputFile(vcf).unsetOption(Options.INDEX_ON_THE_FLY).build()) {
            writer.writeHeader(vcfHeader);
            writer.add(new VariantContextBuilder("test", samHeader.getSequence(0).getSequenceName(), 100, 100,
                    Arrays.asList(Allele.create("A", true), Allele.create("C"))).make());
        }

        final File outputVcf = createTempFile("annotated", ".vcf");
        runCommandLine(new ArgumentsBuilder().addVCF(vcf).addInput(bam).addOutput(outputVcf));

        final List<VariantContext> output = VariantContextTestUtils.streamVcf(outputVcf).collect(Collectors.toList());
        Assert.assertEquals(output.size(), 1);
        Assert.assertEquals(output.get(0).getAttributeAsInt(AnnotateVcfWithBamDepth.POOLED_BAM_DEPTH_ANNOTATION_NAME, -1), 2);
    }

    private static String keyForVariant( final VariantContext variant ) {
        return String.format("%s:%d-%d %s", variant.getContig(), variant.getStart(), variant.getEnd(), variant.getAlleles());
    }
}