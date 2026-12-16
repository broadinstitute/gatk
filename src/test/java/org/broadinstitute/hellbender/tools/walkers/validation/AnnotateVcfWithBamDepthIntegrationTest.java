package org.broadinstitute.hellbender.tools.walkers.validation;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.vcf.VCFFileReader;
import htsjdk.variant.vcf.VCFInfoHeaderLine;
import org.broadinstitute.hellbender.CommandLineProgramTest;
import org.broadinstitute.hellbender.cmdline.StandardArgumentDefinitions;
import org.broadinstitute.hellbender.testutils.VariantContextTestUtils;
import org.broadinstitute.hellbender.utils.read.ArtificialReadUtils;
import org.broadinstitute.hellbender.utils.read.ReadUtils;
import org.testng.Assert;
import org.testng.annotations.Test;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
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

    // an input vcf that already declares BAM_DEPTH (e.g. annotated earlier) must not get a second declaration
    @Test
    public void testInputAlreadyHasBamDepthHeaderLine() throws IOException {
        final SAMFileHeader samHeader = ArtificialReadUtils.createArtificialSamHeader(1, 1, 1000);
        final File bam = createTempFile("empty", ".bam");
        ReadUtils.createCommonSAMWriter(bam, null, samHeader, true, true, false).close();  // indexed bam with no reads
        final File vcf = createTempFile("input", ".vcf");
        Files.write(vcf.toPath(), Arrays.asList(
                "##fileformat=VCFv4.2",
                "##INFO=<ID=" + AnnotateVcfWithBamDepth.POOLED_BAM_DEPTH_ANNOTATION_NAME + ",Number=1,Type=Integer,Description=\"depth from an earlier run\">",
                "##contig=<ID=1,length=1000>",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
                "1\t100\t.\tA\tC\t.\t.\t" + AnnotateVcfWithBamDepth.POOLED_BAM_DEPTH_ANNOTATION_NAME + "=7"));
        final File outputVcf = createTempFile("annotated", ".vcf");

        runCommandLine(new String[] {
                "-" + StandardArgumentDefinitions.VARIANT_SHORT_NAME, vcf.getAbsolutePath(),
                "-" + StandardArgumentDefinitions.INPUT_SHORT_NAME, bam.getAbsolutePath(),
                "-" + StandardArgumentDefinitions.OUTPUT_SHORT_NAME, outputVcf.getAbsolutePath()
        });

        final long bamDepthLinesInOutput;
        try (final VCFFileReader reader = new VCFFileReader(outputVcf, false)) {
            bamDepthLinesInOutput = reader.getFileHeader().getMetaDataInInputOrder().stream()
                    .filter(line -> line instanceof VCFInfoHeaderLine && ((VCFInfoHeaderLine) line).getID().equals(AnnotateVcfWithBamDepth.POOLED_BAM_DEPTH_ANNOTATION_NAME))
                    .count();
        }
        Assert.assertEquals(bamDepthLinesInOutput, 1);
        final List<VariantContext> output = VariantContextTestUtils.streamVcf(outputVcf).collect(Collectors.toList());
        Assert.assertEquals(output.get(0).getAttributeAsInt(AnnotateVcfWithBamDepth.POOLED_BAM_DEPTH_ANNOTATION_NAME, -1), 0);
    }

    private static String keyForVariant( final VariantContext variant ) {
        return String.format("%s:%d-%d %s", variant.getContig(), variant.getStart(), variant.getEnd(), variant.getAlleles());
    }
}