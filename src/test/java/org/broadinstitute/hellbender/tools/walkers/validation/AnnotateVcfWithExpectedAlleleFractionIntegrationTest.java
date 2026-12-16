package org.broadinstitute.hellbender.tools.walkers.validation;

import htsjdk.variant.variantcontext.VariantContext;
import org.broadinstitute.hellbender.CommandLineProgramTest;
import org.broadinstitute.hellbender.cmdline.StandardArgumentDefinitions;
import org.broadinstitute.hellbender.testutils.VariantContextTestUtils;
import org.testng.Assert;
import org.testng.annotations.Test;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.util.Arrays;
import java.util.List;
import java.util.stream.Collectors;

/**
 * Created by David Benjamin on 1/31/17.
 */
public class AnnotateVcfWithExpectedAlleleFractionIntegrationTest extends CommandLineProgramTest {

    private static final String VCF_DIRECTORY = toolsTestDir + "mutect/validation/";
    private static final File INPUT_VCF = new File(VCF_DIRECTORY, "dream_4_mixing.vcf");

    // run with made-up mixing fractions and the doctored 2-sample version of DREAM challenge sample 4
    // described in {@link CalculateMixingFractionsIntegrationTest}
    @Test
    public void test() {
        final File table = createTempFile("mixing", ".table");
        final File outputVcf = createTempFile("output", ".vcf");

        final String sample1 = "SAMPLE1";   //as in the input vcf
        final String sample2 = "SAMPLE2";   //as in the input vcf
        final double fraction1 = 0.4;
        final double fraction2 = 0.6;
        MixingFraction.writeMixingFractions(Arrays.asList(new MixingFraction(sample1, fraction1), new MixingFraction(sample2, fraction2)), table);

        final String[] arguments = {
                "-" + StandardArgumentDefinitions.VARIANT_SHORT_NAME, INPUT_VCF.getAbsolutePath(),
                "-" + AnnotateVcfWithExpectedAlleleFraction.MIXING_FRACTIONS_TABLE_NAME, table.getAbsolutePath(),
                "-" + StandardArgumentDefinitions.OUTPUT_SHORT_NAME, outputVcf.getAbsolutePath()
        };

        runCommandLine(arguments);

        final List<VariantContext> input = VariantContextTestUtils.streamVcf(INPUT_VCF)
                .collect(Collectors.toList());
        final List<VariantContext> output = VariantContextTestUtils.streamVcf(outputVcf).collect(Collectors.toList());

        Assert.assertEquals(input.size(), output.size());

        final List<String> inputKeys = input.stream().map(vc -> keyForVariant(vc)).collect(Collectors.toList());
        final List<String> outputKeys = output.stream().map(vc -> keyForVariant(vc)).collect(Collectors.toList());

        Assert.assertEquals(inputKeys, outputKeys);

        final List<Double> alleleFractions = output.stream()
                .map(vc -> vc.getAttributeAsDouble(AnnotateVcfWithExpectedAlleleFraction.EXPECTED_ALLELE_FRACTION_NAME, -1))
                .collect(Collectors.toList());
        // the first few -- 0.2 is sample1 is het, 0.3 is sample 2 is het, 0.5 if both are het
        final List<Double> firstSeveralAlleleFractionsByHand = Arrays.asList(0.2, 0.2, 0.3, 0.2, 0.3, 0.5, 0.3, 0.2, 0.3, 0.3);
        Assert.assertEquals(alleleFractions.subList(0, firstSeveralAlleleFractionsByHand.size()), firstSeveralAlleleFractionsByHand);

        Assert.assertEquals((double) alleleFractions.get(16), 0.7);  // hom var + het
        Assert.assertEquals((double) alleleFractions.get(18), 0.8);  // het + hom var
        Assert.assertEquals((double) alleleFractions.get(26), 0.0);  //both hom ref

    }

    // sample columns that are not in sorted order must still be matched to their own mixing fractions
    @Test
    public void testUnsortedSampleColumns() throws IOException {
        final File table = createTempFile("mixing", ".table");
        final File inputVcf = createTempFile("unsorted", ".vcf");
        final File outputVcf = createTempFile("output", ".vcf");

        MixingFraction.writeMixingFractions(Arrays.asList(new MixingFraction("zebra", 0.3),
                new MixingFraction("alpha", 0.2), new MixingFraction("mike", 0.5)), table);
        Files.write(inputVcf.toPath(), Arrays.asList(
                "##fileformat=VCFv4.2",
                "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
                "##contig=<ID=1,length=1000>",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tzebra\talpha\tmike",
                "1\t100\t.\tA\tC\t.\t.\t.\tGT\t0/1\t0/0\t0/0"));

        runCommandLine(new String[] {
                "-" + StandardArgumentDefinitions.VARIANT_SHORT_NAME, inputVcf.getAbsolutePath(),
                "-" + AnnotateVcfWithExpectedAlleleFraction.MIXING_FRACTIONS_TABLE_NAME, table.getAbsolutePath(),
                "-" + StandardArgumentDefinitions.OUTPUT_SHORT_NAME, outputVcf.getAbsolutePath()
        });

        final List<VariantContext> output = VariantContextTestUtils.streamVcf(outputVcf).collect(Collectors.toList());
        Assert.assertEquals(output.size(), 1);
        // only zebra is het: 0.5 * 0.3
        Assert.assertEquals(output.get(0).getAttributeAsDouble(AnnotateVcfWithExpectedAlleleFraction.EXPECTED_ALLELE_FRACTION_NAME, -1), 0.15, 1.0e-10);
    }

    private static String keyForVariant( final VariantContext variant ) {
        return String.format("%s:%d-%d %s", variant.getContig(), variant.getStart(), variant.getEnd(), variant.getAlleles());
    }
}