package org.broadinstitute.hellbender.tools.walkers.vqsr;

import htsjdk.variant.variantcontext.VariantContext;
import org.broadinstitute.hellbender.CommandLineProgramTest;
import org.broadinstitute.hellbender.cmdline.StandardArgumentDefinitions;
import org.broadinstitute.hellbender.exceptions.UserException;
import org.broadinstitute.hellbender.testutils.ArgumentsBuilder;
import org.broadinstitute.hellbender.testutils.EnvironmentTestUtils;
import org.broadinstitute.hellbender.testutils.VariantContextTestUtils;
import org.broadinstitute.hellbender.utils.io.IOUtils;
import org.broadinstitute.hellbender.utils.io.Resource;
import org.broadinstitute.hellbender.utils.python.PythonExecutorBase;
import org.broadinstitute.hellbender.utils.python.PythonScriptExecutor;
import org.broadinstitute.hellbender.utils.variant.GATKVCFConstants;
import org.testng.Assert;
import org.testng.annotations.Test;

import java.io.File;
import java.util.Arrays;
import java.util.Iterator;
import java.util.stream.Collectors;

public class NVScoreVariantsIntegrationTest extends CommandLineProgramTest {
    private static final String inputVCF = largeFileTestDir + "VQSR/recalibrated_chr20_start.vcf";
    private static final String inputBAM = largeFileTestDir + "VQSR/g94982_contig_20_start_bamout.bam";
    private static final String reference = b37_reference_20_21;

    private static final double EPSILON_FOR_1D = 0.01;
    private static final double EPSILON_FOR_2D = 0.01;

    @Test(groups = {"python"})
    public void test1DModel() {
        final File tempVcf = createTempFile("test1DModel", ".vcf");
        final File expectedVcf = new File(largeFileTestDir + "VQSR/expected/cnn_1d_chr20_subset_expected.vcf");

        final ArgumentsBuilder argsBuilder = new ArgumentsBuilder();
        argsBuilder.add(StandardArgumentDefinitions.VARIANT_LONG_NAME, inputVCF)
                .add(StandardArgumentDefinitions.OUTPUT_LONG_NAME, tempVcf.getAbsolutePath())
                .add(StandardArgumentDefinitions.REFERENCE_LONG_NAME, reference);

        runCommandLine(argsBuilder);

        assertInfoFieldsAreClose(tempVcf, expectedVcf, GATKVCFConstants.CNN_1D_KEY, EPSILON_FOR_1D);
    }

    @Test(groups = {"python"})
    public void test2DModel() {
        final File tempVcf = createTempFile("test2DModel", ".vcf");
        final File expectedVcf = new File(largeFileTestDir + "VQSR/expected/cnn_2d_chr20_subset_expected.vcf");

        final ArgumentsBuilder argsBuilder = new ArgumentsBuilder();
        argsBuilder.add(StandardArgumentDefinitions.VARIANT_LONG_NAME, inputVCF)
                .add(StandardArgumentDefinitions.OUTPUT_LONG_NAME, tempVcf.getAbsolutePath())
                .add(StandardArgumentDefinitions.REFERENCE_LONG_NAME, reference)
                .add(StandardArgumentDefinitions.INPUT_LONG_NAME, inputBAM)
                .add("tensor-type", NVScoreVariants.TensorType.read_tensor.name());

        runCommandLine(argsBuilder);

        assertInfoFieldsAreClose(tempVcf, expectedVcf, GATKVCFConstants.CNN_2D_KEY, EPSILON_FOR_2D);
    }

    // PyTorch 2.6 changed the default of torch.load to weights_only=True; the model files must still load with that default
    @Test(groups = {"python"})
    public void testModelsLoadWithWeightsOnlyDefault() {
        final File script = IOUtils.writeTempResource(new Resource(NVScoreVariants.NV_SCORE_VARIANTS_SCRIPT, NVScoreVariants.class));
        for (final String model : Arrays.asList(NVScoreVariants.NV_SCORE_VARIANTS_1D_MODEL, NVScoreVariants.NV_SCORE_VARIANTS_2D_MODEL)) {
            final File modelFile = IOUtils.writeTempResourceFromPath(model, null);
            final String command = String.join("\n",
                    "import argparse, functools, runpy, torch",
                    "torch.load = functools.partial(torch.load, weights_only=True)",
                    String.format("runpy.run_path('%s', run_name='nvscorevariants')['get_model'](argparse.Namespace(), '%s')",
                            script.getAbsolutePath(), modelFile.getAbsolutePath()));
            Assert.assertTrue(new PythonScriptExecutor(PythonExecutorBase.PythonExecutableName.PYTHON3, true).executeCommand(command, null, null), "could not load " + model);
        }
    }

    @Test(
        expectedExceptions = UserException.NotAvailableInGatkLiteDocker.class,
        singleThreaded = true
    )
    public void testInGatkLiteDocker() {
        EnvironmentTestUtils.checkWithGATKDockerPropertySet(() -> {
            final File tempVcf = createTempFile("test1DModel", ".vcf");

            final ArgumentsBuilder argsBuilder = new ArgumentsBuilder();
            argsBuilder.add(StandardArgumentDefinitions.VARIANT_LONG_NAME, inputVCF)
                    .add(StandardArgumentDefinitions.OUTPUT_LONG_NAME, tempVcf.getAbsolutePath())
                    .add(StandardArgumentDefinitions.REFERENCE_LONG_NAME, reference);

            runCommandLine(argsBuilder);
        });
    }

    private void assertInfoFieldsAreClose(final File actualVcf, final File expectedVcf, final String infoKey, final double epsilon) {
        Iterator<VariantContext> expectedVi = VariantContextTestUtils.streamVcf(expectedVcf).collect(Collectors.toList()).iterator();
        Iterator<VariantContext> actualVi = VariantContextTestUtils.streamVcf(actualVcf).collect(Collectors.toList()).iterator();
        boolean failed = false;
        int totalCount = 0;
        int mismatchCount = 0;
        int annotationMismatchCount = 0;
        while (expectedVi.hasNext() && actualVi.hasNext()) {
            totalCount++;
            VariantContext expectedVc = expectedVi.next();
            VariantContext actualVc = actualVi.next();
            Assert.assertEquals(actualVc.getContig(), expectedVc.getContig(), "Variants from actual and expected VCFs do not match in their location");
            Assert.assertEquals(actualVc.getStart(), expectedVc.getStart(), "Variants from actual and expected VCFs do not match in their location");

            if( expectedVc.hasAttribute(infoKey) != actualVc.hasAttribute(infoKey)) {
                annotationMismatchCount++;
                failed = true;
            }

            double expectedScore = expectedVc.getAttributeAsDouble(infoKey, 0.0); // Different defaults trigger failures on missing scores
            double actualScore = actualVc.getAttributeAsDouble(infoKey, epsilon+1.0);
            double diff = Math.abs(expectedScore-actualScore);
            if ( diff > epsilon) {
                mismatchCount++;
                System.err.println( "scores at " + expectedVc.getContig() + ":" + expectedVc.getStart() + " differed by " + diff
                        + " (expected: " + expectedScore +", actual:" + actualScore + ")," +
                        " which is greater than the allowed tolerance of " + epsilon);
                failed = true;
            }
        }
        if( totalCount == 0 ) {
            failed = true;
        }
        Assert.assertFalse(failed, "Test failed with " + mismatchCount + " significant differences out of " + totalCount +".\n" +
                "There were " + annotationMismatchCount + " sites where the score annotations were present in one file but not the other.");

        Assert.assertTrue(!expectedVi.hasNext() && !actualVi.hasNext());
    }
}
