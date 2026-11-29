package org.broadinstitute.hellbender.tools.walkers;

import htsjdk.samtools.seekablestream.SeekablePathStream;
import htsjdk.samtools.util.FileExtensions;
import htsjdk.samtools.util.Locatable;
import htsjdk.variant.utils.VCFHeaderReader;
import htsjdk.variant.vcf.VCFFileReader;
import htsjdk.variant.variantcontext.Allele;
import htsjdk.variant.variantcontext.Genotype;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.vcf.VCFConstants;
import htsjdk.variant.vcf.VCFHeader;
import htsjdk.variant.vcf.VCFHeaderLineCount;
import org.apache.commons.codec.digest.DigestUtils;
import org.apache.commons.lang3.tuple.Pair;
import org.broadinstitute.barclay.argparser.CommandLineException;
import org.broadinstitute.hellbender.CommandLineProgramTest;
import org.broadinstitute.hellbender.cmdline.StandardArgumentDefinitions;
import org.broadinstitute.hellbender.exceptions.GATKException;
import org.broadinstitute.hellbender.exceptions.UserException;
import org.broadinstitute.hellbender.testutils.ArgumentsBuilder;
import org.broadinstitute.hellbender.testutils.GenomicsDBTestUtils;
import org.broadinstitute.hellbender.testutils.VariantContextTestUtils;
import org.broadinstitute.hellbender.tools.genomicsdb.GenomicsDBArgumentCollection;
import org.broadinstitute.hellbender.tools.genomicsdb.GenomicsDBImport;
import org.broadinstitute.hellbender.tools.walkers.annotator.RMSMappingQuality;
import org.broadinstitute.hellbender.tools.walkers.annotator.allelespecific.AS_QualByDepth;
import org.broadinstitute.hellbender.tools.walkers.genotyper.GenotypeCalculationArgumentCollection;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.Utils;
import org.broadinstitute.hellbender.utils.io.IOUtils;
import org.broadinstitute.hellbender.utils.runtime.ProcessController;
import org.broadinstitute.hellbender.utils.variant.GATKVCFConstants;
import org.broadinstitute.hellbender.utils.variant.writers.IntervalFilteringVcfWriter;
import org.broadinstitute.hellbender.utils.variant.VariantContextGetters;
import org.testng.Assert;
import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;

import javax.ws.rs.core.Variant;
import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.nio.file.StandardCopyOption;
import java.security.NoSuchAlgorithmException;
import java.util.*;
import java.util.function.BiConsumer;
import java.util.stream.Collectors;
import java.util.stream.Stream;

public class GenotypeGVCFsIntegrationTest extends CommandLineProgramTest {
    //GenotypeGVCFs test coverage should include:
    // * HaplotypeCaller GVCFs
    // * HaplotypeCaller GVCFs post-processed with ReblockGVCF
    // * DRAGEN GVCFs (versions 3.4 and 3.7.8)
    // * DRAGEN GVCFs (3.4 & 3.7.8) post-processed with ReblockGVCF
    //Note that tests may need to create a temp GenomicsDB to take multiple input GVCFs

    // If true, update the expected outputs in tests that assert an exact match vs. prior output,
    // instead of actually running the tests. Can be used with "./gradlew test --tests org.broadinstitute.hellbender.tools.walkers.GenotypeGVCFsIntegrationTest"
    // to update all of the exact-match tests at once. After you do this, you should look at the
    // diffs in the new expected outputs in git to confirm that they are consistent with expectations.
    private static final boolean UPDATE_EXACT_MATCH_EXPECTED_OUTPUTS = false;

    private static final List<String> NO_EXTRA_ARGS = Collections.emptyList();
    private static final String BASE_PAIR_EXPECTED = "gvcf.basepairResolution.gatk3.7_30_ga4f720357.output.vcf";
    private static final String b38_reference_20_21 = largeFileTestDir + "Homo_sapiens_assembly38.20.21.fasta";
    private static final String BASE_PAIR_GVCF = "gvcf.basepairResolution.gvcf";
    private static final double TLOD_THRESHOLD = 4.0;

    private static final File CEUTRIO_20_21_GATK3_4_G_VCF = new File(largeFileTestDir, "gvcfs/CEUTrio.20.21.gatk3.4.g.vcf");
    private static final String CEUTRIO_20_21_EXPECTED_VCF = "CEUTrio.20.21.gatk3.7_30_ga4f720357.expected.vcf";
    private static final File NA12878_HG37 = new File(toolsTestDir + "GenomicsDBImport/expected.testGVCFMode.gatk4.g.vcf");
    private static final List<String> ATTRIBUTES_WITH_JITTER = Arrays.asList(
            "AS_QD",
            "QD",//TODO QD and AS_QD have cap values and anything that reaches that is randomized.  It's difficult to reproduce the same random numbers across gatk3 -> 4
            "FS");//TODO There's some bug in either gatk3 or gatk4 fisherstrand that's making them not agree still, I'm not sure which is correct
    private static final List<String> ATTRIBUTES_TO_IGNORE = Arrays.asList("FS","RAW_MQ","RGQ","MQ"); //MQ data format and key have changed since GATK3

    private static final String ALLELE_SPECIFIC_DIRECTORY = toolsTestDir + "walkers/annotator/allelespecific";

    @DataProvider(name = "gvcfsToGenotype")
    public Object[][] gvcfsToGenotype() {
        return new Object[][]{
                //combine not supported yet, see https://github.com/broadinstitute/gatk/issues/2429 and https://github.com/broadinstitute/gatk/issues/2584
                //{"combine.single.sample.pipeline.1.vcf", null, Arrays.asList("-V", getTestFile("combine.single.sample.pipeline.2.vcf").toString() , "-V", getTestFile("combine.single.sample.pipeline.3.vcf").toString()), b37_reference_20_21},

                {getTestFile("leadingDeletion.g.vcf"), getTestFile("leadingDeletionRestrictToStartExpected.vcf"), Arrays.asList("-L", "20:69512-69513", "--"+ StandardArgumentDefinitions.VARIANT_OUTPUT_INTERVAL_FILTERING_MODE_LONG_NAME, IntervalFilteringVcfWriter.Mode.STARTS_IN.toString()), b37_reference_20_21},
                {getTestFile("leadingDeletion.g.vcf"), getTestFile("leadingDeletionExpected.vcf"), Arrays.asList("-L", "20:69512-69513"), b37_reference_20_21},
                {getTestFile(BASE_PAIR_GVCF), getTestFile( BASE_PAIR_EXPECTED), NO_EXTRA_ARGS, b37_reference_20_21}, //base pair level gvcf
                {getTestFile("testUpdatePGT.gvcf"), getTestFile( "testUpdatePGT.gatk3.7_30_ga4f720357.output.vcf"), NO_EXTRA_ARGS, b37_reference_20_21},   //testUpdatePGT
                {getTestFile("gvcfExample1.vcf"), getTestFile( "gvcfExample1.gatk3.7_30_ga4f720357.expected.vcf"), NO_EXTRA_ARGS, b37_reference_20_21}, //single sample vcf
                {getTestFile("gvcfExample1.vcf"), getTestFile( "gvcfExample1.gatk3.7_30_ga4f720357.expected.vcf"), Arrays.asList("-L", "20"), b37_reference_20_21}, //single sample vcf with -L

                {getTestFile("combined_genotype_gvcf_exception.original.vcf"), getTestFile( "combined_genotype_gvcf_exception.gatk3.7_30_ga4f720357.output.vcf"), NO_EXTRA_ARGS, b37_reference_20_21}, //test that an input vcf with 0/0 already in GT field is overwritten
                {getTestFile("combined_genotype_gvcf_exception.nocall.vcf"), getTestFile( "combined_genotype_gvcf_exception.gatk3.7_30_ga4f720357.output.vcf"), NO_EXTRA_ARGS, b37_reference_20_21},  //same test as above but with ./.
                {getTestFile(BASE_PAIR_GVCF), getTestFile("ndaTest.gatk3.7_30_ga4f720357.expected.vcf"), Collections.singletonList("--annotate-with-num-discovered-alleles"), b37_reference_20_21},  //annotating with the number of alleles discovered option
                {getTestFile(BASE_PAIR_GVCF), getTestFile("maxAltAllelesTest.gatk3.7_30_ga4f720357.expected.vcf"), Arrays.asList("--max-alternate-alleles", "1"), b37_reference_20_21 }, //restricting the max number of alt alleles
                {getTestFile(BASE_PAIR_GVCF), getTestFile("standardConfTest.gatk3.7_30_ga4f720357.expected.vcf"), Arrays.asList("-stand-call-conf", "300"),b37_reference_20_21}, //set minimum calling threshold
                {getTestFile("spanningDel.combined.g.vcf"), getTestFile( "spanningDel.combined.gatk3.7_30_ga4f720357.expected.vcf"), NO_EXTRA_ARGS, b37_reference_20_21},
                {getTestFile("spanningDel.delOnly.g.vcf"), getTestFile( "spanningDel.delOnly.gatk3.7_30_ga4f720357.expected.vcf"), NO_EXTRA_ARGS, b37_reference_20_21},
                {getTestFile("spanningDel.depr.delOnly.g.vcf"), getTestFile( "spanningDel.depr.delOnly.gatk3.7_30_ga4f720357.expected.vcf" ), NO_EXTRA_ARGS, b37_reference_20_21},
                {getTestFile("ad-bug-input.vcf"), getTestFile( "ad-bug-gatk3.7_30_ga4f720357-output.vcf"), NO_EXTRA_ARGS, b37_reference_20_21}, //Bad AD Propagation Haploid Bug
                {CEUTRIO_20_21_GATK3_4_G_VCF, getTestFile(CEUTRIO_20_21_EXPECTED_VCF), Arrays.asList("--dbsnp", largeFileTestDir + "dbsnp_138.b37.20.21.vcf"), b37_reference_20_21},
                {getTestFile("CEUTrio.20.21.missingIndel.g.vcf"), getTestFile( "CEUTrio.20.21.missingIndel.gatk3.7_30_ga4f720357.expected.vcf"), Arrays.asList("--dbsnp", "src/test/resources/large/dbsnp_138.b37.20.21.vcf"), b37_reference_20_21},
                {new File(largeFileTestDir + "gvcfs/gatk3.7_30_ga4f720357.24_sample.21.g.vcf"), new File( largeFileTestDir + "gvcfs/gatk3.7_30_ga4f720357.24_sample.21.expected.vcf"), NO_EXTRA_ARGS, b38_reference_20_21},
                {getTestFile("chr21.bad.pl.g.vcf"), getTestFile( "chr21.bad.pl.gatk3.7_30_ga4f720357.expected.vcf"), Arrays.asList("-L", "chr21:28341770-28341790"), b38_reference_20_21},

                {new File(largeFileTestDir + "gvcfs/combined.gatk3.7_30_ga4f720357.g.vcf.gz"),  new File(largeFileTestDir + "gvcfs/combined.gatk3.7_30_ga4f720357.expected.vcf"), NO_EXTRA_ARGS, b38_reference_20_21},

                //Tests for Allele-Specific Annotations
                {new File(ALLELE_SPECIFIC_DIRECTORY, "NA12878.AS.chr20snippet.g.vcf"), getTestFile( "AS_Annotations.gatk3.7_30_ga4f720357.expected.vcf"), Arrays.asList( "-A", "ClippingRankSumTest", "-G", "AS_StandardAnnotation", "-G", "StandardAnnotation"), b37_reference_20_21},
                {new File(ALLELE_SPECIFIC_DIRECTORY, "NA12878.AS.chr20snippet.g.vcf"), getTestFile( "AS_Annotations.keepRawCombined.expected.vcf"), Arrays.asList( "-A", "ClippingRankSumTest", "-G", "AS_StandardAnnotation", "-G", "StandardAnnotation", "-keep-combined"), b37_reference_20_21},
                //input GVCF doesn't have AS annotations, just new RAW_MQandDP format; expected output annotations include AS_QD because that can be calculated from genotypes; definitely should have MQ and retain F1R2:F2R1 for OxoG in FORMAT
                {getTestFile( "withOxoGReadCounts.g.vcf"), getTestFile( "withOxoGReadCounts.vcf"), Arrays.asList("-G", "AS_StandardAnnotation", "-G", "StandardAnnotation"), b37_reference_20_21},

                {getTestFile( "multiSamples.g.vcf"), getTestFile( "multiSamples.expected.g.vcf"), Arrays.asList( "-A", "ClippingRankSumTest", "-G", "AS_StandardAnnotation", "-G", "StandardAnnotation"), b37_reference_20_21},
                {getTestFile( "testAlleleSpecificAnnotations.CombineGVCF.output.g.vcf"), getTestFile( "testAlleleSpecificAnnotations.CombineGVCF.expected.g.vcf"), Arrays.asList( "-A", "ClippingRankSumTest", "-G", "AS_StandardAnnotation", "-G", "StandardAnnotation"), b37_reference_20_21},

                // all sites/--include-non-variant-sites tests
                // The results from these tests differ from GATK3 in the following ways:
                //  - sites where the only alternate allele is a spanning deletion are emitted by GATK3, but not emitted by GATK4
                //  - LowQual variants are not emitted by GATK3, but are emitted by GATK4
                //  - GATK3 added `AN` annotations to non-variant sites, but GATK3 does not
                {getTestFile(BASE_PAIR_GVCF), getTestFile( "expected/gvcf.basepairResolution.includeNonVariantSites.vcf"), Collections.singletonList("--" + GenotypeGVCFs.ALL_SITES_LONG_NAME), b37_reference_20_21 },
                {getTestFile( "combine.single.sample.pipeline.1.vcf"),
                        getTestFile( "expected/combine.single.sample.pipeline.1.include_nonvariant.vcf"),
                        Arrays.asList( " --" + GenotypeGVCFs.ALL_SITES_LONG_NAME + " -L 20:10,030,000-10,033,000 -L 20:10,386,000-10,386,500 "),
                        b37_reference_20_21},
                {getTestFile( "combine.single.sample.pipeline.2.vcf"),
                        getTestFile( "expected/combine.single.sample.pipeline.2.include_nonvariant.vcf"),
                        Arrays.asList( " --" + GenotypeGVCFs.ALL_SITES_LONG_NAME + " -L 20:10,030,000-10,033,000 -L 20:10,386,000-10,386,500 "),
                        b37_reference_20_21},
                {getTestFile( "combine.single.sample.pipeline.3.vcf"),
                        getTestFile( "expected/combine.single.sample.pipeline.3.include_nonvariant.vcf"),
                        Arrays.asList( " --" + GenotypeGVCFs.ALL_SITES_LONG_NAME + " -L 20:10,030,000-10,033,000 -L 20:10,386,000-10,386,500 "),
                        b37_reference_20_21},
                // combined, with intervals
                {getTestFile( "combined.single.sample.pipeline.gatk3.vcf"),
                        getTestFile( "expected/combined.single.sample.pipeline.include_nonvariant.vcf"),
                        Arrays.asList( " --" + GenotypeGVCFs.ALL_SITES_LONG_NAME + " -L 20:10,030,000-10,033,000 -L 20:10,386,000-10,386,500 "),
                        b37_reference_20_21},
                // test site 10096905 - 10096907 to force coverage around a spanning deletion only site, and 20:10624924-1062492 to
                // force coverage around a multi-allelic variant that includes a spanning deletion
                {getTestFile( "combined.single.sample.pipeline.gatk3.vcf"),
                        getTestFile( "expected/testSpanningDeletion.vcf"),
                        Arrays.asList( " --" + GenotypeGVCFs.ALL_SITES_LONG_NAME + " -L 20:10,096,905-10,096,907 -L 20:10624924-10624926"),
                        b37_reference_20_21},

                // test site 20:10,012,730-10,012,740 to force coverage around LowQual site
                {getTestFile( "combined.single.sample.pipeline.gatk3.vcf"),
                        getTestFile( "expected/includeLowQualSites.vcf"),
                        Arrays.asList( " --" + GenotypeGVCFs.ALL_SITES_LONG_NAME + " -L 20:10,012,730-10,012,740"),
                        b37_reference_20_21},

                //23 highly multi-allelic sites across 54 1000G exomes to test allele subsetting and QUAL calculation
                //plus one 10-allele WGS variant that's all hom-ref with one GT that has unnormalized PLs from some sort of GenomicsDB corner case
                //this VCF still has the haploid-looking GDB no-calls as in sample NA21137 at position chr1:3836468 -- allegedly GATK 4.2.5.0 from February 7, 2022, possibly due to --call-genotypes
                {getTestFile("multiallelicQualRegression.vcf "),
                        getTestFile("multiallelicQualRegression.expected.vcf"),
                        NO_EXTRA_ARGS, hg38Reference}
        };
    }

    @DataProvider(name = "singleSampleGVCFWithNewMQFormat")
    public Object[][] singleSampleGVCFWithNewMQFormat() {
        return new Object[][]{
                {NA12878_HG37, getTestFile("newMQcalc.singleSample.genotyped.vcf"), new SimpleInterval("20", 1, 11_000_000), b37_reference_20_21}
        };
    }

    @DataProvider(name = "GVCFsWithNewMQFormat")
    public Object[][] GVCFsWithNewMQFormat() {
        return new Object[][]{
                {NA12878_HG37, getTestFile("newMQcalc.singleSample.genotyped.vcf"), new SimpleInterval("20", 1, 11_000_000), b37_reference_20_21},
                {new File(getTestDataDir() + "/walkers/CombineGVCFs/newMQcalc.combined.g.vcf"), getTestFile("newMQcalc.combined.genotyped.vcf"), new SimpleInterval("20", 1, 11_000_000), b37_reference_20_21}
        };
    }

    /*
     * Make sure that someone didn't leave the UPDATE_EXACT_MATCH_EXPECTED_OUTPUTS toggle turned on
     */
    @Test
    public void assertThatExpectedOutputUpdateToggleIsDisabled() {
        Assert.assertFalse(UPDATE_EXACT_MATCH_EXPECTED_OUTPUTS, "The toggle to update expected outputs should not be left enabled");
    }

    /*
    This test is useful for testing changes in GATK4 versus different versions of GATK3.
    To use, set GATK3_PATH to point to a particular version of gatk, then enable this test and run.

    It will cache the gatk3 outputs in a folder called gatk3results, it does it's best to avoid reusing bad results by
    comparing the md5 of the gatk3 path, input file path, reference, and commandline, but it doesn't know about internal changes to files
    You have to manually delete the cache if you make changes inside the input files.

    The expected outputs based on gatk3's results will be put in a folder called expectedResults.
    These are overwritten during each test, the names are based on the name of the existing expected output file.

    This method should be removed after GenotypeGVCFs has been completely validated against GATK3.
     */
    @Test(dataProvider = "gvcfsToGenotype", enabled = false)
    public void compareToGATK3(File input, File outputFile, List<String> extraArgs, String reference) throws IOException, NoSuchAlgorithmException {
        final String GATK3_PATH = "gatk3.7-30-ga4f720357.jar";
        final String params = GATK3_PATH + input.getAbsolutePath() + extraArgs.stream().collect(Collectors.joining()) + reference;
        final String md5 = DigestUtils.md5Hex(params);
        final File gatk3ResultsDir = new File("gatk3results");
        if(! gatk3ResultsDir.exists()){
            Assert.assertTrue(gatk3ResultsDir.mkdir());
        }
        final File gatk3Result = new File(gatk3ResultsDir, md5 + ".vcf");
        if (!gatk3Result.exists()) {
            List<String> gatk3Command = new ArrayList<>(
                    Arrays.asList("java", "-jar", GATK3_PATH, "-T", "GenotypeGVCFs"));
            gatk3Command.add("-V");
            gatk3Command.add(input.getAbsolutePath());
            gatk3Command.add("-o");
            gatk3Command.add(gatk3Result.getAbsolutePath());
            gatk3Command.add("-R");
            gatk3Command.add(reference);
            gatk3Command.addAll(extraArgs);

            runProcess(new ProcessController(), gatk3Command.toArray(new String[gatk3Command.size()]));
        } else {
            System.out.println("Found precomputed gatk3Result");
        }
        final Path expectedResultsDir = Paths.get("expectedResults");
        if ( !Files.exists(expectedResultsDir)) {
            Files.createDirectory(expectedResultsDir);
        }
        Files.copy(gatk3Result.toPath(), expectedResultsDir.resolve(outputFile.getName()), StandardCopyOption.REPLACE_EXISTING);

        assertGenotypesMatch(input, gatk3Result, extraArgs, reference);
        assertVariantContextsMatch(input, gatk3Result, extraArgs, reference);
    }

    @Test(dataProvider = "gvcfsToGenotype")
    public void testGenotypesOnly(File input, File expected, List<String> extraArgs, String reference) throws IOException {
        final List<String> extra = new ArrayList<>(extraArgs);
        assertGenotypesMatch(input, expected, extra, reference);
    }

    @DataProvider
    //this is different from the above data provider because we can currently only load a single interval into a genomics db in a sane way
    //so we need to provide a list of intervals and then look at each one
    public Object[][] getGVCFsForGenomicsDB(){
        return new Object[][]{
                {getTestFile(BASE_PAIR_GVCF), getTestFile(BASE_PAIR_EXPECTED), new SimpleInterval("20", 1, 11_000_000), b37_reference_20_21},
                {CEUTRIO_20_21_GATK3_4_G_VCF, getTestFile("CEUTrio.20.gatk3.7_30_ga4f720357.expected.vcf"), new SimpleInterval("20", 1, 11_000_000), b37_reference_20_21},
                {CEUTRIO_20_21_GATK3_4_G_VCF, getTestFile("CEUTrio.21.gatk3.7_30_ga4f720357.expected.vcf"), new SimpleInterval("21", 1, 11_000_000), b37_reference_20_21}
        };
    }

    @DataProvider
    public Object[][] getGVCFsForGenomicsDBOverMultipleIntervals() {
        LinkedList<SimpleInterval> intervals = new LinkedList<SimpleInterval>();
        //[ 10000117, 10020107 ]
        int base = 10000117;
        for (int i = 0; i < 1000; ++i)
            intervals.add(new SimpleInterval("20", base + 20 * i, base + 20 * i + 10)); //intervals of size 10 separated by 10

        return new Object[][]{
                {CEUTRIO_20_21_GATK3_4_G_VCF, getTestFile("NA12878.mergedIntervals.vcf"), intervals, b37_reference_20_21}
        };
    }

    //this only tests single-sample
    @Test(dataProvider = "getGVCFsForGenomicsDB", timeOut = 1000000)
    public void assertMatchingGenotypesFromGenomicsDB(File input, File expected, Locatable interval, String reference) throws IOException {
        final File tempGenomicsDB = GenomicsDBTestUtils.createTempGenomicsDB(input, interval);
        final String genomicsDBUri = GenomicsDBTestUtils.makeGenomicsDBUri(tempGenomicsDB);
        final List<String> args = new ArrayList<String>();
        args.add("--"+GenotypeCalculationArgumentCollection.MAX_ALTERNATE_ALLELES_LONG_NAME);
        args.add("2");
        runGenotypeGVCFSAndAssertCount(genomicsDBUri, args, 2, VariantContextTestUtils::assertVariantContextMaxAltAlleleCount, reference);

        args.clear();
        args.add("--"+GenotypeCalculationArgumentCollection.MAX_ALTERNATE_ALLELES_LONG_NAME);
        args.add("8");
        runGenotypeGVCFSAndAssertComparison(genomicsDBUri, expected, args, VariantContextTestUtils::assertVariantContextsHaveSameGenotypes, reference);

        // The default option with GenomicsDB input uses VCFCodec for decoding, test BCFCodec explicitly
        args.add("--"+GenomicsDBArgumentCollection.USE_BCF_CODEC_LONG_NAME);
        runGenotypeGVCFSAndAssertComparison(genomicsDBUri, expected, args, VariantContextTestUtils::assertVariantContextsHaveSameGenotypes, reference);
    }

    @Test  //here GDBMaxAlts is greater than GGVCFsMaxAlts
    public void testMaxAltsToCombineInGenomicsDB() throws IOException {
        //multi-input tests
        //8 ALT VC will get dropped if GDB max is < 8 because GDB doesn't return PLs and GGVCFs drops variants with no PLs
        final String gnarlyTestPath = toolsTestDir + "walkers/GnarlyGenotyper/";
        final List<File> inputs = Arrays.asList(new File(gnarlyTestPath + "sample6.vcf"),
                new File(gnarlyTestPath + "sample7.vcf"),
                new File(gnarlyTestPath + "sample8.vcf"),
                new File(gnarlyTestPath + "sample9.vcf"));
        final SimpleInterval interval =  new SimpleInterval("chr20", 257008, 257008);
        final File tempGenomicsDB2 = GenomicsDBTestUtils.createTempGenomicsDB(inputs, interval);
        final String genomicsDBUri2 = GenomicsDBTestUtils.makeGenomicsDBUri(tempGenomicsDB2);
        final List<String> args = new ArrayList<>();
        args.add("--"+GenomicsDBArgumentCollection.MAX_ALTS_LONG_NAME);
        args.add("7");
        args.add("--"+GenotypeCalculationArgumentCollection.MAX_ALTERNATE_ALLELES_LONG_NAME);
        args.add("5");
        final File output = runGenotypeGVCFS(genomicsDBUri2, null, args, hg38Reference);
        final Pair<VCFHeader, List<VariantContext>> outputDataNoVariant = VariantContextTestUtils.readEntireVCFIntoMemory(output.getAbsolutePath());
        Assert.assertTrue(outputDataNoVariant.getRight().isEmpty());

        //8 ALT VC will be output if GDB max is >= 8, but with only as many ALTs are requested in the GenotypeCalculationArguments
        final List<String> args2 = new ArrayList<String>();
        args.add("--"+GenomicsDBArgumentCollection.MAX_ALTS_LONG_NAME);
        args.add("15");
        args.add("--"+GenotypeCalculationArgumentCollection.MAX_ALTERNATE_ALLELES_LONG_NAME);
        args.add("5");
        runGenotypeGVCFSAndAssertComparison(genomicsDBUri2, getTestFile("fourSamplesEightAlts.expected.vcf"), args2,
                VariantContextTestUtils::assertVariantContextsHaveSameGenotypes, hg38Reference);
    }

    @Test(expectedExceptions = UserException.BadInput.class)
    public void testGDBMaxAltsLessThanGGVCFsMaxAlts() {
        final File input = CEUTRIO_20_21_GATK3_4_G_VCF;
        final SimpleInterval interval =  new SimpleInterval("20", 1, 11_000_000);
        final File tempGenomicsDB = GenomicsDBTestUtils.createTempGenomicsDB(input, interval);
        final String genomicsDBUri = GenomicsDBTestUtils.makeGenomicsDBUri(tempGenomicsDB);
        final List<String> args = new ArrayList<String>();
        args.add("--"+GenotypeCalculationArgumentCollection.MAX_ALTERNATE_ALLELES_LONG_NAME);
        args.add("20");
        args.add("--"+GenomicsDBArgumentCollection.MAX_ALTS_LONG_NAME);
        args.add("2"); // Too small max_alternate_alleles arg to GenomicsDB, should throw
        File output = runGenotypeGVCFS(genomicsDBUri, null, args, b37_reference_20_21);
    }

    @Test(expectedExceptions = UserException.BadInput.class)
    public void testGDBMaxAltsEqualsGGVCFsMaxAlts() {
        final File input = CEUTRIO_20_21_GATK3_4_G_VCF;
        final SimpleInterval interval =  new SimpleInterval("20", 1, 11_000_000);
        final File tempGenomicsDB = GenomicsDBTestUtils.createTempGenomicsDB(input, interval);
        final String genomicsDBUri = GenomicsDBTestUtils.makeGenomicsDBUri(tempGenomicsDB);
        final List<String> args = new ArrayList<String>();
        args.add("--"+GenomicsDBArgumentCollection.MAX_ALTS_LONG_NAME);
        args.add("5");
        args.add("--"+GenotypeCalculationArgumentCollection.MAX_ALTERNATE_ALLELES_LONG_NAME);
        args.add("5"); // GenomicsDB value needs to be at least one more than this, should throw
        File output = runGenotypeGVCFS(genomicsDBUri, null, args, b37_reference_20_21);
    }

    @Test
    public void testGenotypingOnVCWithMissingPLs() {
        //this regression test input:
        // 1) is missing PLs because it had more than the allowed number of alts for GDB
        // 2) has enough GQ0 samples to achieve a QUAL high enough to pass the initial threshold
        final String input = toolsTestDir + "/walkers/GenotypeGVCFs/test.tooManyAltsNoPLs.g.vcf";
       final List<String> args = new ArrayList<String>();
        args.add("-G");
        args.add("StandardAnnotation");
        args.add("-G");
        args.add("AS_StandardAnnotation");
        final File output = runGenotypeGVCFS(input, null, args, hg38Reference);
        final Pair<VCFHeader, List<VariantContext>> outputData = VariantContextTestUtils.readEntireVCFIntoMemory(output.getAbsolutePath());
        //only variant is a big variant that shouldn't get output because it is missing PLs, but we should skip it gracefully
        Assert.assertEquals(outputData.getRight().size(),0);
    }

    @Test
    public void testGQ0Heterozygote() {
        //this variant has a GQ0 het and lots of ALT alleles
        final String input2 = toolsTestDir + "/walkers/GenotypeGVCFs/badHet.g.vcf";
        final List<String> args2 = new ArrayList<String>();
        args2.add("-G");
        args2.add("StandardAnnotation");
        args2.add("-G");
        args2.add("AS_StandardAnnotation");
        final File output2 = runGenotypeGVCFS(input2, null, args2, hg38Reference);
        final Pair<VCFHeader, List<VariantContext>> outputData2 = VariantContextTestUtils.readEntireVCFIntoMemory(output2.getAbsolutePath());
        Assert.assertEquals(outputData2.getRight().size(), 1);
        final VariantContext vc = outputData2.getRight().get(0);
        Assert.assertEquals(vc.getAlleles().size(), 4);
        //GQ0 het still gets called
        final Genotype g = vc.getGenotype("NA20845");
        Assert.assertTrue(g.isHet());
        Assert.assertTrue(g.hasGQ());
        Assert.assertEquals(g.getGQ(), 0);
        Assert.assertTrue(g.hasPL());
        Assert.assertTrue(g.getPL()[0] > 0);
        //GQ0s with DP>0 still have data
        final Genotype g2 = vc.getGenotype("NA20846");
        Assert.assertTrue(g2.isNoCall());
        Assert.assertTrue(g2.hasDP());
        Assert.assertEquals(g2.getDP(), 9);
        //this was a compressed reblocked GVCF so we don't expect PLs
        Assert.assertFalse(g2.hasPL());
    }

    @Test
    public void testNonRefHomVar() {
        //this variant includes a <NON_REF>/<NON_REF> hom-var
        final String input2 = toolsTestDir + "/walkers/GenotypeGVCFs/anotherError.g.vcf";
        final List<String> args2 = new ArrayList<String>();
        args2.add("-G");
        args2.add("StandardAnnotation");
        args2.add("-G");
        args2.add("AS_StandardAnnotation");
        final File output2 = runGenotypeGVCFS(input2, null, args2, hg38Reference);
        final Pair<VCFHeader, List<VariantContext>> outputData2 = VariantContextTestUtils.readEntireVCFIntoMemory(output2.getAbsolutePath());
        Assert.assertEquals(outputData2.getRight().size(), 1);
        final VariantContext vc = outputData2.getRight().get(0);
        //input <NON_REF>/<NON_REF> should go to ./. with no attributes
        final Genotype g = vc.getGenotype("NA20869");
        Assert.assertTrue(g.isNoCall());
        Assert.assertFalse(g.hasAD());
        Assert.assertFalse(g.hasDP());
        Assert.assertFalse(g.hasGQ());
        Assert.assertFalse(g.hasPL());
    }

    private void runAndCheckGenomicsDBOutput(final ArgumentsBuilder args, final File expected, final File output) {
        Utils.resetRandomGenerator();
        runCommandLine(args);

        // Note that if this isn't working it will take *FOREVER*
        // runs in 0.06 minutes with no input intervals specified
        final List<VariantContext> expectedVC = VariantContextTestUtils.getVariantContexts(expected);
        final List<VariantContext> actualVC = VariantContextTestUtils.getVariantContexts(output);
        VariantContextTestUtils.assertForEachElementInLists(actualVC, expectedVC, VariantContextTestUtils::assertVariantContextsHaveSameGenotypes);
    }

    @Test(dataProvider = "getGVCFsForGenomicsDBOverMultipleIntervals")
    public void testGenotypeGVCFsMultiIntervalGDBQuery(File input, File expected, List<Locatable> intervals, String reference) {
        final File tempGenomicsDB = GenomicsDBTestUtils.createTempGenomicsDB(input, intervals, true);
        final String genomicsDBUri = GenomicsDBTestUtils.makeGenomicsDBUri(tempGenomicsDB);

        final File output = createTempFile("genotypegvcf", ".vcf");

        final ArgumentsBuilder args = new ArgumentsBuilder();
        args.addReference(new File(reference))
                .add("V", genomicsDBUri);
        args.addOutput(output);
        intervals.forEach(args::addInterval);
        args.add(GenomicsDBImport.MERGE_INPUT_INTERVALS_LONG_NAME, true);
        args.add(StandardArgumentDefinitions.VARIANT_OUTPUT_INTERVAL_FILTERING_MODE_LONG_NAME, IntervalFilteringVcfWriter.Mode.STARTS_IN);  //note that this will restrict calls to just the specified intervals

        runAndCheckGenomicsDBOutput(args, expected, output);

        // The default option with GenomicsDB input uses VCFCodec for decoding, test BCFCodec explicitly
        args.addRaw("--"+GenomicsDBArgumentCollection.USE_BCF_CODEC_LONG_NAME);
        runAndCheckGenomicsDBOutput(args, expected, output);
    }

    //this tests single-sample with new MQ format
    @Test (dataProvider = "singleSampleGVCFWithNewMQFormat")
    public void assertMatchingAnnotationsFromGenomicsDB_newMQformat(File input, File expected, Locatable interval, String reference) throws IOException {
        final File tempGenomicsDB = GenomicsDBTestUtils.createTempGenomicsDB(input, interval);
        final String genomicsDBUri = GenomicsDBTestUtils.makeGenomicsDBUri(tempGenomicsDB);

        final VCFHeader header = VCFHeaderReader.readHeaderFrom(new SeekablePathStream(IOUtils.getPath(expected.getAbsolutePath())));
        final List<String> attributesToFilter = Stream.concat(ATTRIBUTES_WITH_JITTER.stream(), ATTRIBUTES_TO_IGNORE.stream()).collect(Collectors.toList());
        runGenotypeGVCFSAndAssertComparison(genomicsDBUri, expected, NO_EXTRA_ARGS, (a, e) -> VariantContextTestUtils.assertVariantContextsAreEqualAlleleOrderIndependent(a, e, ATTRIBUTES_TO_IGNORE, ATTRIBUTES_WITH_JITTER, header), reference);

        // The default option with GenomicsDB input uses VCFCodec for decoding, test BCFCodec explicitly
        final List<String> args = new ArrayList<String>();
        args.add("--"+GenomicsDBArgumentCollection.USE_BCF_CODEC_LONG_NAME);
        runGenotypeGVCFSAndAssertComparison(genomicsDBUri, expected, args, (a, e) -> VariantContextTestUtils.assertVariantContextsAreEqualAlleleOrderIndependent(a, e, ATTRIBUTES_TO_IGNORE, ATTRIBUTES_WITH_JITTER, header), reference);
    }

    @Test(dataProvider = "gvcfsToGenotype")
    public void testEntireVariantContext(File input, File expected, List<String> extraArgs, String reference) throws IOException {
        assertVariantContextsMatch(input, expected, extraArgs, reference);
    }

    private void assertVariantContextsMatch(File input, File expected, List<String> extraArgs, String reference) throws IOException {
        try {
            final VCFHeader header = VCFHeaderReader.readHeaderFrom(new SeekablePathStream(IOUtils.getPath(expected.getAbsolutePath())));
            runGenotypeGVCFSAndAssertComparison(input, expected, extraArgs, (a, e) -> VariantContextTestUtils.assertVariantContextsAreEqualAlleleOrderIndependent(a, e, ATTRIBUTES_TO_IGNORE, ATTRIBUTES_WITH_JITTER, header), reference);
        } catch (java.io.IOException e) {
            throw new AssertionError("There was a problem reading your expected input file");
        }
    }

    private void assertGenotypesMatch(File input, File expected, List<String> additionalArguments, String reference) throws IOException {
        runGenotypeGVCFSAndAssertComparison(input, expected, additionalArguments, VariantContextTestUtils::assertVariantContextsHaveSameGenotypes,
                reference);
    }

    @Test(expectedExceptions = UserException.BadInput.class)
    public void assertDeprecatedMQThrowsUserException() {
        final File output = createTempFile("genotypegvcf", ".vcf");
        // This old gatk3 output file contains the old MQ format
        final File inputWithOldArgument = getTestFile( "combined.single.sample.pipeline.gatk3.vcf");
        final ArgumentsBuilder args = new ArgumentsBuilder();
        args.addReference(new File(b37_reference_20_21))
                .add("V", inputWithOldArgument.getAbsolutePath())
                .addOutput(output);

        // This is expected to fail because RMSMappingQuality.RMS_MAPPING_QUALITY_OLD_BEHAVIOR_OVERRIDE_ARGUMENT is not specified to allow old format MQ calculations.
        runCommandLine(args);
    }

    //this test is separate because all the others use old data and ignore the MQ annotations
    @Test(dataProvider = "GVCFsWithNewMQFormat")
    public void assertNewMQWorks(File input, File expected, Locatable interval, String reference) throws IOException {
        final VCFHeader header = VCFHeaderReader.readHeaderFrom(new SeekablePathStream(IOUtils.getPath(expected.getAbsolutePath())));
        runGenotypeGVCFSAndAssertComparison(input, expected, NO_EXTRA_ARGS, (a, e) -> VariantContextTestUtils.assertVariantContextsAreEqualAlleleOrderIndependent(a, e, ATTRIBUTES_TO_IGNORE, ATTRIBUTES_WITH_JITTER, header), reference);
    }

    private void runGenotypeGVCFSAndAssertComparison(File input, File expected, List<String> additionalArguments, BiConsumer<VariantContext, VariantContext> assertion, String reference) throws IOException {
        runGenotypeGVCFSAndAssertComparison(input.getAbsolutePath(), expected, additionalArguments, assertion, reference
        );
    }


    /**
     * Note that this method does not use expected for comparison, but rather for updating exact match outputs
     */
    private File runGenotypeGVCFS(String input, File expected, List<String> additionalArguments, String reference) {
        final File output = UPDATE_EXACT_MATCH_EXPECTED_OUTPUTS ? expected : createTempFile("genotypegvcf", ".vcf");
        final ArgumentsBuilder args = new ArgumentsBuilder();
        args.addReference(new File(reference))
                .add("V", input)
                .addFlag(RMSMappingQuality.RMS_MAPPING_QUALITY_OLD_BEHAVIOR_OVERRIDE_ARGUMENT)
                .add(StandardArgumentDefinitions.ADD_OUTPUT_VCF_COMMANDLINE, false)
                .addOutput(output);

        additionalArguments.forEach(args::addRaw);

        Utils.resetRandomGenerator();
        runCommandLine(args);

        return output;
    }

    private void runGenotypeGVCFSAndAssertComparison(String input, File expected, List<String> additionalArguments, BiConsumer<VariantContext, VariantContext> assertion, String reference) throws IOException {
        final File output = runGenotypeGVCFS(input, expected, additionalArguments, reference);
        Assert.assertTrue(output.exists());

        if (! UPDATE_EXACT_MATCH_EXPECTED_OUTPUTS) {
            final List<VariantContext> expectedVC = VariantContextTestUtils.getVariantContexts(expected);
            final List<VariantContext> actualVC = VariantContextTestUtils.getVariantContexts(output);
            try {
                VariantContextTestUtils.assertForEachElementInLists(actualVC, expectedVC, assertion);
            } catch (final AssertionError error) {
                throw error;
            }
        }
    }

    private void runGenotypeGVCFSAndAssertCount(final String input, final List<String> additionalArguments, final Integer count,
                                                final BiConsumer<VariantContext, Integer> conditionOnCount, final String reference) {
        final File output = runGenotypeGVCFS(input, null, additionalArguments, reference);
        Assert.assertTrue(output.exists());

        final List<VariantContext> actualVC = VariantContextTestUtils.getVariantContexts(output);
        Assert.assertTrue(actualVC.size() > 0);
        VariantContextTestUtils.assertCountForEachElementInList(actualVC, count, conditionOnCount);
    }

    @Test
    public void testIndexIsCreated(){
        final File output = createTempFile("test", ".vcf");
        final File index = new File(output.getAbsolutePath() + FileExtensions.TRIBBLE_INDEX);
        Assert.assertFalse(index.exists());
        final ArgumentsBuilder args = new ArgumentsBuilder()
                .addVCF(getTestFile(BASE_PAIR_GVCF))
                .addOutput(output)
                .addReference(new File(b37_reference_20_21))
                .add(StandardArgumentDefinitions.CREATE_OUTPUT_VARIANT_INDEX_LONG_NAME, "true");

        runCommandLine(args);
        Assert.assertTrue(index.exists());
    }

    @Test
    public void testIntervalsAndOnlyOutputCallsStartingInIntervalsAreMutuallyRequired(){
        ArgumentsBuilder args =   new ArgumentsBuilder()
                .addVCF(getTestFile("leadingDeletion.g.vcf"))
                .addReference(new File(b37_reference_20_21))
                .addOutput( createTempFile("tmp",".vcf"))
                .add(StandardArgumentDefinitions.VARIANT_OUTPUT_INTERVAL_FILTERING_MODE_LONG_NAME, IntervalFilteringVcfWriter.Mode.STARTS_IN);

        Assert.assertThrows(CommandLineException.MissingArgument.class, () -> runCommandLine(args));
        args.add("L", "20:69512-69513");
        runCommandLine(args);
    }

    @Test
    public void testGenotypingForSomaticGVCFs() throws IOException{
        final List<Integer> starPositions = new ArrayList<>();
        starPositions.add(319);
        starPositions.add(321);
        starPositions.add(322);
        starPositions.add(323);

        final File output = createTempFile("tmp", ".vcf");
        ArgumentsBuilder args =   new ArgumentsBuilder()
                .addVCF(getTestFile("threeSamples.MT.g.vcf"))
                .addReference(new File(b37Reference))
                .addOutput(output)
                .add(CombineGVCFs.SOMATIC_INPUT_LONG_NAME, true);
        runCommandLine(args);

        //compared with the combined GVCF, this output should have called GTs and no alts with LODs less than TLOD_THRESHOLD
        //uncalled alleles should be removed

        final List<VariantContext> results = VariantContextTestUtils.getVariantContexts(output);

        //qualitative match
        for (final VariantContext vc : results) {
            Assert.assertTrue(!vc.getAlleles().contains(Allele.NON_REF_ALLELE));
            Assert.assertTrue(vc.getAlternateAlleles().size() >= 1);
            Assert.assertTrue(vc.filtersWereApplied());  //filtering should happen during combine, but make sure filters aren't dropped

            for (final Genotype g : vc.getGenotypes()) {
                Assert.assertTrue(g.isCalled());
                //homRef sites are sometimes filtered because they had low quality, filtered alleles that GGVCFs genotyped out
                //ideally if the site wasn't homRef and had a good allele it would be PASS, but htsjdk will only output genotype filters if at least one genotype is filtered
            }

            //MT:302 has an alphabet soup of alleles in the GVCF -- make sure the ones we keep are good
            if (vc.getStart() == 302) {
                Assert.assertEquals(vc.getNAlleles(), 6);
                double[] sample0LODs = VariantContextGetters.getAttributeAsDoubleArray(vc.getGenotype(0), GATKVCFConstants.TUMOR_LOG_10_ODDS_KEY, () -> null, 0.0);
                double[] sample1LODs = VariantContextGetters.getAttributeAsDoubleArray(vc.getGenotype(1), GATKVCFConstants.TUMOR_LOG_10_ODDS_KEY, () -> null, 0.0);
                double[] sample2LODs = VariantContextGetters.getAttributeAsDoubleArray(vc.getGenotype(2), GATKVCFConstants.TUMOR_LOG_10_ODDS_KEY, () -> null, 0.0);
                for (int i = 0; i < vc.getNAlleles() - 1; i++) {
                    Assert.assertTrue(sample0LODs[i] > TLOD_THRESHOLD || sample1LODs[i] > TLOD_THRESHOLD || sample2LODs[i] > TLOD_THRESHOLD);
                }
            }

            //make sure phasing is retained
            if (vc.getStart() == 317 || vc.getStart() == 320) {
                VariantContextTestUtils.assertGenotypeIsPhasedWithAttributes(vc.getGenotype(2));
            }

            //make sure *-only variants are dropped
            Assert.assertFalse(starPositions.contains(vc.getStart()));

            //sample 0 is also phased
            if (vc.getStart() == 4713 || vc.getStart() == 4720) {
                VariantContextTestUtils.assertGenotypeIsPhasedWithAttributes(vc.getGenotype(0));
            }

            //MT:4769 in combined GVCF has uncalled alleles
            if (vc.getStart() == 4769) {
                Assert.assertEquals(vc.getNAlleles(), 2);
                Assert.assertTrue(vc.getAlternateAlleles().get(0).basesMatch("G"));
            }
        }

        //exact match
        final File expectedFile = getTestFile("threeSamples.MT.vcf");
        final List<VariantContext> expected = VariantContextTestUtils.getVariantContexts(expectedFile);
        final VCFHeader header = VCFHeaderReader.readHeaderFrom(new SeekablePathStream(IOUtils.getPath(expectedFile.getAbsolutePath())));
        VariantContextTestUtils.assertForEachElementInLists(results, expected,
                (a, e) -> VariantContextTestUtils.assertVariantContextsAreEqualAlleleOrderIndependent(a, e, ATTRIBUTES_TO_IGNORE, ATTRIBUTES_WITH_JITTER, header));

    }

    @Test
    public void testGenotypingForSomaticGVCFs_subsetAlts() {
        final File output = createTempFile("tmp", ".vcf");
        ArgumentsBuilder args =   new ArgumentsBuilder()
                .addVCF(new File(getToolTestDataDir() + "../CombineGVCFs/twoSamples.MT.g.vcf"))
                .addReference(new File(b37Reference))
                .addOutput(output)
                .add(CombineGVCFs.SOMATIC_INPUT_LONG_NAME, true)
                .add("max-alternate-alleles", "2")
                .addInterval(new SimpleInterval("MT:73"));
        runCommandLine(args);

        List<VariantContext> results = VariantContextTestUtils.getVariantContexts(output);
        //MT:302 originally had 5 alts
        for (final VariantContext vc : results) {
            Assert.assertTrue(vc.getNAlleles() <= 3);  //NAlleles includes ref
        }
    }

    @Test
    public void testGenotypingForSomaticGVCFs_withSQ() throws IOException {
        // This test verifies that GenotypeGVCFs can handle somatic data with SQ (Somatic Quality) field
        // instead of TLOD (Tumor LOD) field when the input-is-somatic flag is supplied

        final File output = createTempFile("tmp", ".vcf");
        ArgumentsBuilder args = new ArgumentsBuilder()
                .addVCF(getTestFile("test_somatic_with_sq.vcf"))
                .addReference(new File(b37Reference))
                .addOutput(output)
                .add(CombineGVCFs.SOMATIC_INPUT_LONG_NAME, true);
        runCommandLine(args);

        final List<VariantContext> results = VariantContextTestUtils.getVariantContexts(output);

        // Verify that genotypes are called correctly
        for (final VariantContext vc : results) {
            Assert.assertTrue(!vc.getAlleles().contains(Allele.NON_REF_ALLELE));
            Assert.assertTrue(vc.getAlternateAlleles().size() >= 1);

            for (final Genotype g : vc.getGenotypes()) {
                Assert.assertTrue(g.isCalled());
            }

            // chrM:263 has SQ values - verify that they are correctly processed
            if (vc.getStart() == 263) {
                // Check that we can access SQ values
                for (int i = 0; i < vc.getGenotypes().size(); i++) {
                    double[] sampleSQs = VariantContextGetters.getAttributeAsDoubleArray(vc.getGenotype(i), "SQ", () -> null, 0.0);
                    // Verify that SQ values are above the threshold (using the same threshold as for TLOD)
                    for (int j = 0; j < vc.getNAlleles() - 1; j++) {
                        Assert.assertTrue(sampleSQs[j] > TLOD_THRESHOLD);
                    }
                }
            }
        }

        // Since we're using a new test file, we can't compare to an expected output file
        // Instead, we'll verify specific properties of the output
        Assert.assertEquals(results.size(), 1); // Should only have one variant
        Assert.assertEquals(results.get(0).getContig(), "MT");
        Assert.assertEquals(results.get(0).getStart(), 263);
        Assert.assertEquals(results.get(0).getReference().getBaseString(), "A");
        Assert.assertEquals(results.get(0).getAlternateAllele(0).getBaseString(), "G");
    }

    @Test
    public void testThreeDragenMtSamples() throws IOException {
        final File output = createTempFile("tmp", ".vcf");
        ArgumentsBuilder args =   new ArgumentsBuilder()
                .addVCF(new File(getToolTestDataDir() + "../CombineGVCFs/testCombineDragenMtGvcfs_expected.g.vcf"))
                .addReference(new File(hg38Reference))
                .addOutput(output)
                .add(CombineGVCFs.SOMATIC_INPUT_LONG_NAME, true);
        runCommandLine(args);

        List<VariantContext> results = VariantContextTestUtils.getVariantContexts(output);
        Assert.assertEquals(results.size(), 51); // Check length -- low SQ variants get dropped

        //make sure every line has a variant genotype


        Assert.assertEquals(results.get(2).getContig(), "chrM");
        Assert.assertEquals(results.get(2).getStart(), 302);
        Assert.assertEquals(results.get(2).getReference().getBaseString(), "A");
        Assert.assertEquals(results.get(2).getAlternateAlleles().size(), 2);
        Assert.assertEquals(results.get(2).getGenotype(0).getGenotypeString(), "A/ACC");
        Assert.assertEquals(results.get(2).getGenotype(2).getGenotypeString(), "A/AC");

        final VariantContext lowQualVC = results.get(4);
        Assert.assertEquals(lowQualVC.getContig(), "chrM");
        Assert.assertEquals(lowQualVC.getStart(), 539);
        Assert.assertEquals(lowQualVC.getReference().getBaseString(), "T");
        Assert.assertEquals(lowQualVC.getAlternateAllele(0).getBaseString(), "A");
        final Genotype g1 = lowQualVC.getGenotype(0);
        Assert.assertEquals(g1.getGenotypeString(), "T/A");
        double[] g1_sqs = VariantContextGetters.getAttributeAsDoubleArray(g1, GATKVCFConstants.SOMATIC_QUALITY_KEY, () -> null, 0.0);
        //SQ is low, but above threshold
        Assert.assertEquals(g1_sqs[0], 5.56);

        //VC with one high qual GT, one low qual GT
        final VariantContext lowQualGenotype = results.get(9);
        Assert.assertEquals(lowQualGenotype.getContig(), "chrM");
        Assert.assertEquals(lowQualGenotype.getStart(), 3114);
        Assert.assertEquals(lowQualGenotype.getReference().getBaseString(), "T");
        Assert.assertEquals(lowQualGenotype.getAlternateAllele(0).getBaseString(), "G");
        Assert.assertTrue(lowQualGenotype.getGenotype(1).isHet());

        final VariantContext hetNonRefVC = results.get(47);
        Assert.assertEquals(hetNonRefVC.getContig(), "chrM");
        Assert.assertEquals(hetNonRefVC.getStart(), 16182);
        Assert.assertEquals(hetNonRefVC.getReference().getBaseString(), "A");
        Assert.assertEquals(hetNonRefVC.getAlternateAlleles().size(), 2);
        Assert.assertEquals(hetNonRefVC.getGenotype(0).getGenotypeString(), "A/AC");
        Assert.assertEquals(hetNonRefVC.getGenotype(2).getGenotypeString(), "A/ACC/AC");

        final File output2 = createTempFile("tmp", ".vcf");
        ArgumentsBuilder args2 =   new ArgumentsBuilder()
                .addVCF(new File(getToolTestDataDir() + "../CombineGVCFs/testCombineDragenMtGvcfs_expected.g.vcf"))
                .addReference(new File(hg38Reference))
                .addOutput(output2)
                .add(CombineGVCFs.SOMATIC_INPUT_LONG_NAME, true)
                .add(GenotypeGVCFs.SOMATIC_QUALITY_THRESHOLD_NAME, 20);
        runCommandLine(args2);

        List<VariantContext> results2 = VariantContextTestUtils.getVariantContexts(output2);
        ///if we make SQ threshold 20, then a bunch should get dropped (like 539)
        Assert.assertEquals(results2.size(), 50); // Check length -- low SQ variants get dropped
        Assert.assertTrue(results2.stream().noneMatch(vc -> vc.getStart() == 539));

        //VC with one high qual GT, one low qual GT -- low qual now goes to hom-ref
        final VariantContext lowQualGenotype2 = results2.get(8);
        Assert.assertEquals(lowQualGenotype2.getContig(), "chrM");
        Assert.assertEquals(lowQualGenotype2.getStart(), 3114);
        Assert.assertEquals(lowQualGenotype2.getReference().getBaseString(), "T");
        Assert.assertEquals(lowQualGenotype2.getAlternateAllele(0).getBaseString(), "G");
        Assert.assertTrue(lowQualGenotype2.getGenotype(1).isHomRef());
    }

    @Test
    public void testRawAndFinalizedAlleleSpecificAnnotationsThoroughly() {
        final File output = createTempFile("tmp", ".vcf");
        ArgumentsBuilder args =   new ArgumentsBuilder()
                .addVCF(new File(ALLELE_SPECIFIC_DIRECTORY, "NA12878.AS.chr20snippet.g.vcf"))
                .addReference(new File(b37Reference))
                .addOutput(output)
                .add("keep-combined", true)
                .add("A", "ClippingRankSumTest")
                .add("G", "AS_StandardAnnotation")
                .add("G", "StandardAnnotation")
                .add("allow-old-rms-mapping-quality-annotation-data", true);
        runCommandLine(args);

        List<VariantContext> results = VariantContextTestUtils.getVariantContexts(output);
        //there are only about 25 VCs here so we can read them all into memory
        for (final VariantContext vc : results) {
            VariantContextTestUtils.assertAlleleSpecificAnnotationLengthsCorrect(vc, GATKVCFConstants.AS_RAW_RMS_MAPPING_QUALITY_KEY,
                    VCFHeaderLineCount.R);
            VariantContextTestUtils.assertAlleleSpecificAnnotationLengthsCorrect(vc, GATKVCFConstants.AS_RMS_MAPPING_QUALITY_KEY,
                    VCFHeaderLineCount.A, false);
            VariantContextTestUtils.assertAlleleSpecificAnnotationLengthsCorrect(vc, GATKVCFConstants.AS_RAW_MAP_QUAL_RANK_SUM_KEY,
                    VCFHeaderLineCount.R);
            VariantContextTestUtils.assertAlleleSpecificAnnotationLengthsCorrect(vc, GATKVCFConstants.AS_MAP_QUAL_RANK_SUM_KEY,
                    VCFHeaderLineCount.A, false);
            VariantContextTestUtils.assertAlleleSpecificAnnotationLengthsCorrect(vc, GATKVCFConstants.AS_RAW_READ_POS_RANK_SUM_KEY,
                    VCFHeaderLineCount.R);
            VariantContextTestUtils.assertAlleleSpecificAnnotationLengthsCorrect(vc, GATKVCFConstants.AS_READ_POS_RANK_SUM_KEY,
                    VCFHeaderLineCount.A, false);
            VariantContextTestUtils.assertAlleleSpecificAnnotationLengthsCorrect(vc, GATKVCFConstants.AS_SB_TABLE_KEY,
                    VCFHeaderLineCount.R);
            VariantContextTestUtils.assertAlleleSpecificAnnotationLengthsCorrect(vc, GATKVCFConstants.AS_FISHER_STRAND_KEY,
                    VCFHeaderLineCount.A, false);
            VariantContextTestUtils.assertAlleleSpecificAnnotationLengthsCorrect(vc, GATKVCFConstants.AS_STRAND_ODDS_RATIO_KEY,
                    VCFHeaderLineCount.A, false);
        }

    }

    @Test
    public void testForceOutput() {
        final File input = getTestFile( "combine.single.sample.pipeline.1.vcf");
        final File output1 = createTempFile("output", ".vcf");

        final ArgumentsBuilder argsWithoutForceCalling = new ArgumentsBuilder()
                .addReference(b37Reference)
                .addVCF(input)
                .add(GenotypeGVCFs.FORCE_OUTPUT_INTERVALS_NAME, "20")
                .addInterval(new SimpleInterval("20", 10000000, 10010000))
                .add(RMSMappingQuality.RMS_MAPPING_QUALITY_OLD_BEHAVIOR_OVERRIDE_ARGUMENT, true)
                .addOutput(output1);

        Utils.resetRandomGenerator();
        runCommandLine(argsWithoutForceCalling);

        final List<VariantContext> actualVC = VariantContextTestUtils.getVariantContexts(output1);

        // every site has output
        Assert.assertEquals(actualVC.size(), 10001);

        final File output2 = createTempFile("output", ".vcf");

        final ArgumentsBuilder argsWithForceCalling = new ArgumentsBuilder()
                .addReference(b37Reference)
                .addVCF(input)
                .add(GenotypeGVCFs.FORCE_OUTPUT_INTERVALS_NAME, "20:10000100")
                .addInterval(new SimpleInterval("20", 10000000, 10010000))
                .add(RMSMappingQuality.RMS_MAPPING_QUALITY_OLD_BEHAVIOR_OVERRIDE_ARGUMENT, true)
                .addOutput(output2);

        Utils.resetRandomGenerator();
        runCommandLine(argsWithForceCalling);

        final List<VariantContext> actualVC2 = VariantContextTestUtils.getVariantContexts(output2);

        // one requested site and one variant site have output
        Assert.assertEquals(actualVC2.size(), 2);
        Assert.assertEquals(actualVC2.get(0).getStart(), 10000100);
        Assert.assertTrue(actualVC2.get(0).isMonomorphicInSamples());
        Assert.assertTrue(actualVC2.get(1).isPolymorphicInSamples());
    }

    /**
     * This tests whether NON_REF alleles are properly removed, including multi-allelic sites
     */
    @Test
    public void testForceOutputNonRef() {
        final File input = new File(getToolTestDataDir() + "../CombineGVCFs/NA12878.AS.chr20snippet.g.vcf");

        // No sites should be output
        final File output1 = createTempFile("output", ".vcf");
        final ArgumentsBuilder argsWithoutForceSpecificSites = new ArgumentsBuilder()
                .addReference(b37Reference)
                .addVCF(input)
                .add(RMSMappingQuality.RMS_MAPPING_QUALITY_OLD_BEHAVIOR_OVERRIDE_ARGUMENT, true)
                .addOutput(output1);

        Utils.resetRandomGenerator();
        runCommandLine(argsWithoutForceSpecificSites);

        final List<VariantContext> actualVC = VariantContextTestUtils.getVariantContexts(output1);

        Assert.assertEquals(actualVC.size(), 24);

        // No sites should output
        final File output2 = createTempFile("output2", ".vcf");
        final ArgumentsBuilder argsWithSpecificSites = new ArgumentsBuilder()
                .addReference(b37Reference)
                .addVCF(input)
                .add(GenotypeGVCFs.FORCE_OUTPUT_INTERVALS_NAME, "20:10433049")
                .add(GenotypeGVCFs.FORCE_OUTPUT_INTERVALS_NAME, "20:10433197")
                .add(GenotypeGVCFs.FORCE_OUTPUT_INTERVALS_NAME, "20:10433312")
                .add(GenotypeGVCFs.FORCE_OUTPUT_INTERVALS_NAME, "20:10684106")
                .add(RMSMappingQuality.RMS_MAPPING_QUALITY_OLD_BEHAVIOR_OVERRIDE_ARGUMENT, true)
                .addOutput(output2);

        Utils.resetRandomGenerator();
        runCommandLine(argsWithSpecificSites);

        final List<VariantContext> actualVC2 = VariantContextTestUtils.getVariantContexts(output2);

        Assert.assertEquals(actualVC2.size(), 28);
        actualVC2.forEach(vc -> {
            Assert.assertTrue(!vc.getAlleles().contains(Allele.NON_REF_ALLELE));
        });

        for (VariantContext vc : actualVC2) {
            //If non-used alleles are pruned, this will be true
            Assert.assertEquals(!vc.isPolymorphicInSamples(), vc.getAlleles().size() == 1);
            Assert.assertEquals(vc.getAlleles(), vc.subContextFromSamples(vc.getSampleNames(), true).getAlleles());

            if (vc.getStart() == 10433049) {
                Assert.assertEquals(vc.getAlleles(), Arrays.asList(Allele.REF_C));
            }
            else if (vc.getStart() == 10433197) {
                Assert.assertEquals(vc.getAlleles(), Arrays.asList(Allele.REF_C));
            }
            else if (vc.getStart() == 10433312) {
                Assert.assertEquals(vc.getAlleles(), Arrays.asList(Allele.create("CAAAAAAA", true)));
            }
            else if (vc.getStart() == 10684106) {
                Assert.assertEquals(vc.getAlleles(), Arrays.asList(Allele.create("CCTTTCTTTCTTT", true)));
            }
        }
    }

    @Test
    public void testForceOutputWithSpanningDeletion() {
        final File input = getTestFile("leadingDeletion.g.vcf");
        final File output = createTempFile("genotypegvcf", ".vcf");

        final ArgumentsBuilder args = new ArgumentsBuilder();
        args.addReference(b37Reference)
                .addVCF(input)
                .add(GenotypeGVCFs.FORCE_OUTPUT_INTERVALS_NAME, "20")
                .addInterval(new SimpleInterval("20", 69511, 69515))
                .addOutput(output);

        Utils.resetRandomGenerator();
        runCommandLine(args);

        final List<VariantContext> actualVC = VariantContextTestUtils.getVariantContexts(output);

        Assert.assertEquals(actualVC.size(), 5);
        for (final int n : new int[] {1, 2, 3}) {
            Assert.assertTrue(actualVC.get(n).getAlternateAlleles().stream().anyMatch(a -> a == Allele.SPAN_DEL));
        }
    }

    @Test
    public void testWithReblockedGVCF() {
        final File reblockedGVCF = new File("src/test/resources/org/broadinstitute/hellbender/tools/walkers/GenotypeGVCFs/twoReblocked.g.vcf");
        final File output = createTempFile("reblockedAndGenotyped", ".vcf");

        final ArgumentsBuilder args = new ArgumentsBuilder();
        args.addReference(b37_reference_20_21)
                .addVCF(reblockedGVCF)
                .addOutput(output);
        runCommandLine(args);

        final List<VariantContext> actualVC = VariantContextTestUtils.getVariantContexts(output);
        Assert.assertFalse(actualVC.stream().anyMatch(vc -> vc.getGenotype(1).isHomRef() && vc.getGenotype(1).hasPL()));  //second sample has a bunch of 0/0s -- shouldn't have PLs

        //this comes from a callset of NYGC 1000G samples plus syndip
        //it seems likely that there's a variant that wasn't discovered in the graph because a bunch of samples are hom-ref with PL=[0,0,X]
        //this is a pretty variant dense region with 4 in 20 bases for NA12872
        final File bigCombinedReblockedGVCF = new File("src/test/resources/org/broadinstitute/hellbender/tools/walkers/GenotypeGVCFs/combineReblocked.g.vcf");
        final File cohortOutput = createTempFile("biggerCohort.rb", ".vcf");

        final ArgumentsBuilder args2 = new ArgumentsBuilder();
        args2.addReference(hg38Reference)
                .addVCF(bigCombinedReblockedGVCF)
                .addOutput(cohortOutput);
        runCommandLine(args2);

        final List<VariantContext> outputVCs = VariantContextTestUtils.getVariantContexts(cohortOutput);
        final VariantContext vc0 = outputVCs.get(0);
        Assert.assertTrue(vc0.getAttributeAsDouble(GATKVCFConstants.EXCESS_HET_KEY, 1000.0) < 10.0);
        Assert.assertTrue(vc0.hasAttribute(GATKVCFConstants.INBREEDING_COEFFICIENT_KEY));  //will get dropped if homRefs aren't counted
        Assert.assertEquals(vc0.getAttributeAsInt(VCFConstants.ALLELE_NUMBER_KEY, 0), 362);
        Assert.assertEquals(vc0.getAlternateAlleles().size(), 1);  //had another low quality alt
        Assert.assertEquals(vc0.getAlternateAllele(0).getBaseString(), "G");
        Assert.assertTrue(vc0.getGenotypes().stream().allMatch(g -> g.isCalled() && g.hasGQ() && g.hasDP()));

        //reblocked GVCFs with no PLs have genotypes that will be assigned as no-calls because of GQ0, so AN and ExcessHet differ here
        final VariantContext vc1 = outputVCs.get(1);
        Assert.assertTrue(vc1.getAttributeAsDouble(GATKVCFConstants.EXCESS_HET_KEY, 0.0) > 50.0); //will be ~72 if homRefs aren't counted
        Assert.assertTrue(vc1.hasAttribute(GATKVCFConstants.INBREEDING_COEFFICIENT_KEY));
        Assert.assertEquals(vc1.getAttributeAsInt(VCFConstants.ALLELE_NUMBER_KEY, 0), 300);
        Assert.assertEquals(vc1.getAlternateAlleles().size(), 3);
        Assert.assertTrue(vc1.isIndel());
        Assert.assertTrue(vc0.getGenotypes().stream().allMatch(g -> g.isCalled() && g.hasGQ() && g.hasDP()));

        //subset of 1000G cohort (from WARP exome JG test?) chr1:13273 is the classic GVCF output and chr1:13776 is reblocked
        final File withAndWithoutPLs = new File("src/test/resources/org/broadinstitute/hellbender/tools/walkers/GenotypeGVCFs/compareWithoutPLs.g.vcf");
        final File compareICvalues = createTempFile("compareICvalues", ".vcf");
        final ArgumentsBuilder args3 = new ArgumentsBuilder();
        args3.addReference(hg38Reference)
                .addVCF(withAndWithoutPLs)
                .addOutput(compareICvalues);
        runCommandLine(args3);

        //highlight differences with and without PLs
        final List<VariantContext> compareICvariants = VariantContextTestUtils.getVariantContexts(compareICvalues);
        final VariantContext vcWithPLs = compareICvariants.get(0);
        final VariantContext vcWithoutPLs = compareICvariants.get(1);
        Assert.assertTrue(vcWithPLs.hasAttribute(GATKVCFConstants.INBREEDING_COEFFICIENT_KEY));
        Assert.assertTrue(vcWithoutPLs.hasAttribute(GATKVCFConstants.INBREEDING_COEFFICIENT_KEY));
        final double ic1 = vcWithPLs.getAttributeAsDouble(GATKVCFConstants.INBREEDING_COEFFICIENT_KEY, 0);
        final double ic2 = vcWithoutPLs.getAttributeAsDouble(GATKVCFConstants.INBREEDING_COEFFICIENT_KEY, 0);
        Assert.assertTrue(ic1 > 0);  //make sure lookup worked, otherwise 0 == 0
        Assert.assertTrue(ic2 > 0); //if GQ0s with no data are output as hom-ref, then ic2 is ~0.7
        Assert.assertTrue(ic1 - ic2 > .25); //there will be a significant difference because with reblocking, GQ<20s become no-calls
        final int numLowQualHomRefs = (int)vcWithPLs.getGenotypes().stream().filter(g -> g.isHomRef() && g.hasGQ() && g.getGQ() < 20).count();
        Assert.assertEquals(vcWithPLs.getAttributeAsInt(VCFConstants.ALLELE_NUMBER_KEY, 0) -
                vcWithoutPLs.getAttributeAsInt(VCFConstants.ALLELE_NUMBER_KEY, 0), numLowQualHomRefs * 2);  //don't count no-calls that are PL=[0,0,0] in classic VCF
    }

    @Test
    public void testMissingDPVariant() {
        final File inputNoDP = getTestFile("homVarNoDP.g.vcf");
        final File outputNoDP = createTempFile("outputNoDP", ".vcf");

        final ArgumentsBuilder args = new ArgumentsBuilder();
        args.addReference(hg38Reference)
                .addVCF(inputNoDP)
                .addOutput(outputNoDP)
                .add(GenotypeCalculationArgumentCollection.CALL_CONFIDENCE_SHORT_NAME, 0);
        runCommandLine(args);

        final List<VariantContext> noDPVCs = VariantContextTestUtils.getVariantContexts(outputNoDP);
        Assert.assertEquals(noDPVCs.size(), 0);

        final File input1DP = getTestFile("homVar1DP.g.vcf");
        final File output1DP = createTempFile("output1DP" ,".vcf");

        final ArgumentsBuilder args2 = new ArgumentsBuilder();
        args2.addReference(hg38Reference)
                .addVCF(input1DP)
                .addOutput(output1DP)
                .add(StandardArgumentDefinitions.ANNOTATION_GROUP_SHORT_NAME, "StandardAnnotation")
                .add(StandardArgumentDefinitions.ANNOTATION_GROUP_SHORT_NAME, "AS_StandardAnnotation");
        runCommandLine(args2);

        //interfaces can't have static methods, so we have to create an annotation class to query its keys
        final AS_QualByDepth annotation = new AS_QualByDepth();
        final List<VariantContext> oneDPVCs = VariantContextTestUtils.getVariantContexts(output1DP);
        Assert.assertEquals(oneDPVCs.size(), 1);
        final VariantContext vc = oneDPVCs.get(0);
        Assert.assertTrue(vc.getAttributes().keySet().containsAll(annotation.getKeyNames()));
        Assert.assertFalse(vc.getAttributes().keySet().contains(annotation.getPrimaryRawKey()));
        Assert.assertFalse(vc.getAttributes().keySet().contains(annotation.getSecondaryRawKeys().get(0)));
        Assert.assertFalse(vc.getAttributes().keySet().contains(annotation.getSecondaryRawKeys().get(1)));
    }

    //as for issue #7483 where two GVCFs merged with GenomicsDB produce some empty annotations fields
    @Test
    public void testOnEmptyAnnotations() {
        final String input = getTestDataDir() + "/walkers/GnarlyGenotyper/emptyASAnnotations.g.vcf";
        final File output = createTempFile("GGVCFsOutput", ".vcf");

        final ArgumentsBuilder args = new ArgumentsBuilder();
        args.addReference(new File(hg38Reference))
                .add("V", input)
                .add("G", "StandardAnnotation")
                .add("G", "AS_StandardAnnotation")
                .addOutput(output)
                .add(StandardArgumentDefinitions.ADD_OUTPUT_VCF_COMMANDLINE, "false");
        runCommandLine(args);

        final Pair<VCFHeader, List<VariantContext>> outputData = VariantContextTestUtils.readEntireVCFIntoMemory(output.getAbsolutePath());
        Assert.assertEquals(outputData.getRight().size(), 1);
        final VariantContext vc = outputData.getRight().get(0);
        //span del (*) has empty data, but gets "genotyped out"
        Assert.assertTrue(vc.hasAttribute(GATKVCFConstants.AS_RMS_MAPPING_QUALITY_KEY));
        final List<String> mqs = vc.getAttributeAsStringList(GATKVCFConstants.AS_RMS_MAPPING_QUALITY_KEY,"");
        Assert.assertEquals(mqs.size(), 1);
        Assert.assertTrue(vc.hasAttribute(GATKVCFConstants.AS_FISHER_STRAND_KEY));
        final List<String> fss = vc.getAttributeAsStringList(GATKVCFConstants.AS_RMS_MAPPING_QUALITY_KEY,"");
        Assert.assertEquals(fss.size(), 1);
        Assert.assertTrue(vc.hasAttribute(GATKVCFConstants.AS_STRAND_ODDS_RATIO_KEY));
        final List<String> sors = vc.getAttributeAsStringList(GATKVCFConstants.AS_STRAND_ODDS_RATIO_KEY,"");
        Assert.assertEquals(sors.size(), 1);
    }

    @Test
    public void testRawGtCountAnnotation() {
        final File reblockedGVCF = new File("src/test/resources/org/broadinstitute/hellbender/tools/walkers/GenotypeGVCFs/twoReblocked.g.vcf");
        final File output = createTempFile("reblockedAndGenotyped", ".vcf");

        final ArgumentsBuilder args = new ArgumentsBuilder();
        args.addReference(b37_reference_20_21)
                .addVCF(reblockedGVCF)
                .addOutput(output)
                .add(GenotypeGVCFsAnnotationArgumentCollection.KEEP_SPECIFIED_RAW_COMBINED_ANNOTATION_LONG_NAME, "RawGtCount")
                .add("A", "RawGtCount");
        runCommandLine(args);

        final Pair<VCFHeader, List<VariantContext>> outputData = VariantContextTestUtils.readEntireVCFIntoMemory(output.getAbsolutePath());
        for(VariantContext vc : outputData.getRight()) {
            if (vc.getStart() == 10087820) {
                List<Object> rawGtCount = vc.getAttributeAsList(GATKVCFConstants.RAW_GENOTYPE_COUNT_KEY);
                Assert.assertEquals(rawGtCount.size(), 3);
                Assert.assertEquals(rawGtCount.get(0), ".");
                Assert.assertEquals(rawGtCount.get(1), "2");
                Assert.assertEquals(rawGtCount.get(2), "0");
                Assert.assertFalse(vc.getAttributes().containsKey(GATKVCFConstants.RAW_MAPPING_QUALITY_WITH_DEPTH_KEY));
            }

        }
    }

    @Test(expectedExceptions = UserException.class)
    public void testBadKeepAnnotationArg() {
        final File reblockedGVCF = new File("src/test/resources/org/broadinstitute/hellbender/tools/walkers/GenotypeGVCFs/twoReblocked.g.vcf");
        final File output = createTempFile("reblockedAndGenotyped", ".vcf");

        final ArgumentsBuilder args = new ArgumentsBuilder();
        args.addReference(b37_reference_20_21)
                .addVCF(reblockedGVCF)
                .addOutput(output)
                .add(GenotypeGVCFsAnnotationArgumentCollection.KEEP_SPECIFIED_RAW_COMBINED_ANNOTATION_LONG_NAME, "RawGtCount");
        // This is expected to fail because RawGtCount was not provided as a tool level annotation (-A).
        runCommandLine(args);
    }

    // test case adapted from non-minimally represented site in dbsnp_138 at chr10:46544983
    @Test
    public void dbSNPError() {
        final String input = getTestDataDir() + "/walkers/GnarlyGenotyper/emptyASAnnotations.g.vcf";
        final String dbSnpInput = getToolTestDataDir() + "bad_dbsnp_site.vcf";
        final File output = createTempFile("test", ".vcf");

        final ArgumentsBuilder args = new ArgumentsBuilder();
        args.addReference(hg38Reference)
                .addVCF(input)
                .addOutput(output)
                .add("D", dbSnpInput);

        //make sure it doesn't throw an error
        runCommandLine(args);
    }

    @Test
    public void testSingleSamplePhaseThroughGenotyping() {
        final File output = createTempFile("singleSamplePhase", ".vcf");
        final ArgumentsBuilder args = new ArgumentsBuilder()
                .addReference(getTestFile("single-sample-phase.fa"))
                .addVCF(getTestFile("single-sample-phase.g.vcf"))
                .addOutput(output);
        runCommandLine(args);

        final Map<Integer, VariantContext> byStart = VariantContextTestUtils.getVariantContexts(output).stream()
                .collect(Collectors.toMap(VariantContext::getStart, vc -> vc));
        Assert.assertEquals(byStart.keySet(), Set.of(100, 106, 108, 126, 140, 150));

        final VariantContext deletion = byStart.get(100);
        final Genotype deletionGT = deletion.getGenotype(0);
        Assert.assertTrue(deletionGT.isPhased());
        Assert.assertEquals(deletionGT.getAlleles(), List.of(deletion.getAlternateAllele(0), deletion.getReference()));
        Assert.assertEquals(String.valueOf(deletionGT.getExtendedAttribute(VCFConstants.PHASE_SET_KEY)), "100");

        // The star stays on the deleted copy and the site-specific ALT stays on the other copy.
        for (final int pos : List.of(106, 108)) {
            final VariantContext snv = byStart.get(pos);
            final Genotype gt = snv.getGenotype(0);
            Assert.assertTrue(gt.isPhased());
            Assert.assertEquals(gt.getAlleles(), List.of(Allele.SPAN_DEL, snv.getAlternateAllele(1)));
            Assert.assertEquals(String.valueOf(gt.getExtendedAttribute(VCFConstants.PHASE_SET_KEY)), "100");
            Assert.assertEquals(gt.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY), "0|1");
            Assert.assertEquals(gt.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY), "fixture_phase");
        }

        final VariantContext changed = byStart.get(126);
        final Genotype changedGT = changed.getGenotype(0);
        Assert.assertEquals(changedGT.getAlleles(), List.of(changed.getReference(), Allele.create("G")));
        Assert.assertFalse(changedGT.isPhased());
        Assert.assertFalse(changedGT.hasExtendedAttribute(VCFConstants.PHASE_SET_KEY));
        Assert.assertFalse(changedGT.hasExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY));
        Assert.assertFalse(changedGT.hasExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY));

        final VariantContext renumbered = byStart.get(140);
        final Genotype renumberedGT = renumbered.getGenotype(0);
        Assert.assertEquals(renumbered.getAlternateAlleles(), List.of(Allele.create("G")));
        Assert.assertTrue(renumberedGT.isPhased());
        Assert.assertEquals(renumberedGT.getAlleles(), List.of(renumbered.getReference(), renumbered.getAlternateAllele(0)));
        Assert.assertEquals(renumberedGT.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY), "0|1");
        Assert.assertEquals(String.valueOf(renumberedGT.getExtendedAttribute(VCFConstants.PHASE_SET_KEY)), "140");

        final VariantContext triploid = byStart.get(150);
        final Genotype triploidGT = triploid.getGenotype(0);
        Assert.assertEquals(triploidGT.getAlleles(), List.of(triploid.getReference(), triploid.getReference(), triploid.getAlternateAllele(0)));
        Assert.assertTrue(triploidGT.isPhased());
        Assert.assertEquals(String.valueOf(triploidGT.getExtendedAttribute(VCFConstants.PHASE_SET_KEY)), "150");
    }

    @Test
    public void testConflictingCanonicalPhysicalPhaseIsDropped() throws IOException {
        final String source = Files.readString(getTestFile("single-sample-phase.g.vcf").toPath());
        final String original = "1|0:16:35:1|0:fixture_phase:90,0,95,100,110,120:100";
        Assert.assertTrue(source.contains(original));
        for (final String conflictingPgt : List.of("0|1", "1|1")) {
            final File input = createTempFile("conflictingPhysicalPhase", ".g.vcf");
            Files.writeString(input.toPath(), source.replace(original,
                    "1|0:16:35:" + conflictingPgt + ":fixture_phase:90,0,95,100,110,120:100"));
            final File output = createTempFile("conflictingPhysicalPhase", ".vcf");
            runCommandLine(new ArgumentsBuilder().addReference(getTestFile("single-sample-phase.fa"))
                    .addVCF(input).addOutput(output));
            final VariantContext call = VariantContextTestUtils.getVariantContexts(output).stream()
                    .filter(vc -> vc.getStart() == 100).findFirst().orElseThrow();
            final Genotype gt = call.getGenotype(0);
            Assert.assertEquals(gt.getAlleles(), List.of(call.getAlternateAllele(0), call.getReference()));
            Assert.assertTrue(gt.isPhased());
            Assert.assertEquals(String.valueOf(gt.getExtendedAttribute(VCFConstants.PHASE_SET_KEY)), "100");
            Assert.assertFalse(gt.hasExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY));
            Assert.assertFalse(gt.hasExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY));
        }
    }

    @Test
    public void testUnphasedCanonicalPhysicalPhaseRequiresCalledAltDosage() throws IOException {
        final String source = Files.readString(getTestFile("single-sample-phase.g.vcf").toPath());
        final String original = "1|0:16:35:1|0:fixture_phase:90,0,95,100,110,120:100";
        Assert.assertTrue(source.contains(original));
        for (final String pgt : List.of("1|1", "0|1", "1|0")) {
            final File input = createTempFile("unphasedPhysicalPhase", ".g.vcf");
            Files.writeString(input.toPath(), source.replace(original,
                    "1/0:16:35:" + pgt + ":fixture_phase:90,0,95,100,110,120:."));
            final File output = createTempFile("unphasedPhysicalPhase", ".vcf");
            runCommandLine(new ArgumentsBuilder().addReference(getTestFile("single-sample-phase.fa"))
                    .addVCF(input).addOutput(output));
            final VariantContext call = VariantContextTestUtils.getVariantContexts(output).stream()
                    .filter(vc -> vc.getStart() == 100).findFirst().orElseThrow();
            final Genotype gt = call.getGenotype(0);
            Assert.assertEquals(gt.getAlleles(), List.of(call.getReference(), call.getAlternateAllele(0)));
            Assert.assertFalse(gt.isPhased());
            Assert.assertFalse(gt.hasExtendedAttribute(VCFConstants.PHASE_SET_KEY));
            Assert.assertEquals(gt.getAD(), new int[] {16, 0});
            Assert.assertEquals(gt.getDP(), 16);
            Assert.assertEquals(gt.getGQ(), 90);
            Assert.assertEquals(gt.getPL(), new int[] {90, 0, 95});
            if (pgt.equals("1|1")) {
                Assert.assertFalse(gt.hasExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY));
                Assert.assertFalse(gt.hasExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY));
            } else {
                Assert.assertEquals(gt.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY), pgt);
                Assert.assertEquals(gt.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY),
                        "fixture_phase");
            }
        }
    }

    @Test
    public void testUnsupportedHaploidPhysicalPhaseIsDropped() throws IOException {
        final String source = Files.readString(getTestFile("single-sample-phase.g.vcf").toPath());
        final String original = "GT:DP:GQ:PL:PS\t0|0|1:24:80:95,0,90,100,105,110,115,120,125,130:150";
        Assert.assertTrue(source.contains(original));
        final File reference = getTestFile("single-sample-phase.fa");
        for (final String sample : List.of("GT:DP:GQ:PL\t1:24:80:90,0,100",
                "GT:DP:GQ:PGT:PID:PL\t1:24:80:1:haploid_phase:90,0,100",
                "GT:DP:GQ:PGT:PID:PL\t1:24:80:0|1:haploid_phase:90,0,100")) {
            final File input = createTempFile("haploidPhysicalPhase", ".g.vcf");
            Files.writeString(input.toPath(), source.replace(original, sample));
            final File output = createTempFile("haploidPhysicalPhase", ".vcf");
            runCommandLine(new ArgumentsBuilder().addReference(reference).addVCF(input).addOutput(output));
            final VariantContext call = VariantContextTestUtils.getVariantContexts(output).stream()
                    .filter(vc -> vc.getStart() == 150).findFirst().orElseThrow();
            final Genotype gt = call.getGenotype(0);
            Assert.assertEquals(gt.getAlleles(), List.of(Allele.create("C")));
            Assert.assertEquals(gt.getDP(), 24);
            Assert.assertEquals(gt.getGQ(), 90);
            Assert.assertEquals(gt.getAD(), new int[] {24, 0});
            Assert.assertEquals(gt.getPL(), new int[] {90, 0});
            Assert.assertFalse(gt.isPhased(), gt.toString());
            Assert.assertFalse(gt.hasExtendedAttribute(VCFConstants.PHASE_SET_KEY), gt.toString());
            Assert.assertFalse(gt.hasExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY), gt.toString());
            Assert.assertFalse(gt.hasExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY), gt.toString());
        }
    }

    @Test
    public void testChangedThreeCopyCallLosesUnsupportedPhase() throws IOException {
        final File input = createTempFile("changedThreeCopyPhase", ".g.vcf");
        final String source = Files.readString(getTestFile("single-sample-phase.g.vcf").toPath());
        final String original = "\t0|0|1:24:80:95,0,90,100,105,110,115,120,125,130:150";
        Assert.assertTrue(source.contains(original));
        Files.writeString(input.toPath(), source.replace(original,
                "\t0|0|0:24:80:95,0,90,100,105,110,115,120,125,130:150"));
        final File output = createTempFile("changedThreeCopyPhase", ".vcf");
        runCommandLine(new ArgumentsBuilder().addReference(getTestFile("single-sample-phase.fa"))
                .addVCF(input).addOutput(output));
        final VariantContext call = VariantContextTestUtils.getVariantContexts(output).stream()
                .filter(vc -> vc.getStart() == 150).findFirst().orElseThrow();
        final Genotype gt = call.getGenotype(0);
        Assert.assertEquals(gt.getAlleles(), List.of(call.getReference(), call.getReference(), call.getAlternateAllele(0)));
        Assert.assertFalse(gt.isPhased());
        Assert.assertFalse(gt.hasExtendedAttribute(VCFConstants.PHASE_SET_KEY));
    }

    @Test
    public void testForcedChangedCallClearsUnsupportedPhase() throws IOException {
        final File input = createTempFile("forcedChangedPhase", ".g.vcf");
        final String source = Files.readString(getTestFile("single-sample-phase.g.vcf").toPath());
        final String original = "\t0|0|1:24:80:95,0,90,100,105,110,115,120,125,130:150";
        Assert.assertTrue(source.contains(original));
        Files.writeString(input.toPath(), source.replace(original,
                "\t0|0|0:24:80:95,0,90,100,105,110,115,120,125,130:150"));
        runCommandLine(new ArgumentsBuilder().addInput(input).getArgsList(), "IndexFeatureFile");
        final File output = createTempFile("forcedChangedPhase", ".vcf");
        runCommandLine(new ArgumentsBuilder().addReference(getTestFile("single-sample-phase.fa"))
                .addVCF(input).add(GenotypeGVCFs.FORCE_OUTPUT_INTERVALS_NAME, "fixture:150-150")
                .addOutput(output));
        final VariantContext call = VariantContextTestUtils.getVariantContexts(output).stream()
                .filter(vc -> vc.getStart() == 150).findFirst().orElseThrow();
        final Genotype gt = call.getGenotype(0);
        Assert.assertEquals(gt.getAlleles(), List.of(call.getReference(), call.getReference(), call.getAlternateAllele(0)));
        Assert.assertFalse(gt.isPhased());
        Assert.assertFalse(gt.hasExtendedAttribute(VCFConstants.PHASE_SET_KEY));
        Assert.assertFalse(gt.hasExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY));
        Assert.assertFalse(gt.hasExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY));
    }

    @Test
    public void testForcedOverlappingRecordWithoutExactStartDoesNotCarryPhase() throws IOException {
        final File input = createTempFile("forcedOverlappingPhase", ".g.vcf");
        Files.copy(getTestFile("single-sample-phase.g.vcf").toPath(), input.toPath(),
                java.nio.file.StandardCopyOption.REPLACE_EXISTING);
        runCommandLine(new ArgumentsBuilder().addInput(input).getArgsList(), "IndexFeatureFile");
        Assert.assertTrue(VariantContextTestUtils.getVariantContexts(input).stream()
                .noneMatch(vc -> vc.getStart() == 102));
        final File output = createTempFile("forcedOverlappingPhase", ".vcf");
        runCommandLine(new ArgumentsBuilder().addReference(getTestFile("single-sample-phase.fa"))
                .addVCF(input).add(GenotypeGVCFs.FORCE_OUTPUT_INTERVALS_NAME, "fixture:102-102")
                .addOutput(output));
        final VariantContext call = VariantContextTestUtils.getVariantContexts(output).stream()
                .filter(vc -> vc.getStart() == 102).findFirst().orElseThrow();
        final Genotype gt = call.getGenotype(0);
        Assert.assertFalse(gt.isPhased());
        Assert.assertFalse(gt.hasExtendedAttribute(VCFConstants.PHASE_SET_KEY));
        Assert.assertFalse(gt.hasExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY));
        Assert.assertFalse(gt.hasExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY));
    }

    @Test
    public void testForcedMultipleExactStartsStillFail() throws IOException {
        final String source = Files.readString(getTestFile("single-sample-phase.g.vcf").toPath());
        final String record = source.lines().filter(line -> line.startsWith("fixture\t106\t"))
                .findFirst().orElseThrow();
        final File input = createTempFile("duplicateForcedStarts", ".g.vcf");
        Files.writeString(input.toPath(), source.replace(record, record + "\n" + record));
        runCommandLine(new ArgumentsBuilder().addInput(input).getArgsList(), "IndexFeatureFile");
        final GATKException failure = Assert.expectThrows(GATKException.class, () -> runCommandLine(
                new ArgumentsBuilder().addReference(getTestFile("single-sample-phase.fa"))
                        .addVCF(input).add(GenotypeGVCFs.FORCE_OUTPUT_INTERVALS_NAME, "fixture:106-106")
                        .addOutput(createTempFile("duplicateForcedStarts", ".vcf"))));
        Assert.assertTrue(failure.getCause() instanceof IllegalStateException);
        Assert.assertTrue(failure.getCause().getMessage().contains("more than one variant starting at location"));
    }

    @Test
    public void testReorderedUnchangedThreeCopyCallKeepsPhase() throws IOException {
        final File input = createTempFile("reorderedThreeCopyPhase", ".g.vcf");
        final String source = Files.readString(getTestFile("single-sample-phase.g.vcf").toPath());
        final String original = "\t0|0|1:24:80:95,0,90,100,105,110,115,120,125,130:150";
        Assert.assertTrue(source.contains(original));
        Files.writeString(input.toPath(), source.replace(original,
                "\t0|1|0:24:80:95,0,90,100,105,110,115,120,125,130:150"));
        final File output = createTempFile("reorderedThreeCopyPhase", ".vcf");
        runCommandLine(new ArgumentsBuilder().addReference(getTestFile("single-sample-phase.fa"))
                .addVCF(input).addOutput(output));
        final VariantContext call = VariantContextTestUtils.getVariantContexts(output).stream()
                .filter(vc -> vc.getStart() == 150).findFirst().orElseThrow();
        final Genotype gt = call.getGenotype(0);
        Assert.assertEquals(gt.getAlleles(), List.of(call.getReference(), call.getAlternateAllele(0), call.getReference()));
        Assert.assertTrue(gt.isPhased());
        Assert.assertEquals(String.valueOf(gt.getExtendedAttribute(VCFConstants.PHASE_SET_KEY)), "150");
    }

    @Test
    public void testHomAltKeepsNormalizedPhysicalPhase() throws IOException {
        final File input = createTempFile("homAltPhysicalPhase", ".g.vcf");
        final String source = Files.readString(getTestFile("single-sample-phase.g.vcf").toPath());
        final String original = "GT:DP:GQ:PL:PS\t0|0|1:24:80:95,0,90,100,105,110,115,120,125,130:150";
        Assert.assertTrue(source.contains(original));
        Files.writeString(input.toPath(), source.replace(original,
                "GT:DP:GQ:PGT:PID:PL:PS\t1|1:24:80:0|1:hom_phase:90,95,0,100,105,110:150"));
        final File output = createTempFile("homAltPhysicalPhase", ".vcf");
        runCommandLine(new ArgumentsBuilder().addReference(getTestFile("single-sample-phase.fa"))
                .addVCF(input).addOutput(output));
        final VariantContext call = VariantContextTestUtils.getVariantContexts(output).stream()
                .filter(vc -> vc.getStart() == 150).findFirst().orElseThrow();
        final Genotype gt = call.getGenotype(0);
        Assert.assertEquals(gt.getAlleles(), List.of(call.getAlternateAllele(0), call.getAlternateAllele(0)));
        Assert.assertEquals(Collections.frequency(gt.getAlleles(), call.getAlternateAllele(0)), 2);
        Assert.assertTrue(gt.isPhased());
        Assert.assertEquals(gt.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY), "1|1");
        Assert.assertEquals(gt.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY), "hom_phase");
        Assert.assertEquals(String.valueOf(gt.getExtendedAttribute(VCFConstants.PHASE_SET_KEY)), "150");
    }

    @Test
    public void testUncalledConcreteAltDoesNotDisplaceCalledDeletionPhase() {
        final File output = createTempFile("singleSamplePhaseExtraAlt", ".vcf");
        final ArgumentsBuilder args = new ArgumentsBuilder()
                .addReference(getTestFile("single-sample-phase.fa"))
                .addVCF(getTestFile("single-sample-phase-extra-alt.g.vcf"))
                .addOutput(output);
        runCommandLine(args);

        final VariantContext deletion = VariantContextTestUtils.getVariantContexts(output).stream()
                .filter(vc -> vc.getStart() == 100)
                .findFirst().orElseThrow();
        final Genotype genotype = deletion.getGenotype(0);
        Assert.assertEquals(deletion.getAlternateAlleles(), List.of(Allele.create("A")));
        Assert.assertEquals(genotype.getAlleles(), List.of(deletion.getAlternateAllele(0), deletion.getReference()));
        Assert.assertEquals(Collections.frequency(genotype.getAlleles(), deletion.getAlternateAllele(0)), 1);
        Assert.assertEquals(String.valueOf(genotype.getExtendedAttribute(VCFConstants.PHASE_SET_KEY)), "100");
        Assert.assertEquals(genotype.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY), "fixture_phase");
        Assert.assertEquals(genotype.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY), "1|0");
        Assert.assertEquals(genotype.getDP(), 16);
    }

    @Test
    public void testNativeExtraUncalledAltPreservesDeletionPhaseThroughGenotyping() {
        final List<Map<Integer, VariantContext>> stages = runNativePhaseFixture("native-extra-alt", "fabricated:40-120");
        final VariantContext caller = stages.get(0).get(61);
        final VariantContext finalCall = stages.get(1).get(61);
        final Genotype before = caller.getGenotype(0);
        final Genotype after = finalCall.getGenotype(0);
        Assert.assertEquals(caller.getReference().getBaseString(), "GAAGTCC");
        Assert.assertEquals(caller.getAlternateAlleles(), List.of(Allele.create("G"), Allele.create("GC"), Allele.NON_REF_ALLELE));
        Assert.assertFalse(before.getAlleles().contains(Allele.create("GC")));
        Assert.assertEquals(finalCall.getAlternateAlleles(), List.of(Allele.create("G")));
        Assert.assertEquals(before.getAlleles(), after.getAlleles());
        Assert.assertEquals(Collections.frequency(after.getAlleles(), Allele.create("G")), 1);
        Assert.assertEquals(phaseCopy(before, Allele.create("G")), phaseCopy(after, Allele.create("G")));
        Assert.assertEquals(before.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY), "55_G_A");
        Assert.assertNotNull(before.getExtendedAttribute(VCFConstants.PHASE_SET_KEY));
        for (final String key : List.of(VCFConstants.PHASE_SET_KEY,
                GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY,
                GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY)) {
            Assert.assertEquals(after.getExtendedAttribute(key), before.getExtendedAttribute(key), key);
        }
        final String physical = String.valueOf(after.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY));
        Assert.assertEquals(physical.charAt(phaseCopy(after, Allele.create("G")) * 2), '1');
        Assert.assertEquals(stages.get(0).get(55).getGenotype(0).getExtendedAttribute(VCFConstants.PHASE_SET_KEY),
                before.getExtendedAttribute(VCFConstants.PHASE_SET_KEY));
    }

    @Test
    public void testNativeCalledAStarPhaseWithUncalledPaddedAGAlt() {
        final List<Map<Integer, VariantContext>> stages = runNativePhaseFixture("native-padded-a", "fabricated:130-195");
        final VariantContext caller = stages.get(0).get(160);
        final VariantContext callerChild = stages.get(0).get(163);
        final VariantContext finalCall = stages.get(1).get(160);
        final VariantContext finalChild = stages.get(1).get(163);
        final Genotype parentBefore = caller.getGenotype(0);
        final Genotype childBefore = callerChild.getGenotype(0);
        final Genotype parentAfter = finalCall.getGenotype(0);
        final Genotype childAfter = finalChild.getGenotype(0);
        Assert.assertEquals(caller.getReference().getBaseString(), "ATCG");
        Assert.assertEquals(caller.getAlternateAlleles(), List.of(Allele.create("A"), Allele.create("AG"), Allele.NON_REF_ALLELE));
        Assert.assertFalse(parentBefore.getAlleles().contains(Allele.create("AG")));
        Assert.assertEquals(parentBefore.getAlleles(), List.of(caller.getReference(), Allele.create("A")));
        Assert.assertEquals(finalCall.getAlternateAlleles().size(), 1);
        final Allele finalDeletion = finalCall.getAlternateAllele(0);
        final String ref = finalCall.getReference().getBaseString();
        final String alt = finalDeletion.getBaseString();
        int prefix = 0;
        while (prefix < ref.length() && prefix < alt.length() && ref.charAt(prefix) == alt.charAt(prefix)) {
            prefix++;
        }
        int suffix = 0;
        while (suffix < ref.length() - prefix && suffix < alt.length() - prefix
                && ref.charAt(ref.length() - suffix - 1) == alt.charAt(alt.length() - suffix - 1)) {
            suffix++;
        }
        Assert.assertEquals(finalCall.getStart() + prefix, 161);
        Assert.assertEquals(ref.substring(prefix, ref.length() - suffix), "TCG");
        Assert.assertEquals(alt.substring(prefix, alt.length() - suffix), "");
        Assert.assertEquals(Collections.frequency(parentAfter.getAlleles(), finalDeletion), 1);
        Assert.assertEquals(phaseCopy(parentBefore, Allele.create("A")), phaseCopy(childBefore, Allele.SPAN_DEL));
        Assert.assertEquals(phaseCopy(parentAfter, finalDeletion), phaseCopy(childAfter, Allele.SPAN_DEL));
        Assert.assertNotNull(parentBefore.getExtendedAttribute(VCFConstants.PHASE_SET_KEY));
        Assert.assertEquals(parentBefore.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY),
                "160_ATCG_A");
        Assert.assertEquals(parentBefore.getExtendedAttribute(VCFConstants.PHASE_SET_KEY),
                childBefore.getExtendedAttribute(VCFConstants.PHASE_SET_KEY));
        Assert.assertEquals(parentBefore.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY),
                childBefore.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY));
        Assert.assertEquals(parentAfter.getExtendedAttribute(VCFConstants.PHASE_SET_KEY),
                childAfter.getExtendedAttribute(VCFConstants.PHASE_SET_KEY));
        Assert.assertEquals(parentAfter.getExtendedAttribute(VCFConstants.PHASE_SET_KEY),
                parentBefore.getExtendedAttribute(VCFConstants.PHASE_SET_KEY));
        Assert.assertEquals(parentAfter.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY),
                parentBefore.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY));
        Assert.assertEquals(parentAfter.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY),
                parentBefore.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY));
        Assert.assertEquals(childAfter.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY),
                childBefore.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY));
        final String parentPhysical = String.valueOf(parentAfter.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY));
        Assert.assertEquals(parentPhysical.charAt(phaseCopy(parentAfter, finalDeletion) * 2), '1');
    }

    @Test
    public void testNativeHomozygousSpanningDeletionDoesNotAcquireSnpPhase() {
        // The fabricated BAM has 112 reads spanning a deletion over this site and five reads with the SNP ALT.
        final File output = runNativeHaplotypeCaller("native-double-star", "fabricated:110-200");
        final VariantContext child = indexedNativeRows(output).get(158);
        Assert.assertNotNull(child, "HaplotypeCaller must emit the overlapping SNP site");
        Assert.assertEquals(child.getAlternateAlleles(), List.of(Allele.SPAN_DEL, Allele.create("C"), Allele.NON_REF_ALLELE));
        final Genotype genotype = child.getGenotype(0);
        Assert.assertEquals(genotype.getAlleles(), List.of(Allele.SPAN_DEL, Allele.SPAN_DEL));
        Assert.assertFalse(genotype.isPhased(), "The uncalled SNP cannot supply phase for a homozygous spanning deletion");
        for (final String key : List.of(VCFConstants.PHASE_SET_KEY,
                GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY,
                GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY)) {
            Assert.assertFalse(genotype.hasExtendedAttribute(key), key);
        }
    }

    private File runNativeHaplotypeCaller(final String fixture, final String interval) {
        final File gvcf = createTempFile(fixture, ".g.vcf");
        final ArgumentsBuilder caller = new ArgumentsBuilder().addReference(getTestFile(fixture + ".fa"))
                .addInput(getTestFile(fixture + ".bam")).add("L", interval).addOutput(gvcf)
                .add("ERC", "GVCF").add("native-pair-hmm-threads", 1)
                .add("create-output-variant-index", true)
                .add("add-output-vcf-command-line", false);
        runCommandLine(caller.getArgsList(), "HaplotypeCaller");
        return gvcf;
    }

    private List<Map<Integer, VariantContext>> runNativePhaseFixture(final String fixture, final String interval) {
        final File gvcf = runNativeHaplotypeCaller(fixture, interval);
        final Map<Integer, VariantContext> callerRows = indexedNativeRows(gvcf);
        final File vcf = createTempFile(fixture, ".vcf");
        final ArgumentsBuilder genotype = new ArgumentsBuilder().addReference(getTestFile(fixture + ".fa")).addVCF(gvcf)
                .addOutput(vcf).add("create-output-variant-index", true);
        runCommandLine(genotype);
        return List.of(callerRows, indexedNativeRows(vcf));
    }

    private Map<Integer, VariantContext> indexedNativeRows(final File file) {
        try (final VCFFileReader reader = new VCFFileReader(file, true)) {
            final List<VariantContext> sequential = new ArrayList<>();
            try (final var iterator = reader.iterator()) {
                iterator.forEachRemaining(sequential::add);
            }
            final List<VariantContext> indexed = new ArrayList<>();
            try (final var iterator = reader.query("fabricated", 1, 240)) {
                iterator.forEachRemaining(indexed::add);
            }
            Assert.assertEquals(indexed.stream().map(VariantContext::toString).collect(Collectors.toList()),
                    sequential.stream().map(VariantContext::toString).collect(Collectors.toList()));
            return indexed.stream().filter(vc -> !vc.getAlternateAlleles().equals(List.of(Allele.NON_REF_ALLELE)))
                    .collect(Collectors.toMap(VariantContext::getStart, vc -> vc));
        }
    }

    private int phaseCopy(final Genotype genotype, final Allele allele) {
        Assert.assertTrue(genotype.isPhased());
        Assert.assertEquals(Collections.frequency(genotype.getAlleles(), allele), 1);
        return genotype.getAlleles().indexOf(allele);
    }

    @Test
    public void testNoReadsOutputAsNoCall() {
        //The input data for this test comes from a GVCF produced from an empty region of one of the NA12878 test bams
        // and a GVCF that was edited to have a variant so we can force that position to be output.
        //note these are b37 data
        File no_reads = new File(toolsTestDir, "/walkers/GenotypeGVCFs/combine.single.sample.pipeline.1.vcf");
        File fake_variant = getTestFile("fake_sample2.vcf");
        final SimpleInterval interval =  new SimpleInterval("20", 10000000, 10000000);
        File tempGdb = GenomicsDBTestUtils.createTempGenomicsDB(Arrays.asList(no_reads, fake_variant), interval);
        final String genomicsDBUri = GenomicsDBTestUtils.makeGenomicsDBUri(tempGdb);

        final File output = createTempFile("checkNoCall", ".vcf");

        final ArgumentsBuilder args = new ArgumentsBuilder();
        args.addReference(b37_reference_20_21)
                .addFlag("allow-old-rms-mapping-quality-annotation-data") //old GVCFs have old annotations
                .addVCF(genomicsDBUri)
                .addInterval(interval)
                .addOutput(output);
        runCommandLine(args);

        final Pair<VCFHeader, List<VariantContext>> outputData = VariantContextTestUtils.readEntireVCFIntoMemory(output.getAbsolutePath());
        Assert.assertEquals(outputData.getRight().size(), 1);
        final VariantContext vc = outputData.getRight().get(0);
        Assert.assertEquals(vc.getGenotypes().size(), 2);
        final Genotype g = vc.getGenotype("GTEX-RVPV-0003");
        Assert.assertTrue(g.isNoCall()); //most importantly!
        Assert.assertFalse(g.hasGQ());
        Assert.assertFalse(g.hasDP());
        Assert.assertFalse(g.hasAD());
        Assert.assertFalse(g.hasPL());
    }

    @Test
    public void testNoReadsReblockedOutputAsNoCall() {
        //There's a very similar test for Gnarly, but we expect the outputs to be a bit different here
        //note these are b37 data
        File no_reads = new File(toolsTestDir, "/walkers/GnarlyGenotyper/testNoReads.rb.g.vcf");
        //this is an artisanal, hand-crafted VCF with a QUAL approx that's been artificially enhanced
        File fake_variant = new File(toolsTestDir, "/walkers/GnarlyGenotyper/fake_sample2.rb.g.vcf");
        final SimpleInterval interval =  new SimpleInterval("20", 10000000, 10000000);
        File tempGdb = GenomicsDBTestUtils.createTempGenomicsDB(Arrays.asList(no_reads, fake_variant), interval);
        final String genomicsDBUri = GenomicsDBTestUtils.makeGenomicsDBUri(tempGdb);

        final File output = createTempFile("checkNoCall", ".vcf");

        final ArgumentsBuilder args = new ArgumentsBuilder();
        args.addReference(b37_reference_20_21)
                .addVCF(genomicsDBUri)
                .addInterval(interval)
                .addOutput(output);
        runCommandLine(args);

        final Pair<VCFHeader, List<VariantContext>> outputData = VariantContextTestUtils.readEntireVCFIntoMemory(output.getAbsolutePath());
        Assert.assertEquals(outputData.getRight().size(), 1);
        final VariantContext vc = outputData.getRight().get(0);
        Assert.assertEquals(vc.getGenotypes().size(), 2);
        final Genotype g = vc.getGenotype("GTEX-RVPV-0003");
        Assert.assertTrue(g.isNoCall()); //most importantly!
        Assert.assertFalse(g.hasGQ());
        Assert.assertFalse(g.hasDP());
        Assert.assertFalse(g.hasAD());
        Assert.assertFalse(g.hasPL());
    }

    @Test
    public void testMixHaploidDiploidHighAltSite() {
        final String inputVcfsDir = toolsTestDir + "/walkers/GenotypeGVCFs/mixHaploidDiploidHighAlt/";
        List<File> inputs = new ArrayList<>();

        // list of 3 genotype 1/2 samples and one genotype 1 sample with 6 alt alleles
        inputs.add(new File(inputVcfsDir + "haploid.rb.g.vcf"));
        for (int i = 1; i <= 3; i++) {
            String str = String.format("%ss%02d.rb.g.vcf", inputVcfsDir, i);
            inputs.add(new File(str));
        }
        final SimpleInterval interval =  new SimpleInterval("chrX", 66780645, 66780646);
        final File tempGenomicsDB2 = GenomicsDBTestUtils.createTempGenomicsDB(inputs, interval);
        final String genomicsDBUri2 = GenomicsDBTestUtils.makeGenomicsDBUri(tempGenomicsDB2);
        final File output = createTempFile("mixHaploidDiploidHighAlt", ".vcf");

        final ArgumentsBuilder argsGenotypeGVCFs = new ArgumentsBuilder();
        argsGenotypeGVCFs.addReference(hg38Reference)
                .addVCF(genomicsDBUri2)
                .addInterval(interval)
                // 6 alt alleles is 6C2 = 15 genotypes for diploids, but only 6 genotypes for haploids
                .add("max-genotype-count", 8)
                .addOutput(output);
        //Make sure we don't hit an exception
        runCommandLine(argsGenotypeGVCFs);

        final Pair<VCFHeader, List<VariantContext>> outputData = VariantContextTestUtils.readEntireVCFIntoMemory(output.getAbsolutePath());
        //Make sure the first site was successfully removed
        Assert.assertEquals(outputData.getRight().size(), 1);
        final VariantContext vc = outputData.getRight().get(0);
        //Make sure the second site was successfully genotyped (3 no calls and 1 haploid alt genotype)
        Assert.assertEquals(vc.getStart(), 66780646);
        Assert.assertEquals(vc.getGenotypes().size(), 4);
        List<Genotype> calledGenotypes = vc.getGenotypes().stream().filter(g -> !g.isNoCall()).toList();
        Assert.assertEquals(calledGenotypes.size(), 1);
        Assert.assertEquals(calledGenotypes.get(0).getAlleles().size(), 1);
        Assert.assertEquals(calledGenotypes.get(0).getAlleles().get(0), Allele.create("TA", false));
    }
    @Test
    public void testForceOutputRetainsDeletionStarPhase() {
        final File reference = getTestFile("native-padded-a.fa");
        final File gvcf = createTempFile("forcePhase", ".g.vcf");
        runCommandLine(new ArgumentsBuilder().addReference(reference)
                .addInput(getTestFile("native-padded-a.bam")).add("L", "fabricated:130-195").addOutput(gvcf)
                .add("ERC", "GVCF").add("native-pair-hmm-threads", 1)
                .add("create-output-variant-index", true).add("add-output-vcf-command-line", false).getArgsList(),
                "HaplotypeCaller");
        final Map<Integer, VariantContext> caller = indexedNativeRows(gvcf);
        final Genotype callerParent = caller.get(160).getGenotype(0);
        final Genotype callerChild = caller.get(163).getGenotype(0);
        final Allele deletion = callerParent.getAllele(1);
        Assert.assertTrue(callerParent.isPhased() && callerChild.isPhased());
        Assert.assertTrue(deletion.length() < caller.get(160).getReference().length());
        Assert.assertEquals(callerParent.getExtendedAttribute(VCFConstants.PHASE_SET_KEY),
                callerChild.getExtendedAttribute(VCFConstants.PHASE_SET_KEY));
        Assert.assertEquals(phaseCopy(callerParent, deletion), phaseCopy(callerChild, Allele.SPAN_DEL));

        // A forced interval elsewhere still switches traversal to locus mode at these two records.
        try (final VCFFileReader reader = new VCFFileReader(gvcf, true)) {
            final List<Integer> starts = new ArrayList<>();
            reader.query("fabricated", 163, 163).forEachRemaining(vc -> starts.add(vc.getStart()));
            Assert.assertEquals(starts, List.of(160, 163));
        }
        Map<Integer, VariantContext> ordinaryRows = null;
        for (final String forceInterval : List.of("", "fabricated:130-195", "fabricated:190-190")) {
            final File output = createTempFile("forcePhaseGenotyped", ".vcf");
            final ArgumentsBuilder args = new ArgumentsBuilder().addReference(reference).addVCF(gvcf)
                    .addInterval(new SimpleInterval("fabricated", 130, 195)).addOutput(output)
                    .add("create-output-variant-index", true);
            if (!forceInterval.isEmpty()) {
                args.add(GenotypeGVCFs.FORCE_OUTPUT_INTERVALS_NAME, forceInterval);
            }
            runCommandLine(args);
            final Map<Integer, VariantContext> rows = indexedNativeRows(output);
            if (ordinaryRows == null) {
                ordinaryRows = rows;
            }
            Assert.assertTrue(rows.containsKey(160) && rows.containsKey(163),
                    "Missing deletion or child with forced interval " + forceInterval + ": " + rows);
            final Genotype parent = rows.get(160).getGenotype(0);
            final Genotype child = rows.get(163).getGenotype(0);
            final String observed = "Forced interval '" + forceInterval + "': " + parent + " / " + child;
            Assert.assertTrue(parent.isPhased() && child.isPhased(), observed);
            Assert.assertEquals(parent.getExtendedAttribute(VCFConstants.PHASE_SET_KEY),
                    child.getExtendedAttribute(VCFConstants.PHASE_SET_KEY), observed);
            Assert.assertNotNull(parent.getExtendedAttribute(VCFConstants.PHASE_SET_KEY), observed);
            Assert.assertEquals(phaseCopy(parent, deletion), phaseCopy(child, Allele.SPAN_DEL), observed);
            final String parentPGT = String.valueOf(parent.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY));
            final String childPGT = String.valueOf(child.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY));
            Assert.assertEquals(parentPGT, phaseCopy(parent, deletion) == 0 ? "1|0" : "0|1", observed);
            Assert.assertEquals(childPGT, phaseCopy(child, Allele.SPAN_DEL) == 0 ? "0|1" : "1|0", observed);
            Assert.assertEquals(parent.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY),
                    child.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY), observed);
            for (final int pos : List.of(160, 163)) {
                final Genotype actual = rows.get(pos).getGenotype(0);
                final Genotype input = caller.get(pos).getGenotype(0);
                final Genotype expected = ordinaryRows.get(pos).getGenotype(0);
                Assert.assertEquals(actual.getPloidy(), input.getPloidy(), observed);
                Assert.assertEquals(new HashSet<>(actual.getAlleles()), new HashSet<>(input.getAlleles()), observed);
                Assert.assertEquals(actual.getAlleles(), expected.getAlleles(), observed);
                Assert.assertEquals(actual.getExtendedAttribute(VCFConstants.PHASE_SET_KEY),
                        expected.getExtendedAttribute(VCFConstants.PHASE_SET_KEY), observed);
                Assert.assertEquals(actual.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY),
                        expected.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY), observed);
                Assert.assertEquals(actual.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY),
                        expected.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY), observed);
                Assert.assertEquals(rows.get(pos).getAttributeAsInt(VCFConstants.DEPTH_KEY, -1),
                        ordinaryRows.get(pos).getAttributeAsInt(VCFConstants.DEPTH_KEY, -1), observed);
                Assert.assertEquals(rows.get(pos).getAttributeAsInt(VCFConstants.ALLELE_NUMBER_KEY, -1),
                        ordinaryRows.get(pos).getAttributeAsInt(VCFConstants.ALLELE_NUMBER_KEY, -1), observed);
                Assert.assertEquals(actual.getDP(), expected.getDP(), observed);
                Assert.assertEquals(actual.getGQ(), expected.getGQ(), observed);
                Assert.assertEquals(actual.getAD(), expected.getAD(), observed);
                Assert.assertEquals(actual.getPL(), expected.getPL(), observed);
            }
        }
    }
}
