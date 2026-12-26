package org.broadinstitute.hellbender.tools.walkers;

import htsjdk.samtools.reference.FastaReferenceWriterBuilder;
import htsjdk.samtools.seekablestream.SeekablePathStream;
import htsjdk.samtools.util.FileExtensions;
import htsjdk.samtools.util.Locatable;
import htsjdk.variant.utils.VCFHeaderReader;
import htsjdk.variant.variantcontext.Allele;
import htsjdk.variant.variantcontext.Genotype;
import htsjdk.variant.variantcontext.GenotypeBuilder;
import htsjdk.variant.variantcontext.GenotypeLikelihoods;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.VariantContextBuilder;
import htsjdk.variant.variantcontext.writer.Options;
import htsjdk.variant.variantcontext.writer.VariantContextWriterBuilder;
import htsjdk.variant.vcf.VCFFileReader;
import htsjdk.variant.vcf.VCFConstants;
import htsjdk.variant.vcf.VCFHeader;
import htsjdk.variant.vcf.VCFHeaderLineCount;
import htsjdk.variant.vcf.VCFFormatHeaderLine;
import htsjdk.variant.vcf.VCFHeaderLineType;
import org.apache.commons.codec.digest.DigestUtils;
import org.apache.commons.lang3.tuple.Pair;
import org.broadinstitute.barclay.argparser.CommandLineException;
import org.broadinstitute.hellbender.CommandLineProgramTest;
import org.broadinstitute.hellbender.cmdline.StandardArgumentDefinitions;
import org.broadinstitute.hellbender.cmdline.argumentcollections.DbsnpArgumentCollection;
import org.broadinstitute.hellbender.engine.FeatureContext;
import org.broadinstitute.hellbender.engine.ReferenceContext;
import org.broadinstitute.hellbender.engine.ReferenceFileSource;
import org.broadinstitute.hellbender.exceptions.GATKException;
import org.broadinstitute.hellbender.exceptions.UserException;
import org.broadinstitute.hellbender.testutils.ArgumentsBuilder;
import org.broadinstitute.hellbender.testutils.GenomicsDBTestUtils;
import org.broadinstitute.hellbender.testutils.VariantContextTestUtils;
import org.broadinstitute.hellbender.tools.genomicsdb.GenomicsDBArgumentCollection;
import org.broadinstitute.hellbender.tools.genomicsdb.GenomicsDBImport;
import org.broadinstitute.hellbender.tools.walkers.annotator.RMSMappingQuality;
import org.broadinstitute.hellbender.tools.walkers.annotator.ChromosomeCounts;
import org.broadinstitute.hellbender.tools.walkers.annotator.Annotation;
import org.broadinstitute.hellbender.tools.walkers.annotator.BaseQualityRankSumTest;
import org.broadinstitute.hellbender.tools.walkers.annotator.ClippingRankSumTest;
import org.broadinstitute.hellbender.tools.walkers.annotator.CountNs;
import org.broadinstitute.hellbender.tools.walkers.annotator.ExcessHet;
import org.broadinstitute.hellbender.tools.walkers.annotator.FisherStrand;
import org.broadinstitute.hellbender.tools.walkers.annotator.GenotypeSummaries;
import org.broadinstitute.hellbender.tools.walkers.annotator.LikelihoodRankSumTest;
import org.broadinstitute.hellbender.tools.walkers.annotator.MappingQualityRankSumTest;
import org.broadinstitute.hellbender.tools.walkers.annotator.QualByDepth;
import org.broadinstitute.hellbender.tools.walkers.annotator.RawGtCount;
import org.broadinstitute.hellbender.tools.walkers.annotator.ReadPosRankSumTest;
import org.broadinstitute.hellbender.tools.walkers.annotator.StrandOddsRatio;
import org.broadinstitute.hellbender.tools.walkers.annotator.VariantAnnotatorEngine;
import org.broadinstitute.hellbender.tools.walkers.annotator.allelespecific.AS_BaseQualityRankSumTest;
import org.broadinstitute.hellbender.tools.walkers.annotator.allelespecific.AS_FisherStrand;
import org.broadinstitute.hellbender.tools.walkers.annotator.allelespecific.AS_MappingQualityRankSumTest;
import org.broadinstitute.hellbender.tools.walkers.annotator.allelespecific.AS_QualByDepth;
import org.broadinstitute.hellbender.tools.walkers.annotator.allelespecific.AS_RankSumTest;
import org.broadinstitute.hellbender.tools.walkers.annotator.allelespecific.AS_ReadPosRankSumTest;
import org.broadinstitute.hellbender.tools.walkers.annotator.allelespecific.AS_StrandOddsRatio;
import org.broadinstitute.hellbender.tools.walkers.genotyper.GenotypeCalculationArgumentCollection;
import org.broadinstitute.hellbender.utils.GenotypeUtils;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.Utils;
import org.broadinstitute.hellbender.utils.io.IOUtils;
import org.broadinstitute.hellbender.utils.runtime.ProcessController;
import org.broadinstitute.hellbender.utils.variant.GATKVCFConstants;
import org.broadinstitute.hellbender.utils.variant.GATKVCFHeaderLines;
import org.broadinstitute.hellbender.utils.variant.writers.IntervalFilteringVcfWriter;
import org.broadinstitute.hellbender.utils.variant.VariantContextGetters;
import org.testng.Assert;
import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;

import javax.ws.rs.core.Variant;
import java.io.File;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.nio.file.StandardCopyOption;
import java.security.NoSuchAlgorithmException;
import java.util.*;
import java.util.function.BiConsumer;
import java.util.stream.Collectors;
import java.util.stream.IntStream;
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
        // The placeholder call becomes missing while its measured, zero-valued depths are retained.
        final Genotype g = vc.getGenotype("NA20869");
        Assert.assertTrue(g.isNoCall());
        Assert.assertEquals(g.getAD(), new int[]{0, 0});
        Assert.assertEquals(g.getDP(), 0);
        Assert.assertFalse(g.hasGQ());
        Assert.assertFalse(g.hasPL());
        Assert.assertTrue(vc.getGenotypes().stream().anyMatch(gt -> gt.isMixed() && gt.countAllele(vc.getReference()) == 1));
        Assert.assertEquals(vc.getPhredScaledQual(), 261.86, 0.001);
        Assert.assertEquals(vc.getAttributeAsIntList(GATKVCFConstants.MLE_ALLELE_COUNT_KEY, -1), List.of(1));
        Assert.assertEquals(vc.getAttributeAsDoubleList(GATKVCFConstants.MLE_ALLELE_FREQUENCY_KEY, -1), List.of(0.014));
        Assert.assertEquals(vc.getAttributeAsInt(VCFConstants.ALLELE_NUMBER_KEY, -1), 88);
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
    public void testSpanningDeletionRequiresEmittedParent() throws IOException {
        // A spanning input with reference-favoring likelihoods cannot register a deletion.
        final List<VariantContext> calls = genotypeForcedSpanningDeletion("fabricated:65-65", "fabricated", 65, false);
        Assert.assertFalse(calls.stream().anyMatch(vc -> vc.getStart() == 61), "The input parent should not be emitted");
        assertUnresolvedSpanningDeletion(calls, "fabricated", 65, true);
    }

    @DataProvider
    public Object[][] forcedSpanningDeletionModes() {
        return new Object[][]{{null}, {"fabricated:61-65"}, {"fabricated:61-61"}, {"fabricated:65-65"}};
    }

    @Test(dataProvider = "forcedSpanningDeletionModes")
    public void testSpanningDeletionAcrossForcedOutputBoundary(final String forcedInterval) throws IOException {
        final List<VariantContext> calls = genotypeForcedSpanningDeletion(forcedInterval, "fabricated", 65, true);
        assertEmittedDeletionParent(calls);
        assertSpanningDeletionChild(calls, "fabricated", 65, List.of("*", "G"));
        final VariantContext child = calls.stream().filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
        assertDeletionChildAnnotations(child, child.getGenotype(0), 40);
    }

    private static void assertDeletionChildAnnotations(final VariantContext child, final Genotype gt, final int siteDepth) {
        Assert.assertEquals(child.getAttributeAsInt(VCFConstants.ALLELE_NUMBER_KEY, -1), 2);
        Assert.assertEquals(child.getAttributeAsInt(VCFConstants.DEPTH_KEY, -1), siteDepth);
        Assert.assertEquals(gt.getDP(), 40);
        Assert.assertEquals(child.getNAlleles(), 3);
        final List<Integer> counts = child.getAttributeAsIntList(VCFConstants.ALLELE_COUNT_KEY, -1);
        final List<Double> frequencies = child.getAttributeAsDoubleList(VCFConstants.ALLELE_FREQUENCY_KEY, -1.0);
        final List<Integer> mleCounts = child.getAttributeAsIntList(GATKVCFConstants.MLE_ALLELE_COUNT_KEY, -1);
        final List<Double> mleFrequencies = child.getAttributeAsDoubleList(GATKVCFConstants.MLE_ALLELE_FREQUENCY_KEY, -1.0);
        final List<Allele> alleles = List.of(child.getReference(), Allele.create("G"), Allele.SPAN_DEL);
        final int[] expectedAD = {0, 20, 20};
        final int[] expectedPL = {100, 80, 80, 80, 0, Integer.MAX_VALUE};
        for (int i = 0; i < alleles.size(); i++) {
            final int outputIndex = child.getAlleleIndex(alleles.get(i));
            Assert.assertEquals(gt.getAD()[outputIndex], expectedAD[i]);
            if (i != 0) {
                Assert.assertEquals(counts.get(outputIndex - 1).intValue(), 1);
                Assert.assertEquals(frequencies.get(outputIndex - 1), 0.5, 0.0001);
                Assert.assertEquals(mleCounts.get(outputIndex - 1).intValue(), 1);
                Assert.assertEquals(mleFrequencies.get(outputIndex - 1), 0.5, 0.0001);
            }
            for (int j = 0; j <= i; j++) {
                final int other = child.getAlleleIndex(alleles.get(j));
                final int outputPL = GenotypeLikelihoods.calculatePLindex(Math.min(outputIndex, other), Math.max(outputIndex, other));
                Assert.assertEquals(gt.getPL()[outputPL], expectedPL[GenotypeLikelihoods.calculatePLindex(j, i)]);
            }
        }
    }

    @Test(dataProvider = "forcedSpanningDeletionModes")
    public void testForcedCohortDeletionDoesNotCountOverlappingSampleTwice(final String forcedInterval) throws IOException {
        final File input = createTempFile("forcedCohortDeletion", ".g.vcf");
        Files.copy(getTestFile("forced-cohort-spanning-deletion.g.vcf").toPath(), input.toPath(), StandardCopyOption.REPLACE_EXISTING);
        final List<VariantContext> calls = genotypeForcedSpanningDeletion(input, forcedInterval, "fabricated", 65);
        final VariantContext parent = calls.stream().filter(vc -> vc.getStart() == 61).findFirst().orElseThrow();
        Assert.assertEquals(parent.getGenotype("synthetic").getAlleles(), List.of(Allele.create("GAAGTCC", true), Allele.create("G")));
        final VariantContext child = calls.stream().filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
        final Genotype gt = child.getGenotype("synthetic");
        Assert.assertEquals(new HashSet<>(gt.getAlleles()), Set.of(Allele.SPAN_DEL, Allele.create("G")));
        Assert.assertEquals(gt.getPloidy(), 2);
        Assert.assertTrue(child.getGenotype("spanning").isNoCall());
        assertDeletionChildAnnotations(child, gt, 40);
    }

    @Test(dataProvider = "forcedSpanningDeletionModes")
    public void testSpanningDeletionSupportIsSampleSpecific(final String forcedInterval) throws IOException {
        final File retained = getTestFile("forced-cross-sample-spanning-deletion.g.vcf");
        final File input = createTempFile("crossSampleSpanningDeletion", ".g.vcf");
        Files.copy(retained.toPath(), input.toPath(), StandardCopyOption.REPLACE_EXISTING);
        final List<VariantContext> calls = genotypeForcedSpanningDeletion(input, forcedInterval, "fabricated", 65);
        final VariantContext parent = calls.stream().filter(vc -> vc.getStart() == 61).findFirst().orElseThrow();
        Assert.assertTrue(parent.getGenotype("spanning").isHomRef());
        Assert.assertTrue(parent.getGenotype("synthetic").getAlleles().contains(Allele.create("G")));
        final VariantContext child = calls.stream().filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
        Assert.assertEquals(child.getAlternateAlleles(), List.of(Allele.create("G")));
        Assert.assertEquals(child.getGenotype("synthetic").getAlleles(), List.of(child.getReference(), Allele.create("G")));
        Assert.assertTrue(child.getGenotype("spanning").isNoCall(), child.toString());
        Assert.assertFalse(child.getGenotype("spanning").hasPL());
        Assert.assertEquals(child.getAttributeAsInt(VCFConstants.ALLELE_NUMBER_KEY, -1), 2);
        Assert.assertEquals(child.getAttributeAsInt(VCFConstants.DEPTH_KEY, -1), 80);
        Assert.assertEquals(child.getAttributeAsIntList(VCFConstants.ALLELE_COUNT_KEY, -1), List.of(1));
        Assert.assertEquals(child.getAttributeAsDoubleList(VCFConstants.ALLELE_FREQUENCY_KEY, -1.0), List.of(0.5));
        Assert.assertEquals(child.getAttributeAsIntList(GATKVCFConstants.MLE_ALLELE_COUNT_KEY, -1), List.of(1));
        Assert.assertEquals(child.getAttributeAsDoubleList(GATKVCFConstants.MLE_ALLELE_FREQUENCY_KEY, -1.0), List.of(0.5));
        Assert.assertEquals(child.getGenotype("synthetic").getAD(), new int[]{20, 20});
        Assert.assertEquals(child.getGenotype("synthetic").getPL(), new int[]{90, 0, 90});
        child.getGenotypes().forEach(genotype -> Assert.assertEquals(genotype.getDP(), 40));
    }

    @DataProvider
    public Object[][] competingStarLikelihoods() {
        return new Object[][]{
                {"100,80,80,80,0,80", false, false},
                {"100,80,80,80,0,80", true, true},
                {"100,0,80,0,0,80", false, true},
                {"100,0,80,0,0,80", true, false},
                {"90,0,90,120,120,120", false, false},
                {"90,0,90,120,120,120", true, true}
        };
    }

    @Test(dataProvider = "competingStarLikelihoods")
    public void testMixedSpanningDeletionSupportUsesOriginalLikelihoods(final String competingLikelihoods,
                                                                        final boolean reverseSamples,
                                                                        final boolean missingParent) throws IOException {
        final String original = Files.readString(getTestFile("forced-cross-sample-spanning-deletion.g.vcf").toPath());
        final String independentLikelihoods = "90,0,90,120,120,120";
        final boolean independent = competingLikelihoods.equals(independentLikelihoods);
        final String carrier = "1|2:0,20,20,0:40:70:100,80,80,80,0,80,200,200,200,200:61:61_GAAGTCC_G:1|2";
        final List<String> rows = new ArrayList<>();
        for (final String line : original.lines().toList()) {
            if (line.startsWith("##")) {
                rows.add(line);
                continue;
            }
            final String[] fields = line.split("\t");
            if (line.startsWith("#CHROM")) {
                rows.add("##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\">");
                rows.add("##FORMAT=<ID=PID,Number=1,Type=String,Description=\"Physical phase ID\">");
                rows.add("##FORMAT=<ID=PGT,Number=1,Type=String,Description=\"Physical phase genotype\">");
            } else if (fields[1].equals("61") && missingParent) {
                fields[10] = "./.";
                fields[7] = "DP=88";
            } else if (fields[1].equals("65")) {
                fields[8] += ":PS:PID:PGT";
                fields[9] = carrier;
                fields[10] = (independent && reverseSamples ? "0|1" : "1|2")
                        + ":" + (independent ? "20,20,0,0" : "0,20,20,0") + ":40:70:"
                        + competingLikelihoods + ",200,200,200,200"
                        + (independent && reverseSamples ? ":40:groupB:0|1" : ":61:wrong-parent:1|2");
            }
            if (reverseSamples) {
                final String sample = fields[9];
                fields[9] = fields[10];
                fields[10] = sample;
            }
            rows.add(String.join("\t", fields));
        }
        final File input = createTempFile("mixedCrossSampleSpanningDeletion", ".g.vcf");
        Files.writeString(input.toPath(), String.join("\n", rows) + "\n");
        final List<VariantContext> calls = genotypeForcedSpanningDeletion(input, "fabricated:65-65", "fabricated", 65);
        final VariantContext parent = calls.stream().filter(vc -> vc.getStart() == 61).findFirst().orElseThrow();
        Assert.assertEquals(parent.getGenotype("synthetic").getAlleles(), List.of(parent.getReference(), Allele.create("G")));
        final Genotype competingParent = parent.getGenotype("spanning");
        Assert.assertTrue(missingParent ? competingParent.isNoCall() : competingParent.isHomRef(), competingParent.toString());
        final VariantContext child = calls.stream().filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
        final Genotype supported = child.getGenotype("synthetic");
        final Genotype competing = child.getGenotype("spanning");
        final Allele snp = Allele.create("G");
        Assert.assertEquals(new HashSet<>(child.getAlternateAlleles()), Set.of(snp, Allele.SPAN_DEL));
        Assert.assertEquals(supported.getAlleles(), List.of(snp, Allele.SPAN_DEL));
        Assert.assertTrue(supported.isPhased());
        Assert.assertEquals(supported.getExtendedAttribute("PS").toString(), "61");
        Assert.assertEquals(supported.getExtendedAttribute("PID"), "61_GAAGTCC_G");
        Assert.assertEquals(supported.getExtendedAttribute("PGT"), child.getAlleleIndex(snp) + "|" + child.getAlleleIndex(Allele.SPAN_DEL));
        Assert.assertEquals(competing.isPhased(), independent && reverseSamples);
        if (independent && reverseSamples) {
            Assert.assertEquals(competing.getExtendedAttribute("PS").toString(), "40");
            Assert.assertEquals(competing.getExtendedAttribute("PID"), "groupB");
            Assert.assertEquals(competing.getExtendedAttribute("PGT"), "0|" + child.getAlleleIndex(snp));
        } else {
            for (final String tag : List.of("PS", "PID", "PGT")) {
                Assert.assertFalse(competing.hasExtendedAttribute(tag));
            }
        }
        Assert.assertEquals(child.getAttributeAsInt(VCFConstants.DEPTH_KEY, -1), 80);
        child.getGenotypes().forEach(genotype -> Assert.assertEquals(genotype.getDP(), 40));
        if (independent) {
            Assert.assertEquals(competing.getAlleles(), List.of(child.getReference(), snp));
            Assert.assertEquals(competing.getAD()[child.getAlleleIndex(snp)], 20);
            Assert.assertEquals(competing.getAD()[child.getAlleleIndex(Allele.SPAN_DEL)], 0, "Observed depth was zero in the input");
            Assert.assertEquals(competing.getPL()[GenotypeLikelihoods.calculatePLindex(0, child.getAlleleIndex(snp))], 0);
            Assert.assertEquals(child.getAttributeAsInt(VCFConstants.ALLELE_NUMBER_KEY, -1), 4);
            for (final String annotation : List.of(VCFConstants.ALLELE_COUNT_KEY, GATKVCFConstants.MLE_ALLELE_COUNT_KEY)) {
                final List<Integer> counts = child.getAttributeAsIntList(annotation, -1);
                Assert.assertEquals(counts.get(child.getAlleleIndex(Allele.SPAN_DEL) - 1).intValue(), 1);
                Assert.assertEquals(counts.get(child.getAlleleIndex(snp) - 1).intValue(), 2);
            }
            for (final String annotation : List.of(VCFConstants.ALLELE_FREQUENCY_KEY, GATKVCFConstants.MLE_ALLELE_FREQUENCY_KEY)) {
                final List<Double> frequencies = child.getAttributeAsDoubleList(annotation, -1.0);
                Assert.assertEquals(frequencies.get(child.getAlleleIndex(Allele.SPAN_DEL) - 1), 0.25, 0.0001);
                Assert.assertEquals(frequencies.get(child.getAlleleIndex(snp) - 1), 0.5, 0.0001);
            }
        } else {
            Assert.assertTrue(competing.isNoCall(), competing.toString());
            Assert.assertFalse(competing.hasPL());
            Assert.assertFalse(competing.hasGQ());
            Assert.assertEquals(competing.getAD()[child.getAlleleIndex(Allele.SPAN_DEL)], 20);
            assertDeletionChildAnnotations(child, supported, 80);
        }
    }

    @Test
    public void testReferenceCallWithoutLikelihoodsSurvivesOtherSamplesDeletion() throws IOException {
        final String original = Files.readString(getTestFile("forced-cross-sample-spanning-deletion.g.vcf").toPath());
        for (final String referenceCall : List.of("0", "0/0")) {
            final File input = createTempFile("confidenceOnlyReferenceWithCohortStar", ".g.vcf");
            Files.writeString(input.toPath(), original
                    .replace("1/2:0,20,20,0:40:70:100,80,80,80,0,80,200,200,200,200",
                            referenceCall + ":40,0,0,0:40:70:.")
                    .replace("0/1:20,20,0,0:40:70:90,0,90,120,120,120,200,200,200,200",
                            "1/2:0,20,20,0:40:70:100,80,80,80,0,80,200,200,200,200"));
            final List<VariantContext> calls = genotypeForcedSpanningDeletion(input, "fabricated:65-65", "fabricated", 65);
            final VariantContext child = calls.stream().filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
            final Genotype noLikelihoods = child.getGenotype("spanning");
            final int ploidy = referenceCall.equals("0") ? 1 : 2;
            Assert.assertTrue(noLikelihoods.isHomRef());
            Assert.assertEquals(noLikelihoods.getPloidy(), ploidy);
            Assert.assertEquals(noLikelihoods.getDP(), 40);
            Assert.assertEquals(noLikelihoods.getGQ(), 70);
            Assert.assertFalse(noLikelihoods.hasPL());
            Assert.assertEquals(new HashSet<>(child.getGenotype("synthetic").getAlleles()), Set.of(Allele.create("G"), Allele.SPAN_DEL));
            Assert.assertEquals(child.getAttributeAsInt(VCFConstants.ALLELE_NUMBER_KEY, -1), 2 + ploidy);
            Assert.assertEquals(child.getAttributeAsIntList(VCFConstants.ALLELE_COUNT_KEY, -1), List.of(1, 1));
            // Only diploid GQ-only references are modeled by AF. Both ploidies contribute to called AN.
            final int modeledCopies = ploidy == 2 ? 4 : 2;
            for (final double frequency : child.getAttributeAsDoubleList(GATKVCFConstants.MLE_ALLELE_FREQUENCY_KEY, -1.0)) {
                Assert.assertEquals(frequency, 1.0 / modeledCopies, 0.0005);
            }
        }
    }

    @Test
    public void testMleFrequencyUsesModeledPloidy() throws IOException {
        final String fixture = crossSampleDeletionFixture().lines().map(line -> {
            if (line.startsWith("##")) {
                return line;
            }
            if (line.startsWith("#CHROM")) {
                return line + "\tconfidenceOnly";
            }
            if (line.startsWith("fabricated\t65\t")) {
                return line.replace("DP=80", "DP=120")
                        .replace("0/1:20,20,0,0:40:70:90,0,90,120,120,120,200,200,200,200",
                                "1/2:0,20,20,0:40:70:100,80,80,80,0,80,200,200,200,200")
                        .replaceFirst("1/2:0,20,20,0:40:70:100,80,80,80,0,80,200,200,200,200$",
                                "1:0,40,0,0:40:70:90,0,150,200")
                        + "\t0:40,0,0,0:40:70:.";
            }
            return line + "\t./.";
        }).collect(Collectors.joining("\n", "", "\n"));
        final File input = writeRegressionGvcf(fixture);
        for (final Object[] mode : forcedSpanningDeletionModes()) {
            final VariantContext child = genotypeForcedSpanningDeletion(input, (String) mode[0], "fabricated", 65)
                    .stream().filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
            final Allele g = Allele.create("G");
            Assert.assertEquals(child.getGenotype("spanning").getAlleles(), List.of(g));
            Assert.assertEquals(child.getGenotype("confidenceOnly").getAlleles(), List.of(child.getReference()));
            Assert.assertFalse(child.getGenotype("confidenceOnly").hasPL());
            Assert.assertEquals(new HashSet<>(child.getGenotype("synthetic").getAlleles()), Set.of(g, Allele.SPAN_DEL));
            Assert.assertEquals(child.getAttributeAsInt("AN", -1), 4);
            final int gIndex = child.getAlleleIndex(g) - 1;
            final int starIndex = child.getAlleleIndex(Allele.SPAN_DEL) - 1;
            final List<Integer> counts = child.getAttributeAsIntList("MLEAC", -1);
            final List<Double> mle = child.getAttributeAsDoubleList("MLEAF", -1);
            Assert.assertEquals(counts.get(gIndex).intValue(), 2);
            Assert.assertEquals(counts.get(starIndex).intValue(), 1);
            Assert.assertEquals(mle.get(gIndex).doubleValue(), 2.0 / 3.0, 0.0005);
            Assert.assertEquals(mle.get(starIndex).doubleValue(), 1.0 / 3.0, 0.0005);
        }
    }

    @Test
    public void testPartialDeletionCallPreservesIndependentAllele() throws IOException {
        final String original = crossSampleDeletionFixture();
        for (final String pls : List.of("220,60,80,160,0,180", "90,0,0,90,90,90")) {
            for (final boolean partialOnly : List.of(false, true)) {
                final String carrier = partialOnly ? "./." : "1/2:0,20,20,0:40:70:100,80,80,80,0,80,200,200,200,200";
                final File input = writeRegressionGvcf(original
                        .replace("0/1:20,20,0,0:40:70:90,0,90,120,120,120,200,200,200,200", carrier)
                        .replace("100,80,80,80,0,80,200,200,200,200\n", pls + ",200,200,200,200\n"));
                final VariantContext child = genotypeForcedSpanningDeletion(input, null, "fabricated", 65).stream()
                        .filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
                final Genotype partial = child.getGenotype("spanning");
                Assert.assertEquals(partial.getAlleles(), List.of(Allele.create("G"), Allele.NO_CALL));
                Assert.assertEquals(partial.getDP(), 40);
                Assert.assertEquals(partial.getAD()[child.getAlleleIndex(Allele.create("G"))], 20);
                Assert.assertFalse(partial.hasGQ() || partial.hasPL() || partial.isPhased());
                Assert.assertFalse(child.hasLog10PError());
                Assert.assertFalse(child.hasAttribute(GATKVCFConstants.MLE_ALLELE_COUNT_KEY));
                Assert.assertFalse(child.hasAttribute(GATKVCFConstants.MLE_ALLELE_FREQUENCY_KEY));
                Assert.assertEquals(child.getCalledChrCount(), partialOnly ? 1 : 3);
                Assert.assertEquals(child.getAttributeAsInt(VCFConstants.ALLELE_NUMBER_KEY, -1), partialOnly ? 1 : 3);
                Assert.assertEquals(child.getAttributeAsIntList(VCFConstants.ALLELE_COUNT_KEY, -1),
                        partialOnly ? List.of(1) : List.of(2, 1));
                Assert.assertEquals(child.getAlternateAlleles().contains(Allele.SPAN_DEL), !partialOnly);
            }
        }
    }

    @DataProvider
    public Object[][] lateAllelePruningCases() {
        final List<Object[]> cases = new ArrayList<>();
        for (final Object[] mode : forcedSpanningDeletionModes()) {
            for (final boolean starWinner : List.of(false, true)) {
                cases.add(new Object[]{mode[0], starWinner, true, true});
                cases.add(new Object[]{mode[0], starWinner, false, true});
                cases.add(new Object[]{mode[0], starWinner, false, false});
            }
        }
        return cases.toArray(new Object[0][]);
    }

    @Test(dataProvider = "lateAllelePruningCases")
    public void testFinalAllelePruningPreservesIndependentlySupportedCopies(final String forcedInterval,
                                                                          final boolean starWinner,
                                                                          final boolean partialOnly,
                                                                          final boolean supported) throws IOException {
        final String complete = "0/1:20,20,0,0:40:70:90,0,90,120,120,120,200,200,200,200";
        final String oldChild = "1/2:0,20,20,0:40:70:100,80,80,80,0,80,200,200,200,200";
        final String completeExpanded = "0/1:20,20,0,0,0:40:70:90,0,90,120,120,120,200,200,200,200,220,220,220,220,220";
        final String fixture = crossSampleDeletionFixture().replace("T\tG,*,<NON_REF>", "T\tG,*,C,<NON_REF>");
        final String concretePL = starWinner ? "127,19,61,170,0,180,130,160,131,150"
                : "127,19,61,170,160,180,130,0,131,150";
        // T/G has PL 19. Only a pruned T/<NON_REF> state can challenge the G copy within the 30-PL gap.
        final String winner = (starWinner ? "1|2:0,20,20,0,0" : "1|3:0,20,0,20,0")
                + ":40:19:" + concretePL + "," + (supported ? 210 : 43) + ",210,210,210,210:61:65_T_G:0|1";
        final String withParent = starWinner ? fixture.replace("0/0:40,0,0:40:70:0,100,180,200,200,200",
                "0/1:20,20,0:40:70:70,0,80,200,200,200") : fixture;
        final String input = withDeletionPhaseHeader(withParent.replace(complete, partialOnly ? "./." : completeExpanded)
                .replace(oldChild, winner)).lines().map(line -> line.startsWith("fabricated\t65\t")
                ? line.replace("\tGT:AD:DP:GQ:PL\t", "\tGT:AD:DP:GQ:PL:PS:PID:PGT\t") : line)
                .collect(Collectors.joining("\n", "", "\n"));
        final List<VariantContext> calls = genotypeForcedSpanningDeletion(writeRegressionGvcf(input), forcedInterval, "fabricated", 65);
        if (starWinner) {
            final VariantContext parent = calls.stream().filter(vc -> vc.getStart() == 61).findFirst().orElseThrow();
            Assert.assertEquals(parent.getGenotype("spanning").countAllele(Allele.create("G")), 1);
        }
        final VariantContext child = calls.stream().filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
        final Allele g = Allele.create("G");
        Assert.assertEquals(child.getAlternateAlleles(), List.of(g));
        final Genotype partial = child.getGenotype("spanning");
        Assert.assertEquals(partial.getAlleles(), List.of(supported ? g : Allele.NO_CALL, Allele.NO_CALL));
        Assert.assertEquals(partial.getAD(), new int[]{0, 20});
        Assert.assertEquals(partial.getDP(), 40);
        Assert.assertFalse(partial.hasPL() || partial.hasGQ() || partial.isPhased());
        for (final String tag : List.of("PS", "PID", "PGT")) {
            Assert.assertFalse(partial.hasExtendedAttribute(tag), tag);
        }
        if (supported) {
            Assert.assertFalse(child.hasLog10PError() || child.hasAttribute("MLEAC") || child.hasAttribute("MLEAF"));
        } else {
            Assert.assertTrue(child.hasLog10PError());
            final int modeledCopies = child.getAttributeAsIntList("MLEAC", -1).get(0);
            Assert.assertTrue(modeledCopies > 0);
            Assert.assertEquals(child.getAttributeAsDoubleList("MLEAF", -1).get(0), modeledCopies / 4.0, 0.0005);
        }
        final int an = partialOnly ? 1 : supported ? 3 : 2;
        final int ac = partialOnly || !supported ? 1 : 2;
        Assert.assertEquals(child.getAttributeAsInt("AN", -1), an);
        Assert.assertEquals(child.getAttributeAsIntList("AC", -1), List.of(ac));
        Assert.assertEquals(child.getAttributeAsDoubleList("AF", -1).get(0), (double) ac / an, 0.0005);
        if (!partialOnly) {
            final Genotype retained = child.getGenotype("synthetic");
            Assert.assertEquals(retained.getAlleles(), List.of(child.getReference(), g));
            Assert.assertEquals(retained.getAD(), new int[]{20, 20});
            Assert.assertEquals(retained.getPL(), new int[]{90, 0, 90});
            Assert.assertEquals(retained.getGQ(), 90);
        }
    }

    @Test(dataProvider = "forcedSpanningDeletionModes")
    public void testLatePruningDoesNotRecallNoData(final String forcedInterval) throws IOException {
        final String fixture = crossSampleDeletionFixture()
                .replace("T\tG,*,<NON_REF>", "T\tG,*,C,<NON_REF>")
                .replace("0/1:20,20,0,0:40:70:90,0,90,120,120,120,200,200,200,200",
                        "0/1:20,20,0,0,0:40:70:90,0,90,120,120,120,200,200,200,200,220,220,220,220,220");
        final String oldChild = "1/2:0,20,20,0:40:70:100,80,80,80,0,80,200,200,200,200";
        for (final String pl : List.of("127,19,61,170,160,180,130,0,131,150", "127,0,61,170,160,180,130,19,131,150")) {
            final File input = writeRegressionGvcf(fixture.replace(oldChild, "./.:0,0,0,0,0:0:0:" + pl + ",210,210,210,210,210"));
            final VariantContext child = genotypeForcedSpanningDeletion(input, forcedInterval, "fabricated", 65)
                    .stream().filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
            Assert.assertEquals(child.getAlternateAlleles(), List.of(Allele.create("G")));
            Assert.assertTrue(child.getGenotype("spanning").isNoCall());
            Assert.assertEquals(child.getAttributeAsInt("AN", -1), 2);
            Assert.assertEquals(child.getAttributeAsIntList("AC", -1), List.of(1));
        }
    }

    private static final String BUDGET_COMPLETE_CALL = "0/1:20,20,0,0,0:40:80:90,0,90,150,150,150,150,150,150,150,200,200,200,200,200";
    private static final String BUDGET_PARTIAL_CALL = "2/3:0,0,20,20,0:40:80:220,220,220,200,200,200,60,120,0,80,250,250,250,250,250";
    private static final String PRUNED_CC_WINNER = "3/3:0,20,0,20,0:40:1:34,1,34,150,150,150,34,34,150,0,200,200,200,200,200";
    private static final String WEAK_TG_WINNER = "0/1:20,20,0,0,0:40:35:35,0,35,150,150,150,150,150,150,150,200,200,200,200,200";

    private String partialAltBudgetFixture() throws IOException {
        return crossSampleDeletionFixture()
                .replace("T\tG,*,<NON_REF>", "T\tG,*,C,<NON_REF>")
                .replace("0/1:20,20,0,0:40:70:90,0,90,120,120,120,200,200,200,200", BUDGET_COMPLETE_CALL)
                .replace("1/2:0,20,20,0:40:70:100,80,80,80,0,80,200,200,200,200", BUDGET_PARTIAL_CALL);
    }

    private VariantContext genotypePartialAltBudget(final String fixture, final String forcedInterval,
                                                    final int maxAlts, final boolean annotateNda, final String... additionalArgs) throws IOException {
        return runPartialAltBudget(fixture, forcedInterval, maxAlts, annotateNda, additionalArgs).stream()
                .filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
    }

    private List<VariantContext> runPartialAltBudget(final String fixture, final String forcedInterval,
                                                     final int maxAlts, final boolean annotateNda, final String... additionalArgs) throws IOException {
        final ArgumentsBuilder args = new ArgumentsBuilder().addReference(forcedSpanningDeletionReference("fabricated"))
                .addInterval(new SimpleInterval("fabricated", 40, 70))
                .add(GenotypeCalculationArgumentCollection.MAX_ALTERNATE_ALLELES_LONG_NAME, maxAlts)
                .add("annotate-with-num-discovered-alleles", annotateNda)
                .concat(new ArgumentsBuilder(additionalArgs));
        if (forcedInterval != null) {
            args.add(GenotypeGVCFs.FORCE_OUTPUT_INTERVALS_NAME, forcedInterval);
        }
        return runIndexedSpanningDeletion(writeRegressionGvcf(fixture), args, "fabricated");
    }

    @Test(dataProvider = "forcedSpanningDeletionModes")
    public void testPrunedOriginalWinnerCannotPromoteRunnerUp(final String forcedInterval) throws IOException {
        final String rawWinner = PRUNED_CC_WINNER;
        final String fixture = partialAltBudgetFixture().replace(BUDGET_COMPLETE_CALL, WEAK_TG_WINNER);
        final List<VariantContext> calls = runPartialAltBudget(fixture.replace(BUDGET_PARTIAL_CALL, rawWinner),
                forcedInterval, 1, false);
        final List<VariantContext> control = runPartialAltBudget(fixture.replace(BUDGET_PARTIAL_CALL,
                rawWinner.substring(0, rawWinner.lastIndexOf(':') + 1) + "."), forcedInterval, 1, false);
        final List<VariantContext> children = calls.stream().filter(vc -> vc.getStart() == 65).toList();
        final List<VariantContext> controlChildren = control.stream().filter(vc -> vc.getStart() == 65).toList();
        final boolean forcedChild = "fabricated:61-65".equals(forcedInterval) || "fabricated:65-65".equals(forcedInterval);
        Assert.assertEquals(children.size(), forcedChild ? 1 : 0, "The pruned winner cannot supply evidence for emission");
        VariantContextTestUtils.assertEqualVariants(children, controlChildren);
        if (forcedChild) {
            final VariantContext child = children.get(0);
            Assert.assertTrue(child.getAlternateAlleles().isEmpty());
            Assert.assertEquals(child.getAttributeAsInt("AN", -1), 0);
            Assert.assertEquals(child.getGenotype("spanning").getAlleles(), List.of(Allele.NO_CALL, Allele.NO_CALL));
            Assert.assertFalse(child.getGenotype("spanning").hasPL() || child.getGenotype("spanning").hasGQ());
            for (final String key : List.of("AC", "AF", "MLEAC", "MLEAF")) {
                Assert.assertFalse(child.hasAttribute(key), key);
            }
        }

        final String retainedWinner = "0/1:0,20,0,20,0:40:34:34,0,34,150,150,150,34,34,150,40,200,200,200,200,200";
        final VariantContext retained = genotypePartialAltBudget(fixture.replace(BUDGET_PARTIAL_CALL, retainedWinner),
                forcedInterval, 1, false);
        final Allele g = Allele.create("G");
        Assert.assertEquals(retained.getAlternateAlleles(), List.of(g));
        final Genotype spanning = retained.getGenotype("spanning");
        Assert.assertEquals(spanning.getAlleles(), List.of(retained.getReference(), g));
        Assert.assertEquals(spanning.getAD(), new int[]{0, 20});
        Assert.assertEquals(spanning.getPL(), new int[]{34, 0, 34});
        Assert.assertEquals(retained.getAttributeAsInt("AN", -1), 4);
        Assert.assertEquals(retained.getAttributeAsIntList("AC", -1), List.of(2));
        Assert.assertEquals(retained.getAttributeAsIntList("MLEAC", -1), List.of(2));

        final String partialWinner = "1/3:0,20,0,20,0:40:10:90,10,90,150,150,150,90,0,90,90,200,200,200,200,200";
        final VariantContext partial = genotypePartialAltBudget(partialAltBudgetFixture()
                .replace(BUDGET_PARTIAL_CALL, partialWinner), forcedInterval, 1, false);
        final Genotype partialGT = partial.getGenotype("spanning");
        Assert.assertEquals(partial.getAlternateAlleles(), List.of(g));
        Assert.assertEquals(partialGT.getAlleles(), List.of(g, Allele.NO_CALL));
        Assert.assertEquals(partialGT.getAD(), new int[]{0, 20});
        Assert.assertFalse(partialGT.hasPL() || partialGT.hasGQ() || partialGT.isPhased());
        Assert.assertEquals(partial.getAttributeAsInt("AN", -1), 3);
        Assert.assertEquals(partial.getAttributeAsIntList("AC", -1), List.of(2));
        Assert.assertFalse(partial.hasLog10PError() || partial.hasAttribute("MLEAC") || partial.hasAttribute("MLEAF"));

        final VariantContext blocked = genotypePartialAltBudget(partialAltBudgetFixture()
                .replace(BUDGET_PARTIAL_CALL, partialWinner.replace(",90,200,200,200,200,200", ",90,20,200,200,200,200")),
                forcedInterval, 1, false);
        Assert.assertEquals(blocked.getGenotype("spanning").getAlleles(), List.of(Allele.NO_CALL, Allele.NO_CALL));
        Assert.assertEquals(blocked.getAttributeAsIntList("MLEAC", -1), List.of(1));
    }

    @Test(dataProvider = "forcedSpanningDeletionModes")
    public void testPartialCallsRespectFinalAlternateAlleleBudget(final String forcedInterval) throws IOException {
        final String fixture = partialAltBudgetFixture();
        final Allele g = Allele.create("G");
        final Allele c = Allele.create("C");
        final VariantContext limited = genotypePartialAltBudget(fixture, forcedInterval, 1, true);
        final VariantContext fits = genotypePartialAltBudget(fixture, forcedInterval, 2, true);
        // A tied REF/<NON_REF> state prevents C from becoming a partial call in the matched control.
        final VariantContext control = genotypePartialAltBudget(
                fixture.replace(",0,80,250,250,250,250,250", ",0,80,0,250,250,250,250"), forcedInterval, 1, true);
        Assert.assertEquals(limited.getAlternateAlleles(), List.of(g));
        Assert.assertEquals(fits.getAlternateAlleles(), List.of(g, c));
        final Genotype complete = limited.getGenotype("synthetic");
        final Genotype fullBudget = fits.getGenotype("synthetic");
        Assert.assertEquals(complete.getAlleles(), List.of(limited.getReference(), g));
        Assert.assertEquals(complete.getAlleles(), fullBudget.getAlleles());
        Assert.assertEquals(complete.getAD(), new int[]{fullBudget.getAD()[0], fullBudget.getAD()[fits.getAlleleIndex(g)]});
        final int[] fullPL = fullBudget.getPL();
        final int[] retainedPL = {fullPL[0], fullPL[GenotypeLikelihoods.calculatePLindex(0, fits.getAlleleIndex(g))],
                fullPL[GenotypeLikelihoods.calculatePLindex(fits.getAlleleIndex(g), fits.getAlleleIndex(g))]};
        Assert.assertEquals(complete.getPL(), retainedPL);
        Assert.assertEquals(complete.getPL(), new int[]{90, 0, 90});
        Assert.assertEquals(control.getAlternateAlleles(), limited.getAlternateAlleles());
        final Genotype controlComplete = control.getGenotype("synthetic");
        Assert.assertEquals(complete.getAlleles(), controlComplete.getAlleles());
        Assert.assertEquals(complete.getAD(), controlComplete.getAD());
        Assert.assertEquals(complete.getPL(), controlComplete.getPL());
        Assert.assertEquals(limited.getGenotype("spanning").getAlleles(), List.of(Allele.NO_CALL, Allele.NO_CALL));
        Assert.assertEquals(limited.getGenotype("spanning").getAlleles(), control.getGenotype("spanning").getAlleles());
        Assert.assertEquals(fits.getGenotype("spanning").getAlleles(), List.of(c, Allele.NO_CALL));
        Assert.assertEquals(limited.getPhredScaledQual(), control.getPhredScaledQual(), 0.0001);
        Assert.assertEquals(limited.getPhredScaledQual(), 82.64, 0.0001);
        for (final String key : List.of("AC", "AF", "AN", "MLEAC", "MLEAF", "QD")) {
            Assert.assertEquals(limited.getAttribute(key), control.getAttribute(key), key);
        }
        Assert.assertEquals(limited.getAttributeAsIntList("MLEAC", -1), List.of(1));
        Assert.assertEquals(limited.getAttributeAsDoubleList("MLEAF", -1), List.of(0.5));
        Assert.assertEquals(limited.getAttributeAsDouble("QD", -1), 2.07, 0.0001);
        Assert.assertFalse(fits.hasLog10PError() || fits.hasAttribute("MLEAC") || fits.hasAttribute("MLEAF"));
        Assert.assertEquals(limited.getAttributeAsInt("AN", -1), 2);
        Assert.assertEquals(limited.getAttributeAsIntList("AC", -1), List.of(1));
        Assert.assertEquals(limited.getAttributeAsDoubleList("AF", -1), List.of(0.5));
        Assert.assertEquals(limited.getAttributeAsInt("NDA", -1), 3);
    }

    @DataProvider
    public Object[][] inbreedingSamplesAfterAltPruning() {
        return new Object[][]{{9}, {10}};
    }

    @Test(dataProvider = "inbreedingSamplesAfterAltPruning")
    public void testInbreedingUsesRetainedDiploidLikelihoods(final int usableSamples) throws IOException {
        final String key = GATKVCFConstants.INBREEDING_COEFFICIENT_KEY;
        final String marker = ";" + key + "=0.730";
        final String cohort = partialAltBudgetFixture().lines().map(line -> {
            if (line.startsWith("##")) {
                return line;
            }
            final String[] fields = line.split("\t");
            final List<String> columns = new ArrayList<>(Arrays.asList(fields).subList(0, 9));
            if (line.startsWith("#CHROM")) {
                IntStream.range(0, usableSamples + 1).mapToObj(i -> "sample" + i).forEach(columns::add);
            } else if (fields[1].equals("65")) {
                columns.set(7, "DP=" + 40 * (usableSamples + 1) + marker);
                columns.addAll(Collections.nCopies(usableSamples, BUDGET_COMPLETE_CALL));
                columns.add(PRUNED_CC_WINNER);
            } else {
                columns.addAll(Collections.nCopies(usableSamples + 1, fields[9]));
            }
            return String.join("\t", columns);
        }).collect(Collectors.joining("\n", "", "\n"));
        final String vcf = cohort.replace("#CHROM",
                "##INFO=<ID=" + key + ",Number=1,Type=Float,Description=\"Inbreeding coefficient\">\n#CHROM");
        final VariantContext marked = genotypePartialAltBudget(vcf, null, 1, false);
        final VariantContext unmarked = genotypePartialAltBudget(vcf.replace(marker, ""), null, 1, false);
        final Genotype rejected = marked.getGenotype("sample" + usableSamples);
        Assert.assertEquals(rejected.getAlleles(), List.of(Allele.NO_CALL, Allele.NO_CALL));
        Assert.assertFalse(rejected.hasPL() || rejected.hasGQ());
        Assert.assertEquals(marked.getGenotypes().stream().filter(GenotypeUtils::isDiploidWithLikelihoods).count(), (long) usableSamples);
        Assert.assertEquals(marked.getAttributeAsInt("AN", -1), 2 * usableSamples);
        Assert.assertEquals(marked.getAttributeAsIntList("AC", -1), List.of(usableSamples));
        final boolean recomputed = usableSamples == 10;
        Assert.assertEquals(marked.hasAttribute(key), recomputed, "An inherited coefficient must not survive");
        Assert.assertEquals(unmarked.hasAttribute(key), recomputed);
        if (recomputed) {
            Assert.assertEquals(marked.getAttributeAsDouble(key, Double.NaN), -1.0, 0.0001);
        }
        VariantContextTestUtils.assertEqualVariants(List.of(marked), List.of(unmarked));
    }

    // The original G/C winner loses C after AF. The discarded T/<NON_REF> state blocks partial G recovery.
    private static final String LATE_REJECTED_CALL = "1/3:0,20,0,20,0:40:1:90,1,90,150,150,150,90,0,90,90,25,200,200,200,200";

    @Test(dataProvider = "forcedSpanningDeletionModes")
    public void testRejectedStarEvidenceDoesNotSurviveAnnotations(final String forcedInterval) throws IOException {
        final String key = GATKVCFConstants.INBREEDING_COEFFICIENT_KEY;
        final String asKey = GATKVCFConstants.AS_INBREEDING_COEFFICIENT_KEY;
        final String markers = ";" + key + "=0.730;" + asKey + "=0.730,0.730,0.730,0.730";
        // The late ALT case contributes G to AF before C is pruned from its winning G/C genotype.
        final List<String> rejectedCalls = List.of(
                "1/2:0,20,20,0,0:40:80:100,80,80,80,0,80,180,180,180,180,200,200,200,200,200",
                LATE_REJECTED_CALL);
        for (int i = 0; i < rejectedCalls.size(); i++) {
            final String rejected = rejectedCalls.get(i);
            for (final int usableSamples : List.of(9, 10)) {
                final String fixture = partialAltBudgetFixture().lines().map(line -> {
                    if (line.startsWith("##")) {
                        return line;
                    }
                    final String[] columns = line.split("\t");
                    final List<String> row = new ArrayList<>(Arrays.asList(columns).subList(0, 9));
                    if (line.startsWith("#CHROM")) {
                        IntStream.rangeClosed(0, usableSamples).mapToObj(sample -> "sample" + sample).forEach(row::add);
                    } else if (columns[1].equals("65")) {
                        row.set(7, "DP=" + 40 * (usableSamples + 1) + markers);
                        row.addAll(Collections.nCopies(usableSamples, BUDGET_COMPLETE_CALL));
                        row.add(rejected);
                    } else {
                        row.addAll(Collections.nCopies(usableSamples + 1, columns[10]));
                    }
                    return String.join("\t", row);
                }).collect(Collectors.joining("\n", "", "\n")).replace("#CHROM",
                        "##INFO=<ID=" + key + ",Number=1,Type=Float,Description=\"Inbreeding coefficient\">\n"
                                + "##INFO=<ID=" + asKey + ",Number=A,Type=Float,Description=\"Allele-specific inbreeding coefficient\">\n#CHROM");
                final VariantContext marked = genotypePartialAltBudget(fixture, forcedInterval, 6, false, "-A", asKey);
                final VariantContext unmarked = genotypePartialAltBudget(fixture.replace(markers, ""), forcedInterval, 6, false, "-A", asKey);
                Assert.assertEquals(marked.getAlternateAlleles(), List.of(Allele.create("G")));
                final Genotype excluded = marked.getGenotype("sample" + usableSamples);
                Assert.assertEquals(excluded.getAlleles(), List.of(Allele.NO_CALL, Allele.NO_CALL));
                Assert.assertFalse(excluded.hasPL() || excluded.hasGQ());
                Assert.assertEquals(marked.getAttributeAsInt("AN", -1), 2 * usableSamples);
                Assert.assertEquals(marked.getAttributeAsIntList("AC", -1), List.of(usableSamples));
                Assert.assertEquals(marked.getAttributeAsIntList("MLEAC", -1), List.of(usableSamples + i));
                Assert.assertEquals(unmarked.getAttributeAsDoubleList("MLEAF", -1), List.of(0.5));
                if (usableSamples == 9) {
                    Assert.assertEquals(marked.getPhredScaledQual(), i == 0 ? 807.93 : 899.05, 0.0001);
                    Assert.assertEquals(marked.getAttributeAsDouble("ExcessHet", -1), 19.7754, 0.0001);
                    Assert.assertFalse(marked.hasAttribute(key) || marked.hasAttribute(asKey),
                            "Rejected diploid evidence cannot retain an inherited coefficient");
                    Assert.assertFalse(unmarked.hasAttribute(key) || unmarked.hasAttribute(asKey));
                } else {
                    Assert.assertEquals(marked.getAttributeAsDouble(key, Double.NaN), -1.0, 0.0001);
                    Assert.assertEquals(marked.getAttributeAsDoubleList(asKey, Double.NaN), List.of(-1.0));
                }
                VariantContextTestUtils.assertEqualVariants(List.of(marked), List.of(unmarked));
            }
        }
    }

    @Test(dataProvider = "forcedSpanningDeletionModes")
    public void testForcedRetainedAlternateNoCallPreservesDepth(final String forcedInterval) throws IOException {
        final boolean forcedChild = "fabricated:65-65".equals(forcedInterval) || "fabricated:61-65".equals(forcedInterval);
        for (final boolean measuredDepth : List.of(true, false)) {
            for (final boolean missingSibling : List.of(false, true)) {
                final String input = partialAltBudgetFixture().lines().map(line -> {
                    if (line.startsWith("##")) {
                        return line;
                    }
                    final String[] columns = line.split("\t");
                    final List<String> row = new ArrayList<>(Arrays.asList(columns).subList(0, 9));
                    if (line.startsWith("#CHROM")) {
                        row.add("synthetic");
                        if (missingSibling) {
                            row.add("missing");
                        }
                    } else {
                        if (columns[1].equals("65")) {
                            row.set(7, "DP=40");
                            row.add(measuredDepth ? LATE_REJECTED_CALL : LATE_REJECTED_CALL.replace(":40:1:", ":.:1:"));
                        } else if (columns[1].equals("61")) {
                            row.set(7, "DP=40");
                            row.add(columns[10]);
                        } else {
                            row.add(columns[9]);
                        }
                        if (missingSibling) {
                            row.add("./.");
                        }
                    }
                    return String.join("\t", row);
                }).collect(Collectors.joining("\n", "", "\n"));
                final List<VariantContext> children = runPartialAltBudget(input, forcedInterval, 6, false).stream()
                        .filter(vc -> vc.getStart() == 65).toList();
                Assert.assertEquals(children.size(), forcedChild ? 1 : 0);
                if (forcedChild) {
                    final VariantContext child = children.get(0);
                    Assert.assertEquals(child.getAlternateAlleles(), List.of(Allele.create("G")));
                    Assert.assertEquals(child.getAttributeAsInt("DP", -1), 40);
                    final Genotype rejected = child.getGenotype("synthetic");
                    Assert.assertEquals(rejected.getAlleles(), List.of(Allele.NO_CALL, Allele.NO_CALL));
                    Assert.assertFalse(rejected.hasPL());
                    Assert.assertEquals(rejected.getDP(), measuredDepth ? 40 : -1);
                    if (missingSibling) {
                        final Genotype sibling = child.getGenotype("missing");
                        Assert.assertEquals(sibling.getAlleles(), List.of(Allele.NO_CALL, Allele.NO_CALL));
                        Assert.assertFalse(sibling.hasDP() || sibling.hasPL() || sibling.hasGQ());
                    }
                }
            }
        }
    }

    private String haploidSpanningDeletionFixture(final boolean validHaploid) throws IOException {
        return crossSampleDeletionFixture().lines().map(line -> {
            if (!line.startsWith("fabricated\t65\t")) {
                return line;
            }
            final String[] row = line.split("\t");
            row[9] = row[10];
            row[10] = validHaploid ? "1:0,20,20,0:40:70:90,0,80,200" : "2:0,20,20,0:40:70:90,80,0,200";
            return String.join("\t", row);
        }).collect(Collectors.joining("\n", "", "\n"));
    }

    @Test(dataProvider = "forcedSpanningDeletionModes")
    public void testRetainedRawGenotypeCountsReflectAcceptedEvidence(final String forcedInterval) throws IOException {
        final String key = GATKVCFConstants.RAW_GENOTYPE_COUNT_KEY;
        final String marker = ";" + key + "=0,1,1";
        for (final boolean validHaploid : List.of(false, true)) {
            final String fixture = haploidSpanningDeletionFixture(validHaploid)
                    .replace("\tDP=80\t", "\tDP=80" + marker + "\t").replace("#CHROM",
                    "##INFO=<ID=" + key + ",Number=3,Type=Integer,Description=\"Raw genotype counts\">\n#CHROM");
            final VariantContext marked = genotypePartialAltBudget(fixture, forcedInterval, 6, false, "-A", "RawGtCount",
                    "--keep-combined-raw-annotations");
            final Genotype haploid = marked.getGenotype("spanning");
            Assert.assertEquals(haploid.getAlleles(), List.of(validHaploid ? Allele.create("G") : Allele.NO_CALL));
            Assert.assertEquals(new HashSet<>(marked.getGenotype("synthetic").getAlleles()), Set.of(Allele.create("G"), Allele.SPAN_DEL));
            Assert.assertEquals(marked.getAttributeAsInt("AN", -1), validHaploid ? 3 : 2);
            if (validHaploid) {
                Assert.assertTrue(haploid.hasPL());
                Assert.assertEquals(marked.getAttributeAsStringList(key, ""), List.of(".", "1", "1"));
            } else {
                Assert.assertFalse(haploid.hasPL() || marked.hasAttribute(key));
                final VariantContext control = genotypePartialAltBudget(fixture.replace(marker, ""), forcedInterval, 6, false,
                        "-A", "RawGtCount", "--keep-combined-raw-annotations");
                VariantContextTestUtils.assertEqualVariants(List.of(marked), List.of(control));
            }
        }
    }

    @Test(dataProvider = "forcedSpanningDeletionModes")
    public void testGenotypeQualitySummariesFollowRetainedValues(final String forcedInterval) throws IOException {
        final String summary = "GenotypeSummaries";
        final String mean = GATKVCFConstants.GQ_MEAN_KEY;
        final String deviation = GATKVCFConstants.GQ_STDEV_KEY;
        final String partial = partialAltBudgetFixture().replace(BUDGET_COMPLETE_CALL, "./.");
        final String rejected = haploidSpanningDeletionFixture(false);
        final String retained = haploidSpanningDeletionFixture(true);
        final String noCallGq = retained.replace("1:0,20,20,0:40:70:90,0,80,200", ".:0,20,20,0:40:70:.");
        final String changedValue = retained
                .replace("1/2:0,20,20,0:40:70:100,80,80,80,0,80", "1/2:0,20,20,0:40:10:100,80,80,80,0,10")
                .replace("1:0,20,20,0:40:70:90,0,80,200", ".:0,20,20,0:40:.:0,0,0,0");
        for (final String input : List.of(partial, rejected, noCallGq, changedValue, retained)) {
            final String markers = ";" + mean + "=10;" + deviation + "=7";
            final int maxAlts = input.equals(partial) ? 1 : 6;
            final VariantContext marked = genotypePartialAltBudget(withGqSummaries(input, markers), forcedInterval, maxAlts, false, "-A", summary);
            final VariantContext unmarked = genotypePartialAltBudget(withGqSummaries(input, ""), forcedInterval, maxAlts, false, "-A", summary);
            VariantContextTestUtils.assertEqualVariants(List.of(marked), List.of(unmarked));
            final List<Integer> expectedGqs = input.equals(partial) ? List.of() : input.equals(retained) ? List.of(80, 90) : List.of(80);
            final List<Integer> writtenGqs = marked.getGenotypes().stream().filter(Genotype::hasGQ).map(Genotype::getGQ).sorted().toList();
            Assert.assertEquals(writtenGqs, expectedGqs);
            if (input.equals(partial)) {
                Assert.assertEquals(marked.getGenotype("spanning").getAlleles(), List.of(Allele.create("C"), Allele.NO_CALL));
                Assert.assertFalse(marked.hasAttribute(mean));
            } else {
                Assert.assertEquals(marked.getAttributeAsDouble(mean, -1), input.equals(retained) ? 85.0 : 80.0);
            }
            if (input.equals(retained)) {
                Assert.assertEquals(marked.getAttributeAsDouble(deviation, -1), 7.07);
            } else {
                Assert.assertFalse(marked.hasAttribute(deviation));
            }
            if (input.equals(rejected) || input.equals(changedValue) || input.equals(noCallGq)) {
                final Genotype haploid = marked.getGenotype("spanning");
                Assert.assertEquals(haploid.getAlleles(), List.of(Allele.NO_CALL));
                Assert.assertFalse(haploid.hasPL() || haploid.hasGQ());
            }
        }

        final String unchanged = retained.replace("1/2:0,20,20,0:40:70:", "1/2:0,20,20,0:40:80:")
                .replace("1:0,20,20,0:40:70:90,0,80,200", "1:0,20,20,0:40:90:90,0,150,200");
        final VariantContext unchangedWithSummaries = genotypePartialAltBudget(
                withGqSummaries(unchanged, ";" + mean + "=85;" + deviation + "=7.07"), forcedInterval, 6, false,
                "-AX", summary);
        Assert.assertEquals(unchangedWithSummaries.getGenotype("synthetic").getGQ(), 80);
        Assert.assertEquals(unchangedWithSummaries.getGenotype("spanning").getGQ(), 90);
        Assert.assertEquals(unchangedWithSummaries.getAttributeAsDouble(mean, -1), 85.0);
        Assert.assertEquals(unchangedWithSummaries.getAttributeAsDouble(deviation, -1), 7.07);
    }

    private static String withGqSummaries(final String fixture, final String markers) {
        return fixture.replace("\tDP=80\t", "\tDP=80" + markers + "\t").replace("#CHROM",
                "##INFO=<ID=GQ_MEAN,Number=1,Type=Float,Description=\"Mean genotype quality\">\n"
                        + "##INFO=<ID=GQ_STDDEV,Number=1,Type=Float,Description=\"Genotype quality standard deviation\">\n#CHROM");
    }

    @Test(dataProvider = "forcedSpanningDeletionModes")
    public void testPartialOnlyCallDoesNotRetainExcessHet(final String forcedInterval) throws IOException {
        final String markers = ";ExcessHet=47.21;RAW_GT_COUNT=1,9,2";
        final String fixture = partialAltBudgetFixture().replace(BUDGET_COMPLETE_CALL, "./.")
                .replace("\tDP=80\t", "\tDP=80" + markers + "\t")
                .replace("#CHROM", "##INFO=<ID=ExcessHet,Number=1,Type=Float,Description=\"Excess heterozygosity\">\n"
                        + "##INFO=<ID=RAW_GT_COUNT,Number=3,Type=Integer,Description=\"Raw genotype counts\">\n#CHROM");
        final VariantContext marked = genotypePartialAltBudget(fixture, forcedInterval, 1, false, "-A", "RawGtCount", "--keep-combined-raw-annotations");
        final VariantContext unmarked = genotypePartialAltBudget(fixture.replace(markers, ""), forcedInterval, 1, false,
                "-A", "RawGtCount", "--keep-combined-raw-annotations");
        Assert.assertEquals(marked.getAlternateAlleles(), List.of(Allele.create("C")));
        Assert.assertEquals(marked.getGenotype("spanning").getAlleles(), List.of(Allele.create("C"), Allele.NO_CALL));
        Assert.assertEquals(marked.getAttributeAsInt("AN", -1), 1);
        Assert.assertEquals(marked.getAttributeAsIntList("AC", -1), List.of(1));
        Assert.assertFalse(marked.hasLog10PError() || marked.hasAttribute("MLEAC") || marked.hasAttribute("MLEAF"));
        Assert.assertFalse(marked.hasAttribute("ExcessHet") || marked.hasAttribute("RAW_GT_COUNT"));
        VariantContextTestUtils.assertEqualVariants(List.of(marked), List.of(unmarked));
    }

    @Test(dataProvider = "forcedSpanningDeletionModes")
    public void testPartialOnlyCallUsesRegularDiscoveredAlleleCount(final String forcedInterval) throws IOException {
        final String fixture = partialAltBudgetFixture();
        final String partialOnly = fixture.replace(BUDGET_COMPLETE_CALL, "./.");
        final VariantContext regular = genotypePartialAltBudget(fixture.replace(BUDGET_PARTIAL_CALL, "./."), forcedInterval, 1, true);
        final VariantContext withNda = genotypePartialAltBudget(partialOnly, forcedInterval, 1, true);
        final VariantContext withoutNda = genotypePartialAltBudget(partialOnly, forcedInterval, 1, false);
        Assert.assertEquals(regular.getAlternateAlleles(), List.of(Allele.create("G")));
        Assert.assertEquals(withNda.getAlternateAlleles(), List.of(Allele.create("C")));
        Assert.assertEquals(withNda.getGenotype("spanning").getAlleles(), List.of(Allele.create("C"), Allele.NO_CALL));
        Assert.assertEquals(regular.getAttributeAsInt("NDA", -1), 3);
        Assert.assertEquals(withNda.getAttributeAsInt("NDA", -1), regular.getAttributeAsInt("NDA", -1));
        Assert.assertFalse(withoutNda.hasAttribute("NDA"));
        Assert.assertFalse(withNda.hasLog10PError());
        Assert.assertFalse(withNda.hasAttribute(GATKVCFConstants.MLE_ALLELE_COUNT_KEY));
        Assert.assertFalse(withNda.hasAttribute(GATKVCFConstants.MLE_ALLELE_FREQUENCY_KEY));
    }

    @Test
    public void testCompetingPartialAlternatesAreIndependentOfSampleOrder() throws IOException {
        // Both tied concrete states support G; the other sample independently supports C.
        final String fixture = partialAltBudgetFixture().replace(BUDGET_COMPLETE_CALL,
                "0/1:20,20,0,0,0:40:80:90,0,0,150,150,150,150,150,150,150,200,200,200,200,200");
        final String swapped = fixture.lines().map(line -> {
            if (line.startsWith("##")) {
                return line;
            }
            final String[] fields = line.split("\t");
            final String first = fields[9];
            fields[9] = fields[10];
            fields[10] = first;
            return String.join("\t", fields);
        }).collect(Collectors.joining("\n", "", "\n"));
        for (final String input : List.of(fixture, swapped)) {
            final VariantContext child = genotypePartialAltBudget(input, null, 1, false);
            Assert.assertEquals(child.getAlternateAlleles(), List.of(Allele.create("C")));
            Assert.assertEquals(child.getGenotype("spanning").getAlleles(), List.of(Allele.create("C"), Allele.NO_CALL));
            Assert.assertEquals(child.getGenotype("synthetic").getAlleles(), List.of(Allele.NO_CALL, Allele.NO_CALL));
            Assert.assertEquals(child.getAttributeAsInt("AN", -1), 1);
        }
    }

    @Test
    public void testPhaseRestorationRequiresMatchingAlleleCopies() throws IOException {
        final String original = withDeletionPhaseHeader(crossSampleDeletionFixture()).replace("T\tG,*,<NON_REF>", "T\tG,<NON_REF>")
                .replace("GT:AD:DP:GQ:PL\t0/1:20,20,0,0:40:70:90,0,90,120,120,120,200,200,200,200",
                        "GT:AD:DP:GQ:PL:PS:PID:PGT\t0/1:20,20,0:40:90:90,0,90,180,180,180:.:.:.");
        for (final String sourceGT : List.of("0|0|1", "0/1/1")) {
            final File input = writeRegressionGvcf(original.replace("1/2:0,20,20,0:40:70:100,80,80,80,0,80,200,200,200,200",
                    sourceGT + ":12,28,0:40:90:120,90,0,140,180,180,180,180,180,180:40:groupB:0|0|1"));
            for (final String interval : Arrays.asList(null, "fabricated:65-65")) {
                final VariantContext child = genotypeForcedSpanningDeletion(input, interval, "fabricated", 65).stream()
                        .filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
                final Genotype genotype = child.getGenotype("spanning");
                Assert.assertEquals(genotype.getAlleles(), List.of(child.getReference(), Allele.create("G"), Allele.create("G")));
                Assert.assertFalse(genotype.isPhased());
                Assert.assertFalse(genotype.hasExtendedAttribute("PGT") || genotype.hasExtendedAttribute("PID") || genotype.hasExtendedAttribute("PS"));
                Assert.assertEquals(genotype.getPL(), new int[]{120, 90, 0, 140});
                Assert.assertEquals(child.getAttributeAsInt("AC", -1), 3);
                Assert.assertEquals(child.getAttributeAsInt("AN", -1), 5);
                Assert.assertEquals(child.getAttributeAsInt("MLEAC", -1), 3);
            }
        }
    }

    @Test(dataProvider = "forcedSpanningDeletionModes")
    public void testRawLikelihoodCompetitionAtSpanningDeletionSite(final String forcedInterval) throws IOException {
        final String fixture = crossSampleDeletionFixture().replace("0/1:20,20,0,0:40:70:90,0,90,120,120,120,200,200,200,200",
                "1/2:0,20,20,0:40:70:100,80,80,80,0,80,200,200,200,200");
        for (final boolean complete : List.of(false, true)) {
            for (final int competitor : List.of(0, 200)) {
                // Only REF/<NON_REF> (partial case) or */<NON_REF> (complete case) changes in each pair.
                final String likelihoods = complete ? "220,0,80,160,180,180,200,200," + competitor + ",200"
                        : "220,60,80,160,0,180," + competitor + ",200,200,200";
                final File input = writeRegressionGvcf(fixture.replace("100,80,80,80,0,80,200,200,200,200\n", likelihoods + "\n"));
                final List<VariantContext> calls = genotypeForcedSpanningDeletion(input, forcedInterval, "fabricated", 65);
                final VariantContext parent = calls.stream().filter(vc -> vc.getStart() == 61).findFirst().orElseThrow();
                Assert.assertEquals(parent.getAlternateAlleles(), List.of(Allele.create("G")));
                Assert.assertTrue(parent.getGenotype("spanning").isHomRef());
                final VariantContext child = calls.stream().filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
                final Allele snp = Allele.create("G");
                final Genotype referenceParent = child.getGenotype("spanning");
                final Genotype deletionParent = child.getGenotype("synthetic");
                Assert.assertEquals(child.getAlternateAlleles(), List.of(snp, Allele.SPAN_DEL));
                Assert.assertEquals(deletionParent.getAlleles(), List.of(snp, Allele.SPAN_DEL));
                Assert.assertEquals(deletionParent.getPL(), new int[]{100, 80, 80, 80, 0, Integer.MAX_VALUE});
                Assert.assertEquals(deletionParent.getAD(), new int[]{0, 20, 20});
                Assert.assertEquals(referenceParent.getAD(), new int[]{0, 20, 20});
                final boolean retainG = competitor == 200;
                final List<Allele> expected = !retainG ? List.of(Allele.NO_CALL, Allele.NO_CALL)
                        : complete ? List.of(child.getReference(), snp) : List.of(snp, Allele.NO_CALL);
                Assert.assertEquals(referenceParent.getAlleles(), expected);
                Assert.assertEquals(referenceParent.hasPL(), retainG && complete);
                if (retainG && complete) {
                    Assert.assertEquals(referenceParent.getPL(),
                            new int[]{220, 0, 80, Integer.MAX_VALUE, Integer.MAX_VALUE, Integer.MAX_VALUE});
                    Assert.assertEquals(child.getAttributeAsDouble("QD", -1), child.getPhredScaledQual() / 80.0, 0.0051);
                }
                Assert.assertEquals(child.getAttributeAsInt("AN", -1), retainG ? (complete ? 4 : 3) : 2);
                Assert.assertEquals(child.getAttributeAsIntList("AC", -1), List.of(retainG ? 2 : 1, 1));
            }
        }
    }

    @Test
    public void testAlleleSpecificQdUsesObservedStarDepth() throws IOException {
        final String fixture = crossSampleDeletionFixture()
                .replace("0/1:20,20,0,0:40:70:90,0,90,120,120,120,200,200,200,200",
                        "1/2:0,20,20,0:40:70:100,80,80,80,0,80,200,200,200,200")
                .replace("\t1/2:0,20,20,0:40:70:100,80,80,80,0,80,200,200,200,200\n",
                        "\t1/2:0,20,20,0:40:70:220,0,80,160,180,180,200,200,200,200\n");
        final ArgumentsBuilder args = new ArgumentsBuilder().addReference(forcedSpanningDeletionReference("fabricated"))
                .addInterval(new SimpleInterval("fabricated", 40, 70))
                .add("annotation", "AS_QualByDepth")
                .add(GenotypeGVCFs.KEEP_COMBINED_LONG_NAME, true);
        final VariantContext child = runIndexedSpanningDeletion(writeRegressionGvcf(fixture), args, "fabricated").stream()
                .filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
        Assert.assertEquals(QualByDepth.getDepth(child.getGenotypes(), null), 80);
        final List<Integer> depths = AS_QualByDepth.getAlleleDepths(child.getGenotypes());
        final List<Integer> quals = AS_QualByDepth.parseQualList(child);
        final List<Double> values = child.getAttributeAsDoubleList(GATKVCFConstants.AS_QUAL_BY_DEPTH_KEY, -1);
        for (final Allele allele : List.of(Allele.create("G"), Allele.SPAN_DEL)) {
            final int index = child.getAlleleIndex(allele);
            final int denominator = depths.get(0) + depths.get(index);
            Assert.assertEquals(denominator, 40);
            Assert.assertEquals(values.get(index - 1), quals.get(index - 1) / (double) denominator, 0.0051);
        }
    }

    @Test
    public void testVerifiedLegacyPhaseLinksAcceptedDeletionCopies() throws IOException {
        final String original = withDeletionPhaseHeader(crossSampleDeletionFixture()).replace(
                "0/1:20,20,0,0:40:70:90,0,90,120,120,120,200,200,200,200",
                "2/2:0,0,40,0:40:80:160,160,160,160,160,0,200,200,200,200").replace(
                "1/2:0,20,20,0:40:70:100,80,80,80,0,80,200,200,200,200",
                "0/1:20,20,0,0:40:70:90,0,90,120,120,120,200,200,200,200");
        final String format = "GT:AD:DP:GQ:PL:PID:PGT\t0/1:44,44,0:88:70:70,0,80,200,200,200:legacy:";
        final String refSample = "\t0/0:40,0,0:40:70:0,100,180,200,200,200:.:.\n";
        final String first = "fabricated\t61\tparent\tGAAGTCC\tG,<NON_REF>\t.\t.\tDP=128\t" + format + "0|1" + refSample;
        final String prefix = original.replaceFirst("(?m)^fabricated\\t61\\t[^\\n]*\\n", first);
        for (final String pgt : List.of("0|1", "1|0", "1|1")) {
            final String second = "fabricated\t62\tparent2\tAAGTCC\tA,<NON_REF>\t.\t.\tDP=128\t" + format + pgt + refSample;
            final File input = writeRegressionGvcf(prefix.replace("fabricated\t65\tchild", second + "fabricated\t65\tchild"));
            for (final Object[] mode : forcedSpanningDeletionModes()) {
                final List<VariantContext> calls = genotypeForcedSpanningDeletion(input, (String) mode[0], "fabricated", 65);
                for (final int pos : List.of(61, 62)) {
                    final VariantContext parent = calls.stream().filter(vc -> vc.getStart() == pos).findFirst().orElseThrow();
                    final Genotype gt = parent.getGenotype("synthetic");
                    Assert.assertFalse(gt.isPhased());
                    Assert.assertEquals(gt.getAlleles(), List.of(parent.getReference(), parent.getAlternateAllele(0)));
                    if (pos == 62 && pgt.equals("1|1")) {
                        Assert.assertFalse(gt.hasExtendedAttribute("PGT") || gt.hasExtendedAttribute("PID"));
                    } else {
                        Assert.assertEquals(gt.getExtendedAttribute("PID"), "legacy");
                        Assert.assertEquals(gt.getExtendedAttribute("PGT"), pos == 61 ? "0|1" : pgt);
                    }
                }
                final VariantContext child = calls.stream().filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
                final boolean opposite = pgt.equals("1|0");
                Assert.assertEquals(child.getGenotype("synthetic").getAlleles(),
                        opposite ? List.of(Allele.SPAN_DEL, Allele.SPAN_DEL) : List.of(Allele.NO_CALL, Allele.NO_CALL));
                Assert.assertEquals(child.getAttributeAsInt("AN", -1), opposite ? 4 : 2);
            }
        }
    }

    @Test(dataProvider = "forcedSpanningDeletionModes")
    public void testUnphasedPsDoesNotLinkDistinctLegacyDeletionGroups(final String forcedInterval) throws IOException {
        final String input = overlappingLegacyDeletionFixture();
        for (final String ps : List.of(".", "61")) {
            final String parent1 = legacyDeletionParent(61, "GAAGTCC", "G", false, false, ps, "legacy1", "0|1");
            final String parent2 = legacyDeletionParent(62, "AAGTCC", "A", false, false, ps, "legacy2", "1|0");
            final List<VariantContext> calls = legacyDeletionCalls(input, parent1, parent2, forcedInterval);
            for (final int position : List.of(61, 62)) {
                final VariantContext parent = calls.stream().filter(vc -> vc.getStart() == position).findFirst().orElseThrow();
                final Genotype accepted = parent.getGenotype("synthetic");
                Assert.assertFalse(accepted.isPhased());
                Assert.assertEquals(accepted.getAlleles(), List.of(parent.getReference(), Allele.create(position == 61 ? "G" : "A")));
                Assert.assertEquals(accepted.getExtendedAttribute("PID"), position == 61 ? "legacy1" : "legacy2");
                Assert.assertEquals(accepted.getExtendedAttribute("PGT"), position == 61 ? "0|1" : "1|0");
                Assert.assertFalse(accepted.hasExtendedAttribute("PS"));
            }
            assertLegacyDeletionDosage(calls, false);
        }
    }

    @Test(dataProvider = "forcedSpanningDeletionModes")
    public void testBinaryAndIndexedLegacyPgtAgreeForSecondAlternate(final String forcedInterval) throws IOException {
        final String input = overlappingLegacyDeletionFixture();
        for (final boolean prune : List.of(false, true)) {
            for (final String second : List.of("1|0", "2|0", "0|0")) {
                final String parent1 = legacyDeletionParent(61, "GAAGTCC", "G", true, prune, ".", "legacy",
                        second.equals("2|0") ? "0|2" : "0|1");
                final String parent2 = legacyDeletionParent(62, "AAGTCC", "A", true, prune, ".", "legacy", second);
                final List<VariantContext> calls = legacyDeletionCalls(input, parent1, parent2, forcedInterval);
                for (final int position : List.of(61, 62)) {
                    final VariantContext parent = calls.stream().filter(vc -> vc.getStart() == position).findFirst().orElseThrow();
                    final Allele deletion = Allele.create(position == 61 ? "G" : "A");
                    final Genotype accepted = parent.getGenotype("synthetic");
                    Assert.assertEquals(parent.getAlternateAlleles(), prune ? List.of(deletion) : List.of(Allele.create("C"), deletion));
                    Assert.assertFalse(accepted.isPhased());
                    Assert.assertEquals(accepted.getAlleles(), List.of(parent.getReference(), deletion));
                    if (position == 62 && second.equals("0|0")) {
                        Assert.assertFalse(accepted.hasExtendedAttribute("PGT") || accepted.hasExtendedAttribute("PID"));
                    } else {
                        final String deletionIndex = !prune && second.equals("2|0") ? "2" : "1";
                        Assert.assertEquals(accepted.getExtendedAttribute("PGT"),
                                position == 61 ? "0|" + deletionIndex : deletionIndex + "|0");
                        Assert.assertEquals(accepted.getExtendedAttribute("PID"), "legacy");
                    }
                }
                assertLegacyDeletionDosage(calls, !second.equals("0|0"));
            }
        }
    }

    private String overlappingLegacyDeletionFixture() throws IOException {
        return withDeletionPhaseHeader(crossSampleDeletionFixture()).replace(
                "0/1:20,20,0,0:40:70:90,0,90,120,120,120,200,200,200,200\t",
                "2/2:0,0,40,0:40:80:160,160,160,160,160,0,200,200,200,200\t").replace(
                "\t1/2:0,20,20,0:40:70:100,80,80,80,0,80,200,200,200,200",
                "\t0/1:20,20,0,0:40:70:90,0,90,120,120,120,200,200,200,200");
    }

    private static String legacyDeletionParent(final int position, final String ref, final String deletion,
                                                final boolean multiallelic, final boolean prune,
                                                final String ps, final String pid, final String pgt) {
        final String a = multiallelic ? "0/2:44,0,44,0:88:90:100,110,120,0,130,140,200,200,200,200"
                : "0/1:44,44,0:88:70:70,0,80,200,200,200";
        final String b = !multiallelic ? "0/0:40,0,0:40:70:0,100,180,200,200,200"
                : prune ? "0/0:40,0,0,0:40:90:0,100,120,110,130,140,200,200,200,200"
                : "0/1:20,20,0,0:40:90:100,0,120,110,130,140,200,200,200,200";
        return "fabricated\t" + position + "\tparent\t" + ref + "\t" + (multiallelic ? "C," : "") + deletion
                + ",<NON_REF>\t.\t.\tDP=128\tGT:AD:DP:GQ:PL:PS:PID:PGT\t"
                + a + ":" + ps + ":" + pid + ":" + pgt + "\t" + b + ":.:.:.\n";
    }

    private List<VariantContext> legacyDeletionCalls(final String fixture, final String parent1, final String parent2,
                                                      final String forcedInterval) throws IOException {
        final File input = writeRegressionGvcf(fixture.replaceFirst("(?m)^fabricated\\t61\\t[^\\n]*\\n", parent1 + parent2));
        return genotypeForcedSpanningDeletion(input, forcedInterval, "fabricated", 65);
    }

    private static void assertLegacyDeletionDosage(final List<VariantContext> calls, final boolean twoCopies) {
        final VariantContext child = calls.stream().filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
        Assert.assertEquals(child.getGenotype("synthetic").getAlleles(), twoCopies
                ? List.of(Allele.SPAN_DEL, Allele.SPAN_DEL) : List.of(Allele.NO_CALL, Allele.NO_CALL));
        Assert.assertEquals(child.hasAllele(Allele.SPAN_DEL), twoCopies);
        Assert.assertEquals(child.getAttributeAsIntList("AC", -1), twoCopies ? List.of(1, 2) : List.of(1));
        Assert.assertEquals(child.getAttributeAsInt("AN", -1), twoCopies ? 4 : 2);
    }

    @Test
    public void testForcedDeletionSiteSurvivesWithoutUsableLikelihoods() throws IOException {
        final String fixture = crossSampleDeletionFixture();
        final String original = "0/1:20,20,0,0:40:70:90,0,90,120,120,120,200,200,200,200";
        assertForcedDeletionSiteCounts(writeRegressionGvcf(fixture.replace(original, "0:40,0,0,0:40:70:.")), false);
        assertForcedDeletionSiteCounts(writeRegressionGvcf(fixture.replace(original, "./.:0,0,0,0:40:.:.")), true);
    }

    @DataProvider
    public Object[][] weakForcedNoCallModes() {
        return new Object[][]{{false, false}, {false, true}, {true, false}, {true, true}};
    }

    @Test(dataProvider = "weakForcedNoCallModes")
    public void testForcedWeakNoCallRetainsObservedDepth(final boolean missingSibling, final boolean excludeCounts) throws IOException {
        final String pair = weakForcedNoCallFixture("./.:0,0,0,0,0:0:.:.");
        final String input = missingSibling ? pair : pair.lines().map(line -> line.startsWith("##") ? line
                : line.substring(0, line.lastIndexOf('\t'))).collect(Collectors.joining("\n", "", "\n"));
        final ArgumentsBuilder args = new ArgumentsBuilder().addReference(forcedSpanningDeletionReference("fabricated"))
                .addInterval(new SimpleInterval("fabricated", 40, 70))
                .add(GenotypeGVCFs.FORCE_OUTPUT_INTERVALS_NAME, "fabricated:65-65");
        if (excludeCounts) {
            args.add("annotations-to-exclude", "ChromosomeCounts");
        }
        final VariantContext child = runIndexedSpanningDeletion(writeRegressionGvcf(input), args, "fabricated").stream()
                .filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
        final Genotype weak = child.getGenotype("synthetic");
        Assert.assertEquals(weak.getAlleles(), List.of(Allele.NO_CALL, Allele.NO_CALL));
        Assert.assertEquals(weak.getDP(), 40, "Preserve observed depth after rejecting the call");
        Assert.assertFalse(weak.hasAD() || weak.hasGQ() || weak.hasPL() || weak.hasExtendedAttribute("RGQ"));
        Assert.assertEquals(child.getAttributeAsInt("DP", -1), 40);
        Assert.assertTrue(child.getAlternateAlleles().isEmpty());
        Assert.assertEquals(child.getPhredScaledQual(), 0.01, 0.0001);
        Assert.assertEquals(child.getFilters(), Set.of(GATKVCFConstants.LOW_QUAL_FILTER_NAME));
        if (missingSibling) {
            final Genotype sibling = child.getGenotype("spanning");
            Assert.assertEquals(sibling.getAlleles(), List.of(Allele.NO_CALL, Allele.NO_CALL));
            Assert.assertEquals(sibling.getDP(), 0);
            Assert.assertFalse(sibling.hasGQ() || sibling.hasPL());
        }
        if (excludeCounts) {
            for (final String key : ChromosomeCounts.keyNames) {
                Assert.assertFalse(child.hasAttribute(key), key);
            }
        } else {
            Assert.assertEquals(child.getAttributeAsInt("AN", -1), 0);
        }
    }

    @Test
    public void testForcedWeakNoCallDoesNotPreserveZeroConfidenceReference() throws IOException {
        final String fixture = weakForcedNoCallFixture("0/0:40,0,0,0,0:40:0:0,1,2,150,150,150,150,150,150,150,200,200,200,200,200")
                .replace("\tDP=40\t", "\tDP=80\t");
        final VariantContext child = genotypeForcedSpanningDeletion(writeRegressionGvcf(fixture),
                "fabricated:65-65", "fabricated", 65).stream().filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
        final Genotype reference = child.getGenotype("spanning");
        Assert.assertEquals(reference.getAlleles(), List.of(Allele.NO_CALL, Allele.NO_CALL));
        Assert.assertEquals(reference.getDP(), 40);
        Assert.assertFalse(reference.hasGQ() || reference.hasPL());
        Assert.assertEquals(reference.getExtendedAttribute("RGQ").toString(), "0");
        Assert.assertTrue(child.getGenotype("synthetic").isNoCall());
        Assert.assertEquals(child.getAttributeAsInt("AN", 0), 0);
    }

    @Test(dataProvider = "weakForcedNoCallModes")
    public void testForcedWeakCallsIndependentOfMissingSibling(final boolean missingSibling, final boolean excludeCounts) throws IOException {
        final String pair = weakForcedNoCallFixture("0/0:40,0,0,0,0:40:0:0,1,2,150,150,150,150,150,150,150,200,200,200,200,200")
                .replace("\tDP=40\t", "\tDP=80\t");
        final String fixture = missingSibling ? pair.lines().map(line -> line.startsWith("##") ? line
                : line + (line.startsWith("#CHROM") ? "\tthird" : "\t./.")).collect(Collectors.joining("\n", "", "\n")) : pair;
        final ArgumentsBuilder args = new ArgumentsBuilder().addReference(forcedSpanningDeletionReference("fabricated"))
                .addInterval(new SimpleInterval("fabricated", 40, 70))
                .add(GenotypeGVCFs.FORCE_OUTPUT_INTERVALS_NAME, "fabricated:65-65");
        if (excludeCounts) {
            args.add("annotations-to-exclude", "ChromosomeCounts");
        }
        final VariantContext child = runIndexedSpanningDeletion(writeRegressionGvcf(fixture), args, "fabricated").stream()
                .filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
        for (final String sample : List.of("synthetic", "spanning")) {
            final Genotype gt = child.getGenotype(sample);
            Assert.assertEquals(gt.getAlleles(), List.of(Allele.NO_CALL, Allele.NO_CALL), sample);
            Assert.assertEquals(gt.getDP(), 40, sample);
            Assert.assertFalse(gt.hasAD() || gt.hasGQ() || gt.hasPL(), sample);
        }
        Assert.assertEquals(child.getGenotype("spanning").getExtendedAttribute("RGQ").toString(), "0");
        Assert.assertFalse(child.getGenotype("synthetic").hasExtendedAttribute("RGQ"));
        if (missingSibling) {
            final Genotype third = child.getGenotype("third");
            Assert.assertEquals(third.getAlleles(), List.of(Allele.NO_CALL, Allele.NO_CALL));
            Assert.assertFalse(third.hasAD() || third.hasDP() || third.hasGQ() || third.hasPL());
        }
        Assert.assertEquals(child.getAttributeAsInt("DP", -1), 80);
        if (excludeCounts) {
            Assert.assertFalse(child.hasAttribute("AN"));
        } else {
            Assert.assertEquals(child.getAttributeAsInt("AN", -1), 0);
        }
    }

    private String weakForcedNoCallFixture(final String sibling) throws IOException {
        return partialAltBudgetFixture().replace(BUDGET_COMPLETE_CALL, WEAK_TG_WINNER)
                .replace(BUDGET_PARTIAL_CALL, sibling).replace("\tDP=80\t", "\tDP=40\t");
    }

    private void assertForcedDeletionSiteCounts(final File input, final boolean allMissing) throws IOException {
        try (final VCFFileReader reader = new VCFFileReader(input, false)) {
            Assert.assertNull(reader.getFileHeader().getInfoHeaderLine(VCFConstants.ALLELE_NUMBER_KEY));
        }
        for (final boolean excludeCounts : List.of(false, true)) {
            final ArgumentsBuilder args = new ArgumentsBuilder().addReference(forcedSpanningDeletionReference("fabricated"))
                    .addInterval(new SimpleInterval("fabricated", 40, 70))
                    .add(GenotypeGVCFs.FORCE_OUTPUT_INTERVALS_NAME, "fabricated:65-65");
            if (excludeCounts) {
                args.add("annotations-to-exclude", "ChromosomeCounts");
            }
            final VariantContext child = runIndexedSpanningDeletion(input, args, "fabricated").stream()
                    .filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
            final Genotype retained = child.getGenotype("synthetic");
            Assert.assertEquals(retained.getAlleles(), allMissing
                    ? List.of(Allele.NO_CALL, Allele.NO_CALL) : List.of(child.getReference()));
            Assert.assertEquals(retained.getGQ(), allMissing ? -1 : 70);
            Assert.assertEquals(retained.getDP(), 40);
            Assert.assertFalse(retained.hasPL());
            Assert.assertTrue(child.getGenotype("spanning").isNoCall());
            Assert.assertEquals(child.getGenotype("spanning").getPloidy(), 2);
            Assert.assertTrue(child.getAlternateAlleles().isEmpty());
            Assert.assertEquals(child.getCalledChrCount(), allMissing ? 0 : 1);
            if (excludeCounts) {
                for (final String key : ChromosomeCounts.keyNames) {
                    Assert.assertFalse(child.hasAttribute(key), key);
                }
            } else {
                Assert.assertEquals(child.getAttributeAsInt(VCFConstants.ALLELE_NUMBER_KEY, -1), allMissing ? 0 : 1);
            }
        }
    }

    @Test
    public void testForcedReferenceOutputWithoutAdDeclaration() throws IOException {
        final String header = crossSampleDeletionFixture().lines()
                .filter(line -> line.startsWith("#") && !line.startsWith("##FORMAT=<ID=AD,"))
                .collect(Collectors.joining("\n", "", "\n"));
        final File input = writeRegressionGvcf(header
                + "fabricated\t65\tchild\tT\tG,*,<NON_REF>\t.\t.\tDP=80\tGT:DP:GQ:PL\t0:40:70:.\t1/2:40:70:.\n");
        for (final boolean excludeAD : List.of(false, true)) {
            final ArgumentsBuilder args = new ArgumentsBuilder().addReference(forcedSpanningDeletionReference("fabricated"))
                    .addInterval(new SimpleInterval("fabricated", 40, 70))
                    .add(GenotypeGVCFs.FORCE_OUTPUT_INTERVALS_NAME, "fabricated:65-65");
            if (excludeAD) {
                args.add("annotations-to-exclude", "DepthPerAlleleBySample");
            }
            final VariantContext child = runIndexedSpanningDeletion(input, args, "fabricated").stream()
                    .filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
            Assert.assertTrue(child.getAlternateAlleles().isEmpty());
            Assert.assertEquals(child.getAttributeAsInt("DP", -1), 80);
            Assert.assertEquals(child.getAttributeAsInt("AN", -1), 1);
            final Genotype haploid = child.getGenotype("synthetic");
            Assert.assertEquals(haploid.getAlleles(), List.of(child.getReference()));
            Assert.assertEquals(haploid.getGQ(), 70);
            Assert.assertFalse(haploid.hasPL());
            Assert.assertEquals(child.getGenotype("spanning").getAlleles(), List.of(Allele.NO_CALL, Allele.NO_CALL));
            for (final Genotype genotype : child.getGenotypes()) {
                Assert.assertEquals(genotype.getDP(), 40);
                Assert.assertFalse(genotype.hasAD());
            }
        }
    }

    @Test
    public void testMixedSpanningDeletionRowPreservesInputAdOnly() throws IOException {
        final String fixture = crossSampleDeletionFixture().replace(
                "0/1:20,20,0,0:40:70:90,0,90,120,120,120,200,200,200,200",
                "1/2:0,17,23,0:40:70:100,80,80,80,0,80,200,200,200,200");
        final Allele g = Allele.create("G");
        for (final boolean partial : List.of(false, true)) {
            final File input = writeRegressionGvcf(fixture.replace(
                    "\t1/2:0,20,20,0:40:70:100,80,80,80,0,80,200,200,200,200",
                    partial ? "\t1/2:.:40:70:220,60,80,160,0,180,200,200,200,200" : "\t1/2:.:40:70:."));
            for (final String forced : Arrays.asList(null, "fabricated:65-65")) {
                final VariantContext child = genotypeForcedSpanningDeletion(input, forced, "fabricated", 65).stream()
                        .filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
                final Genotype supported = child.getGenotype("synthetic");
                Assert.assertEquals(new HashSet<>(supported.getAlleles()), Set.of(g, Allele.SPAN_DEL));
                Assert.assertEquals(supported.getAD()[child.getAlleleIndex(g)], 17);
                Assert.assertEquals(supported.getAD()[child.getAlleleIndex(Allele.SPAN_DEL)], 23);
                final Genotype unresolved = child.getGenotype("spanning");
                Assert.assertEquals(unresolved.getAlleles(), List.of(partial ? g : Allele.NO_CALL, Allele.NO_CALL));
                Assert.assertEquals(unresolved.getDP(), 40);
                Assert.assertFalse(unresolved.hasAD());
                Assert.assertFalse(unresolved.hasPL());
            }
        }
    }

    @Test(dataProvider = "forcedSpanningDeletionModes")
    public void testSpanningDeletionDosageFromAcceptedParents(final String forcedInterval) throws IOException {
        final String original = crossSampleDeletionFixture().replace(
                "0/1:20,20,0,0:40:70:90,0,90,120,120,120,200,200,200,200",
                "2/2:0,0,40,0:40:80:160,160,160,160,160,0,200,200,200,200").replace(
                "1/2:0,20,20,0:40:70:100,80,80,80,0,80,200,200,200,200",
                "0/1:20,20,0,0:40:70:90,0,90,120,120,120,200,200,200,200");
        for (final int dosage : List.of(0, 1, 2)) {
            final String likelihoods = switch (dosage) {
                case 0 -> "0/0:88,0,0:88:70:0,80,80,200,200,200";
                case 1 -> "0/1:44,44,0:88:70:70,0,80,200,200,200";
                default -> "1/1:0,88,0:88:70:70,80,0,200,200,200";
            };
            final File input = writeRegressionGvcf(original.replace("0/1:44,44,0:88:70:70,0,80,200,200,200", likelihoods));
            final List<VariantContext> calls = genotypeForcedSpanningDeletion(input, forcedInterval, "fabricated", 65);
            if (dosage > 0) {
                final VariantContext parent = calls.stream().filter(vc -> vc.getStart() == 61).findFirst().orElseThrow();
                Assert.assertEquals(parent.getGenotype("synthetic").getAlleles().stream().filter(allele -> allele.equals(Allele.create("G"))).count(), (long) dosage);
            }
            final VariantContext child = calls.stream().filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
            Assert.assertEquals(child.getAlternateAlleles().contains(Allele.SPAN_DEL), dosage == 2);
            Assert.assertEquals(child.getGenotype("synthetic").getAlleles(),
                    dosage == 2 ? List.of(Allele.SPAN_DEL, Allele.SPAN_DEL) : List.of(Allele.NO_CALL, Allele.NO_CALL));
            Assert.assertEquals(child.getGenotype("spanning").getAlleles(), List.of(child.getReference(), Allele.create("G")));
            Assert.assertEquals(child.getAttributeAsInt(VCFConstants.ALLELE_NUMBER_KEY, -1), dosage == 2 ? 4 : 2);
        }
    }

    @Test
    public void testSourcePhaseEstablishesDistinctParentDeletionCopies() throws IOException {
        final String original = withDeletionPhaseHeader(crossSampleDeletionFixture()).replace(
                "0/1:20,20,0,0:40:70:90,0,90,120,120,120,200,200,200,200",
                "2/2:0,0,40,0:40:80:160,160,160,160,160,0,200,200,200,200").replace(
                "1/2:0,20,20,0:40:70:100,80,80,80,0,80,200,200,200,200",
                "0/1:20,20,0,0:40:70:90,0,90,120,120,120,200,200,200,200");
        final String first = "fabricated\t61\tparent\tGAAGTCC\tG,<NON_REF>\t.\t.\tDP=128\t"
                + "GT:AD:DP:GQ:PL:PS\t0|1:44,44,0:88:70:70,0,80,200,200,200:61\t"
                + "0/0:40,0,0:40:70:0,100,180,200,200,200:.\n";
        final String prefix = original.replaceFirst("(?m)^fabricated\\t61\\t[^\\n]*\\n", first);
        for (final List<String> phase : List.of(List.of("0|1", "61"), List.of("1|0", "61"), List.of("1|0", "62"))) {
            final String second = "fabricated\t62\tparent2\tAAGTCC\tA,<NON_REF>\t.\t.\tDP=128\t"
                    + "GT:AD:DP:GQ:PL:PS\t" + phase.get(0) + ":44,44,0:88:70:70,0,80,200,200,200:" + phase.get(1)
                    + "\t0/0:40,0,0:40:70:0,100,180,200,200,200:.\n";
            final File input = writeRegressionGvcf(prefix.replace("fabricated\t65\tchild", second + "fabricated\t65\tchild"));
            for (final Object[] mode : forcedSpanningDeletionModes()) {
                final List<VariantContext> calls = genotypeForcedSpanningDeletion(input, (String) mode[0], "fabricated", 65);
                for (final int pos : List.of(61, 62)) {
                    final VariantContext parent = calls.stream().filter(vc -> vc.getStart() == pos).findFirst().orElseThrow();
                    final Genotype genotype = parent.getGenotype("synthetic");
                    Assert.assertTrue(genotype.isPhased());
                    Assert.assertEquals(genotype.getAlleles(), pos == 61 || phase.get(0).equals("0|1")
                            ? List.of(parent.getReference(), parent.getAlternateAllele(0))
                            : List.of(parent.getAlternateAllele(0), parent.getReference()));
                    Assert.assertEquals(genotype.getExtendedAttribute("PS").toString(), pos == 61 ? "61" : phase.get(1));
                }
                final VariantContext child = calls.stream().filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
                final boolean twoCopies = phase.equals(List.of("1|0", "61"));
                Assert.assertEquals(child.getGenotype("synthetic").getAlleles(), twoCopies
                        ? List.of(Allele.SPAN_DEL, Allele.SPAN_DEL) : List.of(Allele.NO_CALL, Allele.NO_CALL));
            }
        }
        final File duplicate = writeRegressionGvcf(prefix.replace("fabricated\t65\tchild",
                first.replace("\tparent\t", "\tduplicateParent\t") + "fabricated\t65\tchild"));
        final List<VariantContext> calls = genotypeForcedSpanningDeletion(duplicate, null, "fabricated", 65);
        Assert.assertEquals(calls.stream().filter(vc -> vc.getStart() == 61 && vc.getGenotype("synthetic").isPhased()).count(), 2L);
        final VariantContext child = calls.stream().filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
        Assert.assertTrue(child.getGenotype("synthetic").isNoCall());
    }

    @Test(dataProvider = "forcedSpanningDeletionModes")
    public void testImplicitPhaseSetUsesAcceptedParentOrder(final String forcedInterval) throws IOException {
        final String fixture = overlappingLegacyDeletionFixture();
        final String implicitFirst = phasedDeletionParent(61, "GAAGTCC", "G", "0|1", "");
        for (final String secondGT : List.of("0|1", "1|0")) {
            for (final String secondPS : List.of("", "61")) {
                final String second = phasedDeletionParent(62, "AAGTCC", "A", secondGT, secondPS);
                final List<VariantContext> calls = legacyDeletionCalls(fixture, implicitFirst, second, forcedInterval);
                for (final int pos : List.of(61, 62)) {
                    final VariantContext parent = calls.stream().filter(vc -> vc.getStart() == pos).findFirst().orElseThrow();
                    final Genotype genotype = parent.getGenotype("synthetic");
                    Assert.assertTrue(genotype.isPhased());
                    final Allele deletion = Allele.create(pos == 61 ? "G" : "A");
                    Assert.assertEquals(genotype.getAlleles(), pos == 61 || secondGT.equals("0|1")
                            ? List.of(parent.getReference(), deletion) : List.of(deletion, parent.getReference()));
                    if (pos == 62 && !secondPS.isEmpty()) {
                        Assert.assertEquals(genotype.getExtendedAttribute("PS").toString(), secondPS);
                    } else {
                        Assert.assertFalse(genotype.hasExtendedAttribute("PS"));
                    }
                    Assert.assertFalse(genotype.hasExtendedAttribute("PID") || genotype.hasExtendedAttribute("PGT"));
                }
                assertLegacyDeletionDosage(calls, secondGT.equals("1|0") && secondPS.isEmpty());
            }
        }
        final String sameCopy = phasedDeletionParent(62, "AAGTCC", "A", "0|1", "");
        final String oneStar = fixture.replace("2/2:0,0,40,0:40:80:160,160,160,160,160,0,200,200,200,200",
                "1/2:0,20,20,0:40:80:160,160,160,160,0,160,200,200,200,200");
        final VariantContext child = legacyDeletionCalls(oneStar, implicitFirst, sameCopy, forcedInterval).stream()
                .filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
        Assert.assertEquals(new HashSet<>(child.getGenotype("synthetic").getAlleles()), Set.of(Allele.create("G"), Allele.SPAN_DEL));
        Assert.assertEquals(child.getAttributeAsIntList("AC", -1).get(child.getAlleleIndex(Allele.SPAN_DEL) - 1).intValue(), 1);
    }

    private static String phasedDeletionParent(final int pos, final String ref, final String deletion,
                                                final String gt, final String ps) {
        final String phaseField = ps.isEmpty() ? "" : ":PS";
        final String phaseValue = ps.isEmpty() ? "" : ":" + ps;
        return "fabricated\t" + pos + "\tparent\t" + ref + "\t" + deletion + ",<NON_REF>\t.\t.\tDP=128\t"
                + "GT:AD:DP:GQ:PL" + phaseField + "\t" + gt + ":44,44,0:88:70:70,0,80,200,200,200" + phaseValue
                + "\t0/0:40,0,0:40:70:0,100,180,200,200,200" + (ps.isEmpty() ? "" : ":.") + "\n";
    }

    @Test
    public void testMultiallelicParentDeletionDosageFollowsEachSpan() throws IOException {
        final String original = crossSampleDeletionFixture().replace(
                "0/1:20,20,0,0:40:70:90,0,90,120,120,120,200,200,200,200",
                "2/2:0,0,40,0:40:80:160,160,160,160,160,0,200,200,200,200").replace(
                "1/2:0,20,20,0:40:70:100,80,80,80,0,80,200,200,200,200",
                "0/1:20,20,0,0:40:70:90,0,90,120,120,120,200,200,200,200");
        for (final String secondDeletion : List.of("GCC", "GAGTCC")) {
            final String fixture = original.replace("GAAGTCC\tG,<NON_REF>", "GAAGTCC\tG," + secondDeletion + ",<NON_REF>")
                    .replace("0/1:44,44,0:88:70:70,0,80,200,200,200", "1/2:0,44,44,0:88:90:180,180,180,180,0,180,200,200,200,200")
                    .replace("0/0:40,0,0:40:70:0,100,180,200,200,200", "0/0:40,0,0,0:40:70:0,100,180,100,180,180,200,200,200,200");
            final List<VariantContext> calls = genotypeForcedSpanningDeletion(writeRegressionGvcf(fixture), "fabricated:65-65", "fabricated", 65);
            final VariantContext parent = calls.stream().filter(vc -> vc.getStart() == 61).findFirst().orElseThrow();
            Assert.assertEquals(parent.getGenotype("synthetic").getAlleles(), List.of(Allele.create("G"), Allele.create(secondDeletion)));
            final VariantContext child = calls.stream().filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
            Assert.assertEquals(child.getGenotype("synthetic").getAlleles(), secondDeletion.equals("GCC")
                    ? List.of(Allele.SPAN_DEL, Allele.SPAN_DEL) : List.of(Allele.NO_CALL, Allele.NO_CALL));
        }
    }

    @Test
    public void testReversePhaseSurvivesSpanningDeletionMasking() throws IOException {
        final String original = withDeletionPhaseHeader(crossSampleDeletionFixture());
        for (final String pgt : List.of("1|0", "0|1")) {
            final String fixture = original.replace("GT:AD:DP:GQ:PL\t0/1:20,20,0,0:40:70:90,0,90,120,120,120,200,200,200,200",
                    "GT:AD:DP:GQ:PL:PS:PID:PGT\t0/1:20,20,0,0:40:70:90,0,90,120,120,120,200,200,200,200:.:.:.")
                    .replace("1/2:0,20,20,0:40:70:100,80,80,80,0,80,200,200,200,200",
                            "1|0:20,20,0,0:40:90:90,0,90,120,120,120,200,200,200,200:40:groupB:" + pgt);
            final File input = writeRegressionGvcf(fixture);
            final VariantContext child = genotypeForcedSpanningDeletion(input, "fabricated:65-65", "fabricated", 65).stream()
                    .filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
            final Genotype genotype = child.getGenotype("spanning");
            final boolean compatible = pgt.equals("1|0");
            final Allele snp = Allele.create("G");
            Assert.assertEquals(genotype.getAlleles(), List.of(snp, child.getReference()));
            Assert.assertTrue(genotype.isPhased());
            Assert.assertEquals(genotype.getExtendedAttribute("PS").toString(), "40");
            Assert.assertEquals(genotype.hasExtendedAttribute("PID"), compatible);
            Assert.assertEquals(genotype.hasExtendedAttribute("PGT"), compatible);
            if (compatible) {
                Assert.assertEquals(genotype.getExtendedAttribute("PGT"), "1|0");
            }
        }
        final File reindexed = writeRegressionGvcf(original.replace("T\tG,*,<NON_REF>", "T\t*,G,<NON_REF>")
                .replace("GT:AD:DP:GQ:PL\t0/1:20,20,0,0:40:70:90,0,90,120,120,120,200,200,200,200",
                        "GT:AD:DP:GQ:PL:PS:PID:PGT\t0/2:20,0,20,0:40:70:90,120,120,0,120,90,200,200,200,200:.:.:.")
                .replace("1/2:0,20,20,0:40:70:100,80,80,80,0,80,200,200,200,200",
                        "2|0:20,0,20,0:40:90:90,120,120,0,120,90,200,200,200,200:40:groupB:2|0"));
        final VariantContext pruned = genotypeForcedSpanningDeletion(reindexed, "fabricated:65-65", "fabricated", 65).stream()
                .filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
        Assert.assertEquals(pruned.getAlternateAlleles(), List.of(Allele.create("G")));
        final Genotype genotype = pruned.getGenotype("spanning");
        Assert.assertEquals(genotype.getAlleles(), List.of(Allele.create("G"), pruned.getReference()));
        Assert.assertTrue(genotype.isPhased());
        Assert.assertEquals(genotype.getExtendedAttribute("PGT"), "1|0");
        Assert.assertEquals(genotype.getExtendedAttribute("PS").toString(), "40");
        Assert.assertEquals(genotype.getExtendedAttribute("PID"), "groupB");
        final File legacy = writeRegressionGvcf(Files.readString(reindexed.toPath()).replace("2|0:20,0,20,0", "2/0:20,0,20,0"));
        final VariantContext legacyCall = genotypeForcedSpanningDeletion(legacy, "fabricated:65-65", "fabricated", 65).stream()
                .filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
        final Genotype legacyGenotype = legacyCall.getGenotype("spanning");
        Assert.assertFalse(legacyGenotype.isPhased());
        Assert.assertEquals(legacyGenotype.getAlleles(), List.of(legacyCall.getReference(), Allele.create("G")));
        Assert.assertEquals(legacyGenotype.getExtendedAttribute("PGT"), "1|0");
        Assert.assertEquals(legacyGenotype.getExtendedAttribute("PID"), "groupB");

        final String placeholder = Files.readString(reindexed.toPath()).replace("2|0:20,0,20,0", ".|.:20,0,20,0");
        final File combined = writeRegressionGvcf(placeholder);
        final VariantContext combinedCall = genotypeForcedSpanningDeletion(combined, "fabricated:65-65", "fabricated", 65).stream()
                .filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
        final Genotype combinedGenotype = combinedCall.getGenotype("spanning");
        Assert.assertEquals(combinedGenotype.getAlleles(), List.of(Allele.create("G"), combinedCall.getReference()));
        Assert.assertTrue(combinedGenotype.isPhased());
        Assert.assertEquals(combinedGenotype.getExtendedAttribute("PS").toString(), "40");
        Assert.assertEquals(combinedGenotype.getExtendedAttribute("PID"), "groupB");
        Assert.assertEquals(combinedGenotype.getExtendedAttribute("PGT"), "1|0");

        final File ambiguous = writeRegressionGvcf(placeholder.replace("T\t*,G,<NON_REF>", "T\tC,G,<NON_REF>")
                .replace(":40:groupB:2|0", ":40:groupB:1|0"));
        final VariantContext ambiguousCall = genotypeForcedSpanningDeletion(ambiguous, "fabricated:65-65", "fabricated", 65).stream()
                .filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
        final Genotype ambiguousGenotype = ambiguousCall.getGenotype("spanning");
        Assert.assertEquals(ambiguousGenotype.getAlleles(), List.of(ambiguousCall.getReference(), Allele.create("G")));
        Assert.assertFalse(ambiguousGenotype.isPhased());
        Assert.assertFalse(ambiguousGenotype.hasExtendedAttribute("PS") || ambiguousGenotype.hasExtendedAttribute("PID")
                || ambiguousGenotype.hasExtendedAttribute("PGT"));
    }

    private String crossSampleDeletionFixture() throws IOException {
        return Files.readString(getTestFile("forced-cross-sample-spanning-deletion.g.vcf").toPath());
    }

    private static String withDeletionPhaseHeader(final String fixture) {
        return fixture.replace("#CHROM", "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\">\n"
                + "##FORMAT=<ID=PID,Number=1,Type=String,Description=\"Physical phase ID\">\n"
                + "##FORMAT=<ID=PGT,Number=1,Type=String,Description=\"Physical phase genotype\">\n#CHROM");
    }

    private File writeRegressionGvcf(final String text) throws IOException {
        final File file = createTempFile("syntheticSpanningDeletion", ".g.vcf");
        Files.writeString(file.toPath(), text);
        return file;
    }

    @Test
    public void testCohortProjectionReusesSelectedDepthAndPreservesAmbiguousStarts() throws IOException {
        // A sparse exact-start VariantContext distinguishes an absent genotype from an explicit ./.
        final File file = getTestFile("forced-cohort-spanning-deletion.g.vcf");
        final List<VariantContext> input = VariantContextTestUtils.getVariantContexts(file);
        final VariantContext block = input.get(0);
        final VariantContext parent = input.get(1);
        final VariantContext child = input.get(2).subContextFromSamples(Set.of("synthetic"), false);
        final Genotype spanning = new GenotypeBuilder(parent.getGenotype("spanning"))
                .attribute(GATKVCFConstants.MIN_DP_FORMAT_KEY, 5).make();
        final String rawMQ = GATKVCFConstants.RAW_MAPPING_QUALITY_WITH_DEPTH_KEY;
        final String mq = VCFConstants.RMS_MAPPING_QUALITY_KEY;
        final String rawStrand = GATKVCFConstants.AS_SB_TABLE_KEY;
        final String asFs = GATKVCFConstants.AS_FISHER_STRAND_KEY;
        final String asSor = GATKVCFConstants.AS_STRAND_ODDS_RATIO_KEY;
        final String asQd = GATKVCFConstants.AS_QUAL_BY_DEPTH_KEY;
        final List<AS_RankSumTest> rankSums = List.of(new AS_BaseQualityRankSumTest(),
                new AS_MappingQualityRankSumTest(), new AS_ReadPosRankSumTest());
        final Map<String, List<Double>> siteSummaries = Map.of(
                "BaseQRankSum", List.of(0.0, -8.0), "MQRankSum", List.of(0.0, -4.0),
                "ReadPosRankSum", List.of(0.0, -6.0), "FS", List.of(0.0, 88.0), "SOR", List.of(0.693, 5.50),
                GATKVCFConstants.CLIPPING_RANK_SUM_KEY, List.of(0.0, -9.0),
                GATKVCFConstants.LIKELIHOOD_RANK_SUM_KEY, List.of(0.0, -11.0));
        final String inbreeding = GATKVCFConstants.INBREEDING_COEFFICIENT_KEY;
        final String asInbreeding = GATKVCFConstants.AS_INBREEDING_COEFFICIENT_KEY;
        final Map<String, List<Object>> additionalSummaries = Map.of(
                GATKVCFConstants.N_COUNT_KEY, List.of("4", "27"),
                GATKVCFConstants.HAPLOTYPE_SCORE_KEY, List.of("2.0", "19.0"),
                GATKVCFConstants.RAW_GENOTYPE_COUNT_KEY, List.of(List.of(0, 1, 0), List.of(0, 1, 1)),
                GATKVCFConstants.VARIANT_DEPTH_KEY, List.of("40", "111"),
                GATKVCFConstants.RAW_QUAL_APPROX_KEY, List.of("80", "211"));
        final VariantContext partial = new VariantContextBuilder(parent).genotypes(parent.getGenotype("synthetic"), spanning)
                .attribute(rawMQ, "18000,5").attribute(rawStrand, "5,0|0,0|0,0").make();
        final VariantContext full = new VariantContextBuilder(partial).genotypes(spanning)
                .attribute(VCFConstants.DEPTH_KEY, 13).make();
        final VCFHeader header;
        try (final VCFFileReader reader = new VCFFileReader(file, false)) {
            header = new VCFHeader(reader.getFileHeader());
        }
        header.addMetaDataLine(new VCFFormatHeaderLine(GATKVCFConstants.MIN_DP_FORMAT_KEY, 1, VCFHeaderLineType.Integer, "Minimum depth"));
        header.addMetaDataLine(GATKVCFHeaderLines.getInfoLine(rawMQ));
        header.addMetaDataLine(GATKVCFHeaderLines.getInfoLine(rawStrand));
        rankSums.forEach(rankSum -> header.addMetaDataLine(GATKVCFHeaderLines.getInfoLine(rankSum.getPrimaryRawKey())));
        siteSummaries.keySet().forEach(key -> header.addMetaDataLine(GATKVCFHeaderLines.getInfoLine(key)));
        additionalSummaries.keySet().forEach(key -> header.addMetaDataLine(GATKVCFHeaderLines.getInfoLine(key)));
        header.addMetaDataLine(GATKVCFHeaderLines.getInfoLine(inbreeding));
        header.addMetaDataLine(GATKVCFHeaderLines.getInfoLine(asInbreeding));
        final List<Annotation> active = new ArrayList<>(List.of(
                new ChromosomeCounts(), new RMSMappingQuality(), new AS_FisherStrand(), new AS_StrandOddsRatio(), new AS_QualByDepth(),
                new BaseQualityRankSumTest(), new MappingQualityRankSumTest(), new ReadPosRankSumTest(),
                new ClippingRankSumTest(), new LikelihoodRankSumTest(),
                new FisherStrand(), new StrandOddsRatio(), new CountNs(), new ExcessHet(), new QualByDepth(), new RawGtCount(),
                new GenotypeSummaries()));
        active.addAll(rankSums);
        final VariantAnnotatorEngine annotations = new VariantAnnotatorEngine(active, null, List.of(), false, true);
        final GenotypeGVCFsEngine engine = new GenotypeGVCFsEngine(annotations, new GenotypeCalculationArgumentCollection(), false, header, false);
        final ReferenceConfidenceVariantContextMerger merger = new ReferenceConfidenceVariantContextMerger(annotations, header, false, false, true);
        final File output = createTempFile("cohortSelectedDepth", ".vcf");
        final SimpleInterval locus = new SimpleInterval("fabricated", 65, 65);
        try (final var reference = new ReferenceFileSource(forcedSpanningDeletionReference("fabricated").toPath());
             final var writer = new VariantContextWriterBuilder().setOutputFile(output).setReferenceDictionary(header.getSequenceDictionary())
                     .setOption(Options.INDEX_ON_THE_FLY).build()) {
            engine.setupVCFWriter(Set.of(), true, new DbsnpArgumentCollection(), writer);
            final FeatureContext features = new FeatureContext();
            final SimpleInterval refLocus = new SimpleInterval("fabricated", 45, 45);
            final VariantContext zeroExact = engine.callRegion(refLocus, List.of(block, new VariantContextBuilder(block).start(41)
                            .attribute(VCFConstants.DEPTH_KEY, 11).make()), new ReferenceContext(reference, refLocus), features,
                    merger, false, 0, 0, 0, true);
            Assert.assertEquals(zeroExact.getAttributeAsInt(VCFConstants.DEPTH_KEY, -1), 99);
            final SimpleInterval parentLocus = new SimpleInterval("fabricated", 61, 61);
            engine.callRegion(parentLocus, List.of(parent), new ReferenceContext(reference, parentLocus), features,
                    merger, false, 0, 0, 0, false);
            final ReferenceContext atChild = new ReferenceContext(reference, locus);
            final VariantContext duplicateExact = engine.callRegion(locus, List.of(parent, new VariantContextBuilder(child).id("first").make(),
                            new VariantContextBuilder(child).id("second").make()), atChild, features, merger, false, 0, 0, 0, true);
            Assert.assertEquals(duplicateExact.getAttributeAsInt(VCFConstants.DEPTH_KEY, -1), 168);
            final VariantContext ambiguousSpanning = engine.callRegion(locus, List.of(full, full, child),
                    atChild, features, merger, false, 0, 0, 0, true);
            Assert.assertFalse(ambiguousSpanning.hasGenotype("spanning"));
            assertDeletionChildAnnotations(ambiguousSpanning, ambiguousSpanning.getGenotype("synthetic"), 40);
            final Genotype retainedGT = new GenotypeBuilder(child.getGenotype("synthetic")).AD(new int[]{20, 10, 10, 0}).make();
            final VariantContextBuilder childWithUnavailableGT = new VariantContextBuilder(child)
                    .genotypes(retainedGT, new GenotypeBuilder("spanning").DP(71).make())
                    .attribute(VCFConstants.DEPTH_KEY, 111).attribute(rawMQ, "144000,111").attribute(mq, 36.02)
                    .attribute(rawStrand, "10,10|76,5|5,5|0,0")
                    .attribute(asFs, "47.725").attribute(asSor, "3.000")
                    .attribute(inbreeding, 0.73)
                    .attribute(asInbreeding, Collections.nCopies(child.getAlternateAlleles().size(), 0.73));
            final VariantContextBuilder retainedChild = new VariantContextBuilder(child).genotypes(retainedGT)
                    .attribute(VCFConstants.DEPTH_KEY, 40).attribute(rawMQ, "144000,40")
                    .attribute(rawStrand, "10,10|5,5|5,5|0,0");
            for (final AS_RankSumTest rankSum : rankSums) {
                childWithUnavailableGT.attribute(rankSum.getPrimaryRawKey(), "|0.0,1,-5.0,20|-1.0,1|")
                        .attribute(rankSum.getKeyNames().get(0), "-5.000,-1.000");
                retainedChild.attribute(rankSum.getPrimaryRawKey(), "|0.0,1|-1.0,1|");
            }
            siteSummaries.forEach((key, values) -> {
                retainedChild.attribute(key, values.get(0));
                childWithUnavailableGT.attribute(key, values.get(1));
            });
            additionalSummaries.forEach((key, values) -> {
                retainedChild.attribute(key, values.get(0));
                childWithUnavailableGT.attribute(key, values.get(1));
            });
            final VariantContext projectedBoth = engine.callRegion(locus, List.of(partial, childWithUnavailableGT.make()),
                    atChild, features, merger, false, 0, 0, 0, true);
            Assert.assertEquals(projectedBoth.getAttributeAsInt(VCFConstants.DEPTH_KEY, -1), 45);
            Assert.assertFalse(projectedBoth.hasAttribute(mq));
            Assert.assertFalse(projectedBoth.hasAttribute(rawMQ));
            Assert.assertFalse(projectedBoth.hasAttribute(rawStrand) || projectedBoth.hasAttribute(asFs) || projectedBoth.hasAttribute(asSor));
            final VariantContext retainedMQ = engine.callRegion(locus, List.of(partial, retainedChild.make()), atChild, features,
                    merger, false, 0, 0, 0, true);
            Assert.assertEquals(retainedMQ.getAttributeAsInt(VCFConstants.DEPTH_KEY, -1), 45);
            Assert.assertEquals(retainedMQ.getAttributeAsString(mq, ""), "60.00");
            final int gIndex = retainedMQ.getAlleleIndex(Allele.create("G")) - 1;
            Assert.assertEquals(retainedMQ.getAttributeAsString(asFs, "").split(",")[gIndex], "0.000");
            Assert.assertEquals(retainedMQ.getAttributeAsString(asSor, "").split(",")[gIndex], "0.693");
            for (final Genotype gt : retainedMQ.getGenotypes()) {
                Assert.assertEquals(projectedBoth.getGenotype(gt.getSampleName()).getAlleles(), gt.getAlleles());
            }
            writer.add(projectedBoth);
            writer.add(retainedMQ);
            for (final var scenario : List.of(Map.entry(partial, 45), Map.entry(full, 53))) {
                final VariantContext result = engine.callRegion(locus, List.of(scenario.getKey(), child), atChild, features,
                        merger, false, 0, 0, 0, true);
                Assert.assertEquals(result.getAttributeAsInt(VCFConstants.DEPTH_KEY, -1), scenario.getValue().intValue());
                Assert.assertEquals(result.getGenotype("spanning").getAlleles(), List.of(Allele.REF_T, Allele.REF_T));
                Assert.assertEquals(result.getGenotype("spanning").getDP(), 5);
                Assert.assertEquals(result.getGenotype("synthetic").getDP(), 40);
                Assert.assertEquals(result.getAttributeAsInt(VCFConstants.ALLELE_NUMBER_KEY, -1), 4);
                Assert.assertEquals(new HashSet<>(result.getGenotype("synthetic").getAlleles()), Set.of(Allele.SPAN_DEL, Allele.create("G")));
                writer.add(result);
            }
            final Genotype gq90 = new GenotypeBuilder(child.getGenotype("synthetic"))
                    .GQ(90).PL(new int[]{100, 90, 90, 90, 0, 90, 200, 200, 200, 200}).make();
            final VariantContext markedGq = new VariantContextBuilder(child)
                    .genotypes(gq90, new GenotypeBuilder("spanning").GQ(70).make())
                    .attribute(GATKVCFConstants.GQ_MEAN_KEY, 80.0).attribute(GATKVCFConstants.GQ_STDEV_KEY, 14.14).make();
            writer.add(engine.callRegion(locus, List.of(full, full, markedGq), atChild, features, merger, false, 0, 0, 0, true));
        }
        final List<VariantContext> indexed = new ArrayList<>();
        try (final VCFFileReader reader = new VCFFileReader(output, true);
             final var query = reader.query("fabricated", 65, 65)) {
            query.forEachRemaining(indexed::add);
        }
        VariantContextTestUtils.assertEqualVariants(indexed, VariantContextTestUtils.getVariantContexts(output));
        final VariantContext writtenGq = indexed.get(4);
        Assert.assertEquals(writtenGq.getGenotype("synthetic").getGQ(), 90);
        Assert.assertTrue(writtenGq.getGenotype("spanning").isNoCall());
        Assert.assertEquals(writtenGq.getAttributeAsString(GATKVCFConstants.GQ_MEAN_KEY, ""), "90.00");
        Assert.assertFalse(writtenGq.hasAttribute(GATKVCFConstants.GQ_STDEV_KEY), "Projected-out genotype contributed to the written GQ standard deviation");
        final VariantContext writtenProjected = indexed.get(0);
        final VariantContext writtenControl = indexed.get(1);
        Assert.assertFalse(writtenProjected.hasAttribute(rawStrand) || writtenProjected.hasAttribute(asFs) || writtenProjected.hasAttribute(asSor));
        Assert.assertTrue(writtenControl.hasAttribute(asFs) && writtenControl.hasAttribute(asSor));
        Assert.assertEquals(writtenProjected.getAttributeAsInt("DP", -1), 45);
        Assert.assertEquals(writtenControl.getAttributeAsInt("DP", -1), 45);
        siteSummaries.forEach((key, values) -> {
            Assert.assertFalse(writtenProjected.hasAttribute(key), key);
            Assert.assertEquals(writtenControl.getAttributeAsDouble(key, Double.NaN), values.get(0), 0.0001, key);
        });
        additionalSummaries.keySet().forEach(key -> Assert.assertFalse(writtenProjected.hasAttribute(key), key));
        Assert.assertFalse(writtenProjected.hasAttribute(inbreeding) || writtenProjected.hasAttribute(asInbreeding));
        Assert.assertEquals(writtenControl.getAttributeAsInt(GATKVCFConstants.N_COUNT_KEY, -1), 4);
        Assert.assertEquals(writtenControl.getAttributeAsDouble(GATKVCFConstants.HAPLOTYPE_SCORE_KEY, -1), 2.0);
        Assert.assertEquals(writtenControl.getAttributeAsStringList(GATKVCFConstants.RAW_GENOTYPE_COUNT_KEY, ""), List.of(".", "1", "0"));
        Assert.assertEquals(writtenControl.getAttributeAsInt(GATKVCFConstants.VARIANT_DEPTH_KEY, -1), 40);
        Assert.assertEquals(writtenControl.getAttributeAsInt(GATKVCFConstants.RAW_QUAL_APPROX_KEY, -1), 80);
        Assert.assertEquals(writtenProjected.getAttributeAsDouble("QD", -1), writtenProjected.getPhredScaledQual() / 40, 0.0051);
        for (final String key : List.of("QD", "ExcessHet")) {
            Assert.assertTrue(writtenControl.hasAttribute(key), key);
            Assert.assertEquals(writtenProjected.getAttribute(key), writtenControl.getAttribute(key), key);
        }
        final int controlG = writtenControl.getAlleleIndex(Allele.create("G")) - 1;
        final int controlStar = writtenControl.getAlleleIndex(Allele.SPAN_DEL) - 1;
        for (final AS_RankSumTest rankSum : rankSums) {
            final String key = rankSum.getKeyNames().get(0);
            Assert.assertFalse(writtenProjected.hasAttribute(rankSum.getPrimaryRawKey()) || writtenProjected.hasAttribute(key), key);
            final List<Double> values = writtenControl.getAttributeAsDoubleList(key, Double.NaN);
            Assert.assertEquals(values.get(controlG).doubleValue(), 0.0, key);
            Assert.assertEquals(values.get(controlStar).doubleValue(), -1.0, key);
        }
        Assert.assertTrue(writtenControl.hasAttribute(asQd));
        for (final Allele allele : writtenControl.getAlternateAlleles()) {
            final double controlQd = writtenControl.getAttributeAsDoubleList(asQd, -1).get(writtenControl.getAlleleIndex(allele) - 1);
            final double projectedQd = writtenProjected.getAttributeAsDoubleList(asQd, -1).get(writtenProjected.getAlleleIndex(allele) - 1);
            Assert.assertEquals(projectedQd, controlQd, 0.0001);
        }
        for (final Genotype gt : writtenControl.getGenotypes()) {
            final Genotype projectedGT = writtenProjected.getGenotype(gt.getSampleName());
            Assert.assertEquals(projectedGT.getAlleles(), gt.getAlleles());
            for (final Allele first : writtenControl.getAlleles()) {
                final int i = writtenControl.getAlleleIndex(first);
                final int projectedI = writtenProjected.getAlleleIndex(first);
                Assert.assertEquals(projectedGT.getAD()[projectedI], gt.getAD()[i]);
                for (final Allele second : writtenControl.getAlleles()) {
                    final int j = writtenControl.getAlleleIndex(second);
                    final int projectedJ = writtenProjected.getAlleleIndex(second);
                    Assert.assertEquals(projectedGT.getPL()[GenotypeLikelihoods.calculatePLindex(projectedI, projectedJ)],
                            gt.getPL()[GenotypeLikelihoods.calculatePLindex(i, j)]);
                }
            }
        }
    }

    @DataProvider
    public Object[][] unsupportedDeletionLocations() {
        return new Object[][]{{"fabricated", 68}, {"other", 65}};
    }

    @Test(dataProvider = "unsupportedDeletionLocations")
    public void testSpanningDeletionHistoryRespectsLocation(final String contig, final int position)
            throws IOException {
        final List<VariantContext> calls = genotypeForcedSpanningDeletion(contig + ":" + position, contig, position, true);
        assertEmittedDeletionParent(calls);
        assertUnresolvedSpanningDeletion(calls, contig, position, true);
    }

    @Test
    public void testIndependentlySupportedCallSurvivesDeletionExpiry() throws IOException {
        final String fixture = Files.readString(getTestFile("forced-spanning-deletion.g.vcf").toPath())
                .replace("fabricated\t65\tchild\tT", "fabricated\t68\tchild\tA")
                .replace("100,80,80,80,0,80", "90,0,90,120,120,120");
        final File input = createTempFile("independentCallAfterDeletionExpiry", ".g.vcf");
        Files.writeString(input.toPath(), fixture);
        for (final String forcedInterval : Arrays.asList(null, "fabricated:68-68")) {
            final List<VariantContext> calls = genotypeForcedSpanningDeletion(input, forcedInterval, "fabricated", 68);
            assertEmittedDeletionParent(calls);
            assertSpanningDeletionChild(calls, "fabricated", 68, List.of("A", "G"));
            final VariantContext child = calls.stream().filter(vc -> vc.getStart() == 68).findFirst().orElseThrow();
            Assert.assertEquals(child.getGenotype(0).getPL(), new int[]{90, 0, 90});
            Assert.assertEquals(child.getAlternateAlleles(), List.of(Allele.create("G")));
            Assert.assertEquals(child.getGenotype(0).getAD(), new int[]{0, 20});
        }
    }

    @DataProvider
    public Object[][] paddedSpanningDeletionModes() {
        return new Object[][]{{true, null}, {true, "fabricated:65-65"}, {false, null}, {false, "fabricated:65-65"}};
    }

    @Test(dataProvider = "paddedSpanningDeletionModes")
    public void testPaddedSpanningDeletionDoesNotExtendHistory(final boolean padded, final String forcedInterval) throws IOException {
        final File input = createTempFile("paddedSpanningDeletion", ".g.vcf");
        final File paddedFixture = getTestFile("forced-padded-spanning-deletion.g.vcf");
        if (padded) {
            Files.copy(paddedFixture.toPath(), input.toPath(), StandardCopyOption.REPLACE_EXISTING);
        } else {
            final String downstream = Files.readAllLines(paddedFixture.toPath()).stream()
                    .filter(row -> row.startsWith("fabricated\t69\t")).findFirst().orElseThrow();
            Files.writeString(input.toPath(), Files.readString(getTestFile("forced-spanning-deletion.g.vcf").toPath())
                    + downstream + "\n");
        }
        final List<VariantContext> inputCalls = VariantContextTestUtils.getVariantContexts(input);
        if (padded) {
            final VariantContext paddedChild = inputCalls.stream().filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
            Assert.assertEquals(paddedChild.getReference(), Allele.create("TCCAAA", true));
            Assert.assertEquals(paddedChild.getAlternateAlleles(),
                    List.of(Allele.create("GCCAAA"), Allele.create("T"), Allele.SPAN_DEL, Allele.NON_REF_ALLELE));
        }
        assertSpanningDeletionChild(inputCalls, "fabricated", 65, List.of("*", padded ? "GCCAAA" : "G"));
        assertSpanningDeletionChild(inputCalls, "fabricated", 69, List.of("*", "G"));
        final List<VariantContext> calls = genotypeForcedSpanningDeletion(input, forcedInterval, "fabricated", 69);
        assertEmittedDeletionParent(calls);
        assertSpanningDeletionChild(calls, "fabricated", 65, List.of("*", "G"));
        assertUnresolvedSpanningDeletion(calls, "fabricated", 69, false);
    }

    @DataProvider
    public Object[][] concreteDeletionModes() {
        return new Object[][]{
                {"ACGTAC\tACGC", "ACGTA", "ACG", Set.of(68, 69), null},
                {"ACGTAC\tACGC", "ACGTA", "ACG", Set.of(68, 69), "fabricated:65-65"},
                {"ACGTAC\tACGC", "ACGTA", "ACG", Set.of(68, 69), "fabricated:66-69"},
                {"ACGTAC\tACGA", "ACGTAC", "ACGA", Set.of(66, 67), null},
                {"ACGTAC\tACGA", "ACGTAC", "ACGA", Set.of(66, 67), "fabricated:65-65"},
                {"ACGTAC\tACGA", "ACGTAC", "ACGA", Set.of(66, 67), "fabricated:66-67"},
                {"ACGTAC\tAG", "ACGTAC", "AG", Set.of(66, 67, 68, 69), null},
                {"ACGTAC\tAG", "ACGTAC", "AG", Set.of(66, 67, 68, 69), "fabricated:65-65"},
                {"ACGTAC\tAG", "ACGTAC", "AG", Set.of(66, 67, 68, 69), "fabricated:66-69"},
                {"ACG\tT", "ACG", "T", Set.of(66, 67), null},
                {"ACG\tT", "ACG", "T", Set.of(66, 67), "fabricated:65-67"},
                {"ACG\tT", "ACG", "T", Set.of(66, 67), "fabricated:65-65"},
                {"ACG\tT", "ACG", "T", Set.of(66, 67), "fabricated:66-67"},
                {"ACG\tG", "ACG", "G", Set.of(66, 67), null},
                {"ACG\tG", "ACG", "G", Set.of(66, 67), "fabricated:65-65"},
                {"ACG\tG", "ACG", "G", Set.of(66, 67), "fabricated:66-67"},
                {"ACGTAC\tTTAC", "ACG", "T", Set.of(66, 67), null},
                {"ACGTAC\tTTAC", "ACG", "T", Set.of(66, 67), "fabricated:65-65"},
                {"ACGTAC\tTTAC", "ACG", "T", Set.of(66, 67), "fabricated:66-67"},
                {"ACGTAC\tGTAC", "ACG", "G", Set.of(66, 67), null},
                {"ACGTAC\tGTAC", "ACG", "G", Set.of(66, 67), "fabricated:65-65"},
                {"ACGTAC\tGTAC", "ACG", "G", Set.of(66, 67), "fabricated:66-67"}
        };
    }

    @Test(dataProvider = "concreteDeletionModes")
    public void testConcreteDeletionSupportsOnlyDeletedBases(final String inputParentAlleles, final String outputRef,
                                                              final String outputAlt, final Set<Integer> deletedSites,
                                                              final String forcedInterval) throws IOException {
        final File input = createTempFile("concreteDeletion", ".g.vcf");
        final String fixture = Files.readString(getTestFile("forced-concrete-deletion.g.vcf").toPath());
        Files.writeString(input.toPath(), fixture.replace("ACGTAC\tACGC,", inputParentAlleles + ","));
        final File reference = createTempFile("concreteDeletion", ".fa");
        try (final var fasta = new FastaReferenceWriterBuilder().setFastaFile(reference.toPath())
                .setMakeFaiOutput(true).setMakeDictOutput(true).build()) {
            fasta.appendSequence("fabricated", "", ("A".repeat(64) + "ACGTAC" + "A".repeat(50)).getBytes(StandardCharsets.US_ASCII));
        }
        final ArgumentsBuilder args = new ArgumentsBuilder().addReference(reference)
                .addInterval(new SimpleInterval("fabricated", 64, 70));
        if (forcedInterval != null) {
            args.add(GenotypeGVCFs.FORCE_OUTPUT_INTERVALS_NAME, forcedInterval);
        }
        final List<VariantContext> calls = runIndexedSpanningDeletion(input, args, "fabricated");
        final VariantContext parent = calls.stream().filter(vc -> vc.getStart() == 65).findFirst().orElseThrow();
        Assert.assertEquals(parent.getReference(), Allele.create(outputRef, true));
        assertSpanningDeletionChild(calls, "fabricated", 65,
                Stream.of(outputRef, outputAlt).sorted().collect(Collectors.toList()));
        for (int position = 66; position <= 70; position++) {
            final String ref = "CGTAC".substring(position - 66, position - 65);
            final String alt = ref.equals("G") ? "A" : "G";
            if (deletedSites.contains(position)) {
                assertSpanningDeletionChild(calls, "fabricated", position, List.of("*", alt));
            } else {
                final boolean forced = forcedInterval != null
                        && new SimpleInterval(forcedInterval).contains(new SimpleInterval("fabricated", position, position));
                assertUnresolvedSpanningDeletion(calls, "fabricated", position, forced);
            }
        }
    }

    @DataProvider
    public Object[][] endsInSpanningDeletionModes() {
        return new Object[][]{{65, null}, {65, "fabricated:65-65"}, {67, null}, {67, "fabricated:65-65"}};
    }

    @Test(dataProvider = "endsInSpanningDeletionModes")
    public void testEndsInCanOmitParentOfSupportedSpanningDeletion(final int intervalEnd, final String forcedInterval)
            throws IOException {
        final File input = createTempFile("endsInSpanningDeletion", ".g.vcf");
        Files.copy(getTestFile("forced-spanning-deletion.g.vcf").toPath(), input.toPath(), StandardCopyOption.REPLACE_EXISTING);
        final ArgumentsBuilder args = new ArgumentsBuilder().addReference(forcedSpanningDeletionReference("fabricated"))
                .addInterval(new SimpleInterval("fabricated", 40, intervalEnd))
                .add(StandardArgumentDefinitions.VARIANT_OUTPUT_INTERVAL_FILTERING_MODE_LONG_NAME,
                        IntervalFilteringVcfWriter.Mode.ENDS_IN);
        if (forcedInterval != null) {
            args.add(GenotypeGVCFs.FORCE_OUTPUT_INTERVALS_NAME, forcedInterval);
        }
        final List<VariantContext> calls = runIndexedSpanningDeletion(input, args, "fabricated");
        if (intervalEnd == 65) {
            Assert.assertFalse(calls.stream().anyMatch(vc -> vc.getStart() == 61), "The parent ends outside the output interval");
        } else {
            assertEmittedDeletionParent(calls);
        }
        assertSpanningDeletionChild(calls, "fabricated", 65, List.of("*", "G"));
    }

    private List<VariantContext> genotypeForcedSpanningDeletion(final String forcedInterval, final String childContig,
                                                                final int childPosition, final boolean emitParent) throws IOException {
        String fixture = Files.readString(getTestFile("forced-spanning-deletion.g.vcf").toPath());
        if (!emitParent) {
            fixture = fixture.replace("0/1:44,44,0:88:70:70,0,80,200,200,200", "0/0:88,0,0:88:70:0,70,80,200,200,200");
        }
        if (!childContig.equals("fabricated")) {
            fixture = fixture.replace("#CHROM", "##contig=<ID=" + childContig + ",length=120>\n#CHROM")
                    .replace("fabricated\t65\tchild\tT", childContig + "\t65\tchild\tT");
        } else if (childPosition != 65) {
            fixture = fixture.replace("fabricated\t65\tchild\tT", "fabricated\t" + childPosition + "\tchild\tA");
        }
        final File input = createTempFile("forcedSpanningDeletion", ".g.vcf");
        Files.writeString(input.toPath(), fixture);
        assertSpanningDeletionChild(VariantContextTestUtils.getVariantContexts(input), childContig, childPosition, List.of("*", "G"));
        return genotypeForcedSpanningDeletion(input, forcedInterval, childContig, childPosition);
    }

    private List<VariantContext> genotypeForcedSpanningDeletion(final File input, final String forcedInterval,
                                                                final String childContig, final int childPosition) throws IOException {
        final ArgumentsBuilder args = new ArgumentsBuilder().addReference(forcedSpanningDeletionReference(childContig))
                .addInterval(new SimpleInterval("fabricated", 40, 70));
        if (!childContig.equals("fabricated")) {
            args.addInterval(new SimpleInterval(childContig, childPosition, childPosition));
        }
        if (forcedInterval != null) {
            args.add(GenotypeGVCFs.FORCE_OUTPUT_INTERVALS_NAME, forcedInterval);
        }
        return runIndexedSpanningDeletion(input, args, childContig);
    }

    private List<VariantContext> runIndexedSpanningDeletion(final File input, final ArgumentsBuilder args,
                                                            final String childContig) {
        runCommandLine(new ArgumentsBuilder().addInput(input).getArgsList(), "IndexFeatureFile");
        final File output = createTempFile("forcedSpanningDeletion", ".vcf");
        runCommandLine(args.addVCF(input).addOutput(output));
        final List<VariantContext> sequential = VariantContextTestUtils.getVariantContexts(output);
        final List<VariantContext> indexed = new ArrayList<>();
        try (final VCFFileReader reader = new VCFFileReader(output, true)) {
            try (final var query = reader.query("fabricated", 1, 120)) {
                query.forEachRemaining(indexed::add);
            }
            if (!childContig.equals("fabricated")) {
                try (final var query = reader.query(childContig, 1, 120)) {
                    query.forEachRemaining(indexed::add);
                }
            }
        }
        VariantContextTestUtils.assertEqualVariants(indexed, sequential);
        return sequential;
    }

    private static void assertEmittedDeletionParent(final List<VariantContext> calls) {
        final VariantContext parent = calls.stream().filter(vc -> vc.getContig().equals("fabricated") && vc.getStart() == 61)
                .findFirst().orElseThrow();
        Assert.assertEquals(parent.getEnd(), 67);
        Assert.assertEquals(parent.getGenotype(0).getAlleles().stream().map(Allele::getDisplayString).sorted()
                .collect(Collectors.toList()), List.of("G", "GAAGTCC"));
    }

    private static void assertSpanningDeletionChild(final List<VariantContext> calls, final String contig,
                                                    final int position, final List<String> expectedAlleles) {
        final VariantContext child = calls.stream().filter(vc -> vc.getContig().equals(contig) && vc.getStart() == position)
                .findFirst().orElseThrow();
        Assert.assertEquals(child.getGenotype(0).getAlleles().stream().map(Allele::getDisplayString).sorted()
                .collect(Collectors.toList()), expectedAlleles, "Decoded diploid genotype at " + contig + ":" + position);
        Assert.assertEquals(child.getAlternateAlleles().contains(Allele.SPAN_DEL), expectedAlleles.contains("*"));
    }

    private static void assertUnresolvedSpanningDeletion(final List<VariantContext> calls, final String contig,
                                                         final int position, final boolean forced) {
        final Optional<VariantContext> atLocus = calls.stream().filter(vc -> vc.getContig().equals(contig)
                && vc.getStart() == position).findFirst();
        Assert.assertEquals(atLocus.isPresent(), forced, contig + ":" + position);
        if (forced) {
            final VariantContext child = atLocus.orElseThrow();
            Assert.assertFalse(child.getAlternateAlleles().contains(Allele.SPAN_DEL));
            Assert.assertTrue(child.getGenotype(0).isNoCall());
            Assert.assertFalse(child.getGenotype(0).hasPL());
            Assert.assertEquals(child.getAttributeAsInt(VCFConstants.ALLELE_NUMBER_KEY, -1), 0);
        }
    }

    @DataProvider
    public Object[][] forcedOutputDepthCases() {
        return new Object[][]{
                {"forced-depth-single-sample.g.vcf", 88},
                {"forced-depth-two-samples.g.vcf", 111}
        };
    }

    @Test(dataProvider = "forcedOutputDepthCases")
    public void testForcedOutputKeepsOverlapDepthForTheRightSamples(final String fixture, final int mixedDepth) throws IOException {
        final File reference = forcedSpanningDeletionReference("fabricated");
        final File input = createTempFile("forcedOutputDepth", ".g.vcf");
        Files.copy(getTestFile(fixture).toPath(), input.toPath(), StandardCopyOption.REPLACE_EXISTING);
        runCommandLine(new ArgumentsBuilder().addInput(input).getArgsList(), "IndexFeatureFile");

        final File ordinary = createTempFile("ordinaryDepth", ".vcf");
        final File mixed = createTempFile("mixedDepth", ".vcf");
        for (final File output : List.of(ordinary, mixed)) {
            final ArgumentsBuilder args = new ArgumentsBuilder().addVCF(input).addReference(reference)
                    .addOutput(output).addInterval(new SimpleInterval("fabricated", 40, 70))
                    .add(CombineGVCFs.SOMATIC_INPUT_LONG_NAME, true);
            if (output.equals(mixed)) {
                args.add(GenotypeGVCFs.FORCE_OUTPUT_INTERVALS_NAME, "fabricated:45-45");
            }
            runCommandLine(args);
        }
        final Map<Integer, VariantContext> ordinaryCalls = VariantContextTestUtils.getVariantContexts(ordinary).stream()
                .collect(Collectors.toMap(VariantContext::getStart, vc -> vc));
        final Map<Integer, VariantContext> mixedCalls = VariantContextTestUtils.getVariantContexts(mixed).stream()
                .collect(Collectors.toMap(VariantContext::getStart, vc -> vc));
        Assert.assertFalse(ordinaryCalls.containsKey(45));
        Assert.assertNotNull(mixedCalls.get(45), "The forced site must be emitted from the spanning reference block");
        Assert.assertEquals(mixedCalls.get(45).getAlleles(), List.of(Allele.REF_A));

        final VariantContext ordinaryChild = ordinaryCalls.get(65);
        final VariantContext mixedChild = mixedCalls.get(65);
        Assert.assertEquals(ordinaryChild.getAttributeAsInt(VCFConstants.DEPTH_KEY, -1), 88);
        Assert.assertEquals(mixedChild.getAttributeAsInt(VCFConstants.DEPTH_KEY, -1), mixedDepth,
                "Site depth at the overlapping child");
        Assert.assertEquals(ordinaryChild.getGenotype("synthetic").getDP(), 40);
        Assert.assertEquals(mixedChild.getGenotype("synthetic").getDP(), 40);
        Assert.assertTrue(mixedChild.getGenotype("synthetic").isPhased());
        Assert.assertEquals(mixedChild.getGenotype("synthetic").getExtendedAttribute("PGT"), "0|1");
        Assert.assertEquals(mixedChild.getGenotype("synthetic").getAlleles(),
                List.of(mixedChild.getReference(), Allele.create("G")));
        if (ordinaryChild.getNSamples() == 1) {
            Assert.assertEquals(mixedChild.getGenotype("synthetic").getAlleles(),
                    ordinaryChild.getGenotype("synthetic").getAlleles(), "Decoded GT order");
            final List<String> ordinaryRows = Files.readAllLines(ordinary.toPath()).stream()
                    .filter(line -> !line.startsWith("#")).collect(Collectors.toList());
            final List<String> sharedMixedRows = Files.readAllLines(mixed.toPath()).stream()
                    .filter(line -> !line.startsWith("#") && !line.startsWith("fabricated\t45\t"))
                    .collect(Collectors.toList());
            Assert.assertEquals(sharedMixedRows, ordinaryRows, "Shared VCF rows, including phase tags");
        }
    }

    @Test
    public void testForcedOutputWithMultipleExactStarts() throws IOException {
        final List<String> rows = new ArrayList<>(Files.readAllLines(getTestFile("forced-depth-single-sample.g.vcf").toPath()));
        final String childPrefix = "fabricated\t65\t";
        final String originalChild = rows.remove(rows.size() - 1);
        rows.add(rows.size() - 1, "fabricated\t41\t.\tA\t<NON_REF>\t.\t.\tEND=54;DP=11"
                + "\tGT:AD:AF:DP:TLOD\t0/0:11,0:0:11:-2");
        rows.add(originalChild.replace(childPrefix + ".\t", childPrefix + "first\t"));
        rows.add(originalChild.replace(childPrefix + ".\t", childPrefix + "second\t"));
        final File input = createTempFile("multipleExactStarts", ".g.vcf");
        Files.write(input.toPath(), rows);
        runCommandLine(new ArgumentsBuilder().addInput(input).getArgsList(), "IndexFeatureFile");

        final File reference = forcedSpanningDeletionReference("fabricated");
        final File mixed = createTempFile("multipleExactStarts", ".vcf");
        runCommandLine(new ArgumentsBuilder().addVCF(input).addReference(reference).addOutput(mixed)
                .addInterval(new SimpleInterval("fabricated", 40, 70)).add(CombineGVCFs.SOMATIC_INPUT_LONG_NAME, true)
                .add(GenotypeGVCFs.FORCE_OUTPUT_INTERVALS_NAME, "fabricated:45-45"));
        final Map<Integer, VariantContext> calls = VariantContextTestUtils.getVariantContexts(mixed).stream()
                .collect(Collectors.toMap(VariantContext::getStart, vc -> vc));
        Assert.assertEquals(calls.get(45).getAttributeAsInt(VCFConstants.DEPTH_KEY, -1), 99,
                "When there is no exact start, both spanning reference blocks must reach the merger");
        final VariantContext child = calls.get(65);
        Assert.assertEquals(child.getAttributeAsInt(VCFConstants.DEPTH_KEY, -1), 264,
                "Both exact starts and the spanning record must reach the merger");
        Assert.assertEquals(child.getID(), "first,second", "The merger must see both exact starts in input order");

        final GATKException duplicateStart = Assert.expectThrows(GATKException.class, () ->
                runCommandLine(new ArgumentsBuilder().addVCF(input).addReference(reference)
                        .addOutput(createTempFile("allSitesMultipleExactStarts", ".vcf"))
                        .addInterval(new SimpleInterval("fabricated", 40, 70)).add(CombineGVCFs.SOMATIC_INPUT_LONG_NAME, true)
                        .add(GenotypeGVCFs.ALL_SITES_LONG_NAME, true)));
        Assert.assertTrue(duplicateStart.getCause().getMessage()
                .contains("Variant input contains more than one variant starting at location: fabricated:65"));
    }

    private File forcedSpanningDeletionReference(final String childContig) throws IOException {
        final File reference = createTempFile("forcedOutputDepth", ".fa");
        final byte[] bases = ("A".repeat(60) + "GAAGTCC" + "A".repeat(53)).getBytes(StandardCharsets.US_ASCII);
        try (final var writer = new FastaReferenceWriterBuilder().setFastaFile(reference.toPath())
                .setMakeFaiOutput(true).setMakeDictOutput(true).build()) {
            writer.appendSequence("fabricated", "", bases);
            if (!childContig.equals("fabricated")) {
                writer.appendSequence(childContig, "", bases);
            }
        }
        return reference;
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
        final Genotype withoutCoveringDeletion = vc1.getGenotype("SRS350865");
        Assert.assertEquals(withoutCoveringDeletion.getAlleles(), List.of(vc1.getReference(), Allele.NO_CALL));
        Assert.assertFalse(withoutCoveringDeletion.hasPL() || withoutCoveringDeletion.hasGQ());
        Assert.assertEquals(vc1.getAttributeAsInt(VCFConstants.ALLELE_NUMBER_KEY, 0), 299);
        Assert.assertEquals(vc1.getPhredScaledQual(), 85796.84, 0.001);
        Assert.assertEquals(vc1.getAttributeAsIntList(GATKVCFConstants.MLE_ALLELE_COUNT_KEY, -1), List.of(202, 1, 2));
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
}
