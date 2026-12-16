package org.broadinstitute.hellbender.tools.walkers.validation;

import htsjdk.samtools.metrics.MetricBase;
import htsjdk.samtools.metrics.MetricsFile;
import htsjdk.tribble.util.ParsingUtils;
import htsjdk.variant.variantcontext.Allele;
import htsjdk.variant.variantcontext.Genotype;
import htsjdk.variant.variantcontext.GenotypeBuilder;
import htsjdk.variant.variantcontext.GenotypeType;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.vcf.VCFHeader;
import htsjdk.variant.vcf.VCFConstants;
import htsjdk.variant.vcf.VCFUtils;
import org.apache.commons.collections4.Predicate;
import org.broadinstitute.barclay.argparser.Argument;
import org.broadinstitute.barclay.argparser.CommandLineException;
import org.broadinstitute.barclay.argparser.CommandLineProgramProperties;
import org.broadinstitute.barclay.help.DocumentedFeature;
import org.broadinstitute.hellbender.cmdline.StandardArgumentDefinitions;
import org.broadinstitute.hellbender.engine.AbstractConcordanceWalker;
import org.broadinstitute.hellbender.engine.FeatureContext;
import org.broadinstitute.hellbender.engine.FeatureInput;
import org.broadinstitute.hellbender.engine.GATKPath;
import org.broadinstitute.hellbender.engine.ReadsContext;
import org.broadinstitute.hellbender.engine.ReferenceContext;
import org.broadinstitute.hellbender.engine.filters.VariantFilter;
import org.broadinstitute.hellbender.engine.filters.VariantFilterLibrary;
import org.broadinstitute.hellbender.engine.filters.VariantIDsVariantFilter;
import org.broadinstitute.hellbender.exceptions.GATKException;
import org.broadinstitute.hellbender.exceptions.UserException;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.variant.VariantContextGetters;
import picard.cmdline.programgroups.VariantEvaluationProgramGroup;

import java.io.IOException;
import java.io.OutputStreamWriter;
import java.io.Writer;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.stream.Collectors;

/**
 * Evaluate genotyping accuracy against truth.  Both truth and eval vcfs may be single or multi-sample.  Produces two output files:
 * <ol>
 *     <li>Pearson correlations as a function of alt allele frequency.  Sites are binned by alt allele fraction.  Pearson's r is calculated between the genotypes (or other specified annotation) in the truth and eval data, for each bin.</li>
 *     <li>Accuracy metrics.  True positives, false positive, true negatives, and false negatives are counted for each sample, and recall, precision, and accuracy are calculated.  These are not stratified by alt allele frequency.</li>
 * </ol>
 * All results are stratified by sample and SNP or INDEL.
 *
 * <h3>Usage examples</h3>
 *
 * <h4>Sub-population allele frequencies for sample1 are given by --af-annotations.</h4>
 * <pre>
 *     gatk EvaluateGenotypingPerformance
 *          -eval eval.vcf
 *          -truth truth.vcf
 *          --af-annotations sample1:af1
 *          -O output.correlations.tsv
 *          -OA output.accuracy.tsv
 *          --output-accuracy-af output.accuracy_af.tsv
 * </pre>
 *
 * <h4>Individuals from different subpopulations should have different annotations containing the sub-population allele frequencies for their ethnicity.</h4>
 * <pre>
 *     gatk EvaluateGenotypingPerformance
 *          -eval eval.vcf
 *          -truth truth.vcf
 *          --af-annotations sample1:af1
 *          --af-annotations sample2:af2
 *          -O output.correlations.tsv
 *          -OA output.accuracy.tsv
 *          --output-accuracy-af output.accuracy_af.tsv
 * </pre>
 *
 * <h4>If sample names in eval and truth differ, they can be mapped to one another using --sample-map.</h4>
 * <pre>
 *     gatk EvaluateGenotypingPerformance
 *          -eval eval.vcf
 *          -truth truth.vcf
 *          --af-annotations sample1_eval:af1
 *          --af-annotations sample2_eval:af2
 *          --sample-map sample1_eval:sample1_truth
 *          --sample-map sample2_eval:sample2_truth
 *          -O output.correlations.tsv
 *          -OA output.accuracy.tsv
 *          --output-accuracy-af output.accuracy_af.tsv
 * </pre>
 *
 * <h4>If sample names differ, and both truth and eval contain only a single sample, comparison can be forced between the individual samples regardless of name using --force-compare-single-sample</h4>
 *  <pre>
 *     gatk EvaluateGenotypingPerformance
 *          -eval eval.vcf
 *          -truth truth.vcf
 *          --af-annotations sample1:af1
 *          --force-compare-single-sample
 *          -O output.correlations.tsv
 *          -OA output.accuracy.tsv
 *          --output-accuracy-af output.accuracy_af.tsv
 * </pre>
 *
 * <h4>Allele fractions can be given in a resource vcf instead of the eval vcf using --resource.</h4>
 *  <pre>
 *     gatk EvaluateGenotypingPerformance
 *          -eval eval.vcf
 *          -truth truth.vcf
 *          --af-annotations sample1:af1
 *          --resource af_resource.vcf
 *          -O output.correlations.tsv
 *          -OA output.accuracy.tsv
 *          --output-accuracy-af output.accuracy_af.tsv
 * </pre>
 */
@CommandLineProgramProperties(
        summary = EvaluateGenotypingPerformance.USAGE_SUMMARY,
        oneLineSummary = EvaluateGenotypingPerformance.USAGE_ONE_LINE_SUMMARY,
        programGroup = VariantEvaluationProgramGroup.class
)
@DocumentedFeature
public class EvaluateGenotypingPerformance extends AbstractConcordanceWalker {
    final static String USAGE_SUMMARY = "Evaluate genotyping in a (potentially multisample) vcf against truth genotypes.  This is intended generally for imputed data, where we are evaluating genotype accuracy, not full variant calling accuracy." +
            " Outputs are a table of Pearson correlations vs allele frequency, and well as a table of sensitivity, precision, and accuracy.  Note that this tool evaluates only genotyping accuracy.  That is, if a variant is called in the truth" +
            " but there is no corresponding record in the evaluation vcf, there is no contribution to the result.  If, however, there is a corresponding record in the evaluation vcf, which is genotyped as a hom-ref, while the truth has " +
            "a het, this site would be counted as a false negative.  This is generally useful for evaluating array or imputed data, where the objective is to genotype known sites, but is generally not desirable for sequencing variant calling.";
    final static String USAGE_ONE_LINE_SUMMARY = "Evaluate genotyping in a (potentially multisample) vcf against truth genotypes.";

    /**
     * A resource file from which to extract alt allele frequencies.  If not included, then allele frequencies should be annotated in the vcf being evaluated.
     */
    @Argument(fullName= StandardArgumentDefinitions.RESOURCE_LONG_NAME, doc="External resource VCF file containing alt allele frequencies.", optional=true)
    private FeatureInput<VariantContext> af_resource;

    /**
     * A resource file from which to extract alt allele counts in the reference panel.
     */
    @Argument(fullName = "ac-resource", doc="External resource VCF file containing alt allele counts from reference panel.", optional=true)
    private FeatureInput<VariantContext> ac_resource;

    /**
     * max ac for accuracy stratification
     */
    @Argument(fullName = "max-ac-bin", optional = true, minValue = 1,
            doc = "Maximum reference panel alt allele count bin for AC-stratified accuracy. Sites with AC >= this value are grouped into the last bin.")
    private int maxACBin = 20;
    /**
     * List of IDs (or a .list file containing ids) to select. The tool will only select variants whose ID
     * field is present in this list of IDs. The matching is done by exact string matching. If a file, the file
     * name must end in ".list", and the expected file format is simply plain text with one ID per line.
     */
    @Argument(fullName="keep-ids", shortName="ids", doc="List of variant rsIDs to select", optional=true)
    private Set<String> rsIDsToKeep = new HashSet<>();

    /**
     * Genotype annotation to use for correlation calculation.  Annotation to use for calculating correlation between truth and eval data, instead of genotype.
     * If a genotype does not include this annotation, the the genotype call will be converted into a dosage (this is likely to happen if the truth does not include a dosage field).
     * Usually this will be "DS", if used.
     */
    @Argument(fullName="dosage-field", doc="Genotype annotation to use for correlation calculation. Generally this will be 'DS', if used.", optional=true)
    String dosageField = null;

    @Argument(
            doc = "Output file for correlation.",
            fullName = StandardArgumentDefinitions.OUTPUT_LONG_NAME,
            shortName = StandardArgumentDefinitions.OUTPUT_SHORT_NAME
    )
    private GATKPath outputFile = null;

    @Argument(
            doc = "Output file for accuracy.",
            fullName = "output-accuracy",
            shortName = "OA"
    )
    private GATKPath outputAccuracyFile = null;

    @Argument(
            doc = "Output file for accuracy by AF",
            fullName = "output-accuracy-af"
    )
    private GATKPath outputAccuracyAFFile = null;

    @Argument(
            doc = "Output file for accuracy by AC",
            fullName = "output-accuracy-ac",
            optional = true
    )
    private GATKPath outputAccuracyACFile = null;

    @Argument(
            doc = "Output file for GP calibration",
            fullName = "output-gp-calibration",
            optional = true
    )
    private GATKPath outputCalibrationFile = null;

    @Argument(
            fullName = "n-calibration-bins",
            optional = true,
            minValue = 1,
            doc = "Number of equally spaced genotype probability bins for GP calibration."
    )
    private int nCalibrationBins = 10;

    /**
     * List of strings specifying the annotations from which alt allele frequencies for each sample should be read.  Each string should be the sample name, and corresponding annotation, separated by a colon.
     */
    @Argument(
        fullName = "af-annotations",
        doc="List of mappings from sample name to corresponding annotation storing alt allele frequencies.  Mappings use colon as separator."
    )
    private List<String> afAnnotations = new ArrayList<>();

    /**
     * List of mappings between sample names in the evaluation vcf and in the truth vcf.  Corresponding sample names should be separated by colons.  If no mappings is passed for a particular sample, it is
     * assumed that the same sample name is also in the truth vcf.
     */
    @Argument(
            fullName = "sample-map",
            doc = "List of mappings between corresponding eval and truth sample names.  Mappings use colon as separator.",
            optional = true
    )
    private List<String> sampleMappings = new ArrayList<>();

    /**
     * Number of bins to bin sites by alt allele frequency for correlation calculation.  (nBins - 1) bins will be spaced equally in log space between firstBinRightEdge and 1.  The first bin will span 0 to firstBinRightEdge.
     */
    @Argument(
            fullName = "nbins",
            optional = true,
            doc = "Number of bins to bin sites by alt allele frequency for correlation calculation.",
            minValue = 1
    )
    int nBins = 14;

    @Argument(
            fullName = "first-bin-right-edge",
            optional = true,
            doc = "The right edge of the first bin for binning sites by alt allele frequency for correlation calculation.",
            minValue = Double.MIN_VALUE,
            maxValue = 1
    )
    double firstBinRightEdge = 0.0005;

    @Argument(
            fullName = "min-af-for-accuracy-metrics",
            optional = true,
            doc = "Minimum alt allele frequency to include a site in accuracy calculations. Sites with lower alt allele frequency are not included.",
            minValue = 0,
            maxValue = 1
    )
    double minAfForAccuracyMetrics = 0;

    @Argument(
            fullName = "allow-differing-ploidies",
            optional = true,
            doc = "Allow ploidy to differ at a site between truth and eval.  This should generally only occur if chromosome X is being treated differently in males.  If this option is true " +
                    "and different ploidies are found at a site, the genotypes are considered to agree if the set of observed alleles is the same in both the truth and eval."
    )
    boolean allowDifferingPloidy = false;

    @Argument(
            fullName = "force-compare-single-sample",
            optional = true,
            doc = "Compare single samples in truth and eval vcfs, regardless of sample names.  Both vcfs must contain only one sample, or else error will be thrown.  " +
                    "Cannot be used with --sample-map argument."
    )
    boolean forceCompareSingleSample = false;

    final List<List<AFCorrelationAggregator>> aggregators = new ArrayList<>();
    final List<AccuracyMetrics> snpMetrics = new ArrayList<>();
    final List<AccuracyMetrics> indelMetrics = new ArrayList<>();
    final List<List<AFAccuracyMetrics>> afSnpMetrics = new ArrayList<>();
    final List<List<AFAccuracyMetrics>> afIndelMetrics = new ArrayList<>();
    final List<List<ACAccuracyMetrics>> acSnpMetrics = new ArrayList<>();
    final List<List<ACAccuracyMetrics>> acIndelMetrics = new ArrayList<>();
    final Map<String, String> afAnnotationsMap = new HashMap<>();
    final Set<String> afAnnotationSet = new HashSet<>();
    final Map<String, String> sampleMap = new HashMap<>();
    final List<List<List<GPCalibrationMetrics>>> snpCalibrations = new ArrayList<>();
    final List<List<List<GPCalibrationMetrics>>> indelCalibrations = new ArrayList<>();

    /** genotype types corresponding to diploid GP values, in GP order.  Also the order of the per-bin calibration metrics. */
    static final List<GenotypeType> GP_GENOTYPE_TYPES = Collections.unmodifiableList(Arrays.asList(GenotypeType.HOM_REF, GenotypeType.HET, GenotypeType.HOM_VAR));
    /** genotype types corresponding to haploid GP values, in GP order */
    static final List<GenotypeType> HAPLOID_GP_GENOTYPE_TYPES = Collections.unmodifiableList(Arrays.asList(GenotypeType.HOM_REF, GenotypeType.HOM_VAR));
    @Override
    public void onTraversalStart() {
        if (forceCompareSingleSample && !sampleMappings.isEmpty()) {
             throw new GATKException("Cannot use --force-compare-single-sample and --sample-mappings arguments together");
         }

        final VCFHeader header = getEvalHeader();
        final VCFHeader truthHeader = getTruthHeader();
        final List<String> samples = header.getSampleNamesInOrder();
        final Set<String> truthSamples = new HashSet<>(truthHeader.getSampleNamesInOrder());
        loadMapping("af-annotations", afAnnotations, afAnnotationsMap);
        //create a set of the unique annotations that will need to be extracted for each site
        afAnnotationSet.addAll(afAnnotationsMap.values());

        if (!sampleMappings.isEmpty()) {
             loadMapping("sample-map", sampleMappings, sampleMap);
         }

        if (forceCompareSingleSample) {
            if (samples.size() != 1 || truthSamples.size() != 1) {
                throw new GATKException("When using --force-compare-single-sample buth eval and truth must contain only one sample.  Eval contains " + samples.size() + " samples" +
                        " and truth contains " + truthSamples.size() + " samples");
            }
            sampleMap.put(samples.get(0), truthSamples.iterator().next());
        }

        //initialize the pearson correlation aggregators and accuracy metrics for each sample

        for (final String sample : samples) {
            final String mappedSample = getMappedSample(sample);
            if ((!afAnnotationsMap.containsKey(sample) && !afAnnotationsMap.containsKey(mappedSample))) {
                //samples which are not included in the annotations map are ignored.
                logger.warn("Sample " + sample + " which maps to " + mappedSample + " does not have corresponding afAnnotation given.  " + sample + " will not be included in results.");
                continue;
            }

            if (!truthSamples.contains(mappedSample)) {
                //samples which are not matched to a sample in the truth vcf are ignored
                logger.warn("Sample " + sample + " maps to " + mappedSample + ", but " + mappedSample + " is not found in truth vcf.  " + sample + " will not be included in results.");
                continue;
            }
            //each sample has a list of correlation, snp & indel accuracy aggregators, one for each af bin
            final List<AFCorrelationAggregator> theseAggregators = new ArrayList<>();
            final List<AFAccuracyMetrics> theseSnpMetrics = new ArrayList<>();
            final List<AFAccuracyMetrics> theseIndelMetrics = new ArrayList<>();
            theseAggregators.add(new AFCorrelationAggregator(firstBinRightEdge / 2, sample));
            theseSnpMetrics.add(new AFAccuracyMetrics(firstBinRightEdge / 2, VariantContext.Type.SNP, sample));
            theseIndelMetrics.add(new AFAccuracyMetrics(firstBinRightEdge / 2, VariantContext.Type.INDEL, sample));
            for (int i = 1; i < nBins; i++) {
                //bins are spaced evenly in log space
                final double log10_bin_width = (-Math.log10(firstBinRightEdge)) / (double) (nBins - 1);
                final double logBinCenter = Math.log10(firstBinRightEdge) + (i - 0.5) * log10_bin_width;
                final double binCenter = Math.pow(10, logBinCenter);
                theseAggregators.add(new AFCorrelationAggregator(binCenter, sample));
                theseSnpMetrics.add(new AFAccuracyMetrics(binCenter, VariantContext.Type.SNP, sample));
                theseIndelMetrics.add(new AFAccuracyMetrics(binCenter, VariantContext.Type.INDEL, sample));
            }
            final List<ACAccuracyMetrics> theseACSnpMetrics = new ArrayList<>();
            final List<ACAccuracyMetrics> theseACIndelMetrics = new ArrayList<>();
            for (int i = 0; i < maxACBin; i++) {
                theseACSnpMetrics.add(new ACAccuracyMetrics(i+1, VariantContext.Type.SNP, sample));
                theseACIndelMetrics.add(new ACAccuracyMetrics(i+1, VariantContext.Type.INDEL, sample));
            }

            final List<List<GPCalibrationMetrics>> theseSnpGPCalibrationMetrics = new ArrayList<>();
            final List<List<GPCalibrationMetrics>> theseIndelGPCalibrationMetrics = new ArrayList<>();
            for (int i =0; i < nCalibrationBins; i++) {
                final List<GPCalibrationMetrics> thisBinSnpCalibrationMetrics = new ArrayList<>();
                final List<GPCalibrationMetrics> thisBinIndelCalibrationMetrics = new ArrayList<>();
                for (final GenotypeType genotypeType : GP_GENOTYPE_TYPES) {
                    thisBinSnpCalibrationMetrics.add(new GPCalibrationMetrics(sample, (i + 0.5) / (float) nCalibrationBins, VariantContext.Type.SNP, genotypeType));
                    thisBinIndelCalibrationMetrics.add(new GPCalibrationMetrics(sample, (i + 0.5) / (float) nCalibrationBins, VariantContext.Type.INDEL, genotypeType));
                }
                theseSnpGPCalibrationMetrics.add(thisBinSnpCalibrationMetrics);
                theseIndelGPCalibrationMetrics.add(thisBinIndelCalibrationMetrics);
            }
            aggregators.add(theseAggregators);
            snpMetrics.add(new AccuracyMetrics(VariantContext.Type.SNP, sample));
            indelMetrics.add(new AccuracyMetrics(VariantContext.Type.INDEL, sample));
            afSnpMetrics.add(theseSnpMetrics);
            afIndelMetrics.add(theseIndelMetrics);
            acSnpMetrics.add(theseACSnpMetrics);
            acIndelMetrics.add(theseACIndelMetrics);
            snpCalibrations.add(theseSnpGPCalibrationMetrics);
            indelCalibrations.add(theseIndelGPCalibrationMetrics);
        }

        if (aggregators.isEmpty()) {
             throw new GATKException("There are no valid comparisons to preform, there is likely a mistake in sample or af annotation mappings.");
         }
    }

    /**
     * Load mappings in mappingStrings in map
     * @param mappingStrings list of string which map keys to values
     * @param map map into which the mappings are placed
     */
    /**
     * Parse colon-separated "key:value" mappings into map.
     * @param argName argument the mappings came from, for error reporting
     * @throws CommandLineException.BadArgumentValue if a mapping does not consist of exactly two nonempty colon-separated values
     */
    static void loadMapping(final String argName, final List<String> mappingStrings, final Map<String, String> map) {
        for (final String mappingString : mappingStrings) {
            final String[] tokens = mappingString.split(":", -1);
            if (tokens.length != 2 || tokens[0].trim().isEmpty() || tokens[1].trim().isEmpty()) {
                throw new CommandLineException.BadArgumentValue(argName, mappingString,
                        "Mappings must consist of exactly two nonempty values separated by a colon");
            }
            map.put(tokens[0].trim(), tokens[1].trim());
        }
    }

    /**
     * get corresponding truth sample name for a particular eval sample.
     */
    private String getMappedSample(final String sample) {
        return sampleMap.getOrDefault(sample, sample);
    }

    /**
     * get the annotation from which to extract alt allele frequency information for a particular sample
     */
    private String getAfAnnotation(final String sample) {
        String afAnnotation = afAnnotationsMap.get(sample);
        if (afAnnotation == null) {
            afAnnotation = afAnnotationsMap.get(getMappedSample(sample));
        }

        return afAnnotation;
    }

    @Override
    protected Predicate<VariantContext> makeTruthVariantFilter() {
        return VariantFilterLibrary.ALLOW_ALL_VARIANTS::test;
    }

    @Override
    protected Predicate<VariantContext> makeEvalVariantFilter() {
        final VariantFilter filter;
        if (rsIDsToKeep != null && !rsIDsToKeep.isEmpty()) {
            filter = new VariantFilterLibrary.PassesFiltersVariantFilter().and(new VariantIDsVariantFilter(rsIDsToKeep));
        } else {
            filter = new VariantFilterLibrary.PassesFiltersVariantFilter();
        }
        return filter::test;
    }

    @Override
    protected boolean shouldVariantsBeMatched(final VariantContext truth, final VariantContext eval) {
        return new HashSet<>(truth.getAlleles()).containsAll(eval.getAlleles());
    }

    /**
     * Split multiallelic eval records (e.g. A>C and A>G) should each be compared to the same multiallelic truth record (A>C,G).
     */
    @Override
    protected boolean allowTruthToMatchMultipleEvals() {
        return true;
    }

    @Override
    protected void apply(final TruthVersusEval truthVersusEval, final ReadsContext readsContext, final ReferenceContext refContext) {

        if (!truthVersusEval.hasEval()) {
            //only include sites which have both an eval record
            return;
        }

        final VariantContext evalVC = truthVersusEval.getEval();
        if (evalVC.getAlternateAlleles().isEmpty()) {
            //no alt allele to evaluate
            return;
        }
        validateBiallelicEval(evalVC);
        final Allele evalAltAllele = evalVC.getAlternateAllele(0);

        final VariantContext truthVC = truthVersusEval.getTruth();

        //since multiple samples are likely to share the same afAnnotation, we build a map to store the values for each afAnnotation, instead of extracting the value for each sample
        final Map<String, Double> afMap = buildAFMap(evalVC);
        final Integer ac = getRefPanelAC(evalVC);

        for (int i=0; i<aggregators.size(); i++) {
            //loop through samples
            final String sample = snpMetrics.get(i).SAMPLE;
            final String mappedSample = getMappedSample(sample);
            final String afAnnotation = getAfAnnotation(sample);
            final Double af = afMap.get(afAnnotation);
            if (outputCalibrationFile == null && af == null && ac == null) {
                // if we don't have alt allele frac information for this site, skip it
                continue;
            }
            final Integer bin = af!=null? getBin(af) : null;
            final Genotype evalGenotype = evalVC.getGenotype(sample);
            final Genotype truthGenotype = truthVC != null? truthVC.getGenotype(mappedSample) : null;
            if (isUnusableGenotype(truthGenotype) || isUnusableGenotype(evalGenotype)) {
                //not confident in truth, or eval is a noCall, so skip.  A null truth genotype (no truth record) is treated as hom ref, so is not skipped
                continue;
            }
            final double evalDosageFrac = getDosageFrac(evalGenotype, evalVC, evalAltAllele, dosageField);
            final double truthDosageFrac = getDosageFrac(truthGenotype, truthVC, evalAltAllele, dosageField);
            final int truthAltAlleleCount = truthGenotype == null ? 0 : truthGenotype.countAllele(evalAltAllele);
            //truth may be multiallelic, so only score the truth genotype on the eval alt allele
            final Genotype projectedTruthGenotype = projectGenotypeOntoAltAllele(truthGenotype, evalVC.getReference(), evalAltAllele);
            final ConcordanceState concordanceState = getConcordanceState(projectedTruthGenotype, evalGenotype, evalVC.isFiltered());
            if (evalVC.isSNP()) {
                if (bin != null) {
                    aggregators.get(i).get(bin).snp_pearsonCorrelationAggregator.addEntry(evalDosageFrac, truthDosageFrac);
                    aggregators.get(i).get(bin).snpTruthAltAlleles += truthAltAlleleCount;
                    afSnpMetrics.get(i).get(bin).incrementMetrics(concordanceState);
                    if (af >= minAfForAccuracyMetrics) {
                        snpMetrics.get(i).incrementMetrics(concordanceState);
                    }
                }

                final Integer acBin = getACBin(ac, maxACBin);
                if (acBin != null) {
                    acSnpMetrics.get(i).get(acBin).incrementMetrics(concordanceState);
                }

                if (outputCalibrationFile != null) {
                    updateGPCalibration(snpCalibrations.get(i), evalGenotype, projectedTruthGenotype, evalVC, nCalibrationBins);
                }

            } else if (evalVC.isIndel()) {
                if (bin != null) {
                    aggregators.get(i).get(bin).indel_pearsonCorrelationAggregator.addEntry(evalDosageFrac, truthDosageFrac);
                    aggregators.get(i).get(bin).indelTruthAltAlleles += truthAltAlleleCount;
                    afIndelMetrics.get(i).get(bin).incrementMetrics(concordanceState);
                    if (af >= minAfForAccuracyMetrics) {
                        indelMetrics.get(i).incrementMetrics(concordanceState);
                    }
                }

                final Integer acBin = getACBin(ac, maxACBin);
                if (acBin != null) {
                    acIndelMetrics.get(i).get(acBin).incrementMetrics(concordanceState);
                }

                if (outputCalibrationFile != null) {
                    updateGPCalibration(indelCalibrations.get(i), evalGenotype, projectedTruthGenotype, evalVC, nCalibrationBins);
                }
            }
        }
    }

    /**
     * @return true if genotype is present but cannot be scored: no-call, mixed, or unavailable (e.g. a record with no GT field)
     */
    static boolean isUnusableGenotype(final Genotype genotype) {
        return genotype != null && (!genotype.isAvailable() || genotype.isNoCall() || genotype.isMixed());
    }

    static void validateBiallelicEval(final VariantContext eval) {
        if (eval.getAlternateAlleles().size() > 1) {
            throw new UserException.BadInput("EvaluateGenotypingPerformance does not support multiallelic eval records, found one at " +
                    eval.getContig() + ":" + eval.getStart() + ".  Multiallelic eval records should be split into biallelic records.");
        }
    }

    /**
     * Project a (potentially multiallelic) genotype onto a single alt allele, so that it can be compared to a biallelic eval genotype.
     * Called alleles other than altAllele are replaced with refAllele, so that e.g. a 1/2 truth genotype at A>C,G becomes A/C when
     * scoring the C allele.
     * @return the projected genotype, or null if genotype is null
     */
    static Genotype projectGenotypeOntoAltAllele(final Genotype genotype, final Allele refAllele, final Allele altAllele) {
        if (genotype == null) {
            return null;
        }
        final List<Allele> projectedAlleles = genotype.getAlleles().stream()
                .map(allele -> allele.equals(altAllele) ? allele : refAllele)
                .collect(Collectors.toList());
        return new GenotypeBuilder(genotype).alleles(projectedAlleles).make();
    }

    /**
     * Update GP calibration metrics for a single eval genotype.  Genotypes without usable GP values are skipped.
     * @param calibrations calibration metrics for one sample, indexed by GP bin and then by position in {@link #GP_GENOTYPE_TYPES}
     * @param projectedTruthGenotype truth genotype projected onto the eval alt allele; null is treated as HOM_REF
     */
    static void updateGPCalibration(final List<List<GPCalibrationMetrics>> calibrations, final Genotype evalGenotype,
                                    final Genotype projectedTruthGenotype, final VariantContext evalVC, final int nCalibrationBins) {
        final double[] gps = getGenotypeProbabilities(evalGenotype, evalVC);
        if (gps == null) {
            return;
        }
        final List<GenotypeType> gpGenotypeTypes = gps.length == 3 ? GP_GENOTYPE_TYPES : HAPLOID_GP_GENOTYPE_TYPES;
        final GenotypeType truthGenotypeType = projectedTruthGenotype == null ? GenotypeType.HOM_REF : projectedTruthGenotype.getType();
        for (int j = 0; j < gps.length; j++) {
            final GenotypeType thisGenotypeType = gpGenotypeTypes.get(j);
            calibrations.get(getGPBin(gps[j], nCalibrationBins)).get(GP_GENOTYPE_TYPES.indexOf(thisGenotypeType))
                    .increment(thisGenotypeType == truthGenotypeType);
        }
    }

    /**
     * Extract genotype probabilities from the GP field of a biallelic genotype.  Accepts both comma-separated strings (VCF)
     * and typed lists (BCF).  Diploid genotypes must have 3 values (HOM_REF, HET, HOM_VAR) and haploid genotypes 2 values (REF, ALT).
     * @return the genotype probabilities, or null if the genotype has no GP, has missing GP values, or has an unexpected number of values for its ploidy
     * @throws UserException.BadInput if a GP value is not a probability in [0, 1] (e.g. phred-scaled GP)
     */
    static double[] getGenotypeProbabilities(final Genotype genotype, final VariantContext vc) {
        if (genotype == null || !genotype.hasExtendedAttribute("GP")) {
            return null;
        }
        final List<Object> gpValues = VariantContextGetters.attributeToList(genotype.getExtendedAttribute("GP"));
        final int ploidy = genotype.getPloidy();
        if (!((ploidy == 2 && gpValues.size() == 3) || (ploidy == 1 && gpValues.size() == 2))) {
            return null;
        }
        final double[] gps = new double[gpValues.size()];
        for (int j = 0; j < gps.length; j++) {
            final Object value = gpValues.get(j);
            if (value == null || VCFConstants.MISSING_VALUE_v4.equals(value.toString().trim())) {
                return null;
            }
            final double gp;
            try {
                gp = value instanceof Number ? ((Number) value).doubleValue() : VCFUtils.parseVcfDouble(value.toString().trim());
            } catch (final NumberFormatException e) {
                throw new UserException.BadInput("Could not parse GP value " + value + " for sample " + genotype.getSampleName() +
                        " at " + vc.getContig() + ":" + vc.getStart(), e);
            }
            if (Double.isNaN(gp)) {
                return null;
            }
            if (gp < 0 || gp > 1) {
                throw new UserException.BadInput("GP values must be probabilities between 0 and 1, but found " + value + " for sample " +
                        genotype.getSampleName() + " at " + vc.getContig() + ":" + vc.getStart() + ".  Phred-scaled GP values are not supported for GP calibration.");
            }
            gps[j] = gp;
        }
        return gps;
    }

    static int getGPBin(final double gp, final int nCalibrationBins) {
        return Math.min((int) (gp * nCalibrationBins), nCalibrationBins - 1);
    }

    /**
     * @return the alt allele count at the given alt allele index (0-based, over alt alleles only), or null if AC is missing or has no value for that allele
     */
    static Integer getACForAltAllele(final VariantContext vc, final int altIndex) {
        final List<Integer> acList = vc.getAttributeAsIntList(VCFConstants.ALLELE_COUNT_KEY, 0);
        return altIndex >= 0 && altIndex < acList.size() ? acList.get(altIndex) : null;
    }

    static Integer getACBin(final Integer ac, final int maxACBin) {
        return ac == null || ac == 0 ? null : ac < maxACBin ? ac - 1 : maxACBin - 1;
    }

    /**
     * builds a map storing the alt allele frequency values for all required af annotations for the given eval variant
     * @param vc eval variant context
     * @return map from annotation to extracted alt allele context
     */
    private Map<String, Double> buildAFMap(final VariantContext vc) {
        if (af_resource != null) {
            final FeatureContext featureContext = new FeatureContext(features, new SimpleInterval(vc));
            final List<VariantContext> resourceFeatures = featureContext.getValues(af_resource, vc.getStart());
            for (final VariantContext feature : resourceFeatures) {
                //find the overlapping resource feature which starts at the same position and has the same reference allele as the eval vc
                if (feature.getReference().equals(vc.getReference())) {
                    //find the index in the resource feature which corresponds to the first alt allele of the eval vc
                    final int altAlleleIndex = feature.getAlleleIndex(vc.getAlternateAllele(0));
                    if (altAlleleIndex > 0) {
                        return buildAFMapForIndex(feature, afAnnotationSet,altAlleleIndex - 1);
                    }
                }
            }
            //haven't found a feature to extract afs from, so return empty map
            return Collections.emptyMap();
        } else {
            //if no allele frequency resource has been passed, annotations should be stored in eval vc
            return buildAFMapForIndex(vc, afAnnotationSet, 0);
        }
    }

    private Integer getRefPanelAC(final VariantContext vc) {
        if (ac_resource != null) {
            final FeatureContext featureContext = new FeatureContext(features, new SimpleInterval(vc));
            final List<VariantContext> resourceFeatures = featureContext.getValues(ac_resource, vc.getStart());
            for (final VariantContext feature : resourceFeatures) {
                if (feature.getReference().equals(vc.getReference())) {
                    final int altAlleleIndex = feature.getAlleleIndex(vc.getAlternateAllele(0));
                    if (altAlleleIndex > 0) {
                        return getACForAltAllele(feature, altAlleleIndex - 1);
                    }
                }
            }
        }
        return null;
    }

    /**
     * build a map storing the alt allele frequency values for all required af annotations from the given variant
     * @param vc variant context containing af annotations
     * @param index this index of the alt allele frequency to extract
     * @return map from annotation to extracted alt allele context
     */
    static Map<String, Double> buildAFMapForIndex(final VariantContext vc, final Collection<String> annotations, final int index) {
        final Map<String, Double> afMap = new HashMap<>();
        for (final String afAnnotation : annotations) {
            final List<String> afList = vc.getAttributeAsStringList(afAnnotation, ".");
            if (afList.size() < index + 1) {
                continue;
            }
            final String afValue = afList.get(index);
            if (afValue == null || afValue.equals(".")) {
                continue;
            }
            final Double af = Double.parseDouble(afValue);
            if (!Double.isFinite(af) || af < 0 || af > 1) {
                throw new GATKException("Invalid AF value " + af + " at " + vc.getContig() + ":" + vc.getStart() + " for allele " + vc.getAlternateAllele(index));
            }
            afMap.put(afAnnotation, af);
        }

        return afMap;
    }


    /**
     * Get the dosage frequency of altAllele from the given genotype.  If dosageField is present in the genotype, it is expected to
     * have one value per alt allele in vc.
     */
     static double getDosageFrac(final Genotype geno, final VariantContext vc, final Allele altAllele, final String dosageField) {
         if (geno == null) {
             return 0;
         }
         if (dosageField != null && geno.hasExtendedAttribute(dosageField)) {
             final Object dosageAttribute = geno.getExtendedAttribute(dosageField);
             final List<String> dosages = dosageAttribute instanceof List ?
                     ((List<?>) dosageAttribute).stream().map(d -> d == null ? VCFConstants.MISSING_VALUE_v4 : String.valueOf(d)).collect(Collectors.toList()) :
                     ParsingUtils.split(dosageAttribute.toString(), ',');
             final int altIndex = vc.getAlleleIndex(altAllele) - 1;
             if (dosages.size() == 1 && VCFConstants.MISSING_VALUE_v4.equals(dosages.get(0).trim())) {
                 //whole field is missing, so fall back to genotype call
                 return getDosageFracFromGenotypeCall(geno, altAllele);
             }
             if (altIndex < 0 || altIndex >= dosages.size()) {
                 throw new UserException.BadInput("Genotype for sample " + geno.getSampleName() + " at " + vc.getContig() + ":" + vc.getStart() +
                         " does not have a " + dosageField + " value for allele " + altAllele);
             }
             final String dosageString = dosages.get(altIndex).trim();
             if (!VCFConstants.MISSING_VALUE_v4.equals(dosageString)) {
                 final double dosage;
                 try {
                     dosage = VCFUtils.parseVcfDouble(dosageString);
                 } catch (final NumberFormatException e) {
                     throw new UserException.BadInput("Could not parse " + dosageField + " value " + dosageString + " for sample " + geno.getSampleName() +
                             " at " + vc.getContig() + ":" + vc.getStart(), e);
                 }
                 if (Double.isFinite(dosage)) {
                     return dosage / (double) geno.getPloidy();
                 }
             }
             //missing or non-finite dosage for this allele, so fall back to genotype call
         }

         return getDosageFracFromGenotypeCall(geno, altAllele);
    }

    private static double getDosageFracFromGenotypeCall(final Genotype geno, final Allele altAllele) {
        return (double)geno.countAllele(altAllele)/(double)geno.getPloidy();
    }

    @Override
    protected boolean genotypesAgree(final Genotype geno1, final Genotype geno2) {
        if (geno1 == null || geno2 == null) {
            return false;
        }
         if (geno1.getPloidy() != geno2.getPloidy()) {
             //situation could arise from haploid vs diploid on X
             if (!allowDifferingPloidy) {
                 throw new GATKException("sample " + geno1.getSampleName() + " is ploidy " + geno1.getPloidy() + " while truth sample " + geno2.getSampleName() + " is ploidy " + geno2.getPloidy() + "." +
                         "  This may be due to haploid vs diploid representation on X.  If you would like to allow for this TYPE of data, use the allowDifferingPloidy argument.");
             }

             //build a set of all alleles in truth and eval genotypes.  If sets are the same, then genotypes "agree", if different, then genotypes "agree".  so 0/0 and 0 agree, 1/1 and 1 agree, but 0/1 and 1 disagree.
             final Set<Allele> truthAlleles = new HashSet<>(geno1.getAlleles());
             final Set<Allele> evalAlleles = new HashSet<>(geno2.getAlleles());

             return truthAlleles.equals(evalAlleles);
         } else {
             return super.genotypesAgree(geno1, geno2);
         }
    }

    @Override
    protected ConcordanceState getConcordanceState(final Genotype truth, final Genotype eval, final boolean evalWasFiltered) {
        if (evalWasFiltered && truth != null && eval != null && !isPositive(truth) && !isPositive(eval)) {
            return ConcordanceState.TRUE_NEGATIVE;
        }
        if (truth != null && eval != null && truth.getPloidy() != eval.getPloidy()) {
             //situation could arise from haploid vs diploid on X
             if (!allowDifferingPloidy) {
                 throw new GATKException("sample " + eval.getSampleName() + " is ploidy " + eval.getPloidy() + " while truth sample " + truth.getSampleName() + " is ploidy " + truth.getPloidy() + "." +
                         "  This may be due to haploid vs diploid representation on X.  If you would like to allow for this TYPE of data, use the allowDifferingPloidy argument.");
             }

             //build a set of all alleles in truth and eval genotypes.  If sets are the same, then genotypes "agree", if different, then genotypes "agree".  so 0/0 and 0 agree, 1/1 and 1 agree, but 0/1 and 1 disagree.
             final Set<Allele> truthAlleles = new HashSet<>(truth.getAlleles());
             final Set<Allele> evalAlleles = new HashSet<>(eval.getAlleles());

             final boolean isPositiveEval = isPositive(eval) && !evalWasFiltered;
             final boolean isPositiveTruth = isPositive(truth);
             final boolean genotypesAgree = truthAlleles.equals(evalAlleles);

             if (evalWasFiltered) {
                 if (genotypesAgree) {
                     return isPositiveTruth ? ConcordanceState.FILTERED_FALSE_NEGATIVE : ConcordanceState.TRUE_NEGATIVE;
                 }
                 return isPositive(eval) ? ConcordanceState.FILTERED_TRUE_NEGATIVE : ConcordanceState.FILTERED_FALSE_NEGATIVE;
             }

             return evaluateConcordanceState(isPositiveEval, isPositiveTruth, genotypesAgree, false);
         }

         //now normal situation, agree on ploidy.
         return super.getConcordanceState(truth, eval, evalWasFiltered);
     }



     @Override
     public Object onTraversalSuccess() {
         final MetricsFile<AFCorrelationMetric, Integer> correlationWriter = getMetricsFile();
         for (final List<AFCorrelationAggregator> theseAggregators : aggregators ) {
             for (final AFCorrelationAggregator aggregator : theseAggregators) {
                 correlationWriter.addMetric(new AFCorrelationMetric(aggregator));
             }
         }
         writeMetricsFile(correlationWriter, outputFile);

         //write out accuracy results
         final MetricsFile<AccuracyMetrics, Integer> accuracyWriter = getMetricsFile();
         snpMetrics.forEach(AccuracyMetrics::calculateDerivedMetrics);
         indelMetrics.forEach(AccuracyMetrics::calculateDerivedMetrics);
         accuracyWriter.addAllMetrics(snpMetrics);
         accuracyWriter.addAllMetrics(indelMetrics);
         writeMetricsFile(accuracyWriter, outputAccuracyFile);

         final MetricsFile<AFAccuracyMetrics, Integer> afAccuracryWriter = getMetricsFile();
         for (final List<AFAccuracyMetrics> metrics : afSnpMetrics) {
             metrics.forEach(AccuracyMetrics::calculateDerivedMetrics);
             afAccuracryWriter.addAllMetrics(metrics);
         }
         for (final List<AFAccuracyMetrics> metrics : afIndelMetrics) {
             metrics.forEach(AccuracyMetrics::calculateDerivedMetrics);
             afAccuracryWriter.addAllMetrics(metrics);
         }
         writeMetricsFile(afAccuracryWriter, outputAccuracyAFFile);

         if (outputAccuracyACFile != null) {
             final MetricsFile<ACAccuracyMetrics, Integer> acAccuracyMetricsWriter = getMetricsFile();
             for (final List<ACAccuracyMetrics> metrics : acSnpMetrics) {
                 metrics.forEach(AccuracyMetrics::calculateDerivedMetrics);
                 acAccuracyMetricsWriter.addAllMetrics(metrics);
             }
             for (final List<ACAccuracyMetrics> metrics : acIndelMetrics) {
                 metrics.forEach(AccuracyMetrics::calculateDerivedMetrics);
                 acAccuracyMetricsWriter.addAllMetrics(metrics);
             }
             writeMetricsFile(acAccuracyMetricsWriter, outputAccuracyACFile);
         }

         if (outputCalibrationFile != null) {
             final MetricsFile<GPCalibrationMetrics, Integer> calibrationMetricsWriter = getMetricsFile();
             for (final List<List<GPCalibrationMetrics>> metricsList : snpCalibrations) {
                 for (final List<GPCalibrationMetrics> metrics : metricsList) {
                     calibrationMetricsWriter.addAllMetrics(metrics);
                 }
             }
             for (final List<List<GPCalibrationMetrics>> metricsList : indelCalibrations) {
                 for (final List<GPCalibrationMetrics> metrics : metricsList) {
                     calibrationMetricsWriter.addAllMetrics(metrics);
                 }
             }
             writeMetricsFile(calibrationMetricsWriter, outputCalibrationFile);
         }
         return null;
     }

     private static void writeMetricsFile(final MetricsFile<?, Integer> metricsFile, final GATKPath path) {
         try (final Writer writer = new OutputStreamWriter(path.getOutputStream())) {
             metricsFile.write(writer);
         } catch (final IOException e) {
             throw new UserException.CouldNotCreateOutputFile(path, "Failed to write metrics", e);
         }
     }

     /**
      * get the af bin to assign a particular site to based on its allele frequency
      */
     int getBin(double af) {
         if (af < firstBinRightEdge) {
             return 0;
         }

         return (int)Math.ceil((1-Math.log10(af)/Math.log10(firstBinRightEdge)) * (nBins - 1));
     }

     /**
      * A class for holding Pearson correlation aggregators for a particular sample and af bin.
      */
     private static final class AFCorrelationAggregator {
         final double binCenter;
         final String sampleName;
         final PearsonCorrelationAggregator snp_pearsonCorrelationAggregator = new PearsonCorrelationAggregator();
         final PearsonCorrelationAggregator indel_pearsonCorrelationAggregator = new PearsonCorrelationAggregator();
         //total number of copies of the alt allele in the truth genotypes contributing to each correlation
         int snpTruthAltAlleles;
         int indelTruthAltAlleles;

         AFCorrelationAggregator(final double binCenter, final String sampleName) {
             this.binCenter = binCenter;
             this.sampleName = sampleName;
         }
     }

      public static final class AFCorrelationMetric extends MetricBase {
          public double BIN_CENTER;
          public String SAMPLE;
          public double SNP_CORRELATION;
          public double SNP_SITES;
          /** total number of copies of the alt allele carried by the truth genotypes in this bin */
          public int SNP_TRUTH_ALT_ALLELES;
          public double SNP_SUM_XY;
          public double SNP_SUM_X;
          public double SNP_SUM_Y;
          public double SNP_SUM_X2;
          public double SNP_SUM_Y2;
          public double INDEL_CORRELATION;
          public double INDEL_SITES;
          /** total number of copies of the alt allele carried by the truth genotypes in this bin */
          public int INDEL_TRUTH_ALT_ALLELES;
          public double INDEL_SUM_XY;
          public double INDEL_SUM_X;
          public double INDEL_SUM_Y;
          public double INDEL_SUM_X2;
          public double INDEL_SUM_Y2;

          /** no-argument constructor, required for reading metrics files with {@link MetricsFile#read} */
          public AFCorrelationMetric() {}

          AFCorrelationMetric(final AFCorrelationAggregator afCorrelationAggregator) {
              BIN_CENTER = afCorrelationAggregator.binCenter;
              SAMPLE = afCorrelationAggregator.sampleName;
              SNP_CORRELATION = afCorrelationAggregator.snp_pearsonCorrelationAggregator.getCorrelation();
              SNP_SITES = afCorrelationAggregator.snp_pearsonCorrelationAggregator.n;
              SNP_TRUTH_ALT_ALLELES = afCorrelationAggregator.snpTruthAltAlleles;
              SNP_SUM_XY = afCorrelationAggregator.snp_pearsonCorrelationAggregator.sum_xy;
              SNP_SUM_X = afCorrelationAggregator.snp_pearsonCorrelationAggregator.sum_x;
              SNP_SUM_Y = afCorrelationAggregator.snp_pearsonCorrelationAggregator.sum_y;
              SNP_SUM_X2 = afCorrelationAggregator.snp_pearsonCorrelationAggregator.sum_x2;
              SNP_SUM_Y2 = afCorrelationAggregator.snp_pearsonCorrelationAggregator.sum_y2;
              INDEL_CORRELATION = afCorrelationAggregator.indel_pearsonCorrelationAggregator.getCorrelation();
              INDEL_SITES = afCorrelationAggregator.indel_pearsonCorrelationAggregator.n;
              INDEL_TRUTH_ALT_ALLELES = afCorrelationAggregator.indelTruthAltAlleles;
              INDEL_SUM_XY = afCorrelationAggregator.indel_pearsonCorrelationAggregator.sum_xy;
              INDEL_SUM_X = afCorrelationAggregator.indel_pearsonCorrelationAggregator.sum_x;
              INDEL_SUM_Y = afCorrelationAggregator.indel_pearsonCorrelationAggregator.sum_y;
              INDEL_SUM_X2 = afCorrelationAggregator.indel_pearsonCorrelationAggregator.sum_x2;
              INDEL_SUM_Y2 = afCorrelationAggregator.indel_pearsonCorrelationAggregator.sum_y2;
          }
      }

      /**
       * A class used to calculate Pearson correlation in a single pass with minimal memory usage
       */
      static final class PearsonCorrelationAggregator {
          /*
          The raw sums of xy, x, y, x^2 and y^2 are kept so they can be reported (e.g. to combine results across runs).  The correlation
          itself is computed from running means and co-moments (Welford's algorithm), which avoids the catastrophic cancellation that
          r = (<xy> - <x><y>)/(sqrt(<x^2> - <x>^2) * sqrt(<y^2> - <y>^2)) suffers from when x or y is nearly constant.
           */
          private double sum_xy;
          private double sum_x;
          private double sum_y;
          private double sum_x2;
          private double sum_y2;
          private int n;

          //running means and centered second moments, for numerically stable correlation
          private double mean_x;
          private double mean_y;
          private double m2_x;
          private double m2_y;
          private double c_xy;

          void addEntry(final double x, final double y) {
              sum_xy += x*y;
              sum_x += x;
              sum_y += y;
              sum_x2 += x*x;
              sum_y2 += y*y;
              n++;

              final double dx = x - mean_x;
              final double dy = y - mean_y;
              mean_x += dx / n;
              mean_y += dy / n;
              m2_x += dx * (x - mean_x);
              m2_y += dy * (y - mean_y);
              c_xy += dx * (y - mean_y);
          }

          double getCorrelation() {
              // r = cov(x,y) / (sd(x) * sd(y)); the 1/n factors cancel.  NaN if there are no entries or x or y is constant.
              return c_xy / Math.sqrt(m2_x * m2_y);
          }
      }

      public static class GPCalibrationMetrics extends MetricBase {
          public String SAMPLE;
          public double GP_BIN_CENTER;
          public VariantContext.Type TYPE;
          public GenotypeType GTYPE;
          public int CORRECT;
          public int TOTAL;

          /** no-argument constructor, required for reading metrics files with {@link MetricsFile#read} */
          public GPCalibrationMetrics() {}

          GPCalibrationMetrics(final String sample, final double bin_center, final VariantContext.Type type,
                               final GenotypeType gtype) {
              this.SAMPLE = sample;
              this.GP_BIN_CENTER = bin_center;
              this.TYPE = type;
              this.GTYPE = gtype;
          }

          void increment(final boolean isCorrect) {
              TOTAL++;
              if (isCorrect) {
                  CORRECT++;
              }
          }
      }

      /**
       * A class to store accuracy metrics
       */
      public static class AccuracyMetrics extends MetricBase {
          public String SAMPLE;
          public VariantContext.Type TYPE;
          public int TRUE_POSITIVES;
          public int TRUE_NEGATIVES;
          public int FALSE_POSITIVES;
          public int FALSE_NEGATIVES;
          public double RECALL;
          public double PRECISION;
          public double ACCURACY;


          /** no-argument constructor, required for reading metrics files with {@link MetricsFile#read} */
          public AccuracyMetrics() {}

          AccuracyMetrics(final VariantContext.Type type, final String sampleName) {
              this.TYPE = type;
              this.SAMPLE = sampleName;
          }

          void incrementMetrics(final ConcordanceState concordanceState) {
              switch (concordanceState) {
                  case TRUE_POSITIVE:
                      TRUE_POSITIVES++;
                      break;
                  case TRUE_NEGATIVE:
                  case FILTERED_TRUE_NEGATIVE:
                      TRUE_NEGATIVES++;
                      break;
                  case FALSE_POSITIVE:
                      FALSE_POSITIVES++;
                      break;
                  case FALSE_NEGATIVE:
                  case FILTERED_FALSE_NEGATIVE:
                      FALSE_NEGATIVES++;
              }
          }

          void calculateDerivedMetrics() {
              // recall = TP/(TP + FN)
              RECALL = TRUE_POSITIVES /((double) TRUE_POSITIVES + (double) FALSE_NEGATIVES);

              // precision = TP/(TP + FP)
              PRECISION = TRUE_POSITIVES /((double) TRUE_POSITIVES + (double) FALSE_POSITIVES);

              // accuracy = (TP + FN) / (TP + FP + TN + FN)
              // this is the fraction of sites correctly genotyped
              ACCURACY = (TRUE_POSITIVES + TRUE_NEGATIVES)/(double)(TRUE_POSITIVES + FALSE_POSITIVES + TRUE_NEGATIVES + FALSE_NEGATIVES);
          }
      }

      /**
       * A class to store accuracy metrics for a particular frequency bin
       */
      public static final class AFAccuracyMetrics extends AccuracyMetrics {
          public double BIN_CENTER;

          /** no-argument constructor, required for reading metrics files with {@link MetricsFile#read} */
          public AFAccuracyMetrics() {}

          AFAccuracyMetrics(final double binCenter, final VariantContext.Type type, final String sampleName) {
              super(type, sampleName);
              BIN_CENTER = binCenter;
          }
      }

      /**
       * A class to store accuracy metrics for a particular AC bin
       */
      public static final class ACAccuracyMetrics extends AccuracyMetrics {
          public double AC;

          /** no-argument constructor, required for reading metrics files with {@link MetricsFile#read} */
          public ACAccuracyMetrics() {}

          ACAccuracyMetrics(final double ac, final VariantContext.Type type, final String sampleName) {
              super(type, sampleName);
              AC = ac;
          }
      }

}
