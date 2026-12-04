package org.broadinstitute.hellbender.tools.walkers.genotyper;

import com.google.common.annotations.VisibleForTesting;
import htsjdk.variant.variantcontext.*;
import htsjdk.variant.vcf.VCFConstants;
import htsjdk.variant.vcf.VCFInfoHeaderLine;
import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import org.broadinstitute.hellbender.utils.genotyper.GenotypePriorCalculator;
import org.broadinstitute.hellbender.tools.walkers.ReferenceConfidenceVariantContextMerger;
import org.broadinstitute.hellbender.tools.walkers.annotator.VariantAnnotatorEngine;
import org.broadinstitute.hellbender.tools.walkers.genotyper.afcalc.*;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.AssemblyBasedCallerUtils;
import org.broadinstitute.hellbender.utils.*;
import org.broadinstitute.hellbender.utils.genotyper.SampleList;
import org.broadinstitute.hellbender.utils.haplotype.Event;
import org.broadinstitute.hellbender.utils.logging.OneShotLogger;
import org.broadinstitute.hellbender.utils.read.AlignmentUtils;
import org.broadinstitute.hellbender.utils.variant.GATKVCFConstants;
import org.broadinstitute.hellbender.utils.variant.GATKVCFHeaderLines;
import org.broadinstitute.hellbender.utils.variant.GATKVariantContextUtils;
import org.broadinstitute.hellbender.utils.variant.VariantContextGetters;

import java.util.*;
import java.util.stream.Collectors;
import java.util.stream.IntStream;
import java.util.stream.Stream;

/**
 * Base class for genotyper engines.
 */
public abstract class GenotypingEngine<Config extends StandardCallerArgumentCollection> {

    private final static int TOO_LONG_PL = 100000;

    protected final AlleleFrequencyCalculator alleleFrequencyCalculator;

    protected final Config configuration;

    protected VariantAnnotatorEngine annotationEngine;

    protected Logger logger;

    protected OneShotLogger oneShotLogger;

    protected final int numberOfGenomes;

    protected final SampleList samples;

    // the top of the queue is the upstream deletion that ends first
    // note that we can get away with ordering just by the end and not the contig as long as we preserve the invariant
    // that everything in this queue belongs to the same contig
    private record DeletedCopies(int dosage, String phaseSet, BitSet phasedCopies) {}

    private record UpstreamDeletion(SimpleInterval span, Object parentRecord, Map<String, DeletedCopies> samples) {}

    private final PriorityQueue<UpstreamDeletion> upstreamDeletionsLoc;

    private final boolean doAlleleSpecificCalcs;

    /**
     * Construct a new genotyper engine, on a specific subset of samples.
     *
     * @param configuration engine configuration object.
     * @param samples subset of sample to work on identified by their names. If {@code null}, the full toolkit
     *                    sample set will be used instead.
     * @param doAlleleSpecificCalcs Whether the AS_QUAL key should be calculated and added to newly genotyped variants.
     *
     * @throws IllegalArgumentException if any of {@code samples}, {@code configuration} is {@code null} or if {@code samples} is empty.
     */
    protected GenotypingEngine(final Config configuration,
                               final SampleList samples,
                               final boolean doAlleleSpecificCalcs) {
        this(configuration, samples, doAlleleSpecificCalcs, null);
    }

    protected GenotypingEngine(final Config configuration, final SampleList samples,
                               final boolean doAlleleSpecificCalcs, final GenotypingEngine<?> deletionHistorySource) {
        this.configuration = Utils.nonNull(configuration, "the configuration cannot be null");
        Utils.validate(!samples.asListOfSamples().isEmpty(), "the sample list cannot be null or empty");
        this.samples = samples;
        this.doAlleleSpecificCalcs = doAlleleSpecificCalcs;
        upstreamDeletionsLoc = deletionHistorySource == null
                ? new PriorityQueue<>(Comparator.comparingInt(deletion -> deletion.span().getEnd()))
                : deletionHistorySource.upstreamDeletionsLoc;
        logger = LogManager.getLogger(getClass());
        oneShotLogger = new OneShotLogger(logger);
        numberOfGenomes = this.samples.numberOfSamples() * configuration.genotypeArgs.samplePloidy;
        alleleFrequencyCalculator = AlleleFrequencyCalculator.makeCalculator(configuration.genotypeArgs);
    }

    /**
     * Changes the logger for this genotyper engine.
     *
     * @param logger new logger.
     *
     * @throws IllegalArgumentException if {@code logger} is {@code null}.
     */
    public void setLogger(final Logger logger) {
        this.logger = Utils.nonNull(logger, "the logger cannot be null");
    }

    public Set<VCFInfoHeaderLine> getAppropriateVCFInfoHeaders() {
        final Set<VCFInfoHeaderLine> headerInfo = new LinkedHashSet<>();
        if ( configuration.genotypeArgs.ANNOTATE_NUMBER_OF_ALLELES_DISCOVERED ) {
            headerInfo.add(GATKVCFHeaderLines.getInfoLine(GATKVCFConstants.NUMBER_OF_DISCOVERED_ALLELES_KEY));
        }
        return headerInfo;
    }

    /**
     * Changes the annotation engine for this genotyping-engine.
     *
     * @param annotationEngine the new annotation engine (can be {@code null}).
     */
    public void setAnnotationEngine(final VariantAnnotatorEngine annotationEngine) {
        this.annotationEngine = annotationEngine;
    }

    /**
     * Returns a reference to the engine configuration
     *
     * @return never {@code null}.
     */
    public Config getConfiguration() {
        return configuration;
    }

    /**
     * Main entry function to calculate genotypes of a given VC with corresponding GLs that is shared across
     * genotypers (namely GGVCFs and HC).
     *
     * Completes a variant context with genotype calls and associated annotations given the genotype likelihoods and
     * the model that need to be applied.  Hom-ref likelihoods can be approximated from GQs, but if no genotype has
     * likelihoods then that variant is either all-ref or contains variants with no likelihoods, and in both cases
     * we want to exit.
     *
     * @param vc                                 Input variant context to complete.
     * @return                                   VC with assigned genotypes
     */
    public VariantContext calculateGenotypes(final VariantContext vc, final GenotypePriorCalculator gpc, final List<Event> givenAlleles) {
        return calculateGenotypes(vc, gpc, givenAlleles, false);
    }

    public record GVCFGenotypingResult(VariantContext call, boolean preserveForcedCalls, boolean prunedDiploidLikelihoods,
                                      boolean prunedGenotypeEvidence) {}

    /**
     * Joint genotyping uses the deletion calls accepted at earlier loci. Exclude unsupported star
     * states before the likelihoods can contribute to allele selection or frequency estimation.
     */
    public GVCFGenotypingResult calculateGVCFGenotypes(final VariantContext vc, final VariantContext exactSource) {
        if (vc.getNAlleles() > GenotypeLikelihoods.MAX_DIPLOID_ALT_ALLELES_THAT_CAN_BE_GENOTYPED) {
            return new GVCFGenotypingResult(calculateGenotypes(vc, null, Collections.emptyList(), true), false, false, false);
        }
        final int[] starIndices = IntStream.range(1, vc.getNAlleles())
                .filter(i -> GATKVCFConstants.isSpanningDeletion(vc.getAlleles().get(i))).toArray();
        if (starIndices.length == 0) {
            return new GVCFGenotypingResult(calculateGenotypes(vc, null, Collections.emptyList(), true), false, false, false);
        }

        final Map<String, Integer> dosage = spanningDeletionDosage(vc);
        final List<Allele> sourceAlleles = exactSource == null ? Collections.emptyList()
                : ReferenceConfidenceVariantContextMerger.remapAlleles(exactSource, vc.getReference());
        final GenotypesContext eligible = GenotypesContext.create(vc.getNSamples());
        final GenotypesContext hardCalls = GenotypesContext.create();
        final Set<Allele> partialAlts = new HashSet<>();
        final Map<Integer, int[]> starDosageByPloidy = new HashMap<>();
        final Map<String, Genotype> independentCalls = new HashMap<>();
        boolean prunedDiploidLikelihoods = false;
        boolean prunedGenotypeEvidence = false;
        for (final Genotype genotype : vc.getGenotypes()) {
            final int ploidy = genotype.getPloidy() > 0 ? genotype.getPloidy() : configuration.genotypeArgs.samplePloidy;
            final int limit = dosage.getOrDefault(genotype.getSampleName(), 0);
            final boolean confidenceOnlyRef = !genotype.hasPL() && genotype.isHomRef() && genotype.getGQ() > 0;
            if (limit >= ploidy && !confidenceOnlyRef) {
                eligible.add(genotype);
                continue;
            }
            if (confidenceOnlyRef && ploidy != 2) {
                // The AF calculator has no approximation for these ploidies. Preserve the existing hard reference call.
                hardCalls.add(genotype);
                continue;
            }
            final int[] likelihoods = confidenceOnlyRef
                    ? GenotypeLikelihoods.fromLog10Likelihoods(
                        GenotypeUtils.makeApproximateDiploidLog10LikelihoodsFromGQ(genotype, vc.getNAlleles())).getAsPLs()
                    : genotype.getPL();
            List<Allele> supported = GATKVariantContextUtils.noCallAlleles(ploidy);
            if (likelihoods != null && likelihoods.length == GenotypeLikelihoods.numLikelihoods(vc.getNAlleles(), ploidy)) {
                final int[] originalPLs = originalLikelihoods(exactSource, genotype.getSampleName(), ploidy, sourceAlleles.size());
                final int[] starCopies = starDosageByPloidy.computeIfAbsent(ploidy, p -> {
                    final int[] counts = new int[likelihoods.length];
                    for (final GenotypeAlleleCounts state : GenotypeAlleleCounts.iterable(p, vc.getNAlleles())) {
                        for (final int index : starIndices) {
                            counts[state.index()] += state.alleleCountFor(index);
                        }
                    }
                    return counts;
                });
                final int best = GenotypeUtils.uniqueBestLikelihood(likelihoods);
                final int originalBest = originalPLs == null ? -1 : GenotypeUtils.uniqueBestLikelihood(originalPLs);
                final List<Allele> bestCall = best < 0 ? Collections.emptyList() : GenotypesCache.get(ploidy, best).asAlleleList(vc.getAlleles());
                if (best >= 0 && starCopies[best] <= limit
                        && bestCall.stream().noneMatch(allele -> allele.isSymbolic() && !GATKVCFConstants.isSpanningDeletion(allele))
                        && (originalPLs == null || originalBest >= 0 && GenotypeUtils.sameAlleleCopies(bestCall,
                        GenotypesCache.get(ploidy, originalBest).asAlleleList(sourceAlleles)))) {
                    final int[] masked = likelihoods.clone();
                    for (int i = 0; i < masked.length; i++) {
                        if (starCopies[i] > limit) {
                            masked[i] = Integer.MAX_VALUE;
                        }
                    }
                    independentCalls.put(genotype.getSampleName(), new GenotypeBuilder(genotype).alleles(bestCall).make());
                    eligible.add(new GenotypeBuilder(genotype).PL(masked).make());
                    continue;
                }
                // The selected record retains competing states, including <NON_REF>, lost by the merger's projection.
                if (originalPLs != null) {
                    supported = independentlySupportedCopies(vc.getAlleles(), sourceAlleles, ploidy, originalPLs, limit);
                }
            }
            prunedDiploidLikelihoods |= GenotypeUtils.isDiploidWithLikelihoods(genotype)
                    || GenotypeUtils.isCalledAndDiploidWithLikelihoodsOrWithGQ(genotype);
            prunedGenotypeEvidence |= genotype.hasLikelihoods() || genotype.isCalled();
            addUnresolvedCall(genotype, supported, hardCalls, partialAlts);
        }
        VariantContext eligibleVC = new VariantContextBuilder(vc).genotypes(eligible).make();
        final List<Allele> allelesToKeep = eligible.isEmpty() ? vc.getAlleles() : selectGenotypingAlleles(eligibleVC);
        if (allelesToKeep.size() < vc.getNAlleles() && !independentCalls.isEmpty()) {
            final GenotypesContext retained = GenotypesContext.create(eligible.size());
            for (final Genotype genotype : eligible) {
                final String sample = genotype.getSampleName();
                final Genotype expected = independentCalls.get(sample);
                if (expected == null || allelesToKeep.containsAll(expected.getAlleles())) {
                    retained.add(genotype);
                } else {
                    // A runner-up exposed by ALT pruning must never reach the AF calculator.
                    independentCalls.remove(sample);
                    prunedGenotypeEvidence = true;
                    prunedDiploidLikelihoods |= GenotypeUtils.isDiploidWithLikelihoods(genotype)
                            || GenotypeUtils.isCalledAndDiploidWithLikelihoodsOrWithGQ(genotype);
                    final int ploidy = expected.getPloidy();
                    final int[] originalPLs = originalLikelihoods(exactSource, sample, ploidy, sourceAlleles.size());
                    final List<Allele> supported = originalPLs == null ? GATKVariantContextUtils.noCallAlleles(ploidy)
                            : independentlySupportedCopies(allelesToKeep, sourceAlleles, ploidy, originalPLs, dosage.getOrDefault(sample, 0));
                    addUnresolvedCall(genotype, supported, hardCalls, partialAlts);
                }
            }
            eligibleVC = new VariantContextBuilder(eligibleVC).genotypes(retained).make();
        }
        VariantContext call = eligibleVC.getNSamples() == 0 ? null : calculateGenotypes(eligibleVC,
                null, Collections.emptyList(), true, independentCalls, partialAlts, allelesToKeep);
        boolean rejectedFinalCall = false;
        if (call != null) {
            // A genotype can contribute to AF but lose its complete call during final allele selection.
            for (final Genotype genotype : call.getGenotypes()) {
                final String sample = genotype.getSampleName();
                final Genotype expected = independentCalls.get(sample);
                if (genotype.isNoCall() && expected != null) {
                    rejectedFinalCall = true;
                    prunedDiploidLikelihoods |= GenotypeUtils.isCalledAndDiploidWithLikelihoodsOrWithGQ(expected);
                    final Genotype original = vc.getGenotype(sample);
                    // Other no-call reasons, including a sample with no data, are not allele-pruning rejections.
                    if (call.getAlleles().containsAll(expected.getAlleles()) || original.getDP() == 0 && original.getGQ() == 0) {
                        continue;
                    }
                    final int ploidy = expected.getPloidy();
                    final int[] originalPLs = originalLikelihoods(exactSource, sample, ploidy, sourceAlleles.size());
                    if (originalPLs != null) {
                        final List<Allele> supported = independentlySupportedCopies(call.getAlleles(), sourceAlleles,
                                ploidy, originalPLs, dosage.getOrDefault(sample, 0));
                        if (supported.stream().anyMatch(Allele::isCalled)) {
                            addUnresolvedCall(original, supported, hardCalls, partialAlts);
                        }
                    }
                }
            }
        }
        prunedGenotypeEvidence |= rejectedFinalCall;
        final boolean preserveForcedCalls = emitAllActiveSites() && rejectedFinalCall;
        if (call == null && (!partialAlts.isEmpty() || (!hardCalls.isEmpty() && emitAllActiveSites()))) {
            final List<Allele> alleles = addPartialAlleles(List.of(vc.getReference()), partialAlts);
            final Map<String, Object> attributes = new LinkedHashMap<>();
            addDiscoveredAlleleCount(vc, attributes);
            call = new VariantContextBuilder(callSourceString(), vc.getContig(), vc.getStart(), vc.getEnd(), alleles)
                    .attributes(attributes).make();
        }
        if (call == null || hardCalls.isEmpty()) {
            return new GVCFGenotypingResult(call, preserveForcedCalls, prunedDiploidLikelihoods, prunedGenotypeEvidence);
        }
        final GenotypesContext genotypes = GenotypesContext.copy(call.getGenotypes());
        final List<Allele> callAlleles = call.getAlleles();
        final GenotypesContext retainedHardCalls = GenotypesContext.create(hardCalls.size());
        for (final Genotype hardCall : hardCalls) {
            final List<Allele> retainedCopies = hardCall.getAlleles().stream()
                    .map(allele -> callAlleles.contains(allele) ? allele : Allele.NO_CALL).toList();
            retainedHardCalls.add(retainedCopies.equals(hardCall.getAlleles()) ? hardCall
                    : new GenotypeBuilder(hardCall).alleles(retainedCopies).make());
        }
        for (final Genotype hardCall : AlleleSubsettingUtils.subsetAlleles(retainedHardCalls,
                configuration.genotypeArgs.samplePloidy, vc.getAlleles(), callAlleles, null,
                GenotypeAssignmentMethod.DO_NOT_ASSIGN_GENOTYPES)) {
            if (genotypes.get(hardCall.getSampleName()) == null) {
                genotypes.add(hardCall);
            } else {
                genotypes.replace(hardCall);
            }
        }
        final VariantContextBuilder result = new VariantContextBuilder(call).genotypes(genotypes);
        if (retainedHardCalls.stream().anyMatch(g -> g.isMixed()
                && g.getAlleles().stream().anyMatch(a -> a.isCalled() && a.isNonReference()))) {
            result.rmAttributes(List.of(GATKVCFConstants.MLE_ALLELE_COUNT_KEY, GATKVCFConstants.MLE_ALLELE_FREQUENCY_KEY,
                    GATKVCFConstants.AS_QUAL_KEY)).log10PError(VariantContext.NO_LOG10_PERROR).unfiltered();
        }
        // The forced fallback contains completed calls. Downstream cleanup handles them per sample.
        return new GVCFGenotypingResult(result.make(), preserveForcedCalls || !call.isVariant(),
                prunedDiploidLikelihoods, prunedGenotypeEvidence);
    }

    private static int[] originalLikelihoods(final VariantContext exactSource, final String sample, final int ploidy,
                                              final int sourceAlleleCount) {
        final Genotype source = exactSource == null ? null : exactSource.getGenotype(sample);
        final int[] rawPLs = source != null && source.getPloidy() == ploidy && source.hasPL() ? source.getPL() : null;
        return rawPLs != null && rawPLs.length == GenotypeLikelihoods.numLikelihoods(sourceAlleleCount, ploidy) ? rawPLs : null;
    }

    private static void addUnresolvedCall(final Genotype genotype, final List<Allele> supported,
                                          final GenotypesContext hardCalls, final Set<Allele> partialAlts) {
        supported.stream().filter(allele -> allele.isCalled() && allele.isNonReference()).forEach(partialAlts::add);
        hardCalls.add(clearPhysicalPhase(new GenotypeBuilder(genotype), genotype).alleles(supported).noPL().noGQ().make());
    }

    private List<Allele> independentlySupportedCopies(final List<Allele> allowedAlleles, final List<Allele> sourceAlleles,
                                                      final int ploidy, final int[] likelihoods, final int limit) {
        int bestAdmissible = -1;
        for (final GenotypeAlleleCounts state : GenotypeAlleleCounts.iterable(ploidy, sourceAlleles.size())) {
            final int i = state.index();
            if (likelihoods[i] == Integer.MAX_VALUE || bestAdmissible >= 0 && likelihoods[i] >= likelihoods[bestAdmissible]) {
                continue;
            }
            int stars = 0;
            boolean representable = true;
            for (int rank = 0; rank < state.distinctAlleleCount(); rank++) {
                final Allele allele = sourceAlleles.get(state.alleleIndexAt(rank));
                if (!allowedAlleles.contains(allele) || allele.isSymbolic() && !GATKVCFConstants.isSpanningDeletion(allele)) {
                    representable = false;
                    break;
                }
                if (GATKVCFConstants.isSpanningDeletion(allele)) {
                    stars += state.alleleCountAt(rank);
                }
            }
            if (representable && stars <= limit) {
                bestAdmissible = i;
            }
        }
        if (bestAdmissible < 0) {
            return GATKVariantContextUtils.noCallAlleles(ploidy);
        }
        final int bestPL = likelihoods[bestAdmissible];
        final GenotypeAlleleCounts best = GenotypesCache.get(ploidy, bestAdmissible);
        final List<Allele> supported = new ArrayList<>(ploidy);
        for (int rank = 0; rank < best.distinctAlleleCount(); rank++) {
            final int index = best.alleleIndexAt(rank);
            final Allele allele = sourceAlleles.get(index);
            if (allele.isSymbolic() || GATKVCFConstants.isSpanningDeletion(allele)) {
                continue;
            }
            for (int dose = 1; dose <= best.alleleCountAt(rank); dose++) {
                boolean supportedCopy = true;
                for (final GenotypeAlleleCounts state : GenotypeAlleleCounts.iterable(ploidy, sourceAlleles.size())) {
                    final long margin = (long) likelihoods[state.index()] - bestPL;
                    // Use the configured calling-confidence number as a PL-gap screen, not a genotype quality.
                    if (state.alleleCountFor(index) < dose
                            && (margin <= 0 || margin < configuration.genotypeArgs.standardConfidenceForCalling)) {
                        supportedCopy = false;
                        break;
                    }
                }
                if (!supportedCopy) {
                    break;
                }
                supported.add(allele);
            }
        }
        supported.addAll(GATKVariantContextUtils.noCallAlleles(ploidy - supported.size()));
        return supported;
    }

    private static GenotypeBuilder clearPhysicalPhase(final GenotypeBuilder builder, final Genotype genotype) {
        final Map<String, Object> attributes = new HashMap<>(genotype.getExtendedAttributes());
        attributes.remove(VCFConstants.PHASE_SET_KEY);
        attributes.remove(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY);
        attributes.remove(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY);
        attributes.remove(GATKVCFConstants.PHRED_SCALED_POSTERIORS_KEY);
        attributes.remove(VCFConstants.GENOTYPE_POSTERIORS_KEY);
        attributes.remove(GATKVCFConstants.GENOTYPE_PRIOR_KEY);
        return builder.phased(false).noAttributes().attributes(attributes);
    }

    private VariantContext calculateGenotypes(final VariantContext vc, final GenotypePriorCalculator gpc,
                                              final List<Event> givenAlleles, final boolean useSampleDeletionHistory) {
        return calculateGenotypes(vc, gpc, givenAlleles, useSampleDeletionHistory, Collections.emptyMap(), Collections.emptySet(), null);
    }

    private List<Allele> selectGenotypingAlleles(final VariantContext vc) {
        final int maxAltAlleles = configuration.genotypeArgs.maxAlternateAlleles;
        return maxAltAlleles < vc.getAlternateAlleles().size()
                ? AlleleSubsettingUtils.calculateMostLikelyAlleles(vc, configuration.genotypeArgs.samplePloidy, maxAltAlleles, false)
                : vc.getAlleles();
    }

    private VariantContext calculateGenotypes(final VariantContext vc, final GenotypePriorCalculator gpc,
                                              final List<Event> givenAlleles, final boolean useSampleDeletionHistory,
                                              final Map<String, Genotype> independentCalls, final Set<Allele> partialAlts,
                                              final List<Allele> selectedAlleles) {
        // if input VC can't be genotyped, exit with either null VCC or, in case where we need to emit all sites, an empty call
        if (cannotBeGenotyped(vc) || vc.getNSamples() == 0) {
            return null;
        }

        final int defaultPloidy = configuration.genotypeArgs.samplePloidy;

        VariantContext reducedVC = vc;
        if (configuration.genotypeArgs.maxAlternateAlleles < vc.getAlternateAlleles().size()) {
            final List<Allele> allelesToKeep = selectedAlleles == null ? selectGenotypingAlleles(vc) : selectedAlleles;
            final GenotypesContext reducedGenotypes = allelesToKeep.size() == 1 ? GATKVariantContextUtils.subsetToRefOnly(vc, defaultPloidy) :
                    AlleleSubsettingUtils.subsetAlleles(vc.getGenotypes(), defaultPloidy, vc.getAlleles(), allelesToKeep, gpc,
                            GenotypeAssignmentMethod.BEST_MATCH_TO_ORIGINAL);  //with no PLs in some reblocked GVCFs, no-calls are just going to cause problems, so keep 0/0 genotypes as such without trying to recall
            reducedVC = new VariantContextBuilder(vc).alleles(allelesToKeep).genotypes(reducedGenotypes).make();
        }

        //Calculate the expected total length of the PL arrays for this VC to warn the user in the case that they will be exceptionally large
        final long maxPLLength = GenotypeLikelihoods.numLikelihoods(reducedVC.getNAlleles(), reducedVC.getMaxPloidy(defaultPloidy));
        if(maxPLLength >= TOO_LONG_PL) {
            oneShotLogger.warn("Length of PL arrays for this VC(position:" + reducedVC.getStart() + ", alleles:" + reducedVC.getNAlleles()
                    + ", ploidy:" + reducedVC.getMaxPloidy(defaultPloidy) + ") is likely to reach " + maxPLLength + ", so processing may take a long time.");
        }

        final AFCalculationResult AFresult = alleleFrequencyCalculator.calculate(reducedVC, defaultPloidy);
        final Set<Allele> forcedAlleles = partialAlts.isEmpty()
                ? AssemblyBasedCallerUtils.allelesConsistentWithGivenAlleles(givenAlleles, vc) : partialAlts;
        final OutputAlleleSubset outputAlternativeAlleles = calculateOutputAlleleSubset(AFresult, vc, forcedAlleles);

        // note the math.abs is necessary because -10 * 0.0 => -0.0 which isn't nice
        final double log10Confidence =
                    !outputAlternativeAlleles.siteIsMonomorphic || configuration.annotateAllSitesWithPLs
                            ? AFresult.log10ProbOnlyRefAlleleExists() + 0.0 : AFresult.log10ProbVariantPresent() + 0.0;

        // Add 0.0 removes -0.0 occurrences.
        final double phredScaledConfidence = (-10.0 * log10Confidence) + 0.0;

        // return a null call if we don't pass the confidence cutoff or the most likely allele frequency is zero
        // skip this if we are already looking at a vc with NON_REF as the first alt allele i.e. if we are in GenotypeGVCFs
        if ( !passesEmitThreshold(phredScaledConfidence, outputAlternativeAlleles.siteIsMonomorphic) && !emitAllActiveSites()
                && noAllelesOrFirstAlleleIsNotNonRef(outputAlternativeAlleles.alleles) && forcedAlleles.isEmpty()) {
            return null;
        }

        // return a null call if we aren't forcing site emission and the only alt allele is a spanning deletion
        if (!emitAllActiveSites() && partialAlts.isEmpty() && outputAlternativeAlleles.alleles.size() == 1
                && Allele.SPAN_DEL.equals(outputAlternativeAlleles.alleles.get(0))) {
            return null;
        }

        // start constructing the resulting VC
        final List<Allele> outputAlleles = addPartialAlleles(outputAlternativeAlleles.outputAlleles(vc.getReference()), partialAlts);
        if (!useSampleDeletionHistory) {
            recordDeletions(vc, outputAlleles);
        }

        final VariantContextBuilder builder = new VariantContextBuilder(callSourceString(), vc.getContig(), vc.getStart(), vc.getEnd(), outputAlleles);

        // REF and spanning-deletion states cannot establish a site-specific variant probability.
        final List<Allele> modeledAlleles = AFresult.getAllelesUsedInGenotyping();
        final boolean omitInfiniteQual = useSampleDeletionHistory && emitAllActiveSites()
                && outputAlternativeAlleles.siteIsMonomorphic && outputAlleles.size() == 1
                && log10Confidence == Double.NEGATIVE_INFINITY && modeledAlleles.size() > 1
                && modeledAlleles.subList(1, modeledAlleles.size()).stream().allMatch(GATKVCFConstants::isSpanningDeletion);
        if (!omitInfiniteQual) {
            builder.log10PError(log10Confidence);
        }
        if ( ! passesCallThreshold(phredScaledConfidence) ) {
            builder.filter(GATKVCFConstants.LOW_QUAL_FILTER_NAME);
        }

        // create the genotypes
        //TODO: omit subsetting if output alleles is not a proper subset of vc.getAlleles
        final GenotypesContext genotypes = outputAlleles.size() == 1 ? GATKVariantContextUtils.subsetToRefOnly(vc, defaultPloidy) :
                AlleleSubsettingUtils.subsetAlleles(vc.getGenotypes(), defaultPloidy, vc.getAlleles(), outputAlleles, gpc, configuration.genotypeArgs.genotypeAssignmentMethod);

        // The unique original winner may itself be pruned. Do not turn it into a different call.
        for (final Genotype expected : independentCalls.values()) {
            final Genotype genotype = genotypes.get(expected.getSampleName());
            if (!GenotypeUtils.sameAlleleCopies(expected.getAlleles(), genotype.getAlleles())) {
                genotypes.replace(clearPhysicalPhase(new GenotypeBuilder(genotype), genotype)
                        .alleles(GATKVariantContextUtils.noCallAlleles(genotype.getPloidy())).noPL().noGQ().make());
            } else if (!expected.hasPL()) {
                genotypes.replace(new GenotypeBuilder(genotype).noPL().GQ(expected.getGQ()).make());
            }
        }

        if (configuration.genotypeArgs.usePosteriorProbabilitiesToCalculateQual && hasPosteriors(genotypes)) {
            final double log10NoVariantPosterior = phredNoVariantPosteriorProbability(outputAlleles, genotypes) * -.1;
            final double qualUpdate = !outputAlternativeAlleles.siteIsMonomorphic || configuration.annotateAllSitesWithPLs
                    ? log10NoVariantPosterior + 0.0 : MathUtils.log10OneMinusPow10(log10NoVariantPosterior) + 0.0;
            if (!Double.isNaN(qualUpdate) && (!omitInfiniteQual || Double.isFinite(qualUpdate))) {
                builder.log10PError(qualUpdate);
            }
        }

        // calculating strand bias involves overwriting data structures, so we do it last
        final Map<String, Object> attributes;
        if (partialAlts.stream().noneMatch(outputAlleles::contains)) {
            // GenotypeGVCFs can reject a final GT after its likelihoods have informed the AF model.
            final long mleAlleleNumber = useSampleDeletionHistory
                    ? reducedVC.getGenotypes().stream().filter(GenotypeUtils::genotypeIsUsableForAFCalculation)
                            .mapToLong(Genotype::getPloidy).sum()
                    : genotypes.stream().flatMap(g -> g.getAlleles().stream()).filter(Allele::isCalled).count();
            attributes = composeCallAttributes(vc, outputAlternativeAlleles.alternativeAlleleMLECounts(),
                    AFresult, outputAlleles, mleAlleleNumber);
        } else {
            attributes = new LinkedHashMap<>();
            addDiscoveredAlleleCount(vc, attributes);
        }

        return builder.genotypes(genotypes).attributes(attributes).make();
    }

    private List<Allele> addPartialAlleles(final List<Allele> selectedAlleles, final Set<Allele> partialAlts) {
        if (partialAlts.isEmpty()) {
            return selectedAlleles;
        }
        final List<Allele> candidates = new ArrayList<>(selectedAlleles);
        partialAlts.stream().filter(allele -> !selectedAlleles.contains(allele)).sorted().forEach(candidates::add);
        // Keep likelihood-selected alleles first. Stable ties among additions follow allele order, not sample order.
        final double[] priorities = new double[candidates.size()];
        Arrays.fill(priorities, 0, selectedAlleles.size(), 1);
        return AlleleSubsettingUtils.filterToMaxNumberOfAltAllelesBasedOnScores(
                configuration.genotypeArgs.maxAlternateAlleles, candidates, priorities);
    }

    protected double phredNoVariantPosteriorProbability(final List<Allele> alleles, final GenotypesContext gc) {
        return gc.stream()
                .mapToDouble(gt -> extractPNoAlt(alleles, gt))
                .filter(d -> !Double.isNaN(d))
                .reduce(Double.NaN, (a, b) -> Double.isNaN(a) ? b : (Double.isNaN(b) ? a : a + b) );
    }

    private double extractPNoAlt(final List<Allele> alleles, final Genotype gt) {
        final double[] gpArray = VariantContextGetters.getAttributeAsDoubleArray(gt, VCFConstants.GENOTYPE_POSTERIORS_KEY, () -> new double[]{Double.NaN}, Double.NaN);
        return extractPNoAlt(alleles, gt, gpArray);
    }

    private double extractPNoAlt(final List<Allele> alleles, final Genotype gt, final double[] posteriors) {
        if (!alleles.contains(Allele.SPAN_DEL)) {
            return posteriors[0] - Math.max(0, QualityUtils.phredSum(posteriors));
        } else {
            // here we need to get indices of genotypes composed of REF and * alleles
            final int ploidy = gt.getPloidy();
            final int spanDelIndex = alleles.indexOf(Allele.SPAN_DEL);
            // allele counts are in the GenotypeLikelihoodCalculator format of {ref index, ref count, span del index, span del count}
            final double[] nonVariantLog10Posteriors = IntStream.rangeClosed(0, ploidy)
                    .map(n -> GenotypeIndexCalculator.alleleCountsToIndex(0, ploidy - n, spanDelIndex, n))
                    .mapToDouble(n -> posteriors[n])
                    .toArray();

            // when the only alt allele is the spanning deletion the probability that the site is non-variant
            // may be so close to 1 that finite precision error in log10SumLog10 (called by phredSum) yields a positive value,
            // which is bogus.  Thus we cap it at 0. See AlleleFrequencyCalculator.
            return Math.max(0, QualityUtils.phredSum(nonVariantLog10Posteriors)) - Math.max(0, QualityUtils.phredSum(posteriors));
        }
    }

    //note that posteriors could be Phred-scaled or not depending on the VCF version (!) -- see also issue https://github.com/broadinstitute/gatk/issues/7390
    private boolean hasPosteriors(final GenotypesContext gc) {
        return gc.stream().anyMatch(g -> g.hasExtendedAttribute(VCFConstants.GENOTYPE_POSTERIORS_KEY));
    }

    public VariantContext calculateGenotypes(final VariantContext vc) {
        return calculateGenotypes(vc, null, Collections.emptyList());
    }

    @VisibleForTesting
    static boolean noAllelesOrFirstAlleleIsNotNonRef(List<Allele> altAlleles) {
        Utils.nonNull(altAlleles);
        return altAlleles.isEmpty() ||  altAlleles.get(0) != (Allele.NON_REF_ALLELE);
    }

    /**
     * What string to use as source of variant-context generated by this genotyper-engine.
     * @return never {@code null} nor empty.
     */
    protected abstract String callSourceString();

    /**
     * Holds information about the alternative allele subsetting based on supporting evidence, genotyping and
     * output modes.
     */
    private static class OutputAlleleSubset {
        private  final List<Allele> alleles;
        private  final boolean siteIsMonomorphic;
        private  final List<Integer> mleCounts;

        private OutputAlleleSubset(final List<Allele> alleles, final List<Integer> mleCounts, final boolean siteIsMonomorphic) {
            Utils.nonNull(alleles, "alleles");
            Utils.nonNull(mleCounts, "mleCounts");
            this.siteIsMonomorphic = siteIsMonomorphic;
            this.alleles = alleles;
            this.mleCounts = mleCounts;
        }

        private List<Allele> outputAlleles(final Allele referenceAllele) {
            return Stream.concat(Stream.of(referenceAllele), alleles.stream()).collect(Collectors.toList());
        }

        public List<Integer> alternativeAlleleMLECounts() {
            return mleCounts;
        }
    }


    /**
     * Provided the exact mode computations it returns the appropriate subset of alleles that progress to genotyping.
     * @param afCalculationResult the allele fraction calculation result.
     * @param vc the variant context
     * @param forcedAlleles alleles from the vc input that are consistent with forced alleles in the assembly region {@link AssemblyBasedCallerUtils#allelesConsistentWithGivenAlleles}
     * @return information about the alternative allele subsetting {@code null}.
     */
    private OutputAlleleSubset calculateOutputAlleleSubset(final AFCalculationResult afCalculationResult, final VariantContext vc, final Set<Allele> forcedAlleles) {
        final List<Allele> outputAlleles = new ArrayList<>();
        final List<Integer> mleCounts = new ArrayList<>();
        boolean siteIsMonomorphic = true;
        final List<Allele> alleles = afCalculationResult.getAllelesUsedInGenotyping();
        final int alternativeAlleleCount = alleles.size() - 1;
        int referenceAlleleSize = 0;

        for (final Allele allele : alleles) {
            if (allele.isReference() ) {
                referenceAlleleSize = allele.length();
            } else {
                // we want to keep the NON_REF symbolic allele but only in the absence of a non-symbolic allele, e.g.
                // if we combined a ref / NON_REF gVCF with a ref / alt gVCF
                final boolean isNonRefWhichIsLoneAltAllele = alternativeAlleleCount == 1 && allele.equals(Allele.NON_REF_ALLELE);
                final boolean isPlausible = afCalculationResult.passesThreshold(allele, configuration.genotypeArgs.standardConfidenceForCalling);

                //it's possible that the upstream deletion that spanned this site was not emitted, mooting the symbolic spanning deletion allele
                final boolean isSpuriousSpanningDeletion = GATKVCFConstants.isSpanningDeletion(allele) && !isVcCoveredByDeletion(vc);

                final boolean toOutput = (isPlausible || forceKeepAllele(allele) || isNonRefWhichIsLoneAltAllele || forcedAlleles.contains(allele) ) && !isSpuriousSpanningDeletion;

                siteIsMonomorphic &= !(isPlausible && !isSpuriousSpanningDeletion);

                if (toOutput) {
                    outputAlleles.add(allele);
                    mleCounts.add(afCalculationResult.getAlleleCountAtMLE(allele));
                }
            }
        }

        return new OutputAlleleSubset(outputAlleles,mleCounts,siteIsMonomorphic);
    }

    void clearUpstreamDeletionsLoc() {
        upstreamDeletionsLoc.clear();
    }

    /**
     *  Record emitted deletions in order to remove downstream spanning deletion alleles that are not covered by any emitted deletion.
     *  In addition to recording new deletions, this method culls previously-recorded deletions that end before the current variant
     *  context.  This assumes that variants are traversed in order.
     *
     * @param vc                VariantContext, potentially multiallelic and potentially containing one or more deletion alleles
     * @param emittedAlleles    The subset of the variant's alt alleles that are actually emitted
     */
    @VisibleForTesting
    void recordDeletions(final VariantContext vc, final Collection<Allele> emittedAlleles) {
        recordDeletions(vc, emittedAlleles, false);
    }

    /** Record only concrete deletions present in the accepted sample genotypes. */
    public void recordSampleDeletions(final VariantContext vc) {
        recordDeletions(vc, vc.getAlternateAlleles(), true);
    }

    private void recordDeletions(final VariantContext vc, final Collection<Allele> emittedAlleles,
                                 final boolean requireCarrier) {
        while (!upstreamDeletionsLoc.isEmpty() && (!upstreamDeletionsLoc.peek().span().contigsMatch(vc)
                || upstreamDeletionsLoc.peek().span().getEnd() < vc.getStart())) {
            upstreamDeletionsLoc.poll();
        }

        final Object parentRecord = requireCarrier ? new Object() : null;
        for (final Allele allele : emittedAlleles) {
            if (GATKVCFConstants.isSpanningDeletion(allele) || allele.isSymbolic() || !allele.isCalled()
                    || allele.length() >= vc.getReference().length()) {
                continue;
            }
            final byte[] ref = vc.getReference().getBases();
            final byte[] alt = allele.getBases();
            // Reserve a shared left anchor, then trim this REF/ALT pair suffix-first as in GATK normalization.
            final int anchor = ref[0] == alt[0] ? 1 : 0;
            final IndexRange refRange = new IndexRange(anchor, ref.length);
            final IndexRange altRange = new IndexRange(anchor, alt.length);
            final int suffixTrim = Math.min(AlignmentUtils.normalizeAlleles(List.of(ref, alt),
                    List.of(refRange, altRange), 0, true).getRight(), alt.length - 1);
            // EventMap can substitute the anchor in a SNP + deletion. Strip suffix padding
            // without consuming that base. At POS 1, use the right-padding rule below.
            if (alt.length - suffixTrim == 1 && vc.getStart() > 1) {
                registerDeletion(vc, allele, vc.getStart(), vc.getStart() + ref.length - suffixTrim - 1, parentRecord);
            } else if (altRange.size() == 0) {
                // Coverage uses a strict lower bound. A right-padded deletion cannot justify another call at its own start.
                final int lowerBound = vc.getStart() + Math.max(0, refRange.getStart() - 1);
                final int end = vc.getStart() + refRange.getEnd() - 1;
                if (lowerBound < end) {
                    registerDeletion(vc, allele, lowerBound, end, parentRecord);
                }
            } else {
                // Preserve the historical net-length estimate for compound alleles with unresolved deletion coordinates.
                registerDeletion(vc, allele, vc.getStart(), vc.getStart() + ref.length - alt.length, parentRecord);
            }
        }
    }

    /**
     * Is the variant context covered by an upstream deletion?
     *
     * @param vc    variant context
     * @return  true if the location is covered by an upstream deletion, false otherwise
     */
    boolean isVcCoveredByDeletion(final VariantContext vc) {
        // note: the code below seems like it's duplicating Locatable.overlaps, but here if the upstream deletion
        // has the same start as the vc we don't want to count it
        return upstreamDeletionsLoc.stream().anyMatch(deletion -> covers(deletion, vc));
    }

    private static boolean covers(final UpstreamDeletion deletion, final VariantContext vc) {
        final SimpleInterval span = deletion.span();
        return span.contigsMatch(vc) && span.getStart() < vc.getStart() && vc.getStart() <= span.getEnd();
    }

    private Map<String, Integer> spanningDeletionDosage(final VariantContext vc) {
        final Map<Object, Map<String, Integer>> byParent = new IdentityHashMap<>();
        final Map<String, Map<String, BitSet>> byPhaseSet = new HashMap<>();
        for (final UpstreamDeletion deletion : upstreamDeletionsLoc) {
            if (!covers(deletion, vc)) {
                continue;
            }
            final Map<String, Integer> counts = byParent.computeIfAbsent(deletion.parentRecord(), ignored -> new HashMap<>());
            deletion.samples().forEach((sample, copies) -> {
                counts.merge(sample, copies.dosage(), Integer::sum);
                if (copies.phaseSet() != null) {
                    byPhaseSet.computeIfAbsent(sample, ignored -> new HashMap<>())
                            .computeIfAbsent(copies.phaseSet(), ignored -> new BitSet()).or(copies.phasedCopies());
                }
            });
        }
        // Alleles at one parent occupy distinct slots. Across parents, combine only slots in a common phase set.
        final Map<String, Integer> dosage = new HashMap<>();
        byParent.values().forEach(parent -> parent.forEach((sample, count) -> dosage.merge(sample, count, Math::max)));
        byPhaseSet.forEach((sample, groups) -> groups.values().forEach(slots -> dosage.merge(sample, slots.cardinality(), Math::max)));
        return dosage;
    }

    private void registerDeletion(final VariantContext vc, final Allele allele, final int start, final int end,
                                  final Object parentRecord) {
        final Map<String, DeletedCopies> samples = new HashMap<>();
        if (parentRecord != null) {
            for (final Genotype genotype : vc.getGenotypes()) {
                if (!genotype.getAlleles().contains(allele)) {
                    continue;
                }
                List<Allele> ordered = genotype.getAlleles();
                String phaseSet = null;
                if (genotype.isCalled() && !genotype.isMixed()) {
                    final Object ps = genotype.getExtendedAttribute(VCFConstants.PHASE_SET_KEY);
                    if (genotype.isPhased() && ps == null) {
                        // Covering entries already share the contig, and dosage groups are per sample and ploidy.
                        phaseSet = "IMPLICIT";
                    } else if (genotype.isPhased() && !ps.toString().equals(".")) {
                        phaseSet = "PS:" + ps;
                    } else {
                        final Object pid = genotype.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY);
                        final Object pgt = genotype.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY);
                        if (pid != null && !pid.toString().equals(".") && pgt != null) {
                            final List<Allele> legacy = GenotypeUtils.decodeLegacyPhysicalPhase(
                                    pgt.toString(), vc.getAlleles(), ordered, genotype.isPhased());
                            if (!legacy.isEmpty()) {
                                ordered = legacy;
                                phaseSet = "PID:" + pid;
                            }
                        }
                    }
                }
                final BitSet copies = new BitSet();
                for (int i = 0; i < ordered.size(); i++) {
                    if (ordered.get(i).equals(allele)) {
                        copies.set(i);
                    }
                }
                samples.put(genotype.getSampleName(), new DeletedCopies(copies.cardinality(),
                        phaseSet == null ? null : genotype.getPloidy() + ":" + phaseSet, copies));
            }
        }
        if (parentRecord == null || !samples.isEmpty()) {
            upstreamDeletionsLoc.add(new UpstreamDeletion(new SimpleInterval(vc.getContig(), start, end), parentRecord, samples));
        }
    }

    /**
     * Checks whether even if the allele is not well supported by the data, we should keep it for genotyping.
     *
     * @param allele target allele.
     *
     * @return {@code true} iff we need to keep this alleles even if does not seem plausible.
     */
    protected abstract boolean forceKeepAllele(final Allele allele);


    /**
     * Checks whether the variant context has too many alternative alleles for progress to genotyping the site.
     * <p>
     *     AF calculation may get into trouble with too many alternative alleles.
     * </p>
     *
     * @param vc the variant context to evaluate.
     *
     * @throws NullPointerException if {@code vc} is {@code null}.
     *
     * @return {@code true} iff there is too many alternative alleles based on
     * {@link GenotypeLikelihoods#MAX_DIPLOID_ALT_ALLELES_THAT_CAN_BE_GENOTYPED}.
     */
    protected final boolean cannotBeGenotyped(final VariantContext vc) {
        if (vc.getNAlleles() <= GenotypeLikelihoods.MAX_DIPLOID_ALT_ALLELES_THAT_CAN_BE_GENOTYPED
                // likelihoods may be missing when reading from GenomicsDB if there are more alts that GDB args allow
                // so ensure all genotypes (outside of 0/0 and ./.) have likelihoods
            && vc.getGenotypes().stream().filter( g -> !(g.isNoCall() || g.isHomRef()) ).allMatch(Genotype::hasLikelihoods)
                // if all sites are no calls or hom refs then keep a site where any samples have likelihoods
            && vc.getGenotypes().stream().anyMatch(Genotype::hasLikelihoods)) {
            return false;
        }
        // protect against too many alternate alleles that we can't even run AF on:
        if (vc.getNAlleles() > GenotypeLikelihoods.MAX_DIPLOID_ALT_ALLELES_THAT_CAN_BE_GENOTYPED) {
            logger.warn("Attempting to genotype more than " + GenotypeLikelihoods.MAX_DIPLOID_ALT_ALLELES_THAT_CAN_BE_GENOTYPED +
                    " alleles. Site will be skipped at location " + vc.getContig() + ":" + vc.getStart());
            return true;
        } else {
            logger.warn("Some genotypes contained insufficient data to recalculate site and allele qualities. Site will be skipped at location "
                    + vc.getContig() + ":" + vc.getStart());
            return true;
        }
    }

    /**
     * Whether or not all calls at any region over the activity threshold should be emitted regardless of confidence.
     * This does not necessarily emit calls for all sites in a region (see {@link OutputMode}).
     */
    protected boolean emitAllActiveSites() {
        return configuration.outputMode == OutputMode.EMIT_ALL_ACTIVE_SITES;
    }

    protected final boolean passesEmitThreshold(final double conf, final boolean bestGuessIsRef) {
        return (configuration.outputMode == OutputMode.EMIT_ALL_CONFIDENT_SITES || !bestGuessIsRef) &&
                passesCallThreshold(conf);
    }

    protected final boolean passesCallThreshold(final double conf) {
        return conf >= configuration.genotypeArgs.standardConfidenceForCalling;
    }

    protected Map<String,Object> composeCallAttributes(final VariantContext vc, final List<Integer> alleleCountsofMLE,
                                                       final AFCalculationResult AFresult, final List<Allele> allAllelesToUse, final long mleAlleleNumber) {
        final Map<String, Object> attributes = new LinkedHashMap<>();

        // add the MLE AC and AF annotations
        if (!alleleCountsofMLE.isEmpty()) {
            attributes.put(GATKVCFConstants.MLE_ALLELE_COUNT_KEY, alleleCountsofMLE);
            if (mleAlleleNumber > 0) {
                attributes.put(GATKVCFConstants.MLE_ALLELE_FREQUENCY_KEY, alleleCountsofMLE.stream()
                        .map(count -> Math.min(1.0, (double) count / mleAlleleNumber)).collect(Collectors.toList()));
            }
        }

        if (doAlleleSpecificCalcs){
            List<Integer> perAlleleQuals = new ArrayList<>();
            //Per-allele quals are not calculated for biallelic sites
            if (AFresult.getAllelesUsedInGenotyping().size() > 2) {
                for (final Allele a : allAllelesToUse) {
                    if (a.isNonReference()) {
                        //*-10 to convert from log10-scale to Phred-scale, as QUALs are typically represented
                        perAlleleQuals.add((int)Math.round(AFresult.getLog10PosteriorOfAlleleAbsent(a)*-10));
                    }
                }
            }
            else {
                //*-10 to convert from log10-scale to Phred-scale, as QUALs are typically represented
                perAlleleQuals.add((int)Math.round(AFresult.log10ProbOnlyRefAlleleExists()*-10));
            }

            attributes.put(GATKVCFConstants.AS_QUAL_KEY, perAlleleQuals.stream().mapToInt(q -> Math.round(q)).boxed().collect(Collectors.toList()));
        }

        addDiscoveredAlleleCount(vc, attributes);
        return attributes;
    }

    private void addDiscoveredAlleleCount(final VariantContext vc, final Map<String, Object> attributes) {
        if (configuration.genotypeArgs.ANNOTATE_NUMBER_OF_ALLELES_DISCOVERED) {
            attributes.put(GATKVCFConstants.NUMBER_OF_DISCOVERED_ALLELES_KEY, vc.getAlternateAlleles().size());
        }
    }

    /**
     * Calculates the active state profile value for a single sample.
     *
     * @param log10GenotypeLikelihoods the single sample genotype likelihoods.
     * @return log10 probability from 0 to -Infinity.
     */
    public double calculateSingleSampleRefVsAnyActiveStateProfileValue(final double[] log10GenotypeLikelihoods) {
        Utils.nonNull(log10GenotypeLikelihoods, "the input likelihoods cannot be null");
        return alleleFrequencyCalculator.calculateSingleSampleBiallelicNonRefPosterior(log10GenotypeLikelihoods, true);
    }
}
