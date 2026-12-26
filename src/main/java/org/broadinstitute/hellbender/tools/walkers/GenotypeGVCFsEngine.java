package org.broadinstitute.hellbender.tools.walkers;


import com.google.common.annotations.VisibleForTesting;
import htsjdk.samtools.util.Locatable;
import htsjdk.variant.variantcontext.*;
import htsjdk.variant.variantcontext.writer.VariantContextWriter;
import htsjdk.variant.vcf.*;
import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import org.broadinstitute.hellbender.cmdline.argumentcollections.DbsnpArgumentCollection;
import org.broadinstitute.hellbender.engine.FeatureContext;
import org.broadinstitute.hellbender.engine.ReferenceContext;
import org.broadinstitute.hellbender.utils.dragstr.DragstrParams;
import org.broadinstitute.hellbender.tools.walkers.annotator.*;
import org.broadinstitute.hellbender.tools.walkers.annotator.allelespecific.AS_RMSMappingQuality;
import org.broadinstitute.hellbender.tools.walkers.genotyper.*;
import org.broadinstitute.hellbender.utils.GenotypeUtils;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.Utils;
import org.broadinstitute.hellbender.utils.genotyper.IndexedSampleList;
import org.broadinstitute.hellbender.utils.genotyper.SampleList;
import org.broadinstitute.hellbender.utils.variant.GATKVCFConstants;
import org.broadinstitute.hellbender.utils.variant.GATKVCFHeaderLines;
import org.broadinstitute.hellbender.utils.variant.GATKVariantContextUtils;
import org.broadinstitute.hellbender.utils.variant.VariantContextGetters;

import java.util.*;
import java.util.stream.Collectors;

/**
 * Engine class to allow for other classes to replicate the behavior of GenotypeGVCFs. See {@link GenotypeGVCFs} for details
 *
 * Usage:
 * -Pass the genotype args into the constructor, which will the initialize the engine completely
 * Get the appropriate writer and write the appropriate header via {@link #setupVCFWriter}
 * Repeatedly call {@link #callRegion} to call variants in each region, and add them to your writer
 */

public class GenotypeGVCFsEngine
{
    private static final Logger logger = LogManager.getLogger(GenotypeGVCFsEngine.class);
    private static final String GVCF_BLOCK = "GVCFBlock";

    //the annotation engine
    private VariantAnnotatorEngine annotationEngine = null;

    //the genotyping engine
    private GenotypingEngine<?> forceOutputGenotypingEngine = null;
    private MinimalGenotypingEngine genotypingEngine = null;

    // the INFO field annotation key names to remove
    private final List<String> infoFieldAnnotationKeyNamesToRemove = new ArrayList<>();

    private GenotypeCalculationArgumentCollection genotypeArgs;

    // INFO Header names that require alt alleles
    final LinkedHashSet<String> infoHeaderAltAllelesLineNames = new LinkedHashSet<>();

    private boolean includeNonVariants;

    private VCFHeader outputHeader;

    private SampleList samples;

    private DragstrParams dragStrParams;

    final VCFHeader inputVCFHeader;

    final boolean   keepSB;

    /**
     * Create and initialize a new GenotypeGVCFsEngine given a collection of GenotypeGVCF arguments and a VCF header
     *  @param annotationEngine variantAnnotatorEngine with annotations to process already added
     * @param genotypeArgs command-line arguments for the GenotypeGVCFs caller
     * @param includeNonVariants true to save INFO header names that require alt alleles
     * @param inputVCFHeader header for the VCF
     * @param keepSB keep SB attribute (STRAND_BIAS_BY_SAMPLE)
     */
    public GenotypeGVCFsEngine(final VariantAnnotatorEngine annotationEngine, final GenotypeCalculationArgumentCollection genotypeArgs,
                               final boolean includeNonVariants, final VCFHeader inputVCFHeader, final boolean keepSB)
    {
        this.annotationEngine = annotationEngine;
        this.genotypeArgs = genotypeArgs;
        this.includeNonVariants = includeNonVariants;
        this.inputVCFHeader = inputVCFHeader;
        this.keepSB = keepSB;
        initialize();
    }

    private void initialize()
    {
        samples = new IndexedSampleList(inputVCFHeader.getGenotypeSamples()); //todo should this be getSampleNamesInOrder?

        // Request INFO field annotations inheriting from RankSumTest and RMSAnnotation added to remove list
        for ( final InfoFieldAnnotation annotation :  annotationEngine.getInfoAnnotations() ) {
            if ( annotation instanceof RankSumTest ||
                    annotation instanceof AS_RMSMappingQuality ||
                    annotation instanceof RMSMappingQuality) {
                final List<String> keyNames = annotation.getKeyNames();
                if ( !keyNames.isEmpty() ) {
                    infoFieldAnnotationKeyNamesToRemove.add(keyNames.get(0));
                }
            }
        }

        // We only want the engine to generate the AS_QUAL key if we are using AlleleSpecific annotations.
        genotypingEngine = new MinimalGenotypingEngine(createMinimalArgs(false), samples,
                annotationEngine.getInfoAnnotations().stream().anyMatch(AnnotationUtils::isAlleleSpecific), this.dragStrParams);
        forceOutputGenotypingEngine = new MinimalGenotypingEngine(createMinimalArgs(true), samples,
                annotationEngine.getInfoAnnotations().stream().anyMatch(AnnotationUtils::isAlleleSpecific), null, genotypingEngine);

        if ( includeNonVariants ) {
            // Save INFO header names that require alt alleles
            for ( final VCFHeaderLine headerLine : inputVCFHeader.getMetaDataInInputOrder() ) {
                if (headerLine instanceof VCFInfoHeaderLine ) {
                    if (((VCFInfoHeaderLine) headerLine).getCountType() == VCFHeaderLineCount.A) {
                        infoHeaderAltAllelesLineNames.add(((VCFInfoHeaderLine) headerLine).getID());
                    }
                }
            }
        }
    }

    public VariantContext callRegion(Locatable loc, List<VariantContext> variants, ReferenceContext ref, FeatureContext features,
                                     ReferenceConfidenceVariantContextMerger merger, boolean somaticInput, double tlodThreshold,
                                     double sqThreshold, double afTolerance, final boolean outputNonVariants) //do work for apply
    {
        final List<VariantContext> variantsToProcess = getVariantSubsetToProcess(loc, variants);

        if (dragStrParams == null || genotypeArgs.dontUseDragstrPriors) {
            ref.setWindow(10, 10); //TODO this matches the gatk3 behavior but may be unnecessary
        } else {
            ref.setWindow(dragStrParams.maximumLengthInBasePairs(), dragStrParams.maximumLengthInBasePairs());
        }
        genotypingEngine.setReferenceContext(ref);
        final List<VariantContext> selected = !somaticInput && variantsToProcess.size() > 1 && inputVCFHeader.getNGenotypeSamples() > 1
                ? selectCohortLocusGenotypes(loc, variantsToProcess) : variantsToProcess;
        final List<VariantContext> exactStarts = somaticInput ? Collections.emptyList()
                : selected.stream().filter(record -> record.getStart() == loc.getStart()).limit(2).toList();
        final VariantContext mergedVC = merger.merge(selected, loc, ref.getBase(), true, false);
        final VariantContext regenotypedVC = somaticInput ? regenotypeSomaticVC(mergedVC, ref, features, outputNonVariants, tlodThreshold, sqThreshold, afTolerance) :
                regenotypeVC(mergedVC, ref, features, outputNonVariants, exactStarts.size() == 1 ? exactStarts.get(0) : null);

        if (!somaticInput && regenotypedVC != null) {
            genotypingEngine.recordSampleDeletions(regenotypedVC);
        }
        return regenotypedVC;
    }


    /**
     * Re-genotype (and re-annotate) a combined genomic VC
     * @return a new VariantContext or null if the site turned monomorphic and we don't want such sites
     */
    private VariantContext regenotypeVC(final VariantContext originalVC, final ReferenceContext ref, final FeatureContext features,
                                       final boolean includeNonVariants, final VariantContext phaseSource) {
        Utils.nonNull(originalVC);

        final VariantContext result;
        boolean preserveForcedCalls = false;

        // only re-genotype polymorphic sites
        if ( originalVC.isVariant()  && originalVC.getAttributeAsInt(VCFConstants.DEPTH_KEY,0) > 0 ) {
            // note that the calculateGenotypes method also calculates the QUAL score
            final GenotypingEngine.GVCFGenotypingResult genotyped =
                    (includeNonVariants ? forceOutputGenotypingEngine : genotypingEngine).calculateGVCFGenotypes(originalVC, phaseSource);
            final VariantContext regenotypedVC = genotyped.call();
            if (regenotypedVC == null) {
                return null;
            }
            if (GATKVariantContextUtils.isProperlyPolymorphic(regenotypedVC) || includeNonVariants) {
                // Note that reversetrimAlleles must be performed after the annotations are finalized because the reducible annotation data maps
                // were generated and keyed on the un reverseTrimmed alleles from the starting VariantContexts. Thus reversing the order will make
                // it difficult to recover the data mapping due to the keyed alleles no longer being present in the variant context.
                preserveForcedCalls = genotyped.preserveForcedCalls();
                final VariantContext phased = restorePhase(regenotypedVC, phaseSource, originalVC.getReference());
                final VariantContext withGenotypingAnnotations =
                        addGenotypingAnnotations(originalVC, phased, genotyped.prunedDiploidLikelihoods(),
                                genotyped.prunedGenotypeEvidence());
                final VariantContext withAnnotations = annotationEngine.finalizeAnnotations(withGenotypingAnnotations, originalVC);
                final int[] relevantIndices = regenotypedVC.getAlleles().stream().mapToInt(a -> originalVC.getAlleles().indexOf(a)).toArray();
                final VariantContext trimmed = GATKVariantContextUtils.reverseTrimAlleles(withAnnotations);
                final GenotypesContext updatedGTs = subsetAlleleSpecificFormatFields(outputHeader, trimmed.getGenotypes(), relevantIndices);
                result = new VariantContextBuilder(trimmed).genotypes(updatedGTs).make();
            } else {
                return null;
            }
        } else {
            result = originalVC;
        }


        // if it turned monomorphic then we either need to ignore or fix such sites
        // Note that the order of these actions matters and is different for polymorphic and monomorphic sites.
        // For polymorphic sites we need to make sure e.g. the SB tag is sent to the annotation engine and then removed later.
        // For monomorphic sites we need to make sure e.g. the hom ref genotypes are created and only then are passed to the annotation engine.
        // We could theoretically make 2 passes to re-create the genotypes, but that gets extremely expensive with large sample sizes.
        // Note that we also check depth because the previous conditions were also contingent on depth
        if (result.isPolymorphicInSamples()  && result.getAttributeAsInt(VCFConstants.DEPTH_KEY,0) > 0) {
            // For polymorphic sites we need to make sure e.g. the SB tag is sent to the annotation engine and then removed later.
            final VariantContextBuilder vcBuilder = new VariantContextBuilder(result);
            //don't count sites with no depth and no confidence towards things like AN and InbreedingCoeff
            vcBuilder.genotypes(assignNoCallsAnnotationExcludedGenotypes(result.getGenotypes()));
            VariantContext annotated = annotationEngine.annotateContext(vcBuilder.make(), features, ref, null, a -> true);
            return new VariantContextBuilder(annotated).genotypes(cleanupGenotypeAnnotations(annotated, false, keepSB)).make();
        } else if (includeNonVariants) {
            // For monomorphic sites we need to make sure e.g. the hom ref genotypes are created and only then are passed to the annotation engine.
            VariantContext preannotated = new VariantContextBuilder(result)
                    .genotypes(cleanupGenotypeAnnotations(result, true, false, preserveForcedCalls)).make();
            final boolean annotatePreservedCounts = preserveForcedCalls && !result.isVariant()
                    && annotationEngine.getInfoAnnotations().stream().anyMatch(ChromosomeCounts.class::isInstance);
            final VariantContext annotated = annotationEngine.annotateContext(preannotated, features, ref, null,
                    a -> annotationShouldBeSkippedForHomRefSites(a) || (annotatePreservedCounts && a instanceof ChromosomeCounts));
            // ChromosomeCounts omits AN when no genotypes are called. Keep the explicit zero on this path.
            return annotatePreservedCounts && !annotated.hasAttribute(VCFConstants.ALLELE_NUMBER_KEY)
                    ? new VariantContextBuilder(annotated).attribute(VCFConstants.ALLELE_NUMBER_KEY, 0).make()
                    : annotated;
        } else {
            return null;
        }
    }

    private static VariantContext restorePhase(final VariantContext call, final VariantContext source, final Allele mergedReference) {
        if (call.getGenotypes().stream().noneMatch(GenotypeGVCFsEngine::hasPhysicalPhase)
                && (source == null || source.getGenotypes().stream().noneMatch(GenotypeGVCFsEngine::hasPhysicalPhase))) {
            return call;
        }
        final List<Allele> mapped = source == null ? Collections.emptyList()
                : ReferenceConfidenceVariantContextMerger.remapAlleles(source, mergedReference);
        final GenotypesContext genotypes = GenotypesContext.create(call.getNSamples());
        for (final Genotype genotype : call.getGenotypes()) {
            final Genotype input = source == null ? null : source.getGenotype(genotype.getSampleName());
            if (!hasPhysicalPhase(genotype) && (input == null || !hasPhysicalPhase(input))) {
                genotypes.add(genotype);
                continue;
            }
            final Map<String, Object> attrs = new HashMap<>(genotype.getExtendedAttributes());
            attrs.remove(VCFConstants.PHASE_SET_KEY);
            attrs.remove(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY);
            attrs.remove(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY);
            final GenotypeBuilder builder = new GenotypeBuilder(genotype).phased(false);
            if (input != null && genotype.isCalled() && !genotype.isMixed() && !input.isMixed()
                    && input.getPloidy() == genotype.getPloidy()) {
                final List<Allele> ordered = input.isNoCall() ? List.of() : input.getAlleles().stream()
                        .map(allele -> mapped.get(source.getAlleleIndex(allele))).toList();
                if (input.isNoCall() || GenotypeUtils.sameAlleleCopies(ordered, genotype.getAlleles())) {
                    final Object ps = input.getExtendedAttribute(VCFConstants.PHASE_SET_KEY);
                    final boolean explicitPS = ps != null && !ps.toString().equals(VCFConstants.MISSING_VALUE_v4);
                    final Object pid = input.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY);
                    final String pgt = pid == null || pid.toString().equals(VCFConstants.MISSING_VALUE_v4) ? null
                            : physicalPhase(call, source, input, mapped, genotype);
                    if (input.isPhased() && !input.isNoCall()) {
                        builder.alleles(ordered).phased(true);
                        if (explicitPS) {
                            attrs.put(VCFConstants.PHASE_SET_KEY, ps);
                        }
                    }
                    if (pgt != null) {
                        attrs.put(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY, pgt);
                        attrs.put(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_ID_KEY, pid);
                        // A combined gVCF can preserve phase tags while replacing its GT with a placeholder.
                        if (input.isNoCall() && explicitPS) {
                            if (input.isPhased()) {
                                builder.alleles(GenotypeUtils.decodeLegacyPhysicalPhase(pgt, call.getAlleles(),
                                        genotype.getAlleles(), false)).phased(true);
                            }
                            attrs.put(VCFConstants.PHASE_SET_KEY, ps);
                        }
                    }
                }
            }
            genotypes.add(builder.noAttributes().attributes(attrs).make());
        }
        return new VariantContextBuilder(call).genotypes(genotypes).make();
    }

    private static boolean hasPhysicalPhase(final Genotype genotype) {
        return genotype.isPhased() || genotype.hasExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY);
    }

    private static String physicalPhase(final VariantContext call, final VariantContext source, final Genotype input,
                                        final List<Allele> mapped, final Genotype genotype) {
        final Object pgt = input.getExtendedAttribute(GATKVCFConstants.HAPLOTYPE_CALLER_PHASING_GT_KEY);
        if (pgt == null) {
            return null;
        }
        final String encoded = pgt.toString();
        final List<Allele> indexed = GenotypeUtils.decodePhasedAlleles(encoded, mapped, genotype.getPloidy());
        List<Allele> remapped = input.isNoCall() ? indexed : GenotypeUtils.decodeLegacyPhysicalPhase(
                encoded, source.getAlleles(), input.getAlleles(), input.isPhased()).stream()
                .map(a -> mapped.get(source.getAlleleIndex(a))).toList();
        final List<Allele> called = genotype.getAlleles();
        if (input.isNoCall() && !GenotypeUtils.sameAlleleCopies(remapped, called)) {
            if (indexed.stream().anyMatch(a -> a.isNonReference() && !a.isSymbolic() && !called.contains(a))) {
                return null;
            }
            // Only use legacy binary phase for a placeholder if its original PLs identify the same copies.
            final int[] pls = input.getPL();
            final int best = pls != null && pls.length == GenotypeLikelihoods.numLikelihoods(mapped.size(), input.getPloidy())
                    ? GenotypeUtils.uniqueBestLikelihood(pls) : -1;
            if (best >= 0) {
                final List<Allele> sourceCopies = GenotypesCache.get(input.getPloidy(), best).asAlleleList(source.getAlleles());
                remapped = GenotypeUtils.decodeLegacyPhysicalPhase(encoded, source.getAlleles(), sourceCopies, false).stream()
                        .map(a -> mapped.get(source.getAlleleIndex(a))).toList();
            }
        }
        if (!GenotypeUtils.sameAlleleCopies(remapped, called)) {
            // HaplotypeCaller historically encoded homozygous ALT phase with the binary heterozygous marker.
            if (genotype.getPloidy() != 2 || !genotype.isHomVar() || called.get(0).isSymbolic()
                    || !(encoded.equals("0|1") || encoded.equals("1|0")) || !indexed.contains(called.get(0))) {
                return null;
            }
            remapped = called;
        }
        if (remapped.equals(GenotypeUtils.decodeLegacyPhysicalPhase(encoded, call.getAlleles(), called, false))) {
            return encoded;
        }
        return remapped.stream().map(a -> Integer.toString(call.getAlleleIndex(a))).collect(Collectors.joining("|"));
    }

    private static boolean annotationShouldBeSkippedForHomRefSites(VariantAnnotation annotation) {
        return annotation instanceof RankSumTest || annotation instanceof RMSMappingQuality || annotation instanceof AS_RMSMappingQuality;
    }

    private GenotypesContext subsetAlleleSpecificFormatFields(final VCFHeader outputHeader, final GenotypesContext originalGs, final int[] relevantIndices) {
        final GenotypesContext newGTs = GenotypesContext.create(originalGs.size());
        for (final Genotype g : originalGs) {
            final GenotypeBuilder gb = new GenotypeBuilder(g);
            final Set<String> keys = g.getExtendedAttributes().keySet();
            for (final String key : keys) {
                final VCFFormatHeaderLine headerLine = outputHeader.getFormatHeaderLine(key);
                final Object attribute;
                if (headerLine.getCountType().equals(VCFHeaderLineCount.INTEGER) && headerLine.getCount() == 1) {
                    attribute = g.getAnyAttribute(key);
                }
                else {
                    attribute = ReferenceConfidenceVariantContextMerger.generateAnnotationValueVector(headerLine.getCountType(),
                            VariantContextGetters.attributeToList(g.getAnyAttribute(key)), relevantIndices);
                }
                gb.attribute(key, attribute);
            }
            newGTs.add(gb.make());
        }
        return newGTs;
    }

    /**
     * Add genotyping-based annotations to the new VC
     *
     * @param originalVC the original VC before genotype assignment
     * @param newVC the new non-null VC
     * @return a non-null VC
     */
    private VariantContext addGenotypingAnnotations(final VariantContext originalVC, final VariantContext newVC,
                                                    final boolean prunedDiploidLikelihoods, final boolean prunedGenotypeEvidence) {
        // we want to carry forward the attributes from the original VC but make sure to add the MLE-based annotations and any other annotations generated by the genotyper.
        final Map<String, Object> attrs = new LinkedHashMap<>(originalVC.getAttributes());
        if (prunedDiploidLikelihoods) {
            attrs.remove(GATKVCFConstants.INBREEDING_COEFFICIENT_KEY);
            attrs.remove(GATKVCFConstants.AS_INBREEDING_COEFFICIENT_KEY);
        }
        if (prunedDiploidLikelihoods || !newVC.hasLog10PError()) {
            attrs.remove(GATKVCFConstants.EXCESS_HET_KEY);
        }
        if (prunedGenotypeEvidence || !newVC.hasLog10PError()) {
            attrs.remove(GATKVCFConstants.RAW_GENOTYPE_COUNT_KEY);
        }
        // GenotypeSummaries may abstain after a contributing GQ is removed or changed.
        if ((attrs.containsKey(GATKVCFConstants.GQ_MEAN_KEY) || attrs.containsKey(GATKVCFConstants.GQ_STDEV_KEY))
                && originalVC.getGenotypes().stream().filter(Genotype::hasGQ).anyMatch(original -> {
                    final Genotype updated = newVC.getGenotype(original.getSampleName());
                    return updated == null || updated.getGQ() != original.getGQ();
                })) {
            attrs.remove(GATKVCFConstants.GQ_MEAN_KEY);
            attrs.remove(GATKVCFConstants.GQ_STDEV_KEY);
        }
        for (final String key : List.of(GATKVCFConstants.MLE_ALLELE_COUNT_KEY, GATKVCFConstants.MLE_ALLELE_FREQUENCY_KEY)) {
            attrs.remove(key);
            if (newVC.hasAttribute(key)) {
                attrs.put(key, newVC.getAttribute(key));
            }
        }
        if (!newVC.hasLog10PError()) {
            List.of(GATKVCFConstants.AS_QUAL_KEY, GATKVCFConstants.RAW_QUAL_APPROX_KEY, GATKVCFConstants.AS_RAW_QUAL_APPROX_KEY,
                    GATKVCFConstants.QUAL_BY_DEPTH_KEY, GATKVCFConstants.AS_QUAL_BY_DEPTH_KEY).forEach(attrs::remove);
        }
        if (newVC.hasAttribute(GATKVCFConstants.NUMBER_OF_DISCOVERED_ALLELES_KEY)) {
            attrs.put(GATKVCFConstants.NUMBER_OF_DISCOVERED_ALLELES_KEY, newVC.getAttribute(GATKVCFConstants.NUMBER_OF_DISCOVERED_ALLELES_KEY));
        }
        if (newVC.hasAttribute(GATKVCFConstants.AS_QUAL_KEY)) {
            attrs.put(GATKVCFConstants.AS_QUAL_KEY, newVC.getAttribute(GATKVCFConstants.AS_QUAL_KEY));
        }
        return new VariantContextBuilder(newVC).attributes(attrs).make();
    }

    /**
     * Re-genotype (and re-annotate) a combined genomic VC
     * @return a new VariantContext or null if the site turned monomorphic and we don't want such sites
     */
    private VariantContext regenotypeSomaticVC(final VariantContext originalVC, final ReferenceContext ref, final FeatureContext features, boolean includeNonVariants, double tlodThreshold, double sqThreshold, double afTolerance) {
        Utils.nonNull(originalVC);

        final VariantContext result;
        if ( originalVC.isVariant()  && originalVC.getAttributeAsInt(VCFConstants.DEPTH_KEY,0) > 0 ) {
            result = callSomaticGenotypes(originalVC, tlodThreshold, sqThreshold, afTolerance);
        } else if (includeNonVariants) {
            result = originalVC;
        } else {
            result = null;
        }
        return result;
    }

    /**
     * Drop low quality alleles and call genotypes
     * CombineGVCFs will convert calls to no-call (of varying ploidy, as is the case in somatic)
     *
     * @param vc input VariantContext with no-called genotypes
     * @return a VC with called genotypes and low quality alleles removed, may be null
     */
    private VariantContext callSomaticGenotypes(final VariantContext vc, double tlodThreshold, double sqThreshold, double afTolerance) {
        final List<Genotype> newGenotypes = new ArrayList<>();
        final GenotypesContext genotypes = vc.getGenotypes();
        final double[] perAlleleLikelihoodSums = new double[vc.getAlleles().size()];  //needs the ref for the subsetting utils

        for(final Genotype g : genotypes) {
            GenotypeBuilder gb = new GenotypeBuilder(g);
            // First try to get SQ (Somatic Quality) values, if not available fall back to TLOD
            final boolean hasSQ = g.hasExtendedAttribute(GATKVCFConstants.SOMATIC_QUALITY_KEY);
            final String likelihoodKey = hasSQ ? GATKVCFConstants.SOMATIC_QUALITY_KEY : GATKVCFConstants.TUMOR_LOG_10_ODDS_KEY;
            final double[] likelihoodArray = VariantContextGetters.getAttributeAsDoubleArray(g, likelihoodKey, () -> null, 0.0);
            final double[] variantAFArray = VariantContextGetters.getAttributeAsDoubleArray(g, GATKVCFConstants.ALLELE_FRACTION_KEY, () -> null, 0.0);
            double variantAFtotal = 0;
            final List<Allele> calledAlleles = new ArrayList<>();
            for(int i = 0; i < vc.getAlleles().size()-1; i++) {
                variantAFtotal += variantAFArray[i];
                // Use sqThreshold for SQ values and tlodThreshold for TLOD values
                double threshold = hasSQ ? sqThreshold : tlodThreshold;
                if (likelihoodArray[i] > threshold) {
                    calledAlleles.add(vc.getAlternateAllele(i));
                    perAlleleLikelihoodSums[i+1] += likelihoodArray[i];
                }
            }
            //hack for weird Mutect2 ploidy -- if the variant is non-homoplasmic, call the reference allele too
            if(variantAFtotal < 1-afTolerance && (!g.hasAD() || g.getAD()[0] > 0)) {

                calledAlleles.add(0, vc.getReference());
            }
            //"ploidy" gets set according to the size of the alleles List in the Genotype
            gb.alleles(calledAlleles);
            newGenotypes.add(gb.make());
        }

        final VariantContextBuilder builder = new VariantContextBuilder(vc);
        final VariantContext regenotypedVC = builder.genotypes(newGenotypes).make();

        final int maxAltAlleles = genotypingEngine.getConfiguration().genotypeArgs.maxAlternateAlleles;
        List<Allele> allelesToKeep;

        //we need to make sure all alleles pass the threshold
        allelesToKeep = new ArrayList<>(perAlleleLikelihoodSums.length-1);
        allelesToKeep.add(vc.getReference());
        // Use the minimum of the two thresholds since perAlleleLikelihoodSums could contain a mix of SQ and TLOD values
        double minThreshold = Math.min(tlodThreshold, sqThreshold);
        for (int i = 1; i < perAlleleLikelihoodSums.length; i++) {
            if (perAlleleLikelihoodSums[i] > minThreshold) {
                allelesToKeep.add(vc.getAlternateAllele(i-1));
            }
        }

        if (regenotypedVC.getAlternateAlleles().size() > maxAltAlleles) {
            allelesToKeep = AlleleSubsettingUtils.filterToMaxNumberOfAltAllelesBasedOnScores(maxAltAlleles, allelesToKeep, perAlleleLikelihoodSums);
        }

        if (allelesToKeep.size() == 1) {
            return null;
        }

        //if we didn't drop alleles then we're done!
        if (allelesToKeep.size() == regenotypedVC.getAlleles().size()) {
            return regenotypedVC;
        }

        final int[] relevantIndices = allelesToKeep.stream().mapToInt(a -> regenotypedVC.getAlleles().indexOf(a)).toArray();

        //do another pass over genotypes to drop the alleles that aren't called
        final GenotypesContext reducedGenotypes = AlleleSubsettingUtils.subsetSomaticAlleles(outputHeader, regenotypedVC.getGenotypes(), allelesToKeep, relevantIndices);
        final VariantContext subsetVC = builder.alleles(allelesToKeep).genotypes(reducedGenotypes).make();
        final VariantContext trimmedVC = GATKVariantContextUtils.trimAlleles(subsetVC, true, true);
        if (GATKVariantContextUtils.isProperlyPolymorphic(trimmedVC)) {
            return trimmedVC;
        }
        else {
            return null;
        }
    }

    // Preserve all-sites selection. In a single-sample locus traversal, an exact-start record also takes
    // precedence over spanning records so the same sample's depth is not counted again.
    private List<VariantContext> getVariantSubsetToProcess(final Locatable loc, List<VariantContext> preProcessedVariants) {
        if (includeNonVariants || (preProcessedVariants.size() > 1 && inputVCFHeader.getNGenotypeSamples() == 1)) {
            final List<VariantContext> matchingStart =
                    preProcessedVariants.stream().filter(vc -> vc.getStart() == loc.getStart()).collect(Collectors.toList());
            if (matchingStart.size() == 1) {
                return matchingStart;
            }
            if (includeNonVariants && matchingStart.size() > 1) {
                throw new IllegalStateException(
                        String.format(
                                "Variant input contains more than one variant starting at location: %s",
                                new SimpleInterval(matchingStart.get(0))));
            }
        }
        return preProcessedVariants;
    }

    private static List<VariantContext> selectCohortLocusGenotypes(final Locatable loc, final List<VariantContext> variants) {
        final List<VariantContext> exactStarts = variants.stream().filter(vc -> vc.getStart() == loc.getStart())
                .collect(Collectors.toList());
        if (exactStarts.size() != 1) {
            return variants;
        }
        final VariantContext exact = exactStarts.get(0);
        // An explicit no-call is still a genotype at this locus. An unavailable GT supplies no ploidy.
        final Set<String> exactSamples = exact.getGenotypes().stream().filter(Genotype::isAvailable)
                .map(Genotype::getSampleName).collect(Collectors.toSet());
        if (exactSamples.isEmpty()) {
            return variants;
        }
        // A sample absent at the exact start can use one spanning source. Two do not establish
        // which likelihood vector to use, so leave that sample missing.
        final Map<String, Long> spanningCounts = variants.stream().filter(vc -> vc != exact)
                .flatMap(vc -> vc.getGenotypes().stream()).filter(Genotype::isAvailable)
                .filter(gt -> !exactSamples.contains(gt.getSampleName()))
                .collect(Collectors.groupingBy(Genotype::getSampleName, Collectors.counting()));

        final List<VariantContext> selected = new ArrayList<>(variants.size());
        for (final VariantContext vc : variants) {
            final Set<String> retained = vc == exact ? exactSamples : vc.getGenotypes().stream().filter(Genotype::isAvailable)
                    .map(Genotype::getSampleName).filter(sample -> spanningCounts.getOrDefault(sample, 0L) == 1)
                    .collect(Collectors.toSet());
            if (!retained.isEmpty()) {
                // Rebuild depth from the retained genotypes. Site-wide aggregates without per-sample
                // evidence cannot be split. Only the unique exact start supplies INFO annotations.
                selected.add(retained.size() == vc.getNSamples() ? vc : new VariantContextBuilder(vc.subContextFromSamples(retained, false))
                        .rmAttributes(List.of(VCFConstants.DEPTH_KEY, VCFConstants.RMS_MAPPING_QUALITY_KEY,
                                GATKVCFConstants.RAW_MAPPING_QUALITY_WITH_DEPTH_KEY, GATKVCFConstants.RAW_RMS_MAPPING_QUALITY_DEPRECATED,
                                GATKVCFConstants.MAPPING_QUALITY_DEPTH_DEPRECATED, GATKVCFConstants.AS_RAW_RMS_MAPPING_QUALITY_KEY,
                                GATKVCFConstants.AS_RMS_MAPPING_QUALITY_KEY, GATKVCFConstants.AS_SB_TABLE_KEY,
                                GATKVCFConstants.AS_FISHER_STRAND_KEY, GATKVCFConstants.AS_STRAND_ODDS_RATIO_KEY,
                                GATKVCFConstants.AS_RAW_BASE_QUAL_RANK_SUM_KEY, GATKVCFConstants.AS_BASE_QUAL_RANK_SUM_KEY,
                                GATKVCFConstants.AS_RAW_MAP_QUAL_RANK_SUM_KEY, GATKVCFConstants.AS_MAP_QUAL_RANK_SUM_KEY,
                                GATKVCFConstants.AS_RAW_READ_POS_RANK_SUM_KEY, GATKVCFConstants.AS_READ_POS_RANK_SUM_KEY,
                                GATKVCFConstants.BASE_QUAL_RANK_SUM_KEY, GATKVCFConstants.MAP_QUAL_RANK_SUM_KEY,
                                GATKVCFConstants.READ_POS_RANK_SUM_KEY, GATKVCFConstants.CLIPPING_RANK_SUM_KEY,
                                GATKVCFConstants.LIKELIHOOD_RANK_SUM_KEY, GATKVCFConstants.FISHER_STRAND_KEY,
                                GATKVCFConstants.STRAND_ODDS_RATIO_KEY, GATKVCFConstants.N_COUNT_KEY,
                                GATKVCFConstants.HAPLOTYPE_SCORE_KEY, GATKVCFConstants.RAW_GENOTYPE_COUNT_KEY,
                                GATKVCFConstants.VARIANT_DEPTH_KEY, GATKVCFConstants.RAW_QUAL_APPROX_KEY,
                                GATKVCFConstants.GQ_MEAN_KEY, GATKVCFConstants.GQ_STDEV_KEY,
                                GATKVCFConstants.INBREEDING_COEFFICIENT_KEY, GATKVCFConstants.AS_INBREEDING_COEFFICIENT_KEY)).make());
            }
        }
        return selected;
    }

    /**
     * Creates a StandardCallerArgumentCollection with appropriate values filled in from the arguments in this walker
     */
    private StandardCallerArgumentCollection createMinimalArgs(final boolean forceOutput) {
        final StandardCallerArgumentCollection args = new StandardCallerArgumentCollection();
        args.genotypeArgs = genotypeArgs.clone();

        //keep hom ref calls even if no PLs
        args.genotypeArgs.genotypeAssignmentMethod = GenotypeAssignmentMethod.PREFER_PLS;

        //whether to emit non-variant sites is not contained in genotypeArgs and must be passed to args separately
        //Note: GATK3 uses OutputMode.EMIT_ALL_CONFIDENT_SITES when includeNonVariants is requested
        //GATK4 uses EMIT_ALL_ACTIVE_SITES to ensure LowQual sites are emitted.
        args.outputMode = forceOutput ? OutputMode.EMIT_ALL_ACTIVE_SITES : OutputMode.EMIT_VARIANTS_ONLY;
        return args;
    }

    /**
     * Create a VCF header in the writer
     *
     * @param vcfWriter
     * @return a VCF writer

     */
    public VariantContextWriter setupVCFWriter(Set<VCFHeaderLine> defaultToolVCFHeaderLines, boolean keepCombined, DbsnpArgumentCollection dbsnp, VariantContextWriter vcfWriter) {
        final Set<VCFHeaderLine> headerLines = new LinkedHashSet<>(inputVCFHeader.getMetaDataInInputOrder());
        headerLines.addAll(defaultToolVCFHeaderLines);

        // Remove GCVFBlocks
        headerLines.removeIf(vcfHeaderLine -> vcfHeaderLine.getKey().startsWith(GVCF_BLOCK));

        headerLines.addAll(annotationEngine.getVCFAnnotationDescriptions(false));
        headerLines.addAll(genotypingEngine.getAppropriateVCFInfoHeaders());

        // add headers for annotations added by this tool
        headerLines.add(GATKVCFHeaderLines.getInfoLine(GATKVCFConstants.MLE_ALLELE_COUNT_KEY));
        headerLines.add(GATKVCFHeaderLines.getInfoLine(GATKVCFConstants.MLE_ALLELE_FREQUENCY_KEY));
        headerLines.add(GATKVCFHeaderLines.getFormatLine(GATKVCFConstants.REFERENCE_GENOTYPE_QUALITY));
        headerLines.add(VCFStandardHeaderLines.getInfoLine(VCFConstants.DEPTH_KEY));   // needed for gVCFs without DP tags
        if (keepCombined) {
            headerLines.add(GATKVCFHeaderLines.getInfoLine(GATKVCFConstants.AS_QUAL_KEY));
            headerLines.add(GATKVCFHeaderLines.getInfoLine(GATKVCFConstants.AS_RAW_QUAL_APPROX_KEY));
        }
        if ( dbsnp.dbsnp != null  ) {
            VCFStandardHeaderLines.addStandardInfoLines(headerLines, true, VCFConstants.DBSNP_KEY);
        }
        headerLines.add(GATKVCFHeaderLines.getFilterLine(GATKVCFConstants.LOW_QUAL_FILTER_NAME));

        final Set<String> sampleNameSet = samples.asSetOfSamples();
        outputHeader = new VCFHeader(headerLines, new TreeSet<>(sampleNameSet));
        vcfWriter.writeHeader(outputHeader);

        return vcfWriter;
    }


    /**
     * Cleans up genotype-level annotations that need to be updated.
     * 1. move MIN_DP to DP if present
     * 2. propagate DP to AD if not present
     * 3. remove SB if present
     * 4. move GQ to RGQ if the site is monomorphic
     *
     * @param vc            the VariantContext with the Genotypes to fix
     * @param createRefGTs  if true we will also create proper hom ref genotypes since we assume the site is monomorphic
     * @param keepSB        keep value of SB attribute
     * @return a new set of Genotypes
     */
    @VisibleForTesting
    static List<Genotype> cleanupGenotypeAnnotations(final VariantContext vc, final boolean createRefGTs, final boolean keepSB) {
        return cleanupGenotypeAnnotations(vc, createRefGTs, keepSB, false);
    }

    private static List<Genotype> cleanupGenotypeAnnotations(final VariantContext vc, final boolean createRefGTs,
                                                            final boolean keepSB, final boolean preserveForcedCalls) {
        final GenotypesContext oldGTs = vc.getGenotypes();
        final List<Genotype> recoveredGs = new ArrayList<>(oldGTs.size());
        for ( final Genotype oldGT : oldGTs ) {
            final Map<String, Object> attrs = new HashMap<>(oldGT.getExtendedAttributes());

            final GenotypeBuilder builder = new GenotypeBuilder(oldGT);
            int depth = oldGT.hasDP() ? oldGT.getDP() : 0;

            // move the MIN_DP to DP
            if ( oldGT.hasExtendedAttribute(GATKVCFConstants.MIN_DP_FORMAT_KEY) ) {
                depth = parseInt(oldGT.getAnyAttribute(GATKVCFConstants.MIN_DP_FORMAT_KEY));
                builder.DP(depth);
                attrs.remove(GATKVCFConstants.MIN_DP_FORMAT_KEY);
            }

            if ( !keepSB ) {
                attrs.remove(GATKVCFConstants.STRAND_BIAS_BY_SAMPLE_KEY);
            }

            // Unresolved copies do not provide reference-depth evidence.
            if (!oldGT.hasAD() && oldGT.isCalled() && !oldGT.isMixed() && vc.isVariant() && depth > 0) {
                final int[] AD = new int[vc.getNAlleles()];
                AD[0] = depth;
                builder.AD(AD);
            }

            final boolean preserveCall = preserveForcedCalls && (oldGT.isMixed()
                    || oldGT.isNoCall() && !oldGT.hasGQ() && !oldGT.hasPL()
                    || oldGT.isHomRef() && oldGT.getPloidy() != 2 && oldGT.getGQ() > 0 && !oldGT.hasPL());
            if (createRefGTs && !preserveCall) {
                 //keep 0 depth samples and 0 GQ samples as no-call
                if (depth > 0 && oldGT.hasGQ()) {
                    if (oldGT.getGQ() > 0) {
                        final List<Allele> refAlleles = Collections.nCopies(oldGT.getPloidy(), vc.getReference());
                        builder.alleles(refAlleles);
                    } else {
                        builder.alleles(Collections.nCopies(oldGT.getPloidy(),Allele.NO_CALL));
                    }

                    // move the GQ to RGQ
                    builder.noGQ();
                    attrs.put(GATKVCFConstants.REFERENCE_GENOTYPE_QUALITY, oldGT.getGQ());
                } else {
                    builder.alleles(Collections.nCopies(oldGT.getPloidy(),Allele.NO_CALL));
                    builder.noGQ().noDP();
                }

                // also, the PLs are technically no longer usable
                builder.noPL();
            }

            recoveredGs.add(builder.noAttributes().attributes(attrs).make());
        }
        return recoveredGs;
    }

    /**
     *  Does this genotype look like it has no reads and should be excluded from annotations?
     */
    static boolean excludeFromAnnotations(Genotype oldGT) {
        return (oldGT.isHomRef() || oldGT.isNoCall())
                && (!oldGT.hasDP() || oldGT.getDP() == 0)
                && oldGT.hasGQ() && oldGT.getGQ() == 0;
    }

    /**
     *  for GQ0 hom-refs that have no data, turn them back into no-calls so they don't affect the INFO annotations
     */
    private List<Genotype> assignNoCallsAnnotationExcludedGenotypes(final GenotypesContext genotypes) {
        final List<Genotype> returnList = new ArrayList<>();
        for (final Genotype oldGT : genotypes) {
            //convert GQ0s that were reblocked back to no-calls for better AN and InbreedingCoeff annotations
            if (excludeFromAnnotations(oldGT)) {
                final GenotypeBuilder builder = new GenotypeBuilder(oldGT);
                builder.alleles(Collections.nCopies(oldGT.getPloidy(), Allele.NO_CALL));
                returnList.add(builder.make());
            } else {
                returnList.add(oldGT);
            }

        }
        return returnList;
    }


    private static int parseInt(Object attribute){
        if( attribute instanceof String) {
            return Integer.parseInt((String)attribute);
        } else if ( attribute instanceof Number){
            return ((Number) attribute).intValue();
        } else {
            throw new IllegalArgumentException("Expected a Number or a String but found something else.");
        }
    }
}
