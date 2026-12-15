package org.broadinstitute.hellbender.tools.gvs.common;

import org.broadinstitute.hellbender.engine.ReferenceContext;
import org.broadinstitute.hellbender.exceptions.GATKException;

import java.util.ArrayList;
import java.util.List;
import java.util.stream.Collectors;

/**
 * Computes the VRS allele records for the ALTs of one vet row.
 *
 * <p>This is the one place GVS turns a (contig, position, REF, ALTs) into VRS IDs. Ingest
 * ({@code VetCreator}) and {@code CreateVrsAlleleIds}, which computes IDs for alleles already in BigQuery
 * (VS-2064) or for VAT vids, both call it, so the two paths cannot drift apart.
 *
 * <p>The result is aligned entry for entry with the ALTs passed in. An ALT gets a null entry where it has no
 * ID: a spanning-deletion {@code *}, which VRS cannot represent, and every ALT on a contig with no refget
 * accession (alt, decoy, HLA).
 */
public final class VrsAlleleRecorder {

    /** The ALT string for a spanning deletion, as vet's {@code alt} column writes it. */
    public static final String SPANNING_DELETION = "*";

    /**
     * Written to {@code vrs_allele_ids} where an ALT has no ID: a spanning-deletion {@code *}, or any ALT on a
     * contig with no refget accession. A placeholder rather than nothing, so {@code vrs_allele_ids} stays aligned
     * entry for entry with {@code vet.alt} (BigQuery arrays cannot hold NULL).
     */
    public static final String NO_VRS_ALLELE_ID = "";

    private final VrsNormalizer vrsNormalizer = new VrsNormalizer();

    /**
     * Normalize each ALT and compute its full VRS record.
     *
     * @param contig           the row's contig, which must be the contig of {@code referenceContext}
     * @param position         the row's 1-based VCF position
     * @param refLength        the length of the row's REF; normalization reads the REF bases from the reference
     * @param alts             the row's ALTs in vet order, without {@code <NON_REF>}; {@link #SPANNING_DELETION}
     *                         for a spanning deletion
     * @param referenceContext a context on {@code contig}, backed by the reference
     * @return one entry per ALT, null where the ALT has no ID
     */
    public List<VrsAlleleRecord> compute(final String contig, final int position, final int refLength,
                                         final List<String> alts, final ReferenceContext referenceContext) {
        if (referenceContext == null || !referenceContext.hasBackingDataSource()) {
            throw new GATKException("VRS IDs need a reference, and none is available at " + contig + ":" + position);
        }
        if (!contig.equals(referenceContext.getContig())) {
            // VrsNormalizer reads the contig length from the context's own sequence record.
            throw new GATKException("ReferenceContext is on " + referenceContext.getContig() +
                    ", but the allele is at " + contig + ":" + position);
        }
        final boolean knownContig = RefGetAccessionProvider.isKnownContig(contig);
        final String refgetAccession = knownContig ? RefGetAccessionProvider.getAccession(contig) : null;
        final long vrsStart = (long) position - 1;
        final long vrsEnd = vrsStart + refLength;
        final List<VrsAlleleRecord> records = new ArrayList<>(alts.size());
        for (final String alt : alts) {
            if (SPANNING_DELETION.equals(alt) || !knownContig) {
                records.add(null); // keeps the list aligned with vet alt, which keeps *
                continue;
            }
            final NormalizedAllele normalized = vrsNormalizer.normalize(contig, vrsStart, vrsEnd, alt, referenceContext);
            final String locationId = VrsIdComputer.computeLocationId(refgetAccession, normalized.start, normalized.end);
            if (normalized.state.type == NormalizedAllele.SequenceState.StateType.REFERENCE_LENGTH_EXPRESSION) {
                final String alleleId = VrsIdComputer.computeAlleleIdForReferenceLengthExpression(
                        refgetAccession, normalized.start, normalized.end,
                        normalized.state.length, normalized.state.repeatSubunitLength);
                records.add(new VrsAlleleRecord(alleleId, locationId, refgetAccession,
                        normalized.start, normalized.end,
                        normalized.state.length, normalized.state.repeatSubunitLength));
            } else {
                final String alleleId = VrsIdComputer.computeAlleleId(
                        refgetAccession, normalized.start, normalized.end, normalized.state.sequence);
                records.add(new VrsAlleleRecord(alleleId, locationId, refgetAccession,
                        normalized.start, normalized.end, normalized.state.sequence));
            }
        }
        return records;
    }

    /**
     * The {@code vrs_allele_ids} value for a vet row: one entry per record, {@link #NO_VRS_ALLELE_ID} where the
     * record is null (a spanning-deletion ALT, or any ALT on a contig with no refget accession).
     */
    public static List<String> vrsAlleleIds(final List<VrsAlleleRecord> vrsRecords) {
        return vrsRecords.stream()
                .map(r -> r == null ? NO_VRS_ALLELE_ID : r.vrsAlleleId)
                .collect(Collectors.toList());
    }
}
