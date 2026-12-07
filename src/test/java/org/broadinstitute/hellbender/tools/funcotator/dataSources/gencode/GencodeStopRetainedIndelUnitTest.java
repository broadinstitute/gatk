package org.broadinstitute.hellbender.tools.funcotator.dataSources.gencode;

import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.reference.FastaReferenceWriter;
import htsjdk.samtools.reference.FastaReferenceWriterBuilder;
import htsjdk.samtools.util.SequenceUtil;
import htsjdk.tribble.annotation.Strand;
import htsjdk.variant.variantcontext.Allele;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.VariantContextBuilder;
import org.broadinstitute.hellbender.GATKBaseTest;
import org.broadinstitute.hellbender.engine.ReferenceContext;
import org.broadinstitute.hellbender.engine.ReferenceMemorySource;
import org.broadinstitute.hellbender.tools.funcotator.FlankSettings;
import org.broadinstitute.hellbender.tools.funcotator.Funcotation;
import org.broadinstitute.hellbender.tools.funcotator.FuncotatorUtils;
import org.broadinstitute.hellbender.tools.funcotator.TranscriptSelectionMode;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.codecs.gtf.GencodeGtfCDSFeature;
import org.broadinstitute.hellbender.utils.codecs.gtf.GencodeGtfCodec;
import org.broadinstitute.hellbender.utils.codecs.gtf.GencodeGtfExonFeature;
import org.broadinstitute.hellbender.utils.codecs.gtf.GencodeGtfFeature;
import org.broadinstitute.hellbender.utils.codecs.gtf.GencodeGtfGeneFeature;
import org.broadinstitute.hellbender.utils.codecs.gtf.GencodeGtfStopCodonFeature;
import org.broadinstitute.hellbender.utils.codecs.gtf.GencodeGtfTranscriptFeature;
import org.broadinstitute.hellbender.utils.reference.ReferenceBases;
import org.testng.Assert;
import org.testng.annotations.DataProvider;
import org.testng.annotations.Test;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Set;

import static org.broadinstitute.hellbender.tools.funcotator.dataSources.gencode.GencodeFuncotation.VariantClassification.*;

/** Exercises termination changes through the GENCODE factory using synthetic transcripts. */
public class GencodeStopRetainedIndelUnitTest extends GATKBaseTest {
    private static final String CONTIG = "chrSynthetic";
    private static final int EXON_START = 101;

    @DataProvider
    public Object[][] stopCodonIndels() {
        return new Object[][] {
                { Strand.POSITIVE, "ATGCAGTAGAACCCCCCCCCC", 108, "AG", "A", 2, SILENT, "p.*3*" },
                { Strand.NEGATIVE, "ATGCAGTAGAACCCCCCCCCC", 112, "TC", "T", 2, SILENT, "p.*3*" },
                { Strand.POSITIVE, "ATGCAGTAGAACCCCCCCCCC", 107, "T", "TA", 2, SILENT, "p.*3*" },
                { Strand.NEGATIVE, "ATGCAGTAGAACCCCCCCCCC", 114, "T", "TT", 2, SILENT, "p.*3*" },
                { Strand.POSITIVE, "ATGCAGTAGCTAACCCCCCCC", 108, "AG", "A", 2, NONSTOP, null },
                { Strand.POSITIVE, "ATGCAGTAGAACCCCCCCCCC", 104, "CA", "C", 2, FRAME_SHIFT_DEL, "p.Q2fs" },
                { Strand.POSITIVE, "ATGCAGTAATAACCCCCCCCC", 105, "AGTA", "A", 2, SILENT, "p.*3*" },
                { Strand.POSITIVE, "ATGCACTAATAACCCCCCCCC", 105, "ACTA", "A", 2, NONSTOP, null },
                { Strand.POSITIVE, "ATGCAGTAGAACCCCCCCCCC", 108, "AG", "A", 10, SPLICE_SITE, "p.*3*" },
                { Strand.POSITIVE, "ATGCAGTAGAACCCCCCCCCC", 109, "G", "A", 10, SPLICE_SITE, "p.*3*" },
        };
    }

    @Test(dataProvider = "stopCodonIndels")
    public void testStopCodonIndels(final Strand strand, final String transcriptBases, final int position,
                                   final String ref, final String alt, final int spliceWindow,
                                   final GencodeFuncotation.VariantClassification classification,
                                   final String proteinChange) throws IOException {
        final boolean forward = strand == Strand.POSITIVE;
        final int exonEnd = EXON_START + transcriptBases.length() - 1;
        final int stopStart = forward ? EXON_START + 6 : exonEnd - 8;
        final int cdsStart = forward ? EXON_START : stopStart + 3;
        final int cdsEnd = forward ? stopStart - 1 : exonEnd;
        final int firstExonStart = forward ? 71 : 151;
        final int firstExonEnd = firstExonStart + 9;
        final int geneStart = Math.min(EXON_START, firstExonStart);
        final int geneEnd = Math.max(exonEnd, firstExonEnd);

        final String genomicExon = forward ? transcriptBases : SequenceUtil.reverseComplement(transcriptBases);
        final byte[] genome = ("C".repeat(EXON_START - 1) + genomicExon + "C".repeat(100)).getBytes(StandardCharsets.US_ASCII);
        final ReferenceMemorySource reference = new ReferenceMemorySource(
                new ReferenceBases(genome, new SimpleInterval(CONTIG, 1, genome.length)),
                new SAMSequenceDictionary(List.of(new SAMSequenceRecord(CONTIG, genome.length))));
        final VariantContext variant = new VariantContextBuilder("test", CONTIG, position, position + ref.length() - 1,
                List.of(Allele.create(ref, true), Allele.create(alt))).make();
        final ReferenceContext context = new ReferenceContext(reference, new SimpleInterval(variant));
        Assert.assertEquals(new String(context.getBases(), StandardCharsets.US_ASCII), ref);

        final GencodeGtfGeneFeature gene = (GencodeGtfGeneFeature) feature("gene", strand, geneStart, geneEnd, 0);
        final GencodeGtfTranscriptFeature transcript = (GencodeGtfTranscriptFeature) feature("transcript", strand, geneStart, geneEnd, 0);
        final GencodeGtfExonFeature exon = (GencodeGtfExonFeature) feature("exon", strand, EXON_START, exonEnd, 2);
        exon.setCds((GencodeGtfCDSFeature) feature("CDS", strand, cdsStart, cdsEnd, 2));
        exon.setStopCodon((GencodeGtfStopCodonFeature) feature("stop_codon", strand, stopStart, stopStart + 2, 2));
        transcript.addExon((GencodeGtfExonFeature) feature("exon", strand, firstExonStart, firstExonEnd, 1));
        transcript.addExon(exon);
        gene.addTranscript(transcript);

        final Path fasta = createTempDir("stopRetained").toPath().resolve("transcripts.fa");
        try (final FastaReferenceWriter writer = new FastaReferenceWriterBuilder().setFastaFile(fasta).build()) {
            writer.startSequence("TEST_TRANSCRIPT|UTR5:1-10|CDS:11-19|UTR3:20-" + (transcriptBases.length() + 10));
            final String fivePrimeUtr = (forward ? "C" : "G").repeat(10);
            writer.appendBases((fivePrimeUtr + transcriptBases).getBytes(StandardCharsets.US_ASCII));
        }
        try (final GencodeFuncotationFactory factory = new GencodeFuncotationFactory(fasta, "test", "test",
                TranscriptSelectionMode.ALL, Set.of(), new LinkedHashMap<>(), null, new FlankSettings(0, 0), false,
                "test", false, FuncotatorUtils.DEFAULT_MIN_NUM_BASES_FOR_VALID_SEGMENT, spliceWindow, false)) {
            final List<Funcotation> annotations = factory.createFuncotationsOnVariant(variant, context, List.of(gene));
            Assert.assertEquals(annotations.size(), 1);
            final GencodeFuncotation annotation = (GencodeFuncotation) annotations.get(0);
            Assert.assertEquals(annotation.getVariantClassification(), classification);
            if (proteinChange != null) {
                Assert.assertEquals(annotation.getProteinChange(), proteinChange);
                if (variant.isIndel() && (classification == SILENT || classification == SPLICE_SITE)) {
                    final String referenceStop = transcriptBases.substring(6, 9).toLowerCase(Locale.ROOT);
                    Assert.assertEquals(annotation.getCodonChange(), "c.(7-9)" + referenceStop + ">taa");
                }
            }
            if (classification == SPLICE_SITE) {
                Assert.assertEquals(annotation.getSecondaryVariantClassification(), SILENT);
            }
        }
    }

    private static GencodeGtfFeature feature(final String type, final Strand strand, final int start,
                                             final int end, final int exonNumber) {
        final String attributes = "gene_id \"TEST_GENE\"; transcript_id \"TEST_TRANSCRIPT\"; gene_type \"protein_coding\"; "
                + "gene_name \"TEST\"; transcript_type \"protein_coding\"; transcript_name \"TEST\"; level 1; tag \"basic\";"
                + (exonNumber == 0 ? "" : " exon_number " + exonNumber + "; exon_id \"TEST_EXON_" + exonNumber + "\";");
        final String phase = type.equals("CDS") || type.equals("stop_codon") ? "0" : ".";
        final GencodeGtfFeature feature = GencodeGtfFeature.create(String.join("\t", CONTIG, "HAVANA", type,
                Integer.toString(start), Integer.toString(end), ".", strand.toString(), phase, attributes),
                GencodeGtfCodec.GTF_FILE_TYPE_STRING);
        feature.setUcscGenomeVersion("test");
        return feature;
    }
}
