/*
 * The corpus a covering array is run over, written inside the pinned container.
 *
 * The fixtures are NOT committed: they are rebuilt from this program on every run, which keeps
 * them deterministic and keeps binary files out of the tree. Three of them are the three shapes
 * IndexFeatureFile's index kinds fall into: a plain VCF (linear index), a BED (linear index over a
 * different codec) and a block-compressed VCF (tabix). The fourth is a small coordinate-sorted BAM
 * with its index, which is what a read walker needs to run at all.
 *
 * Usage: MakeFixtures <directory>
 */

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMReadGroupRecord;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.SAMRecordCoordinateComparator;
import htsjdk.samtools.SAMRecordQueryNameComparator;
import htsjdk.samtools.SamPairUtil;
import htsjdk.samtools.util.BlockCompressedOutputStream;
import htsjdk.samtools.util.zip.DeflaterFactory;

import java.io.OutputStream;
import java.io.PrintWriter;
import java.io.File;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;
import java.util.Random;

public class MakeFixtures {

    /**
     * A VCF of INDELS at measured distances, which is what `RemoveNearbyIndels` needs.
     *
     * Every other VCF in this corpus holds SNPs alone, and a run over one of those emits every
     * record whatever the spacing is: the array would measure the traversal and not the tool. The
     * records here are, in order: an isolated indel; a PAIR ten bases apart, which any spacing above
     * ten removes; a SNP between them, which survives its neighbours being dropped; a RUN of three
     * indels, which the buffer loses whole because it measures the next one against an indel it has
     * already thrown away; and a last indel a hundred bases past the run, which a spacing of 200
     * takes with it and a spacing of 10 does not.
     */
    static String indelVcf() {
        final StringBuilder text = new StringBuilder("##fileformat=VCFv4.2\n");
        text.append("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
        text.append("##contig=<ID=chr1,length=100000>\n");
        text.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n");
        final int[][] records = {
                // position, kind: 0 is a deletion, 1 an insertion, 2 a snp
                {1000, 0}, {2000, 1}, {2010, 0}, {2015, 2}, {3000, 1}, {3005, 0}, {3010, 1},
                {3110, 0},
        };
        for (final int[] record : records) {
            final String reference = record[1] == 0 ? "ACGT" : "A";
            final String alternate = record[1] == 0 ? "A" : (record[1] == 1 ? "ACGT" : "C");
            text.append("chr1\t").append(record[0]).append("\trs").append(record[0])
                    .append('\t').append(reference).append('\t').append(alternate)
                    .append("\t100\tPASS\t.\tGT\t0/1\n");
        }
        return text.toString();
    }

    /**
     * A TWO-sample VCF whose records are singleton hets, alternating which sample carries them.
     *
     * `CalculateMixingFractions` fills one bucket per sample and then divides each bucket's alt
     * fraction by the SUM of every sample's, so a one-sample file can only ever answer `1.0` or
     * `NaN`. With two samples the table has two rows that add up, and their ORDER is a
     * `HashMap`'s iteration order rather than the header's, which is the property the tool's own
     * golden pins and which no command line could reach while the corpus had one sample.
     */
    static String duoVcf() {
        final StringBuilder text = new StringBuilder("##fileformat=VCFv4.2\n");
        text.append("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
        text.append("##contig=<ID=chr1,length=100000>\n");
        text.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\tsample2\n");
        // The sites sit one base INTO each read rather than at its start. `reads.bam`'s reads are
        // `ACGTACGTAC` beginning at 100, 800, and so on, so the base at the read's own start is the
        // reference `A` and the base one further in is `C`, which is this file's alternate. A site
        // at the start counts a total and no alt, every fraction is `0/0`, and the table is NaN
        // whatever else the row says: the first version of this fixture did exactly that.
        //
        // The hets are dealt five to `sample1` and three to `sample2`, so the two mixing fractions
        // are different numbers rather than one number twice.
        final boolean[] toFirstSample = {true, true, false, true, false, true, false, true};
        int index = 0;
        for (int position = 101; position <= 5001; position += 700) {
            text.append("chr1\t").append(position).append("\trs").append(position)
                    .append("\tA\tC\t100\tPASS\t.\tGT\t")
                    .append(toFirstSample[index] ? "0/1\t0/0" : "0/0\t0/1").append('\n');
            index++;
        }
        return text.toString();
    }

    /**
     * A copy-ratio segment file, which is what `CallCopyRatioSegments` reads.
     *
     * Written by hand rather than produced by `ModelSegments`, which would need read counts and
     * allelic counts this corpus does not carry. The format is htsjdk's SAM header, a column line
     * and the rows, and the reference validates all three when it reads the file: a header without
     * the `@RG` line's sample name, or a column line that is not this one, is refused there rather
     * than accepted quietly.
     *
     * The segments straddle the copy-neutral window on purpose: two sit inside it, one is far
     * below and one far above, so the calls are `0`, `-` and `+` rather than one letter repeated,
     * and the length-weighted statistics have something to weigh.
     */
    static String copyRatioSegments() {
        final StringBuilder text = new StringBuilder();
        text.append("@HD\tVN:1.6\n");
        text.append("@SQ\tSN:chr1\tLN:100000\n");
        text.append("@RG\tID:GATKCopyNumber\tSM:sample1\n");
        text.append("CONTIG\tSTART\tEND\tNUM_POINTS_COPY_RATIO\tMEAN_LOG2_COPY_RATIO\n");
        final int[][] segments = {{1, 10000, 100}, {10001, 20000, 120}, {20001, 30000, 90},
                {30001, 40000, 80}, {40001, 50000, 110}};
        final double[] means = {0.01, -0.02, -1.5, 1.2, 0.03};
        for (int index = 0; index < segments.length; index++) {
            text.append("chr1\t").append(segments[index][0]).append('\t')
                    .append(segments[index][1]).append('\t').append(segments[index][2])
                    .append('\t').append(means[index]).append('\n');
        }
        return text.toString();
    }

    static String vcf() {
        final StringBuilder text = new StringBuilder("##fileformat=VCFv4.2\n");
        text.append("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
        text.append("##contig=<ID=chr1,length=100000>\n");
        text.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n");
        for (int position = 100; position <= 5000; position += 700) {
            text.append("chr1\t").append(position).append("\trs").append(position)
                    .append("\tA\tC\t100\tPASS\t.\tGT\t0/1\n");
        }
        return text.toString();
    }

    /**
     * A POPULATION VCF: biallelic SNPs carrying the `AF` info field `GetPileupSummaries` reads.
     *
     * The corpus's own `reads.vcf` declares no `AF` at all, and that tool refuses such a file
     * before its first locus, so an array built on it would measure one refusal on every row. This
     * one carries the field in its header and on every record, and the frequencies straddle the
     * tool's default window (0.01 to 0.2, both bounds STRICT): 0.005 is below it, 0.2 is exactly
     * the upper bound and therefore excluded, and the rest are inside.
     *
     * The records sit on the reads of `reads.bam`, one per read, because a site the reads do not
     * cover produces no pileup and therefore no row. The last is a triallelic site, which the tool
     * skips whatever its frequency is: without it nothing in the array distinguishes the
     * biallelic-SNP test from the frequency test.
     */
    static String populationVcf() {
        final StringBuilder text = new StringBuilder("##fileformat=VCFv4.2\n");
        text.append("##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">\n");
        text.append("##contig=<ID=chr1,length=100000>\n");
        text.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
        final double[] frequencies = {0.005, 0.02, 0.05, 0.1, 0.15, 0.2, 0.03};
        int index = 0;
        for (int position = 100; position <= 4300; position += 700) {
            text.append("chr1\t").append(position).append("\trs").append(position)
                    .append("\tA\tC\t100\tPASS\tAF=").append(frequencies[index]).append('\n');
            index++;
        }
        text.append("chr1\t5000\trs5000\tA\tC,G\t100\tPASS\tAF=0.05,0.03\n");
        return text.toString();
    }

    /**
     * `population.vcf` with every allele frequency moved, which is what gives
     * `EvaluateInfoFieldConcordance` a difference to average.
     *
     * A file compared with itself produces a delta of zero at every true positive, so the mean and
     * the standard deviation are zero whatever the arithmetic does: the first version of that
     * tool's array had exactly that, and measured the walk rather than the numbers. The shift is
     * not uniform, because a constant offset would make the standard deviation zero as well.
     */
    static String shiftedPopulationVcf() {
        final StringBuilder text = new StringBuilder("##fileformat=VCFv4.2\n");
        text.append("##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">\n");
        text.append("##contig=<ID=chr1,length=100000>\n");
        text.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
        final double[] frequencies = {0.01, 0.03, 0.04, 0.2, 0.1, 0.25, 0.02};
        int index = 0;
        for (int position = 100; position <= 4300; position += 700) {
            text.append("chr1\t").append(position).append("\trs").append(position)
                    .append("\tA\tC\t100\tPASS\tAF=").append(frequencies[index]).append('\n');
            index++;
        }
        text.append("chr1\t5000\trs5000\tA\tC,G\t100\tPASS\tAF=0.07,0.01\n");
        return text.toString();
    }

    static String bed() {
        final StringBuilder text = new StringBuilder();
        for (int start = 100; start <= 5000; start += 700) {
            text.append("chr1\t").append(start).append('\t').append(start + 50)
                    .append("\tregion").append(start).append('\n');
        }
        return text.toString();
    }

    /** A small coordinate-sorted BAM: eight reads on one contig, one of them a duplicate. */
    /**
     * Reads for every record type MarkDuplicatesSpark makes: optical and library duplicates among
     * pairs, a set of four for the finder's graph, FR against RF at one key, fragments alone and
     * beside a pair, an unmapped mate, secondaries and supplementaries, a mate missing from the file,
     * names with no location, and a failed vendor check.
     */
    static void markingFixture(final Path bam, final SAMFileHeader.SortOrder order, final String variant) {
        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        dictionary.addSequence(new SAMSequenceRecord("chr1", 100000));
        dictionary.addSequence(new SAMSequenceRecord("chr2", 100000));
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(order);
        if (variant.equals("scattered")) {
            header.setGroupOrder(SAMFileHeader.GroupOrder.query);
        }
        if (!variant.equals("no-groups")) {
            for (final String[] group : new String[][] {{"rg1", "lib1"}, {"rg2", "lib2"}, {"rg3", null}}) {
                final SAMReadGroupRecord record = new SAMReadGroupRecord(group[0]);
                record.setSample("sample1");
                record.setLibrary(group[1]);
                header.addReadGroup(record);
            }
        }
        final List<SAMRecord> records = new ArrayList<>();
        // name, contig, start, flags, cigar, mate contig, mate start, quality, group, mapping quality
        final Object[][] reads = variant.equals("clean") ? new Object[][] {
                {"c:1:1101:10:10", 0, 100, 0x63, "10M", 0, 200, 30, "rg1", 60},
                {"c:1:1101:10:10", 0, 200, 0x93, "10M", 0, 100, 30, "rg1", 60},
                {"c:1:1101:20:20", 0, 300, 0x63, "10M", 0, 400, 30, "rg1", 60},
                {"c:1:1101:20:20", 0, 400, 0x93, "10M", 0, 300, 30, "rg1", 60},
        } : new Object[][] {
                // Optical and library duplicates of one pair, and the best in the middle.
                {"x:1:1101:1000:1000", 0, 100, 0x63, "10M", 0, 200, 30, "rg1", 60},
                {"x:1:1101:1000:1000", 0, 200, 0x93, "10M", 0, 100, 30, "rg1", 60},
                {"x:1:1101:1010:1010", 0, 100, 0x63, "10M", 0, 200, 40, "rg1", 60},
                {"x:1:1101:1010:1010", 0, 200, 0x93, "10M", 0, 100, 40, "rg1", 60},
                {"x:1:1102:5000:5000", 0, 100, 0x63, "10M", 0, 200, 20, "rg1", 60},
                {"x:1:1102:5000:5000", 0, 200, 0x93, "10M", 0, 100, 20, "rg1", 60},
                // The same place in the other library is no duplicate of it.
                {"y:1:1101:1000:1000", 0, 100, 0x63, "10M", 0, 200, 30, "rg2", 60},
                {"y:1:1101:1000:1000", 0, 200, 0x93, "10M", 0, 100, 30, "rg2", 60},
                // Four and more: the graph, a chain of three and one apart.
                {"g:1:1101:1000:1000", 0, 1000, 0x63, "10M", 0, 1100, 20, "rg1", 60},
                {"g:1:1101:1000:1000", 0, 1100, 0x93, "10M", 0, 1000, 20, "rg1", 60},
                {"g:1:1101:1090:1000", 0, 1000, 0x63, "10M", 0, 1100, 20, "rg1", 60},
                {"g:1:1101:1090:1000", 0, 1100, 0x93, "10M", 0, 1000, 20, "rg1", 60},
                {"g:1:1101:1180:1000", 0, 1000, 0x63, "10M", 0, 1100, 25, "rg1", 60},
                {"g:1:1101:1180:1000", 0, 1100, 0x93, "10M", 0, 1000, 25, "rg1", 60},
                {"g:1:1101:9000:9000", 0, 1000, 0x63, "10M", 0, 1100, 40, "rg1", 60},
                {"g:1:1101:9000:9000", 0, 1100, 0x93, "10M", 0, 1000, 40, "rg1", 60},
                {"g:1:1101:9050:9000", 0, 1000, 0x63, "10M", 0, 1100, 10, "rg1", 60},
                {"g:1:1101:9050:9000", 0, 1100, 0x93, "10M", 0, 1000, 10, "rg1", 60},
                // FR and RF at one key: which read is first of pair flips the optical orientation.
                {"o:1:1101:1000:1000", 0, 2000, 0x63, "10M", 0, 2100, 30, "rg1", 60},
                {"o:1:1101:1000:1000", 0, 2100, 0x93, "10M", 0, 2000, 30, "rg1", 60},
                {"o:1:1101:1020:1000", 0, 2000, 0xA3, "10M", 0, 2100, 20, "rg1", 60},
                {"o:1:1101:1020:1000", 0, 2100, 0x53, "10M", 0, 2000, 20, "rg1", 60},
                {"o:1:1101:1040:1000", 0, 2000, 0x63, "10M", 0, 2100, 10, "rg1", 60},
                {"o:1:1101:1040:1000", 0, 2100, 0x93, "10M", 0, 2000, 10, "rg1", 60},
                {"o:1:1101:1060:1000", 0, 2000, 0xA3, "10M", 0, 2100, 10, "rg1", 60},
                {"o:1:1101:1060:1000", 0, 2100, 0x53, "10M", 0, 2000, 10, "rg1", 60},
                // Both reads on one start, and a pair across contigs.
                {"s:1:1101:1:1", 0, 3000, 0x73, "10M", 0, 3000, 30, "rg1", 60},
                {"s:1:1101:1:1", 0, 3000, 0xB3, "10M", 0, 3000, 30, "rg1", 60},
                {"t:1:1101:1:1", 0, 3100, 0x43, "10M", 1, 3200, 30, "rg1", 60},
                {"t:1:1101:1:1", 1, 3200, 0x83, "10M", 0, 3100, 30, "rg1", 60},
                {"t:1:1101:2:2", 1, 3200, 0x43, "10M", 0, 3100, 40, "rg1", 60},
                {"t:1:1101:2:2", 0, 3100, 0x83, "10M", 1, 3200, 40, "rg1", 60},
                // Fragments on their own, and clipping that moves the unclipped start.
                {"f:1:1101:1:1", 0, 4000, 0, "10M", -1, 0, 30, "rg1", 60},
                {"f:1:1101:2:2", 0, 4000, 0, "10M", -1, 0, 35, "rg1", 60},
                {"f:1:1101:3:3", 0, 4002, 0, "2S8M", -1, 0, 39, "rg1", 60},
                {"f:1:1101:4:4", 0, 4100, 0x10, "10M", -1, 0, 30, "rg1", 60},
                {"f:1:1101:5:5", 0, 4095, 0x10, "5M5S", -1, 0, 30, "rg1", 60},
                // A fragment on a pair's read's place loses to the pair whatever it scores.
                {"h:1:1101:1:1", 0, 5000, 0x63, "10M", 0, 5100, 10, "rg1", 60},
                {"h:1:1101:1:1", 0, 5100, 0x93, "10M", 0, 5000, 10, "rg1", 60},
                {"h:1:1101:2:2", 0, 5000, 0, "10M", -1, 0, 40, "rg1", 60},
                // A mapped read with its unmapped mate, beside a duplicate of it.
                {"u:1:1101:1:1", 0, 6000, 0x49, "10M", 0, 6000, 40, "rg1", 60},
                {"u:1:1101:1:1", 0, 6000, 0x85, "*", 0, 6000, 40, "rg1", 0},
                {"u:1:1101:2:2", 0, 6000, 0x49, "10M", 0, 6000, 20, "rg1", 60},
                {"u:1:1101:2:2", 0, 6000, 0x85, "*", 0, 6000, 20, "rg1", 0},
                // Both unmapped, and unmapped alone.
                {"n:1:1101:1:1", -1, 0, 0x4D, "*", -1, 0, 30, "rg1", 0},
                {"n:1:1101:1:1", -1, 0, 0x8D, "*", -1, 0, 30, "rg1", 0},
                {"n:1:1101:2:2", -1, 0, 0x4, "*", -1, 0, 30, "rg1", 0},
                // A primary that lost keeps its secondary and supplementary company in the verdict.
                {"p:1:1101:1:1", 0, 7000, 0x63, "10M", 0, 7100, 30, "rg1", 60},
                {"p:1:1101:1:1", 0, 7100, 0x93, "10M", 0, 7000, 30, "rg1", 60},
                {"p:1:1101:1:1", 0, 7500, 0x163, "10M", 0, 7100, 30, "rg1", 60},
                {"p:1:1101:2:2", 0, 7000, 0x63, "10M", 0, 7100, 40, "rg1", 60},
                {"p:1:1101:2:2", 0, 7100, 0x93, "10M", 0, 7000, 40, "rg1", 60},
                {"p:1:1101:2:2", 0, 7600, 0x863, "10M", 0, 7100, 40, "rg1", 60},
                // Nothing but a supplementary, and a mate the file does not hold.
                {"q:1:1101:1:1", 0, 7700, 0x800, "10M", -1, 0, 30, "rg1", 60},
                {"l:1:1101:1:1", 0, 7800, 0x63, "10M", 0, 7900, 30, "rg1", 60},
                {"l:1:1101:2:2", 0, 7800, 0x63, "10M", 0, 7900, 30, "rg1", 60},
                // Names with no location, and one where a failed check loses it the score.
                {"plainA", 0, 8000, 0x63, "10M", 0, 8100, 30, "rg1", 60},
                {"plainA", 0, 8100, 0x93, "10M", 0, 8000, 30, "rg1", 60},
                {"plainB", 0, 8000, 0x63, "10M", 0, 8100, 31, "rg1", 60},
                {"plainB", 0, 8100, 0x93, "10M", 0, 8000, 31, "rg1", 60},
                {"v:1:1101:1:1", 0, 8200, 0x263, "10M", 0, 8300, 40, "rg1", 60},
                {"v:1:1101:1:1", 0, 8300, 0x293, "10M", 0, 8200, 40, "rg1", 60},
                {"v:1:1101:2:2", 0, 8200, 0x63, "10M", 0, 8300, 10, "rg1", 60},
                {"v:1:1101:2:2", 0, 8300, 0x93, "10M", 0, 8200, 10, "rg1", 60},
                // The group with no library.
                {"w:1:1101:1:1", 0, 9000, 0, "10M", -1, 0, 30, "rg3", 60},
                {"w:1:1101:2:2", 0, 9000, 0, "10M", -1, 0, 20, "rg3", 60},
                {"w:1:1101:3:3", 0, 9300, 0x400, "20M", -1, 0, 20, "rg3", 60},
        };
        for (final Object[] read : reads) {
            if (variant.equals("one-library") && !"rg1".equals(read[8])) {
                continue;
            }
            final SAMRecord record = new SAMRecord(header);
            record.setReadName((String) read[0]);
            record.setFlags((int) read[3]);
            record.setReferenceIndex((int) read[1]);
            record.setAlignmentStart((int) read[2]);
            record.setCigarString((String) read[4]);
            record.setMateReferenceIndex((int) read[5]);
            record.setMateAlignmentStart((int) read[6]);
            record.setMappingQuality((int) read[9]);
            record.setReadString("ACGTACGTACACGTACGTAC".substring(0, ((String) read[4]).equals("20M") ? 20 : 10));
            final char[] qualities = new char[record.getReadLength()];
            java.util.Arrays.fill(qualities, (char) (33 + (int) read[7]));
            record.setBaseQualityString(new String(qualities));
            if (!variant.equals("no-groups")) {
                record.setAttribute("RG", read[8]);
            }
            // A marking the input already carries is taken back.
            if (read[0].equals("x:1:1101:1000:1000")) {
                record.setAttribute("DT", "LB");
            }
            records.add(record);
        }
        final SAMRecord first = records.get(0);
        if (variant.equals("no-read-group")) {
            records.get(4).setAttribute("RG", null);
        }
        if (variant.equals("unknown-read-group")) {
            records.get(4).setAttribute("RG", "elsewhere");
        }
        if (variant.equals("three")) {
            final SAMRecord third = first.deepCopy();
            third.setAlignmentStart(50);
            records.add(third);
        }
        if (variant.equals("collision")) {
            // One name: a read whose mate is mapped and a fragment, both answered as not duplicate.
            final SAMRecord alone = new SAMRecord(header);
            alone.setReadName("l:1:1101:1:1");
            alone.setFlags(0);
            alone.setReferenceIndex(0);
            alone.setAlignmentStart(7850);
            alone.setCigarString("10M");
            alone.setMappingQuality(60);
            alone.setReadString("ACGTACGTAC");
            alone.setBaseQualityString("IIIIIIIIII");
            alone.setAttribute("RG", "rg1");
            records.add(alone);
        }
        final boolean scattered = variant.equals("scattered");
        final boolean presorted = order == SAMFileHeader.SortOrder.unsorted || scattered;
        if (scattered) {
            // Ordered by position under a header that says grouped: a name comes back later.
            records.sort(java.util.Comparator.comparingInt(SAMRecord::getAlignmentStart));
        }
        try (final SAMFileWriter writer = new SAMFileWriterFactory()
                .setCreateIndex(order == SAMFileHeader.SortOrder.coordinate)
                .makeBAMWriter(header, presorted, bam.toFile())) {
            records.forEach(writer::addAlignment);
        }
    }

    /**
     * insert_pairs.bam: proper pairs in two read groups of one sample, FR with one far outlier, then RF and
     * TANDEM, for CollectInsertSizeMetricsSpark. `widen` lengthens the FR inserts, which moves the
     * median and the widths.
     */
    static void insertSizePairs(final Path bam, final int widen) {
        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        dictionary.addSequence(new SAMSequenceRecord("chr1", 100000));
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        final SAMReadGroupRecord one = new SAMReadGroupRecord("rg1");
        one.setSample("sample1");
        one.setLibrary("lib1");
        one.setPlatformUnit("unit1");
        header.addReadGroup(one);
        final SAMReadGroupRecord two = new SAMReadGroupRecord("rg2");
        two.setSample("sample1");
        two.setLibrary("lib2");
        two.setPlatformUnit("unit2");
        header.addReadGroup(two);
        // start, insert, reverse, mate reverse, group.
        final Object[][] pairs = {
                {100, 100, false, true, "rg1"}, {300, 110, false, true, "rg1"},
                {500, 100, false, true, "rg2"}, {700, 120, false, true, "rg1"},
                {900, 130, false, true, "rg2"}, {1100, 5000, false, true, "rg1"},
                {1300, 100, false, true, "rg2"}, {1500, 140, false, true, "rg1"},
                {1700, -40, true, false, "rg1"}, {1900, -50, true, false, "rg2"},
                {2100, 110, false, false, "rg1"},
        };
        final List<SAMRecord> records = new ArrayList<>();
        for (int index = 0; index < pairs.length; index++) {
            final Object[] pair = pairs[index];
            final boolean reverse = (boolean) pair[2];
            final boolean mateReverse = (boolean) pair[3];
            final int start = (int) pair[0];
            final int insert = (int) pair[1] + (reverse == mateReverse || reverse ? 0 : widen);
            final int mate = reverse || reverse == mateReverse
                    ? start + insert : start + insert - 10;
            for (final boolean first : new boolean[] {true, false}) {
                final SAMRecord record = new SAMRecord(header);
                record.setReadName("pair" + index);
                record.setFlags(0x1 | 0x2 | (first ? 0x40 : 0x80)
                        | ((first ? reverse : mateReverse) ? 0x10 : 0)
                        | ((first ? mateReverse : reverse) ? 0x20 : 0));
                record.setReferenceIndex(0);
                record.setAlignmentStart(first ? start : mate);
                record.setMateReferenceIndex(0);
                record.setMateAlignmentStart(first ? mate : start);
                record.setInferredInsertSize(first ? insert : -insert);
                record.setCigarString("10M");
                record.setMappingQuality(60);
                record.setReadString("ACGTACGTAC");
                record.setBaseQualityString("IIIIIIIIII");
                record.setAttribute("RG", pair[4]);
                records.add(record);
            }
        }
        records.sort(java.util.Comparator.comparingInt(SAMRecord::getAlignmentStart));
        try (final SAMFileWriter writer =
                     new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header, true,
                             bam.toFile())) {
            records.forEach(writer::addAlignment);
        }
    }

    /**
     * dup_*.bam: eight reads in groups of the MarkDuplicates key, for CompareDuplicatesSpark. a1/a2,
     * b1/b2 and c1/c2 share a start, d1 is reverse and clipped, e1 is on chr2 in a read group with no
     * library. `moveMarks` moves one mark inside a group and adds one to another.
     */
    static void duplicateGroups(final Path bam, final boolean moveMarks) {
        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        dictionary.addSequence(new SAMSequenceRecord("chr1", 100000));
        dictionary.addSequence(new SAMSequenceRecord("chr2", 100000));
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        final SAMReadGroupRecord withLibrary = new SAMReadGroupRecord("rg1");
        withLibrary.setSample("sample1");
        withLibrary.setLibrary("lib1");
        header.addReadGroup(withLibrary);
        final SAMReadGroupRecord noLibrary = new SAMReadGroupRecord("rg2");
        noLibrary.setSample("sample1");
        header.addReadGroup(noLibrary);
        final Object[][] reads = {
                {"a1", 0, 100, 0x400, 0, "10M"}, {"a2", 0, 100, 0, 0, "10M"},
                {"b1", 0, 200, 0, 0x400, "10M"}, {"b2", 0, 200, 0x400, 0, "10M"},
                {"c1", 0, 300, 0, 0x400, "10M"}, {"c2", 0, 300, 0, 0, "10M"},
                {"d1", 0, 402, 0x10, 0x10, "2S8M"},
                {"e1", 1, 50, 0, 0, "10M"},
        };
        try (final SAMFileWriter writer =
                     new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header, false,
                             bam.toFile())) {
            for (final Object[] read : reads) {
                final String name = (String) read[0];
                final SAMRecord record = new SAMRecord(header);
                record.setReadName(name);
                record.setFlags(moveMarks ? (int) read[4] : (int) read[3]);
                record.setReferenceIndex((int) read[1]);
                record.setAlignmentStart((int) read[2]);
                record.setCigarString((String) read[5]);
                record.setMappingQuality(name.equals("c2") ? 10 : 60);
                record.setReadString("ACGTACGTAC");
                record.setBaseQualityString("IIIIIIIIII");
                record.setAttribute("RG", name.equals("e1") ? "rg2" : "rg1");
                writer.addAlignment(record);
            }
        }
    }

    static void bam(final Path bam) {
        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        dictionary.addSequence(new SAMSequenceRecord("chr1", 100000));
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        final SAMReadGroupRecord group = new SAMReadGroupRecord("rg1");
        group.setSample("sample1");
        group.setLibrary("lib1");
        group.setPlatformUnit("unit1");
        group.setPlatform("ILLUMINA");
        header.addReadGroup(group);
        try (final SAMFileWriter writer =
                     new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header, true,
                             bam.toFile())) {
            for (int index = 0; index < 8; index++) {
                final SAMRecord record = new SAMRecord(header);
                record.setReadName("HWI:1:FC:1:1:" + (index + 1) + ":" + (index + 1));
                record.setFlags(index == 7 ? 0x400 : 0);
                record.setReferenceName("chr1");
                record.setAlignmentStart(100 + index * 700);
                record.setCigarString("10M");
                record.setMappingQuality(60);
                record.setReadString("ACGTACGTAC");
                record.setBaseQualityString("IIIIIIIIII");
                record.setAttribute("RG", "rg1");
                writer.addAlignment(record);
            }
        }
    }

    /**
     * The same BAM, with an `M5` on its one `@SQ` line taken from `reference.fasta`'s own
     * dictionary.
     *
     * `CheckReferenceCompatibility` takes one of two paths depending on a single property of its
     * input: with an MD5 on EVERY sequence it compares bases through `CompareReferences`' table,
     * and without one it compares names and lengths alone and says so in every summary. No BAM in
     * this corpus carries an M5, so without this one the first path is unreachable from a command
     * line, and adding it to `reads.bam` would change a header that several goldens print.
     */
    static void md5Bam(final Path bam, final Path reference) {
        md5Bam(bam, reference, null);
    }

    /**
     * The same BAM with a `UR` after the `M5`, which is the `@SQ` line `CreateSequenceDictionary`
     * and every aligner write. The copy-number collectors write their input's dictionary into
     * their tables through `SAMTextHeaderCodec`, every attribute in order; a port writing `SN` and
     * `LN` alone matched every row until chr20 30x, whose BAM carries both.
     */
    static void md5Bam(final Path bam, final Path reference, final String uri) {
        final SAMFileHeader header = new SAMFileHeader();
        // The reference's own `.dict`, M5 included, which is what makes this BAM's dictionary
        // agree with `reference.fasta` base for base rather than by name alone.
        header.setSequenceDictionary(htsjdk.samtools.reference.ReferenceSequenceFileFactory
                .getReferenceSequenceFile(reference).getSequenceDictionary());
        if (uri != null) {
            header.getSequenceDictionary().getSequences().forEach(sequence -> sequence.setAttribute("UR", uri));
        }
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        final SAMReadGroupRecord group = new SAMReadGroupRecord("rg1");
        group.setSample("sample1");
        group.setLibrary("lib1");
        group.setPlatformUnit("unit1");
        group.setPlatform("ILLUMINA");
        header.addReadGroup(group);
        try (final SAMFileWriter writer =
                     new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header, true,
                             bam.toFile())) {
            for (int index = 0; index < 8; index++) {
                final SAMRecord record = new SAMRecord(header);
                record.setReadName("HWI:1:FC:1:1:" + (index + 1) + ":" + (index + 1));
                record.setReferenceName("chr1");
                record.setAlignmentStart(100 + index * 700);
                record.setCigarString("10M");
                record.setMappingQuality(60);
                record.setReadString("ACGTACGTAC");
                record.setBaseQualityString("IIIIIIIIII");
                record.setAttribute("RG", "rg1");
                writer.addAlignment(record);
            }
        }
    }

    /**
     * A coordinate-sorted BAM whose reads carry `N` in their cigars, which is what
     * `SplitNCigarReads` splits on, and one whose cigar has none.
     *
     * A read with k `N` elements becomes k+1 reads, so a file of plain `10M` reads comes out of
     * the tool unchanged and measures the traversal rather than the split. The `N` here is ten
     * bases of reference between two matched sections, which is a splice a reference of repeats
     * still supports.
     */
    static void spliced(final Path bam) {
        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        dictionary.addSequence(new SAMSequenceRecord("chr1", 100000));
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        final SAMReadGroupRecord group = new SAMReadGroupRecord("rg1");
        group.setSample("sample1");
        group.setLibrary("lib1");
        group.setPlatformUnit("unit1");
        group.setPlatform("ILLUMINA");
        header.addReadGroup(group);
        final String[] cigars = {"4M10N6M", "3M5N3M5N4M", "10M"};
        try (final SAMFileWriter writer =
                     new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header, true,
                             bam.toFile())) {
            for (int index = 0; index < cigars.length; index++) {
                final SAMRecord record = new SAMRecord(header);
                record.setReadName("HWI:1:FC:1:1:" + (index + 1) + ":" + (index + 1));
                record.setReferenceName("chr1");
                record.setAlignmentStart(5 + index * 700);
                record.setCigarString(cigars[index]);
                record.setMappingQuality(60);
                record.setReadString("ACGTACGTAC");
                record.setBaseQualityString("IIIIIIIIII");
                record.setAttribute("RG", "rg1");
                writer.addAlignment(record);
            }
        }
    }

    /**
     * A coordinate-sorted BAM that reads like bisulfite sequencing over the corpus's reference.
     *
     * The reference is `ACGT` repeated, so a C sits at every fourth base and a G beside it. The
     * tool counts, at a reference C, the FORWARD reads that kept the C against those that read T,
     * and at a reference G the REVERSE reads that kept the G against those that read A. Both
     * strands are here and both conversions, so the array has records to compare rather than an
     * empty VCF: four forward reads of which two are converted, and four reverse reads of which
     * two are.
     */
    static void methylation(final Path bam) {
        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        dictionary.addSequence(new SAMSequenceRecord("chr1", 100000));
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        final SAMReadGroupRecord group = new SAMReadGroupRecord("rg1");
        group.setSample("sample1");
        group.setLibrary("lib1");
        group.setPlatformUnit("unit1");
        group.setPlatform("ILLUMINA");
        header.addReadGroup(group);
        try (final SAMFileWriter writer =
                     new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header, true,
                             bam.toFile())) {
            for (int index = 0; index < 8; index++) {
                final boolean reverse = index >= 4;
                final boolean converted = index % 4 >= 2;
                final SAMRecord record = new SAMRecord(header);
                record.setReadName("HWI:1:FC:1:1:" + (index + 1) + ":" + (index + 1));
                record.setReferenceName("chr1");
                // Every row of the array excludes an interval near the start of the contig, so
                // reads placed there are filtered out and the tool writes a header and no record.
                // 1005 is in phase with the ACGT repeat and outside both excluded ranges.
                record.setAlignmentStart(1005);
                record.setCigarString("12M");
                record.setMappingQuality(60);
                // The reference from position 1005 is ACGTACGTACGT. A converted forward read reads
                // T where the reference has C, and a converted reverse read reads A where it has G.
                final String bases;
                if (!converted) {
                    bases = "ACGTACGTACGT";
                } else if (reverse) {
                    bases = "ACATACATACAT";
                } else {
                    bases = "ATGTATGTATGT";
                }
                record.setReadString(bases);
                record.setBaseQualityString("IIIIIIIIIIII");
                record.setReadNegativeStrandFlag(reverse);
                record.setAttribute("RG", "rg1");
                writer.addAlignment(record);
            }
        }
    }

    /**
     * A coordinate-sorted BAM whose reads PILE UP: eight of them at one locus, four at the next.
     *
     * `--max-depth-per-sample` thins a pileup deeper than its target, and every other file in this
     * corpus has a depth of one, so the argument decided nothing and could not be measured. Eight
     * at one position is deep enough for the reservoir to draw and the leveller to level at any
     * target the array uses.
     *
     * The bases differ read by read, which is what makes a thinned pileup VISIBLE: eight identical
     * reads would print the same column whichever four survived.
     */
    static void deep(final Path bam) {
        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        dictionary.addSequence(new SAMSequenceRecord("chr1", 100000));
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        final SAMReadGroupRecord group = new SAMReadGroupRecord("rg1");
        group.setSample("sample1");
        group.setLibrary("lib1");
        group.setPlatformUnit("unit1");
        group.setPlatform("ILLUMINA");
        header.addReadGroup(group);
        try (final SAMFileWriter writer =
                     new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header, true,
                             bam.toFile())) {
            final String[] bases = {
                    "ACGTACGTAC", "ACGTACGTAG", "ACGTACGTAT", "ACGTACGTAA",
                    "CCGTACGTAC", "GCGTACGTAC", "TCGTACGTAC", "ACGTACGTCC",
            };
            for (int index = 0; index < bases.length; index++) {
                final SAMRecord record = new SAMRecord(header);
                record.setReadName("HWI:1:FC:1:1:" + (index + 1) + ":" + (index + 1));
                record.setReferenceName("chr1");
                // Eight at 1005 and four more at 1105, so a run sees one deep locus and one that is
                // deep for half as long: the leveller's plan depends on the stacks it is given.
                record.setAlignmentStart(index < 8 ? 1005 : 1105);
                record.setCigarString("10M");
                record.setMappingQuality(60);
                record.setReadString(bases[index]);
                record.setBaseQualityString("IIIIIIIIII");
                record.setAttribute("RG", "rg1");
                writer.addAlignment(record);
            }
            for (int index = 0; index < 4; index++) {
                final SAMRecord record = new SAMRecord(header);
                record.setReadName("HWI:1:FC:1:2:" + (index + 1) + ":" + (index + 1));
                record.setReferenceName("chr1");
                record.setAlignmentStart(1105);
                record.setCigarString("10M");
                record.setMappingQuality(60);
                record.setReadString(bases[index]);
                record.setBaseQualityString("IIIIIIIIII");
                record.setAttribute("RG", "rg1");
                writer.addAlignment(record);
            }
        }
    }

    /**
     * A coordinate-sorted BAM with TWO read groups, differing in sample and in library.
     *
     * `SplitReads` writes one file per key, so a file with a single read group is one file
     * whichever splitter is asked for, and an array over it would compare one output to itself.
     * Two groups make `--split-sample`, `--split-read-group` and `--split-library-name` each
     * produce two files, and their keys differ from one another.
     */
    /**
     * One coordinate-sorted BAM carrying TWO samples over the same locus, which is the shape
     * `GetNormalArtifactData` reads: the split is by sample name and not by file.
     *
     * Six reads per sample, forty bases each, all starting at chr1:101 so that every read covers
     * every locus of the window. Forty rather than ten because Mutect2's chain refuses a read
     * shorter than thirty, and one start rather than six because a locus the normal does not reach
     * has no alternate and produces nothing.
     *
     * Two sites carry an alternate, and they are different on purpose:
     *
     *   chr1:101  one normal read and two tumour reads carry `C`, so the tumour p-value is tiny,
     *             the keep probability is all but one and the locus becomes a row;
     *   chr1:121  one normal read carries `G` and no tumour read does, so the p-value is one, the
     *             keep probability falls to its floor of 0.05, and whether the locus survives is
     *             the seeded draw's answer rather than the counts'.
     *
     * Every other locus matches the reference in both samples, which is what leaves the table
     * short enough to read.
     */
    /** One record of `truth.vcf` or `calls.vcf`. */
    static String concordanceRecord(final int position, final String reference, final String alternate,
                                    final String filter) {
        return String.format("chr1\t%d\t.\t%s\t%s\t50\t%s\t.\tGT\t0/1%n", position, reference,
                alternate, filter).replace(System.lineSeparator(), "\n");
    }

    /** The corpus reference's bases at a one-based position: `ACGT`, repeated. */
    static String referenceBases(final int position, final int length) {
        final StringBuilder bases = new StringBuilder();
        for (int index = 0; index < length; index++) {
            bases.append("ACGT".charAt((position + index - 1) % 4));
        }
        return bases.toString();
    }

    /** One heterozygous record of `shiftable.vcf`. */
    static String shiftableRecord(final int position, final String reference, final String alternate) {
        return String.format("chr1\t%d\t.\t%s\t%s\t100\tPASS\t.\tGT\t0/1%n", position, reference,
                alternate).replace(System.lineSeparator(), "\n");
    }

    static void tumorAndNormal(final Path bam) {
        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        dictionary.addSequence(new SAMSequenceRecord("chr1", 100000));
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        for (final String[] group : new String[][] {
                {"rgn", "normal", "libn"}, {"rgt", "tumor", "libt"}}) {
            final SAMReadGroupRecord record = new SAMReadGroupRecord(group[0]);
            record.setSample(group[1]);
            record.setLibrary(group[2]);
            record.setPlatformUnit("unit1");
            record.setPlatform("ILLUMINA");
            header.addReadGroup(record);
        }
        // The reference repeats `ACGT`, and position 101 is an `A`, so a read of `ACGT` ten times
        // over matches it base for base.
        final String matching = "ACGT".repeat(10);
        try (final SAMFileWriter writer =
                     new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header, true,
                             bam.toFile())) {
            for (final String[] read : new String[][] {
                    {"n0", "rgn", matching},
                    {"n1", "rgn", matching},
                    {"n2", "rgn", matching},
                    {"n3", "rgn", matching},
                    {"n4", "rgn", "C" + matching.substring(1)},
                    {"n5", "rgn", matching.substring(0, 20) + "G" + matching.substring(21)},
                    {"t0", "rgt", matching},
                    {"t1", "rgt", matching},
                    {"t2", "rgt", matching},
                    {"t3", "rgt", matching},
                    {"t4", "rgt", "C" + matching.substring(1)},
                    {"t5", "rgt", "C" + matching.substring(1)}}) {
                final SAMRecord record = new SAMRecord(header);
                record.setReadName(read[0]);
                record.setReferenceName("chr1");
                record.setAlignmentStart(101);
                record.setCigarString("40M");
                record.setMappingQuality(60);
                record.setReadString(read[2]);
                record.setBaseQualityString("I".repeat(40));
                record.setAttribute("RG", read[1]);
                writer.addAlignment(record);
            }
        }
    }

    /**
     * The reads `CollectF1R2Counts` sorts into its three places, one sample, forty-base pairs over
     * `reference.fasta`'s `ACGT` repeat so every read clears Mutect2's length filter.
     *
     * At 1001 one block holds a reference-only stretch, an alt of six reads (the alt table), an
     * alt of one (a depth-one histogram), an alt of four whose base qualities sit under the default
     * `--f1r2-min-bq`, and a tie between two alt bases. Every alt of the table has at least four
     * reads, alternating first and second of pair, so a filter that keeps one half of the pairs
     * still leaves an alt-table site. At 2001 every read has mapping quality 40,
     * under the default median of 50. At 3001 two reads carry a deletion, which makes each site
     * they cover an indel site. At 1 and at 99961 the k-mer runs off the contig at its end base.
     */
    static void f1r2Reads(final Path bam) {
        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        dictionary.addSequence(new SAMSequenceRecord("chr1", 100000));
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        final SAMReadGroupRecord group = new SAMReadGroupRecord("rgf");
        group.setSample("f1r2");
        group.setLibrary("libf");
        group.setPlatformUnit("unit1");
        group.setPlatform("ILLUMINA");
        header.addReadGroup(group);
        final List<SAMRecord> records = new ArrayList<>();
        // {name, start, cigar, alt offset, alt base, quality at that offset, mapping quality}
        final Object[][] reads = {
                {"a0", 1001, "40M", -1, 'N', 'I', 60}, {"a1", 1001, "40M", -1, 'N', 'I', 60},
                {"a2", 1001, "40M", -1, 'N', 'I', 60}, {"a3", 1001, "40M", -1, 'N', 'I', 60},
                {"a4", 1001, "40M", -1, 'N', 'I', 60}, {"a5", 1001, "40M", -1, 'N', 'I', 60},
                {"a6", 1001, "40M", 10, 'T', 'I', 60}, {"a7", 1001, "40M", 10, 'T', 'I', 60},
                {"a8", 1001, "40M", 10, 'T', 'I', 60}, {"a9", 1001, "40M", 10, 'T', 'I', 60},
                {"a10", 1001, "40M", 10, 'T', 'I', 60}, {"a11", 1001, "40M", 10, 'T', 'I', 60},
                {"a12", 1001, "40M", 20, 'C', 'I', 60}, {"a13", 1001, "40M", 30, 'A', '+', 60},
                {"a14", 1001, "40M", 30, 'A', '+', 60}, {"a15", 1001, "40M", 30, 'A', '+', 60},
                {"a16", 1001, "40M", 30, 'A', '+', 60}, {"a17", 1001, "40M", 34, 'A', 'I', 60},
                {"a18", 1001, "40M", 34, 'C', 'I', 60}, {"b0", 2001, "40M", -1, 'N', 'I', 40},
                {"b1", 2001, "40M", -1, 'N', 'I', 40}, {"b2", 2001, "40M", -1, 'N', 'I', 40},
                {"b3", 2001, "40M", -1, 'N', 'I', 40}, {"b4", 2001, "40M", 5, 'T', 'I', 40},
                {"b5", 2001, "40M", 5, 'T', 'I', 40}, {"b6", 2001, "40M", 5, 'T', 'I', 40},
                {"b7", 2001, "40M", 5, 'T', 'I', 40}, {"c0", 3001, "40M", -1, 'N', 'I', 60},
                {"c1", 3001, "40M", -1, 'N', 'I', 60}, {"c2", 3001, "40M", 3, 'G', 'I', 60},
                {"c3", 3001, "40M", 3, 'G', 'I', 60}, {"c4", 3001, "40M", 3, 'G', 'I', 60},
                {"c5", 3001, "40M", 3, 'G', 'I', 60}, {"c6", 3001, "20M1D20M", -1, 'N', 'I', 60},
                {"c7", 3001, "20M1D20M", -1, 'N', 'I', 60}, {"d0", 1, "40M", 0, 'G', 'I', 60},
                {"d1", 1, "40M", 1, 'T', 'I', 60}, {"d2", 1, "40M", 1, 'T', 'I', 60},
                {"d3", 1, "40M", 1, 'T', 'I', 60}, {"d4", 1, "40M", 1, 'T', 'I', 60},
                {"d5", 1, "40M", -1, 'N', 'I', 60}, {"e0", 99961, "40M", -1, 'N', 'I', 60},
                {"e1", 99961, "40M", 39, 'A', 'I', 60}, {"e2", 99961, "40M", 38, 'A', 'I', 60},
                {"e3", 99961, "40M", 38, 'A', 'I', 60}, {"e4", 99961, "40M", 38, 'A', 'I', 60},
                {"e5", 99961, "40M", 38, 'A', 'I', 60}};
        for (int index = 0; index < reads.length; index++) {
            final Object[] read = reads[index];
            final int start = (Integer) read[1];
            final String cigar = (String) read[2];
            final int altOffset = (Integer) read[3];
            final StringBuilder bases = new StringBuilder();
            // The reference under the read, skipping the one deleted base of `20M1D20M`.
            final int span = cigar.equals("40M") ? 40 : 41;
            for (int position = start; position < start + span; position++) {
                if (span == 41 && position == start + 20) {
                    continue;
                }
                bases.append("ACGT".charAt((position - 1) % 4));
            }
            final StringBuilder qualities = new StringBuilder("I".repeat(40));
            if (altOffset >= 0) {
                bases.setCharAt(altOffset, (Character) read[4]);
                qualities.setCharAt(altOffset, (Character) read[5]);
            }
            final boolean first = index % 2 == 0;
            final boolean reverse = (index / 2) % 2 == 1;
            final SAMRecord record = new SAMRecord(header);
            record.setReadName("F1R2:" + read[0]);
            record.setReferenceName("chr1");
            record.setAlignmentStart(start);
            record.setCigarString(cigar);
            record.setMappingQuality((Integer) read[6]);
            record.setReadString(bases.toString());
            record.setBaseQualityString(qualities.toString());
            record.setAttribute("RG", "rgf");
            record.setReadPairedFlag(true);
            record.setProperPairFlag(true);
            record.setFirstOfPairFlag(first);
            record.setSecondOfPairFlag(!first);
            record.setReadNegativeStrandFlag(reverse);
            record.setMateNegativeStrandFlag(!reverse);
            record.setMateReferenceName("chr1");
            record.setMateAlignmentStart(start);
            records.add(record);
        }
        records.sort(Comparator.comparingInt(SAMRecord::getAlignmentStart));
        try (final SAMFileWriter writer =
                     new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header, true,
                             bam.toFile())) {
            records.forEach(writer::addAlignment);
        }
    }

    /**
     * The normals `CreateSomaticPanelOfNormals` reads and the germline resource it weighs them
     * against, both indexed so `-L` reaches a traversal.
     *
     * Three samples with AD at every site shape the panel's rules: a site with two carriers, one
     * with a single carrier (dropped at the default `--min-sample-count`), a multiallelic site
     * that counts every genotype including one with no AD, a spanning deletion and a site with no
     * alternate (both skipped), a site the resource calls common enough to be germline, and a site
     * whose resource AF is missing. The second VCF has no contig line, which the tool reads as a
     * null dictionary once the writer exists.
     */
    static void ponFixtures(final Path dir) throws java.io.IOException {
        final String format = "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n"
                + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n";
        final String columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tn1\tn2\tn3\n";
        final String body = "chr1\t100\t.\tA\tC\t.\t.\t.\tGT:AD\t0/1:10,3\t0/1:12,2\t0/0:20,0\n"
                + "chr1\t200\t.\tC\tT\t.\t.\t.\tGT:AD\t0/1:10,1\t0/0:9,0\t0/0:11,0\n"
                + "chr1\t300\t.\tG\tA,T\t.\t.\t.\tGT:AD\t0/1:5,1,0\t0/0:5,0,0\t./.\n"
                + "chr1\t400\t.\tT\t*\t.\t.\t.\tGT:AD\t0/1:5,2\t0/1:5,2\t0/1:5,2\n"
                + "chr1\t500\t.\tA\t.\t.\t.\t.\tGT:AD\t0/0:5\t0/0:5\t0/0:5\n"
                + "chr1\t600\t.\tG\tA\t.\t.\t.\tGT:AD\t0/1:5,5\t0/1:4,6\t0/1:3,7\n"
                + "chr1\t700\t.\tC\tT\t.\t.\t.\tGT:AD\t0/1:20,2\t0/1:20,3\t0/1:18,2\n"
                + "chr1\t800\t.\tT\tG\t.\t.\t.\tGT:AD\t0/1:30,4\t0/1:25,5\t0/0:40,0\n";
        final Path normals = dir.resolve("pon_normals.vcf");
        Files.writeString(normals, "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100000,assembly=test>\n"
                + format + columns + body, StandardCharsets.UTF_8);
        final Path bare = dir.resolve("pon_nocontig.vcf");
        Files.writeString(bare, "##fileformat=VCFv4.2\n" + format + columns + body,
                StandardCharsets.UTF_8);
        final Path germline = dir.resolve("pon_germline.vcf");
        Files.writeString(germline, "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100000>\n"
                + "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                + "chr1\t100\t.\tA\tC\t.\t.\tAF=.\n"
                + "chr1\t600\t.\tG\tA\t.\t.\tAF=0.3\n"
                + "chr1\t700\t.\tC\tT\t.\t.\tAF=0.01\n"
                + "chr1\t800\t.\tT\tG,C\t.\t.\tAF=0.2,0.25\n", StandardCharsets.UTF_8);
        for (final Path path : new Path[] {normals, bare, germline}) {
            htsjdk.tribble.index.IndexFactory.createDynamicIndex(
                            path, new htsjdk.variant.vcf.VCFCodec(),
                            htsjdk.tribble.index.IndexFactory.IndexBalanceApproach.FOR_SEEK_TIME)
                    .write(Paths.get(path + ".idx"));
        }
    }

    /**
     * The CRAM `SplitCRAM` cuts: ten twenty-base reads over `reference.fasta`, three to a slice
     * and one slice to a container, so the file holds four containers of 3, 3, 3 and 1 records
     * and a `--shard-records` of 3, 7 or ten million cuts it three different ways.
     */
    static void splitCram(final Path dir) throws Exception {
        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        dictionary.addSequence(new SAMSequenceRecord("chr1", 100000));
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        final SAMReadGroupRecord group = new SAMReadGroupRecord("rgc");
        group.setSample("cram");
        header.addReadGroup(group);
        final htsjdk.samtools.cram.structure.CRAMEncodingStrategy strategy =
                new htsjdk.samtools.cram.structure.CRAMEncodingStrategy()
                        .setMinimumSingleReferenceSliceSize(1)
                        .setReadsPerSlice(3)
                        .setSlicesPerContainer(1);
        final htsjdk.samtools.cram.ref.ReferenceSource source =
                new htsjdk.samtools.cram.ref.ReferenceSource(dir.resolve("reference.fasta"));
        try (final OutputStream os = Files.newOutputStream(dir.resolve("split.cram"))) {
            final htsjdk.samtools.CRAMFileWriter writer = new htsjdk.samtools.CRAMFileWriter(
                    strategy, os, null, true, source, header, "split.cram");
            for (int index = 0; index < 10; index++) {
                final int start = 100 + index * 50;
                final StringBuilder bases = new StringBuilder();
                for (int position = start; position < start + 20; position++) {
                    bases.append("ACGT".charAt((position - 1) % 4));
                }
                // One mismatch in every other read, so the containers are not all alike.
                if (index % 2 == 1) {
                    bases.setCharAt(5, bases.charAt(5) == 'A' ? 'C' : 'A');
                }
                final SAMRecord record = new SAMRecord(header);
                record.setReadName("CRAM:" + index);
                record.setReferenceName("chr1");
                record.setAlignmentStart(start);
                record.setCigarString("20M");
                record.setMappingQuality(60);
                record.setReadString(bases.toString());
                record.setBaseQualityString("I".repeat(20));
                record.setAttribute("RG", "rgc");
                writer.addAlignment(record);
            }
            writer.close();
        }
    }

    /**
     * Calls for `FilterMutectCalls`, made by the reference's own Mutect2 so every INFO field and
     * header line a real run carries is there, and its `.stats` beside them.
     *
     * The corpus's `reference.fasta` repeats `ACGT`, where every k-mer recurs and the assembler finds
     * nothing, so these calls have a reference of their own: three thousand bases drawn from a
     * seeded `java.util.Random`. The BAM holds a tumour and a normal sample over it, fifty-base reads
     * tiled every
     * five bases from 800 to 2150, one forward and one reverse per start and sample, so each site is
     * about twenty reads deep in each sample; mutect_t.bam is the tumour sample alone. Six sites
     * carry an alternate: at 1000 a clean somatic
     * variant (two reads in five of the tumour), at 1200 a germline het in both samples, at 1400
     * two tumour reads only, at 1600 an alternate on forward reads alone, at 1800 an alternate whose
     * base quality is low, and at 1950 one near the reads' first bases.
     */
    static void mutectFixtures(final Path dir) throws Exception {
        final java.util.Random random = new java.util.Random(20260923L);
        final StringBuilder sequence = new StringBuilder();
        for (int i = 0; i < 3000; i++) {
            sequence.append("ACGT".charAt(random.nextInt(4)));
        }
        final String referenceBases = sequence.toString();
        try (final htsjdk.samtools.reference.FastaReferenceWriter reference =
                     new htsjdk.samtools.reference.FastaReferenceWriterBuilder()
                             .setFastaFile(dir.resolve("mutect_ref.fasta"))
                             .setMakeFaiOutput(true)
                             .setMakeDictOutput(true)
                             .build()) {
            reference.addSequence(new htsjdk.samtools.reference.ReferenceSequence("chr1", 0,
                    referenceBases.getBytes(StandardCharsets.US_ASCII)));
        }
        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        dictionary.addSequence(new SAMSequenceRecord("chr1", 3000));
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        for (final String[] group : new String[][] {{"rgT", "tumor"}, {"rgN", "normal"}}) {
            final SAMReadGroupRecord record = new SAMReadGroupRecord(group[0]);
            record.setSample(group[1]);
            record.setLibrary("lib" + group[1]);
            record.setPlatform("ILLUMINA");
            header.addReadGroup(record);
        }
        final int[] sites = {1000, 1200, 1400, 1600, 1800, 1950};
        final java.util.Map<String, Integer> seen = new java.util.HashMap<>();
        final List<SAMRecord> records = new ArrayList<>();
        for (int start = 800; start <= 2150; start += 5) {
            for (final String group : new String[] {"rgT", "rgN"}) {
                final boolean tumor = group.equals("rgT");
                for (final boolean reverse : new boolean[] {false, true}) {
                    final StringBuilder bases = new StringBuilder();
                    bases.append(referenceBases, start - 1, start + 49);
                    final StringBuilder qualities = new StringBuilder("I".repeat(50));
                    for (final int site : sites) {
                        if (site < start || site >= start + 50) {
                            continue;
                        }
                        final String key = group + site;
                        final int count = seen.merge(key, 1, Integer::sum);
                        final int offset = site - start;
                        final boolean alt;
                        switch (site) {
                            case 1000: alt = tumor && count % 5 < 2; break;
                            case 1200: alt = count % 2 == 0; break;
                            case 1400: alt = tumor && (count == 3 || count == 7); break;
                            case 1600: alt = tumor && !reverse && count % 3 == 0; break;
                            case 1800: alt = tumor && count % 3 == 0; break;
                            default: alt = tumor && offset < 6 && count % 2 == 0; break;
                        }
                        if (alt) {
                            final char reference = bases.charAt(offset);
                            bases.setCharAt(offset, "CGTA".charAt("ACGT".indexOf(reference)));
                            if (site == 1800) {
                                qualities.setCharAt(offset, '/');
                            }
                        }
                    }
                    final SAMRecord record = new SAMRecord(header);
                    record.setReadName(group + ":" + start + (reverse ? "r" : "f"));
                    record.setReferenceName("chr1");
                    record.setAlignmentStart(start);
                    record.setCigarString("50M");
                    record.setMappingQuality(60);
                    record.setReadNegativeStrandFlag(reverse);
                    record.setReadString(bases.toString());
                    record.setBaseQualityString(qualities.toString());
                    record.setAttribute("RG", group);
                    records.add(record);
                }
            }
        }
        final Path bam = dir.resolve("mutect_tn.bam");
        try (final SAMFileWriter writer =
                     new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header, true,
                             bam.toFile())) {
            records.forEach(writer::addAlignment);
        }
        // The tumour sample alone, for the germline callers: HaplotypeCaller's reference-confidence
        // mode refuses more than one sample, and a header still naming the normal read group
        // would make it two even with none of its reads.
        final SAMFileHeader tumorHeader = header.clone();
        tumorHeader.setReadGroups(List.of(header.getReadGroup("rgT")));
        try (final SAMFileWriter writer =
                     new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(tumorHeader, true,
                             dir.resolve("mutect_t.bam").toFile())) {
            for (final SAMRecord record : records) {
                if ("rgT".equals(record.getAttribute("RG"))) {
                    record.setHeader(tumorHeader);
                    writer.addAlignment(record);
                    record.setHeader(header);
                }
            }
        }
        // The same reads where the read group names a platform, which a recalibration requires.
        final SAMFileHeader platformHeader = tumorHeader.clone();
        platformHeader.getReadGroup("rgT").setPlatform("ILLUMINA");
        try (final SAMFileWriter writer =
                     new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(platformHeader, true,
                             dir.resolve("mutect_pl.bam").toFile())) {
            for (final SAMRecord record : records) {
                if ("rgT".equals(record.getAttribute("RG"))) {
                    record.setHeader(platformHeader);
                    writer.addAlignment(record);
                    record.setHeader(header);
                }
            }
        }
        // A pedigree over the two samples, for the callers' --pedigree: the normal is the tumour's
        // mother and the only founder, and with one parent there is no trio.
        Files.writeString(dir.resolve("callers.ped"), "fam1\ttumor\t0\tnormal\t2\t2\nfam1\tnormal\t0\t0\t2\t1\n");
        // GenotypeGVCFs' --pedigree over the CombineGVCFs samples: sA the child of sB and sC, who found.
        Files.writeString(dir.resolve("gg.ped"), "fam1\tsA\tsB\tsC\t1\t2\nfam1\tsB\t0\t0\t1\t1\nfam1\tsC\t0\t0\t2\t1\n");
        // DRAGstr's default table, for HaplotypeCaller's --dragstr-params-path.
        org.broadinstitute.hellbender.utils.dragstr.DragstrParamUtils.print(
                org.broadinstitute.hellbender.utils.dragstr.DragstrParams.DEFAULT,
                new org.broadinstitute.hellbender.engine.GATKPath(dir.resolve("dragstr.txt").toString()),
                "origin", "fixtures");
        new org.broadinstitute.hellbender.tools.walkers.mutect.Mutect2().instanceMain(new String[] {
                "--input", bam.toString(),
                "--reference", dir.resolve("mutect_ref.fasta").toString(),
                "--tumor-sample", "tumor",
                "--normal-sample", "normal",
                "--intervals", "chr1:900-2100",
                "--output", dir.resolve("mutect.vcf").toString(),
        });
        // RampedHaplotypeCaller's on-ramp files, its own off ramps over the tumour and normal: the
        // read likelihoods before filtering, and the assembled haplotypes.
        for (final String[] ramp : new String[][] {
                {"PRE_FILTER_OFF", "ramp_pre_filter.zip"}, {"POST_ASSEMBLER_OFF", "ramp_post_assembler.zip"}}) {
            Files.deleteIfExists(dir.resolve(ramp[1]));
            new org.broadinstitute.hellbender.tools.walkers.haplotypecaller.RampedHaplotypeCaller().instanceMain(new String[] {
                    "--input", bam.toString(),
                    "--reference", dir.resolve("mutect_ref.fasta").toString(),
                    "--pair-hmm-implementation", "LOGLESS_CACHING",
                    "--smith-waterman", "JAVA",
                    "--off-ramp-type", ramp[0],
                    "--off-ramp-file", dir.resolve(ramp[1]).toString(),
                    "--output", dir.resolve("ramp_off.vcf").toString(),
            });
        }
        // The same calls with a stats table saying nothing was callable, which switches the
        // empirical priors off.
        // REPLACE_EXISTING because the conformance runner builds the corpus a second time into the
        // same directory, and a plain copy refuses a target that is already there.
        Files.copy(dir.resolve("mutect.vcf"), dir.resolve("mutect_nocallable.vcf"),
                java.nio.file.StandardCopyOption.REPLACE_EXISTING);
        Files.copy(dir.resolve("mutect.vcf.idx"), dir.resolve("mutect_nocallable.vcf.idx"),
                java.nio.file.StandardCopyOption.REPLACE_EXISTING);
        Files.writeString(dir.resolve("mutect_nocallable.vcf.stats"), "statistic\tvalue\ncallable\t0.0\n",
                StandardCharsets.UTF_8);
    }

    /**
     * `CalibrateDragstrModel`'s inputs over `mutect_ref.fasta`: the STR table the reference's own
     * `ComposeSTRTableFile` writes for it, and one sample's fifty-base reads tiled every three bases.
     * A read whose middle holds a homopolymer of three or more carries, one read in four, a deletion
     * of one of its bases and, one in seven, an insertion of one more; one read in five says its
     * mapping quality in `XQ`, one in eleven is supplementary and one in thirteen maps at 10.
     */
    static void calibrationFixtures(final Path dir) throws Exception {
        final Path reference = dir.resolve("mutect_ref.fasta");
        final String bases;
        try (final htsjdk.samtools.reference.ReferenceSequenceFile file =
                     htsjdk.samtools.reference.ReferenceSequenceFileFactory.getReferenceSequenceFile(reference)) {
            bases = new String(file.getSequence("chr1").getBases(), StandardCharsets.US_ASCII);
        }
        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        dictionary.addSequence(new SAMSequenceRecord("chr1", bases.length()));
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        final SAMReadGroupRecord group = new SAMReadGroupRecord("rgD");
        group.setSample("dragstr");
        group.setPlatform("ILLUMINA");
        header.addReadGroup(group);
        final List<SAMRecord> records = new ArrayList<>();
        int index = 0;
        for (int start = 1; start + 60 <= bases.length(); start += 3, index++) {
            final String window = bases.substring(start - 1, start - 1 + 60);
            // The first homopolymer of three or more that starts ten bases in and ends ten before
            // the fiftieth.
            int run = -1;
            int runLength = 0;
            for (int i = 10; i < 38 && run < 0; i++) {
                int j = i;
                while (j + 1 < 60 && window.charAt(j + 1) == window.charAt(i)) {
                    j++;
                }
                if (j - i + 1 >= 3 && j < 40) {
                    run = i;
                    runLength = j - i + 1;
                }
            }
            String read = window.substring(0, 50);
            String cigar = "50M";
            if (run >= 0 && index % 4 == 0) {
                read = window.substring(0, run) + window.substring(run + 1, 51);
                cigar = run + "M1D" + (50 - run) + "M";
            } else if (run >= 0 && index % 7 == 0) {
                read = window.substring(0, run) + window.charAt(run) + window.substring(run, 49);
                cigar = run + "M1I" + (49 - run) + "M";
            }
            final SAMRecord record = new SAMRecord(header);
            record.setReadName("DRAG:" + index);
            record.setReferenceName("chr1");
            record.setAlignmentStart(start);
            record.setCigarString(cigar);
            record.setMappingQuality(index % 13 == 0 ? 10 : 60);
            record.setReadNegativeStrandFlag(index % 2 == 1);
            record.setSupplementaryAlignmentFlag(index % 11 == 0);
            record.setReadString(read);
            record.setBaseQualityString("I".repeat(50));
            record.setAttribute("RG", "rgD");
            if (index % 5 == 0) {
                record.setAttribute("XQ", 120);
            }
            records.add(record);
        }
        try (final SAMFileWriter writer =
                     new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header, true,
                             dir.resolve("dragstr.bam").toFile())) {
            records.forEach(writer::addAlignment);
        }
        new org.broadinstitute.hellbender.tools.dragstr.ComposeSTRTableFile().instanceMain(new String[] {
                "--reference", reference.toString(),
                "--output", dir.resolve("dragstr_str.zip").toString(),
        });
        new org.broadinstitute.hellbender.tools.dragstr.ComposeSTRTableFile().instanceMain(new String[] {
                "--reference", reference.toString(),
                "--decimation", "NONE",
                "--output", dir.resolve("dragstr_str_all.zip").toString(),
        });
    }

    /**
     * `GeneExpressionEvaluation`'s inputs over `mutect_ref.fasta`: an indexed gff3 of three genes
     * (two stranded with an mRNA and two exons each, one unstranded that overlaps the second), a
     * copy whose last gene has no `Name`, and a paired BAM of one sample. The pairs are fifty-base
     * reads 150 apart with `MC` and `MQ` written; a pair starting between 256 and 295 is spliced
     * across the first gene's intron, one in seven maps twice (`NH` 2), one in eleven maps at 5, and one in thirteen
     * is a duplicate.
     */
    /**
     * flow.bam: Ultima flow reads over mutect_ref.fasta. Two read groups, one under TGCA with the
     * default maximal class and one under TACG with mc 8, so the matrix has two shapes. Every read
     * carries a signed tp array (mostly zero, some +-1 and +-2) and varied qualities; every third
     * carries a t0 string, and one holds a 13-base hmer, longer than either maximal class. One read is
     * supplementary and one fails the vendor check, which AddFlowSNVQuality's switches drop.
     */
    /**
     * flow_calls.bam: mutect_t.bam's reads as Ultima flow reads, for the callers' flow-based
     * engines: one read group under TGCA (no mc, so the maximal class is twelve), every read given
     * a tp array (mostly zero, some +-1) with qualities that follow it, and every other one a t0
     * string. Its calls are mutect_t.bam's, scored in flow space.
     */
    static void flowCallsFixtures(final Path dir) throws Exception {
        final java.util.Random random = new java.util.Random(20261014L);
        try (final htsjdk.samtools.SamReader reader =
                     htsjdk.samtools.SamReaderFactory.makeDefault().open(dir.resolve("mutect_t.bam"))) {
            final SAMFileHeader header = reader.getFileHeader().clone();
            final SAMReadGroupRecord group = new SAMReadGroupRecord("rgFlow");
            group.setSample("tumor");
            group.setPlatform("ULTIMA");
            group.setFlowOrder("TGCATGCATGCA");
            header.setReadGroups(List.of(group));
            try (final SAMFileWriter writer = new SAMFileWriterFactory().setCreateIndex(true)
                    .makeBAMWriter(header, true, dir.resolve("flow_calls.bam").toFile())) {
                int n = 0;
                for (final SAMRecord record : reader) {
                    record.setHeader(header);
                    record.setAttribute("RG", "rgFlow");
                    final int length = record.getReadLength();
                    final byte[] tp = new byte[length];
                    final byte[] quals = new byte[length];
                    final StringBuilder t0 = new StringBuilder();
                    for (int i = 0; i < length; i++) {
                        final int roll = random.nextInt(10);
                        tp[i] = (byte) (roll < 7 ? 0 : roll < 9 ? 1 : -1);
                        quals[i] = (byte) (tp[i] == 0 ? 30 + random.nextInt(11) : 8 + random.nextInt(15));
                        t0.append((char) ('!' + 10 + random.nextInt(31)));
                    }
                    record.setBaseQualities(quals);
                    record.setAttribute("tp", tp);
                    if (n++ % 2 == 0) {
                        record.setAttribute("t0", t0.toString());
                    }
                    writer.addAlignment(record);
                }
            }
        }
    }

    /**
     * The callers' `--alleles` over `mutect_ref.fasta`, inside the reads' chr1:900-2100: a SNP, a
     * filtered SNP, a three-base deletion, a two-base insertion, and a multiallelic record whose
     * MNP shares its second base, all made from the reference so their REF alleles hold.
     */
    static void givenAllelesFixtures(final Path dir) throws Exception {
        final String bases;
        try (final htsjdk.samtools.reference.ReferenceSequenceFile file =
                     htsjdk.samtools.reference.ReferenceSequenceFileFactory.getReferenceSequenceFile(dir.resolve("mutect_ref.fasta"))) {
            bases = new String(file.getSequence("chr1").getBases(), StandardCharsets.US_ASCII).toUpperCase();
        }
        final java.util.function.IntFunction<String> at = pos -> bases.substring(pos - 1, pos);
        final java.util.function.Function<String, String> other = b -> b.equals("A") ? "C" : "A";
        final StringBuilder vcf = new StringBuilder("##fileformat=VCFv4.2\n")
                .append("##FILTER=<ID=LowQual,Description=\"Low quality\">\n")
                .append("##contig=<ID=chr1,length=").append(bases.length()).append(">\n")
                .append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
        vcf.append("chr1\t1000\t.\t").append(at.apply(1000)).append('\t').append(other.apply(at.apply(1000))).append("\t.\t.\t.\n");
        vcf.append("chr1\t1100\t.\t").append(at.apply(1100)).append('\t').append(other.apply(at.apply(1100))).append("\t.\tLowQual\t.\n");
        vcf.append("chr1\t1200\t.\t").append(bases, 1199, 1203).append('\t').append(at.apply(1200)).append("\t.\t.\t.\n");
        vcf.append("chr1\t1300\t.\t").append(at.apply(1300)).append('\t').append(at.apply(1300)).append("GA\t.\t.\t.\n");
        final String mnp = bases.substring(1399, 1401);
        vcf.append("chr1\t1400\t.\t").append(mnp).append('\t').append(other.apply(mnp.substring(0, 1))).append(mnp.substring(1))
                .append(',').append(other.apply(mnp.substring(0, 1))).append(other.apply(mnp.substring(1))).append("\t.\t.\t.\n");
        final Path path = dir.resolve("given_alleles.vcf");
        Files.writeString(path, vcf.toString(), StandardCharsets.UTF_8);
        htsjdk.tribble.index.IndexFactory.createDynamicIndex(path, new htsjdk.variant.vcf.VCFCodec(),
                        htsjdk.tribble.index.IndexFactory.IndexBalanceApproach.FOR_SEEK_TIME)
                .write(Paths.get(path + ".idx"));
    }

    /**
     * The callers' variant resources (--dbsnp, --comparison, --population-callset) over
     * `mutect_ref.fasta`: at each of the mutect reads' variant sites, and at one site they do not
     * vary, a record for every alternate base, each with an rsID and allele counts, so whatever
     * a caller finds there one record shares its event.
     */
    static void resourceFixtures(final Path dir) throws Exception {
        final String bases;
        try (final htsjdk.samtools.reference.ReferenceSequenceFile file =
                     htsjdk.samtools.reference.ReferenceSequenceFileFactory.getReferenceSequenceFile(dir.resolve("mutect_ref.fasta"))) {
            bases = new String(file.getSequence("chr1").getBases(), StandardCharsets.US_ASCII).toUpperCase();
        }
        final StringBuilder vcf = new StringBuilder("##fileformat=VCFv4.2\n")
                .append("##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count\">\n")
                .append("##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Allele number\">\n")
                .append("##INFO=<ID=MLEAC,Number=A,Type=Integer,Description=\"MLE allele count\">\n")
                .append("##contig=<ID=chr1,length=").append(bases.length()).append(">\n")
                .append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
        int id = 1;
        for (final int pos : new int[] {1000, 1100, 1200, 1400, 1600, 1800, 1950}) {
            final String ref = bases.substring(pos - 1, pos);
            for (final char alt : "ACGT".toCharArray()) {
                if (ref.charAt(0) == alt) {
                    continue;
                }
                vcf.append("chr1\t").append(pos).append("\trs").append(id).append('\t').append(ref).append('\t')
                        .append(alt).append("\t.\t.\tAC=").append(id % 7 + 1).append(";AN=40;MLEAC=")
                        .append(id % 5 + 1).append('\n');
                id++;
            }
        }
        final Path path = dir.resolve("resources.vcf");
        Files.writeString(path, vcf.toString(), StandardCharsets.UTF_8);
        htsjdk.tribble.index.IndexFactory.createDynamicIndex(path, new htsjdk.variant.vcf.VCFCodec(),
                        htsjdk.tribble.index.IndexFactory.IndexBalanceApproach.FOR_SEEK_TIME)
                .write(Paths.get(path + ".idx"));
    }

    /**
     * The callers' `--ploidy-regions` over `mutect_ref.fasta`: one haploid interval over the sites
     * at 1000, 1100 and 1200, and a mixed file whose triploid, haploid and tetraploid intervals
     * cover the other sites, the last two overlapping so the larger ploidy wins there.
     */
    static void ploidyRegionFixtures(final Path dir) throws Exception {
        Files.writeString(dir.resolve("ploidy_haploid.bed"), "chr1\t900\t1250\t1\n", StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("ploidy_mixed.bed"),
                "chr1\t0\t1150\t3\nchr1\t1350\t1700\t1\nchr1\t1500\t1900\t4\n", StandardCharsets.UTF_8);
    }

    /**
     * The callers' `--contamination-fraction-per-sample-file`: the tumour and the normal of the
     * mutect reads at their own fractions, and a sample the reads do not hold, which is ignored.
     */
    static void contaminationFixtures(final Path dir) throws Exception {
        Files.writeString(dir.resolve("contamination.txt"), "tumor\t0.15\nnormal\t0.3\nabsent\t0.5\n",
                StandardCharsets.UTF_8);
    }

    /**
     * Mutect2's `--germline-resource` and `--panel-of-normals` over `mutect_ref.fasta`, at the
     * sites `resources.vcf` covers: a record for every alternate base, with an AF from common to
     * rare (and a missing one) in the resource, and the panel at every other site.
     */
    static void germlineFixtures(final Path dir) throws Exception {
        final String bases;
        try (final htsjdk.samtools.reference.ReferenceSequenceFile file =
                     htsjdk.samtools.reference.ReferenceSequenceFileFactory.getReferenceSequenceFile(dir.resolve("mutect_ref.fasta"))) {
            bases = new String(file.getSequence("chr1").getBases(), StandardCharsets.US_ASCII).toUpperCase();
        }
        final String header = "##fileformat=VCFv4.2\n"
                + "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">\n"
                + "##contig=<ID=chr1,length=" + bases.length() + ">\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        final String[] frequencies = {"0.5", "0.02", "0.001", "1e-5", "."};
        final StringBuilder germline = new StringBuilder(header);
        final StringBuilder pon = new StringBuilder(header);
        int n = 0;
        int site = 0;
        for (final int pos : new int[] {1000, 1100, 1200, 1400, 1600, 1800, 1950}) {
            final String ref = bases.substring(pos - 1, pos);
            for (final char alt : "ACGT".toCharArray()) {
                if (ref.charAt(0) == alt) {
                    continue;
                }
                germline.append("chr1\t").append(pos).append("\t.\t").append(ref).append('\t').append(alt)
                        .append("\t.\t.\tAF=").append(frequencies[n++ % frequencies.length]).append('\n');
                if (site % 2 == 0) {
                    pon.append("chr1\t").append(pos).append("\t.\t").append(ref).append('\t').append(alt)
                            .append("\t.\t.\t.\n");
                }
            }
            site++;
        }
        for (final String[] file : new String[][] {{"m2_germline.vcf", germline.toString()}, {"m2_pon.vcf", pon.toString()}}) {
            final Path path = dir.resolve(file[0]);
            Files.writeString(path, file[1], StandardCharsets.UTF_8);
            htsjdk.tribble.index.IndexFactory.createDynamicIndex(path, new htsjdk.variant.vcf.VCFCodec(),
                            htsjdk.tribble.index.IndexFactory.IndexBalanceApproach.FOR_SEEK_TIME)
                    .write(Paths.get(path + ".idx"));
        }
    }

    /**
     * mutect_paired.bam: mutect_t.bam's reads paired, each read with the next as its mate (same
     * name, both mapped, the earlier one first of pair), each carrying Ultima's si and rq tags, so
     * Mutect2's Permutect datasets can featurize them in either mode.
     */
    static void mutectPairedFixtures(final Path dir) throws Exception {
        try (final htsjdk.samtools.SamReader reader =
                     htsjdk.samtools.SamReaderFactory.makeDefault().open(dir.resolve("mutect_t.bam"))) {
            final SAMFileHeader header = reader.getFileHeader().clone();
            final List<SAMRecord> records = new ArrayList<>();
            for (final SAMRecord record : reader) {
                records.add(record);
            }
            try (final SAMFileWriter writer = new SAMFileWriterFactory().setCreateIndex(true)
                    .makeBAMWriter(header, true, dir.resolve("mutect_paired.bam").toFile())) {
                for (int i = 0; i + 1 < records.size(); i += 2) {
                    final SAMRecord a = records.get(i);
                    final SAMRecord b = records.get(i + 1);
                    final int insert = Math.max(a.getAlignmentEnd(), b.getAlignmentEnd())
                            - Math.min(a.getAlignmentStart(), b.getAlignmentStart()) + 1;
                    b.setReadName(a.getReadName());
                    for (final SAMRecord[] pair : new SAMRecord[][] {{a, b}, {b, a}}) {
                        final SAMRecord read = pair[0];
                        final SAMRecord mate = pair[1];
                        read.setHeader(header);
                        read.setReadPairedFlag(true);
                        read.setProperPairFlag(true);
                        read.setFirstOfPairFlag(read == a);
                        read.setSecondOfPairFlag(read == b);
                        read.setMateReferenceName(mate.getReferenceName());
                        read.setMateAlignmentStart(mate.getAlignmentStart());
                        read.setMateNegativeStrandFlag(mate.getReadNegativeStrandFlag());
                        read.setInferredInsertSize(read == a ? insert : -insert);
                        read.setAttribute("si", 100 + i);
                        read.setAttribute("rq", (float) (0.9 - 0.1 * (i % 5)));
                    }
                    writer.addAlignment(a);
                    writer.addAlignment(b);
                }
            }
        }
    }

    static void flowFixtures(final Path dir) throws Exception {
        final String bases;
        try (final htsjdk.samtools.reference.ReferenceSequenceFile file =
                     htsjdk.samtools.reference.ReferenceSequenceFileFactory.getReferenceSequenceFile(dir.resolve("mutect_ref.fasta"))) {
            bases = new String(file.getSequence("chr1").getBases(), StandardCharsets.US_ASCII).toUpperCase();
        }
        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        dictionary.addSequence(new SAMSequenceRecord("chr1", bases.length()));
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        final SAMReadGroupRecord tgca = new SAMReadGroupRecord("rgU");
        tgca.setSample("flow");
        tgca.setPlatform("ULTIMA");
        tgca.setFlowOrder("TGCA");
        header.addReadGroup(tgca);
        final SAMReadGroupRecord tacg = new SAMReadGroupRecord("rgV");
        tacg.setSample("flow");
        tacg.setPlatform("ULTIMA");
        tacg.setFlowOrder("TACG");
        tacg.setAttribute("mc", "8");
        header.addReadGroup(tacg);
        final java.util.Random random = new java.util.Random(8768);
        final List<SAMRecord> records = new ArrayList<>();
        int n = 0;
        for (int start = 50; start + 60 < bases.length() && n < 60; start += 37, n++) {
            final int length = 30 + random.nextInt(20);
            String read = bases.substring(start - 1, start - 1 + length);
            if (n == 4) {
                read = read.substring(0, 10) + "A".repeat(13) + read.substring(23);
            }
            final SAMRecord record = new SAMRecord(header);
            record.setReadName("F:" + n);
            record.setReferenceName("chr1");
            record.setAlignmentStart(start);
            record.setCigarString(length + "M");
            record.setReadString(read);
            final byte[] quals = new byte[length];
            final byte[] tp = new byte[length];
            final StringBuilder t0 = new StringBuilder();
            for (int i = 0; i < length; i++) {
                final int roll = random.nextInt(10);
                tp[i] = (byte) (roll < 6 ? 0 : roll < 8 ? 1 : roll < 9 ? -1 : (random.nextBoolean() ? 2 : -2));
                quals[i] = (byte) (tp[i] == 0 ? 30 + random.nextInt(11) : 5 + random.nextInt(20));
                t0.append((char) ('!' + 10 + random.nextInt(31)));
            }
            record.setBaseQualities(quals);
            record.setMappingQuality(60);
            record.setSupplementaryAlignmentFlag(n == 7);
            record.setReadFailsVendorQualityCheckFlag(n == 11);
            record.setAttribute("RG", n % 2 == 0 ? "rgU" : "rgV");
            record.setAttribute("tp", tp);
            if (n % 3 == 0) {
                record.setAttribute("t0", t0.toString());
            }
            records.add(record);
        }
        records.sort(Comparator.comparingInt(SAMRecord::getAlignmentStart));
        try (final SAMFileWriter writer =
                     new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header, true,
                             dir.resolve("flow.bam").toFile())) {
            records.forEach(writer::addAlignment);
        }
        // Haplotypes for FlowPairHMMAlignReadsToHaplotypes over the same stretch of chr1: the
        // reference, one with three substitutions, one with a three-base deletion and one shorter
        // than any read. The second file repeats the reference's bases under another name, which
        // the writer's name-by-bases map resolves to the last.
        final String ref = bases.substring(0, 2400);
        final StringBuilder snp = new StringBuilder(ref);
        for (final int at : new int[] {200, 700, 1300}) {
            snp.setCharAt(at, snp.charAt(at) == 'A' ? 'C' : 'A');
        }
        final String del = ref.substring(0, 1000) + ref.substring(1003);
        Files.writeString(dir.resolve("haplotypes.fasta"),
                ">ref\n" + ref + "\n>snp\n" + snp + "\n>del\n" + del + "\n>short\n" + ref.substring(100, 125) + "\n",
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("haplotypes_dup.fasta"),
                ">ref\n" + ref + "\n>snp\n" + snp + "\n>copy\n" + ref + "\n",
                StandardCharsets.UTF_8);
    }

    /**
     * flow_snv.bam: overlapping Ultima reads over mutect_ref.fasta that carry substitutions, for
     * FlowFeatureMapper. The substitutions sit at a few shared sites, so several reads report a
     * feature at the same position and the queue decides their order. One read is soft-clipped,
     * one carries an insertion, every third is on the reverse strand, one is a duplicate and one
     * in five holds an integer XI tag; every other one carries a t0 string.
     */
    static void flowSnvFixtures(final Path dir) throws Exception {
        final String bases;
        try (final htsjdk.samtools.reference.ReferenceSequenceFile file =
                     htsjdk.samtools.reference.ReferenceSequenceFileFactory.getReferenceSequenceFile(dir.resolve("mutect_ref.fasta"))) {
            bases = new String(file.getSequence("chr1").getBases(), StandardCharsets.US_ASCII).toUpperCase();
        }
        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        dictionary.addSequence(new SAMSequenceRecord("chr1", bases.length()));
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        final SAMReadGroupRecord tgca = new SAMReadGroupRecord("rgU");
        tgca.setSample("flow");
        tgca.setPlatform("ULTIMA");
        tgca.setFlowOrder("TGCA");
        header.addReadGroup(tgca);
        final SAMReadGroupRecord tacg = new SAMReadGroupRecord("rgV");
        tacg.setSample("flow");
        tacg.setPlatform("ULTIMA");
        tacg.setFlowOrder("TACG");
        tacg.setAttribute("mc", "8");
        header.addReadGroup(tacg);
        final int[] sites = {230, 255, 301, 322, 377, 420, 461, 503, 555, 610};
        final java.util.Random random = new java.util.Random(1223);
        final List<SAMRecord> records = new ArrayList<>();
        for (int n = 0; n < 40; n++) {
            final int start = 200 + n * 11;
            final int length = 40 + random.nextInt(21);
            final StringBuilder read = new StringBuilder(bases.substring(start - 1, start - 1 + length));
            for (final int site : sites) {
                if (site >= start + 2 && site < start + length - 2 && random.nextInt(3) != 0) {
                    final int at = site - start;
                    final char was = read.charAt(at);
                    read.setCharAt(at, was == 'A' ? 'G' : was == 'G' ? 'T' : was == 'T' ? 'C' : 'A');
                }
            }
            String cigar = length + "M";
            String sequence = read.toString();
            int alignmentStart = start;
            if (n == 6) {
                cigar = "5S" + (length - 5) + "M";
                alignmentStart = start + 5;
            } else if (n == 9) {
                sequence = read.substring(0, 20) + "TT" + read.substring(20);
                cigar = "20M2I" + (length - 20) + "M";
            }
            final SAMRecord record = new SAMRecord(header);
            record.setReadName("S:" + n);
            record.setReferenceName("chr1");
            record.setAlignmentStart(alignmentStart);
            record.setCigarString(cigar);
            record.setReadString(sequence);
            final int total = sequence.length();
            final byte[] quals = new byte[total];
            final byte[] tp = new byte[total];
            final StringBuilder t0 = new StringBuilder();
            for (int i = 0; i < total; i++) {
                final int roll = random.nextInt(10);
                tp[i] = (byte) (roll < 6 ? 0 : roll < 8 ? 1 : -1);
                quals[i] = (byte) (tp[i] == 0 ? 25 + random.nextInt(16) : 5 + random.nextInt(20));
                t0.append((char) ('!' + 10 + random.nextInt(31)));
            }
            record.setBaseQualities(quals);
            record.setMappingQuality(60);
            record.setReadNegativeStrandFlag(n % 3 == 2);
            record.setDuplicateReadFlag(n == 13);
            record.setAttribute("RG", n % 4 == 3 ? "rgV" : "rgU");
            record.setAttribute("tp", tp);
            if (n % 2 == 0) {
                record.setAttribute("t0", t0.toString());
            }
            if (n % 5 == 0) {
                record.setAttribute("XI", n * 3);
            }
            records.add(record);
        }
        records.sort(Comparator.comparingInt(SAMRecord::getAlignmentStart));
        try (final SAMFileWriter writer =
                     new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header, true,
                             dir.resolve("flow_snv.bam").toFile())) {
            records.forEach(writer::addAlignment);
        }
    }

    /**
     * What GroundTruthScorer reads, over mutect_ref.fasta. gt.bam holds Ultima reads under the two
     * flow orders of flow.bam, carrying substitutions at shared sites, one insertion and one
     * deletion (cycle-skip material), a left, a right and a two-sided soft clip, reverse reads,
     * and an rq tag that is a float on some reads and an integer on one. gt_prior.csv is a genome
     * prior, one row per base with a hundred and two columns; gt_prior_short.csv has too few
     * columns. gt_features.vcf (indexed) holds SNPs at the substitution sites and elsewhere, so the
     * feature filter keeps some reads and drops others.
     */
    static void groundTruthFixtures(final Path dir) throws Exception {
        final String bases;
        try (final htsjdk.samtools.reference.ReferenceSequenceFile file =
                     htsjdk.samtools.reference.ReferenceSequenceFileFactory.getReferenceSequenceFile(dir.resolve("mutect_ref.fasta"))) {
            bases = new String(file.getSequence("chr1").getBases(), StandardCharsets.US_ASCII).toUpperCase();
        }
        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        dictionary.addSequence(new SAMSequenceRecord("chr1", bases.length()));
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        final SAMReadGroupRecord tgca = new SAMReadGroupRecord("rgU");
        tgca.setSample("flow");
        tgca.setPlatform("ULTIMA");
        tgca.setFlowOrder("TGCA");
        header.addReadGroup(tgca);
        final SAMReadGroupRecord tacg = new SAMReadGroupRecord("rgV");
        tacg.setSample("flow");
        tacg.setPlatform("ULTIMA");
        tacg.setFlowOrder("TACG");
        tacg.setAttribute("mc", "8");
        header.addReadGroup(tacg);
        final int[] sites = {612, 640, 677, 703, 741, 779, 820};
        final java.util.Random random = new java.util.Random(20260930L);
        final List<SAMRecord> records = new ArrayList<>();
        for (int n = 0; n < 36; n++) {
            final int start = 600 + n * 7;
            final int length = 36 + random.nextInt(20);
            final StringBuilder read = new StringBuilder(bases.substring(start - 1, start - 1 + length));
            for (final int site : sites) {
                if (site >= start + 3 && site < start + length - 3 && random.nextInt(3) == 0) {
                    final int at = site - start;
                    final char was = read.charAt(at);
                    read.setCharAt(at, was == 'A' ? 'C' : was == 'C' ? 'G' : was == 'G' ? 'T' : 'A');
                }
            }
            String cigar = length + "M";
            String sequence = read.toString();
            int alignmentStart = start;
            if (n == 3) {
                cigar = "4S" + (length - 4) + "M";
                alignmentStart = start + 4;
            } else if (n == 5) {
                cigar = (length - 6) + "M6S";
            } else if (n == 8) {
                cigar = "3S" + (length - 6) + "M3S";
                alignmentStart = start + 3;
            } else if (n == 11) {
                sequence = read.substring(0, 15) + "GG" + read.substring(15);
                cigar = "15M2I" + (length - 15) + "M";
            } else if (n == 14) {
                sequence = read.substring(0, 12) + read.substring(15);
                cigar = "12M3D" + (length - 15) + "M";
            } else if (n == 17) {
                cigar = "5S" + (length - 5) + "M";
                alignmentStart = start + 5;
            }
            final SAMRecord record = new SAMRecord(header);
            record.setReadName("G:" + n);
            record.setReferenceName("chr1");
            record.setAlignmentStart(alignmentStart);
            record.setCigarString(cigar);
            record.setReadString(sequence);
            final int total = sequence.length();
            final byte[] quals = new byte[total];
            final byte[] tp = new byte[total];
            for (int i = 0; i < total; i++) {
                final int roll = random.nextInt(10);
                tp[i] = (byte) (roll < 6 ? 0 : roll < 8 ? 1 : -1);
                quals[i] = (byte) (tp[i] == 0 ? 25 + random.nextInt(16) : 5 + random.nextInt(20));
            }
            record.setBaseQualities(quals);
            record.setMappingQuality(n % 5 == 0 ? 20 : 60);
            record.setReadNegativeStrandFlag(n % 3 == 1);
            record.setAttribute("RG", n % 4 == 2 ? "rgV" : "rgU");
            record.setAttribute("tp", tp);
            if (n % 4 == 1) {
                record.setAttribute("rq", 0.9f + random.nextInt(1000) / 10000f);
            } else if (n == 6) {
                record.setAttribute("rq", 1);
            }
            if (n % 6 == 2) {
                record.setAttribute("tm", "Q");
            } else if (n % 6 == 4) {
                record.setAttribute("tm", "Z");
            } else if (n == 9) {
                record.setAttribute("tm", "AQ");
            }
            records.add(record);
        }
        records.sort(Comparator.comparingInt(SAMRecord::getAlignmentStart));
        try (final SAMFileWriter writer =
                     new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header, true,
                             dir.resolve("gt.bam").toFile())) {
            records.forEach(writer::addAlignment);
        }
        final StringBuilder prior = new StringBuilder();
        final StringBuilder shortPrior = new StringBuilder();
        for (final char base : new char[] {'T', 'G', 'C', 'A'}) {
            prior.append(base);
            shortPrior.append(base);
            for (int i = 0; i <= 101; i++) {
                final long count = i == 0 ? 400 + random.nextInt(200) : Math.max(1, 1000000 >> (2 * i)) + random.nextInt(50);
                prior.append(',').append(count);
                if (i < 30) {
                    shortPrior.append(',').append(count);
                }
            }
            prior.append('\n');
            shortPrior.append('\n');
        }
        Files.writeString(dir.resolve("gt_prior.csv"), prior.toString(), StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("gt_prior_short.csv"), shortPrior.toString(), StandardCharsets.UTF_8);
        final StringBuilder vcf = new StringBuilder("##fileformat=VCFv4.2\n##contig=<ID=chr1,length="
                + bases.length() + ">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
        for (final int site : new int[] {640, 703, 760, 820}) {
            final char ref = bases.charAt(site - 1);
            vcf.append("chr1\t").append(site).append("\t.\t").append(ref).append('\t')
                    .append(ref == 'A' ? 'C' : 'A').append("\t50\tPASS\t.\n");
        }
        Files.writeString(dir.resolve("gt_features.vcf"), vcf.toString(), StandardCharsets.UTF_8);
        // GroundTruthReadsBuilder's two ancestors of chr1: the maternal one carries substitutions
        // and keeps every position, the paternal one carries a two-base insertion after 760 and
        // a translation table that moves every later position two to the right. The tables sit
        // under a base path the tool appends `<ancestor>.<contig>.csv` to, header line first.
        final StringBuilder maternal = new StringBuilder(bases);
        for (final int at : new int[] {650, 700, 820}) {
            maternal.setCharAt(at - 1, maternal.charAt(at - 1) == 'A' ? 'G' : 'A');
        }
        final String paternal = bases.substring(0, 760) + "TT" + bases.substring(760);
        for (final String[] ancestor : new String[][] {{"maternal", maternal.toString()}, {"paternal", paternal}}) {
            try (final htsjdk.samtools.reference.FastaReferenceWriter writer =
                         new htsjdk.samtools.reference.FastaReferenceWriterBuilder()
                                 .setFastaFile(dir.resolve("gt_" + ancestor[0] + ".fasta"))
                                 .setMakeFaiOutput(true)
                                 .setMakeDictOutput(true)
                                 .build()) {
                writer.startSequence("chr1_" + ancestor[0]).appendBases(ancestor[1]);
            }
        }
        Files.createDirectories(dir.resolve("gtrb"));
        Files.writeString(dir.resolve("gtrb/maternal.chr1.csv"), "pos,offset\n1,0\n", StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("gtrb/paternal.chr1.csv"), "pos,offset\n1,0\n761,2\n", StandardCharsets.UTF_8);
        // A second base whose tables start at 620, so the reads before it index the table at -1.
        Files.createDirectories(dir.resolve("gtrb_late"));
        Files.writeString(dir.resolve("gtrb_late/maternal.chr1.csv"), "pos,offset\n620,0\n", StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("gtrb_late/paternal.chr1.csv"), "pos,offset\n620,0\n761,2\n", StandardCharsets.UTF_8);
        new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                .instanceMain(new String[] {"-I", dir.resolve("gt_features.vcf").toString()});
    }

    /**
     * One column of an alignment to mutect_ref.fasta: a base at a reference position (M), a base
     * between two positions (I), or a position with no base (D).
     */
    static final class Column {
        final char op;
        final int position;
        final char base;

        Column(final char op, final int position, final char base) {
            this.op = op;
            this.position = position;
            this.base = base;
        }
    }

    /**
     * The reference from `start` to `end` with edits applied, as alignment columns. An edit is
     * {position, kind, argument}: kind 0 substitutes the base at the position (the argument steps
     * through ACGT), kind 1 inserts `argument` bases after it, kind 2 deletes the `argument` bases
     * after it, so a VCF record for the event is anchored at the position.
     */
    static List<Column> edited(final String bases, final int start, final int end, final int[][] edits) {
        final List<Column> columns = new ArrayList<>();
        int position = start;
        while (position <= end) {
            char base = bases.charAt(position - 1);
            int insert = 0;
            int delete = 0;
            for (final int[] edit : edits) {
                if (edit[0] != position) {
                    continue;
                }
                if (edit[1] == 0) {
                    base = "ACGT".charAt(("ACGT".indexOf(base) + edit[2]) % 4);
                } else if (edit[1] == 1) {
                    insert = edit[2];
                } else {
                    delete = edit[2];
                }
            }
            columns.add(new Column('M', position, base));
            for (int i = 0; i < insert; i++) {
                columns.add(new Column('I', position, "GATC".charAt(i % 4)));
            }
            for (int i = 1; i <= delete; i++) {
                columns.add(new Column('D', position + i, '-'));
            }
            position += 1 + delete;
        }
        return columns;
    }

    /** The columns' bases and cigar, and the reference position the first of them aligns to. */
    static Object[] alignment(final List<Column> columns) {
        final StringBuilder sequence = new StringBuilder();
        final StringBuilder cigar = new StringBuilder();
        char op = 0;
        int run = 0;
        for (final Column column : columns) {
            if (column.op != 'D') {
                sequence.append(column.base);
            }
            if (column.op != op && run > 0) {
                cigar.append(run).append(op);
                run = 0;
            }
            op = column.op;
            run++;
        }
        cigar.append(run).append(op);
        return new Object[] {sequence.toString(), cigar.toString(), columns.get(0).position};
    }

    /** The columns a read over [from, to] of a haplotype carries: M to M, what lies between too. */
    static List<Column> window(final List<Column> columns, final int from, final int to) {
        int first = -1;
        int last = -1;
        for (int i = 0; i < columns.size(); i++) {
            final Column column = columns.get(i);
            if (column.op == 'M' && column.position >= from && column.position <= to) {
                if (first < 0) {
                    first = i;
                }
                last = i;
            }
        }
        return columns.subList(first, last + 1);
    }

    /**
     * HaplotypeBasedVariantRecaller's inputs over mutect_ref.fasta.
     *
     * hbvr_haps.bam holds four groups of HC_ haplotypes. Over 1000-1099: the reference, a
     * substitution at 1050, the other substitution there with a two-base insertion after 1070, and
     * a three-base deletion after 1029. Over 1000-1199, the same site off-centre, so the fitness
     * score passes it over. Over 1500-1649: the reference, a four-base deletion after 1558 that
     * spans 1562, a substitution at 1562, and two substitutions at 1600 and 1601 that a max MNP
     * distance merges. Over 2200-2299: an insertion and a deletion after 2249 and a substitution at
     * 2249. One record over 1000-1099 is not named HC_ and is passed over.
     *
     * hbvr_reads.bam: sixty reads of 60 to 80 bases, each taken from one haplotype of the group it
     * falls in, with a sequencing error in one in four at a low quality; every third is reverse,
     * one in eleven is a duplicate, one in thirteen has mapping quality 10 and one in seventeen 25,
     * and one in nine is soft-clipped at its start. hbvr_alleles.vcf (indexed, and a copy without
     * an index) names the sites, with one at 1700 that no haplotype covers.
     */
    static void haplotypeRecallerFixtures(final Path dir) throws Exception {
        final String bases;
        try (final htsjdk.samtools.reference.ReferenceSequenceFile file =
                     htsjdk.samtools.reference.ReferenceSequenceFileFactory.getReferenceSequenceFile(dir.resolve("mutect_ref.fasta"))) {
            bases = new String(file.getSequence("chr1").getBases(), StandardCharsets.US_ASCII).toUpperCase();
        }
        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        dictionary.addSequence(new SAMSequenceRecord("chr1", bases.length()));
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        final SAMReadGroupRecord group = new SAMReadGroupRecord("rg1");
        group.setSample("sm1");
        group.setPlatform("ILLUMINA");
        header.addReadGroup(group);

        // {start, end, name, edits}
        final Object[][] haplotypes = {
                {1000, 1099, "HC_a_ref", new int[][] {}},
                {1000, 1099, "HC_a_snp", new int[][] {{1050, 0, 1}}},
                {1000, 1099, "HC_a_snp_ins", new int[][] {{1050, 0, 2}, {1070, 1, 2}}},
                {1000, 1099, "HC_a_del", new int[][] {{1029, 2, 3}}},
                {1000, 1099, "a_not_haplotype", new int[][] {{1050, 0, 3}}},
                {1000, 1199, "HC_b_ref", new int[][] {}},
                {1000, 1199, "HC_b_snp", new int[][] {{1050, 0, 3}}},
                {1500, 1649, "HC_c_ref", new int[][] {}},
                {1500, 1649, "HC_c_del", new int[][] {{1558, 2, 4}}},
                {1500, 1649, "HC_c_snp", new int[][] {{1562, 0, 1}}},
                {1500, 1649, "HC_c_mnp", new int[][] {{1600, 0, 1}, {1601, 0, 2}}},
                {2200, 2299, "HC_d_ref", new int[][] {}},
                {2200, 2299, "HC_d_ins", new int[][] {{2249, 1, 3}}},
                {2200, 2299, "HC_d_del", new int[][] {{2249, 2, 2}}},
                {2200, 2299, "HC_d_snp", new int[][] {{2249, 0, 1}, {2275, 0, 2}}},
        };
        final List<SAMRecord> haps = new ArrayList<>();
        for (final Object[] haplotype : haplotypes) {
            final Object[] aligned = alignment(edited(bases, (Integer) haplotype[0], (Integer) haplotype[1], (int[][]) haplotype[3]));
            final SAMRecord record = new SAMRecord(header);
            record.setReadName((String) haplotype[2]);
            record.setReferenceName("chr1");
            record.setAlignmentStart((Integer) aligned[2]);
            record.setCigarString((String) aligned[1]);
            record.setReadString((String) aligned[0]);
            final byte[] quals = new byte[((String) aligned[0]).length()];
            java.util.Arrays.fill(quals, (byte) 60);
            record.setBaseQualities(quals);
            record.setMappingQuality(60);
            record.setAttribute("RG", "rg1");
            haps.add(record);
        }
        haps.sort(Comparator.comparingInt(SAMRecord::getAlignmentStart));
        try (final SAMFileWriter writer = new SAMFileWriterFactory().setCreateIndex(true)
                .makeBAMWriter(header, true, dir.resolve("hbvr_haps.bam").toFile())) {
            haps.forEach(writer::addAlignment);
        }

        final java.util.Random random = new java.util.Random(2026);
        final int[][] regions = {{1000, 1099}, {1500, 1649}, {2200, 2299}};
        final int[][] members = {{0, 1, 2, 3}, {7, 8, 9, 10}, {11, 12, 13, 14}};
        final List<SAMRecord> reads = new ArrayList<>();
        for (int n = 0; n < 60; n++) {
            final int region = n % 3;
            final Object[] haplotype = haplotypes[members[region][(n / 3) % 4]];
            final List<Column> columns = edited(bases, (Integer) haplotype[0], (Integer) haplotype[1], (int[][]) haplotype[3]);
            final int length = 60 + random.nextInt(21);
            final int span = regions[region][1] - regions[region][0] + 1;
            final int from = regions[region][0] + random.nextInt(Math.max(1, span - length + 1));
            final Object[] aligned = alignment(window(columns, from, from + length - 1));
            final StringBuilder sequence = new StringBuilder((String) aligned[0]);
            String cigar = (String) aligned[1];
            int start = (Integer) aligned[2];
            final byte[] quals = new byte[sequence.length()];
            for (int i = 0; i < quals.length; i++) {
                quals[i] = (byte) (25 + random.nextInt(16));
            }
            if (n % 4 == 1) {
                final int at = 5 + random.nextInt(sequence.length() - 10);
                sequence.setCharAt(at, sequence.charAt(at) == 'A' ? 'C' : 'A');
                quals[at] = (byte) (8 + random.nextInt(8));
            }
            if (n % 9 == 4 && cigar.matches("\\d+M.*")) {
                final int first = Integer.parseInt(cigar.substring(0, cigar.indexOf('M')));
                if (first > 10) {
                    for (int i = 0; i < 4; i++) {
                        sequence.setCharAt(i, "TTGA".charAt(i));
                    }
                    cigar = "4S" + (first - 4) + cigar.substring(cigar.indexOf('M'));
                    start += 4;
                }
            }
            final SAMRecord record = new SAMRecord(header);
            record.setReadName("V:" + n);
            record.setReferenceName("chr1");
            record.setAlignmentStart(start);
            record.setCigarString(cigar);
            record.setReadString(sequence.toString());
            record.setBaseQualities(quals);
            record.setMappingQuality(n % 13 == 6 ? 10 : n % 17 == 8 ? 25 : 60);
            record.setReadNegativeStrandFlag(n % 3 == 1);
            record.setDuplicateReadFlag(n % 11 == 5);
            record.setAttribute("RG", "rg1");
            reads.add(record);
        }
        reads.sort(Comparator.comparingInt(SAMRecord::getAlignmentStart));
        try (final SAMFileWriter writer = new SAMFileWriterFactory().setCreateIndex(true)
                .makeBAMWriter(header, true, dir.resolve("hbvr_reads.bam").toFile())) {
            reads.forEach(writer::addAlignment);
        }

        final StringBuilder vcf = new StringBuilder("##fileformat=VCFv4.2\n"
                + "##contig=<ID=chr1,length=" + bases.length() + ">\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
        final java.util.function.IntFunction<String> at = p -> String.valueOf(bases.charAt(p - 1));
        vcf.append("chr1\t1029\t.\t").append(bases, 1028, 1032).append('\t').append(at.apply(1029)).append("\t.\t.\t.\n");
        vcf.append("chr1\t1050\t.\t").append(at.apply(1050)).append("\tA,C\t.\t.\t.\n");
        vcf.append("chr1\t1070\t.\t").append(at.apply(1070)).append('\t').append(at.apply(1070)).append("GA\t.\t.\t.\n");
        vcf.append("chr1\t1558\t.\t").append(bases, 1557, 1562).append('\t').append(at.apply(1558)).append("\t.\t.\t.\n");
        vcf.append("chr1\t1562\t.\t").append(at.apply(1562)).append("\tT\t.\t.\t.\n");
        vcf.append("chr1\t1600\t.\t").append(bases, 1599, 1601).append("\tAA\t.\t.\t.\n");
        vcf.append("chr1\t1700\t.\t").append(at.apply(1700)).append("\tG\t.\t.\t.\n");
        vcf.append("chr1\t2249\t.\t").append(bases, 2248, 2251).append('\t').append(at.apply(2249))
                .append(',').append(at.apply(2249)).append("GAT").append(bases, 2249, 2251).append("\t.\t.\t.\n");
        vcf.append("chr1\t2275\t.\t").append(at.apply(2275)).append("\tA\t.\t.\t.\n");
        for (final String name : new String[] {"hbvr_alleles.vcf", "hbvr_alleles_noidx.vcf"}) {
            Files.writeString(dir.resolve(name), vcf.toString(), StandardCharsets.UTF_8);
        }
        htsjdk.tribble.index.IndexFactory.createDynamicIndex(
                        dir.resolve("hbvr_alleles.vcf"), new htsjdk.variant.vcf.VCFCodec(),
                        htsjdk.tribble.index.IndexFactory.IndexBalanceApproach.FOR_SEEK_TIME)
                .write(dir.resolve("hbvr_alleles.vcf.idx"));
    }

    static void geneExpressionFixtures(final Path dir) throws Exception {
        final String gff = "##gff-version 3\n"
                + "chr1\ttest\tgene\t100\t900\t.\t+\t.\tID=gene1;Name=GeneOne\n"
                + "chr1\ttest\tmRNA\t100\t900\t.\t+\t.\tID=tx1;Parent=gene1\n"
                + "chr1\ttest\texon\t100\t300\t.\t+\t.\tID=ex1;Parent=tx1\n"
                + "chr1\ttest\texon\t501\t900\t.\t+\t.\tID=ex2;Parent=tx1\n"
                + "chr1\ttest\tgene\t1200\t2000\t.\t-\t.\tID=gene2;Name=GeneTwo\n"
                + "chr1\ttest\tmRNA\t1200\t2000\t.\t-\t.\tID=tx2;Parent=gene2\n"
                + "chr1\ttest\texon\t1200\t1500\t.\t-\t.\tID=ex3;Parent=tx2\n"
                + "chr1\ttest\tgene\t1400\t1600\t.\t.\t.\tID=gene3;Name=GeneThree\n"
                + "chr1\ttest\texon\t1400\t1600\t.\t.\t.\tID=ex5;Parent=gene3\n"
                + "chr1\ttest\texon\t1800\t2000\t.\t-\t.\tID=ex4;Parent=tx2\n";
        final String noName = gff + "chr1\ttest\tgene\t2500\t2800\t.\t+\t.\tID=gene4\n"
                + "chr1\ttest\texon\t2500\t2800\t.\t+\t.\tParent=gene4\n";
        for (final String[] file : new String[][] {{"genes.gff3", gff}, {"genes_noname.gff3", noName}}) {
            final Path path = dir.resolve(file[0]);
            Files.writeString(path, file[1], StandardCharsets.UTF_8);
            htsjdk.tribble.index.IndexFactory.createDynamicIndex(path, new htsjdk.tribble.gff.Gff3Codec())
                    .write(dir.resolve(file[0] + ".idx"));
        }
        final String bases;
        try (final htsjdk.samtools.reference.ReferenceSequenceFile file =
                     htsjdk.samtools.reference.ReferenceSequenceFileFactory.getReferenceSequenceFile(dir.resolve("mutect_ref.fasta"))) {
            bases = new String(file.getSequence("chr1").getBases(), StandardCharsets.US_ASCII);
        }
        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        dictionary.addSequence(new SAMSequenceRecord("chr1", bases.length()));
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        final SAMReadGroupRecord group = new SAMReadGroupRecord("rgR");
        group.setSample("rna");
        group.setPlatform("ILLUMINA");
        header.addReadGroup(group);
        final List<SAMRecord> records = new ArrayList<>();
        int pair = 0;
        for (int start = 60; start + 250 < bases.length(); start += 23, pair++) {
            final boolean spliced = start >= 256 && start <= 295;
            final String firstCigar = spliced ? (301 - start) + "M200N" + (50 - (301 - start)) + "M" : "50M";
            final String firstRead = spliced
                    ? bases.substring(start - 1, 300) + bases.substring(500, 500 + 50 - (301 - start))
                    : bases.substring(start - 1, start - 1 + 50);
            final int mateStart = spliced ? 560 : start + 150;
            final String mateRead = bases.substring(mateStart - 1, mateStart - 1 + 50);
            final int mq = pair % 11 == 0 ? 5 : 60;
            final int end = mateStart + 49;
            for (int k = 0; k < 2; k++) {
                final boolean first = k == 0;
                final SAMRecord record = new SAMRecord(header);
                record.setReadName("RNA:" + pair);
                record.setReferenceName("chr1");
                record.setAlignmentStart(first ? start : mateStart);
                record.setCigarString(first ? firstCigar : "50M");
                record.setReadString(first ? firstRead : mateRead);
                record.setBaseQualityString("I".repeat(50));
                record.setMappingQuality(mq);
                record.setReadPairedFlag(true);
                record.setProperPairFlag(true);
                record.setFirstOfPairFlag(first);
                record.setSecondOfPairFlag(!first);
                record.setReadNegativeStrandFlag(!first);
                record.setMateNegativeStrandFlag(first);
                record.setMateReferenceName("chr1");
                record.setMateAlignmentStart(first ? mateStart : start);
                record.setInferredInsertSize(first ? end - start + 1 : -(end - start + 1));
                record.setDuplicateReadFlag(pair % 13 == 0);
                record.setAttribute("RG", "rgR");
                record.setAttribute("MC", first ? "50M" : firstCigar);
                record.setAttribute("MQ", mq);
                if (pair % 7 == 0) {
                    record.setAttribute("NH", 2);
                }
                records.add(record);
            }
        }
        records.sort(Comparator.comparingInt(SAMRecord::getAlignmentStart));
        try (final SAMFileWriter writer =
                     new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header, true,
                             dir.resolve("rna.bam").toFile())) {
            records.forEach(writer::addAlignment);
        }
    }

    /**
     * CRAMs for `CRAMIssue8768Detector` over `two_contigs.fasta`: three reads a container, the first
     * container of each contig opening at position 1, so the second container of each is the one
     * the detector suspects; every third read carries four mismatches and the last reads are
     * unmapped. The same reads two slices to a container make a file the detector calls foreign.
     */
    static void cramIssueFixtures(final Path dir) throws Exception {
        final Path referencePath = dir.resolve("two_contigs.fasta");
        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        final java.util.Map<String, String> contigs = new java.util.LinkedHashMap<>();
        try (final htsjdk.samtools.reference.ReferenceSequenceFile file =
                     htsjdk.samtools.reference.ReferenceSequenceFileFactory.getReferenceSequenceFile(referencePath)) {
            for (final String name : new String[] {"chr1", "chr2"}) {
                final String bases = new String(file.getSequence(name).getBases(), StandardCharsets.US_ASCII);
                contigs.put(name, bases);
                dictionary.addSequence(new SAMSequenceRecord(name, bases.length()));
            }
        }
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        final SAMReadGroupRecord group = new SAMReadGroupRecord("rgX");
        group.setSample("cram");
        header.addReadGroup(group);
        final List<SAMRecord> records = new ArrayList<>();
        int index = 0;
        for (final java.util.Map.Entry<String, String> contig : contigs.entrySet()) {
            for (int start = 1; start <= 400; start += 40, index++) {
                final StringBuilder bases = new StringBuilder(contig.getValue().substring(start - 1, start - 1 + 30));
                if (index % 3 == 2) {
                    for (final int offset : new int[] {3, 9, 15, 21}) {
                        bases.setCharAt(offset, bases.charAt(offset) == 'A' ? 'C' : 'A');
                    }
                }
                final SAMRecord record = new SAMRecord(header);
                record.setReadName("X:" + index);
                record.setReferenceName(contig.getKey());
                record.setAlignmentStart(start);
                record.setCigarString("30M");
                record.setMappingQuality(60);
                record.setReadString(bases.toString());
                record.setBaseQualityString("I".repeat(30));
                record.setAttribute("RG", "rgX");
                records.add(record);
            }
        }
        for (int u = 0; u < 3; u++) {
            final SAMRecord record = new SAMRecord(header);
            record.setReadName("U:" + u);
            record.setReadUnmappedFlag(true);
            record.setReadString("ACGTACGTACGTACGTACGTACGTACGTAC");
            record.setBaseQualityString("I".repeat(30));
            record.setAttribute("RG", "rgX");
            records.add(record);
        }
        final htsjdk.samtools.cram.ref.ReferenceSource source = new htsjdk.samtools.cram.ref.ReferenceSource(referencePath);
        for (final Object[] spec : new Object[][] {{"issue8768.cram", 1}, {"multislice.cram", 2}}) {
            final htsjdk.samtools.cram.structure.CRAMEncodingStrategy strategy =
                    new htsjdk.samtools.cram.structure.CRAMEncodingStrategy()
                            .setMinimumSingleReferenceSliceSize(1)
                            .setReadsPerSlice(3)
                            .setSlicesPerContainer((Integer) spec[1]);
            try (final OutputStream os = Files.newOutputStream(dir.resolve((String) spec[0]))) {
                final htsjdk.samtools.CRAMFileWriter writer = new htsjdk.samtools.CRAMFileWriter(
                        strategy, os, null, true, source, header, (String) spec[0]);
                records.forEach(writer::addAlignment);
                writer.close();
            }
        }
    }

    static void twoGroups(final Path bam) {
        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        dictionary.addSequence(new SAMSequenceRecord("chr1", 100000));
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        for (final String[] group : new String[][] {
                {"rg1", "sample1", "lib1"}, {"rg2", "sample2", "lib2"}}) {
            final SAMReadGroupRecord record = new SAMReadGroupRecord(group[0]);
            record.setSample(group[1]);
            record.setLibrary(group[2]);
            record.setPlatformUnit("unit1");
            record.setPlatform("ILLUMINA");
            header.addReadGroup(record);
        }
        try (final SAMFileWriter writer =
                     new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header, true,
                             bam.toFile())) {
            for (int index = 0; index < 6; index++) {
                final SAMRecord record = new SAMRecord(header);
                record.setReadName("HWI:1:FC:1:1:" + (index + 1) + ":" + (index + 1));
                record.setReferenceName("chr1");
                record.setAlignmentStart(100 + index * 700);
                record.setCigarString("10M");
                record.setMappingQuality(60);
                record.setReadString("ACGTACGTAC");
                record.setBaseQualityString("II##IIII##");
                record.setAttribute("RG", index % 2 == 0 ? "rg1" : "rg2");
                writer.addAlignment(record);
            }
        }
    }

    /**
     * A coordinate-sorted BAM whose reads carry INDELS inside the reference's repeat, which is
     * what `LeftAlignIndels` needs to move anything.
     *
     * The reference this corpus carries is `ACGT` repeated, so an indel of a whole four-base unit
     * can walk left through the repeat: a deletion that reaches the front of the read's window is
     * DROPPED and the read moves right by the bases it removed, and an insertion that reaches it
     * is kept where it is. Both branches are here, next to the two kinds of read that never reach
     * the call at all: one whose cigar is a single element, and an unmapped one.
     *
     * A file of plain `10M` reads would leave every row of the array with the input unchanged,
     * which is an array that measures the traversal and not the tool.
     */
    static void indels(final Path bam) {
        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        dictionary.addSequence(new SAMSequenceRecord("chr1", 100000));
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        final SAMReadGroupRecord group = new SAMReadGroupRecord("rg1");
        group.setSample("sample1");
        group.setLibrary("lib1");
        group.setPlatformUnit("unit1");
        group.setPlatform("ILLUMINA");
        header.addReadGroup(group);
        // Position 5 is an `A`, so a read starting there is in phase with the repeat and an indel
        // of one whole unit leaves the alignment just as good four bases to the left.
        final String[][] reads = {
                {"4M4D6M", "ACGTACGTAC"},
                {"4M4I6M", "ACGTACGTACGTAC"},
                {"10M", "ACGTACGTAC"},
        };
        try (final SAMFileWriter writer =
                     new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header, true,
                             bam.toFile())) {
            for (int index = 0; index < reads.length; index++) {
                final SAMRecord record = new SAMRecord(header);
                record.setReadName("HWI:1:FC:1:1:" + (index + 1) + ":" + (index + 1));
                record.setReferenceName("chr1");
                record.setAlignmentStart(5 + index * 700);
                record.setCigarString(reads[index][0]);
                record.setMappingQuality(60);
                record.setReadString(reads[index][1]);
                record.setBaseQualityString("I".repeat(reads[index][1].length()));
                record.setAttribute("RG", "rg1");
                writer.addAlignment(record);
            }
            final SAMRecord unmapped = new SAMRecord(header);
            unmapped.setReadName("HWI:1:FC:1:1:9:9");
            unmapped.setReadUnmappedFlag(true);
            unmapped.setReadString("ACGTACGTAC");
            unmapped.setBaseQualityString("IIIIIIIIII");
            unmapped.setAttribute("RG", "rg1");
            writer.addAlignment(unmapped);
        }
    }

    /**
     * A coordinate-sorted BAM whose every read carries `OQ`, which is what
     * `RevertBaseQualityScores` needs to do anything at all.
     *
     * That tool ABORTS on the first read without the tag rather than skipping it, so a corpus
     * holding only `reads.bam` measures the refusal and nothing else. Here every read has one, and
     * the original qualities DIFFER from the current ones -- `2` against `I`, which is quality two
     * against forty -- so a row that reverts is a different file rather than the same one.
     */
    static void bamWithOriginalQualities(final Path bam) {
        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        dictionary.addSequence(new SAMSequenceRecord("chr1", 100000));
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        final SAMReadGroupRecord group = new SAMReadGroupRecord("rg4");
        group.setSample("sample4");
        group.setLibrary("lib4");
        group.setPlatformUnit("unit4");
        group.setPlatform("ILLUMINA");
        header.addReadGroup(group);
        try (final SAMFileWriter writer =
                     new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header, true,
                             bam.toFile())) {
            for (int index = 0; index < 6; index++) {
                final SAMRecord record = new SAMRecord(header);
                record.setReadName("OQ:1:FC:1:1:" + (index + 1) + ":" + (index + 1));
                record.setFlags(0);
                record.setReferenceName("chr1");
                record.setAlignmentStart(150 + index * 800);
                record.setCigarString("10M");
                record.setMappingQuality(60);
                record.setReadString("ACGTACGTAC");
                record.setBaseQualityString("IIIIIIIIII");
                // The original qualities the tool restores, and they are not the current ones.
                record.setAttribute("OQ", "##########");
                record.setAttribute("RG", "rg4");
                writer.addAlignment(record);
            }
        }
    }

    /**
     * A second coordinate-sorted BAM, so that `--input` has two values rather than one.
     *
     * An argument with a single fixture value is held at it and no row can notice whether it
     * matters, which is the difference between an argument that is covered and one that is only
     * present. The reads differ from `reads.bam` in the three ways the corpus needs: a different
     * count, positions that fall on the other side of both interval fixtures, and two records that
     * the default read filters disagree about. `1D9M` is a well-formed cigar that
     * `GoodCigarReadFilter` refuses for its leading deletion, and the unmapped record is what
     * `MappedReadFilter` is there to remove; without them every filter fixture would be inert.
     */
    static void bamTwo(final Path bam) {
        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        dictionary.addSequence(new SAMSequenceRecord("chr1", 100000));
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        final SAMReadGroupRecord group = new SAMReadGroupRecord("rg2");
        group.setSample("sample2");
        group.setLibrary("lib2");
        group.setPlatformUnit("unit2");
        group.setPlatform("ILLUMINA");
        header.addReadGroup(group);
        final int[] starts = {200, 900, 1600, 50500, 51200};
        try (final SAMFileWriter writer =
                     new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header, true,
                             bam.toFile())) {
            for (int index = 0; index < starts.length; index++) {
                final SAMRecord record = new SAMRecord(header);
                record.setReadName("HWI:2:FC:1:1:" + (index + 1) + ":" + (index + 1));
                record.setFlags(0);
                record.setReferenceName("chr1");
                record.setAlignmentStart(starts[index]);
                // One record carries the leading deletion, and it consumes nine read bases.
                final boolean clipped = index == 2;
                record.setCigarString(clipped ? "1D9M" : "10M");
                record.setMappingQuality(60);
                record.setReadString(clipped ? "ACGTACGTA" : "ACGTACGTAC");
                record.setBaseQualityString(clipped ? "IIIIIIIII" : "IIIIIIIIII");
                record.setAttribute("RG", "rg2");
                writer.addAlignment(record);
            }
            final SAMRecord unmapped = new SAMRecord(header);
            unmapped.setReadName("HWI:2:FC:1:1:9:9");
            unmapped.setReadUnmappedFlag(true);
            unmapped.setReadString("ACGTACGTAC");
            unmapped.setBaseQualityString("IIIIIIIIII");
            unmapped.setAttribute("RG", "rg2");
            writer.addAlignment(unmapped);
        }
    }

    /**
     * A BAM of PAIRS, which is what a tool asking for mate information needs.
     *
     * `PrintDistantMates` reads every record's mate, and the two BAMs above are unpaired: the
     * REFERENCE itself answers `Cannot get mate information for an unpaired read` on eight of that
     * tool's twenty-one rows, so a corpus without pairs cannot measure it at all. Three pairs, and
     * they differ in the one way the tool selects on: the first two mates sit beside each other,
     * the second pair straddles most of the contig, and the third is a pair whose mate is
     * unmapped.
     */
    /**
     * A QUERY-NAME sorted BAM of pairs, which is what the two tools that are no walkers require.
     *
     * `PostProcessReadsForRSEM` refuses anything else outright, and `TransferReadTags` refuses an
     * aligned file whose header does not say `SO:queryname`, so every other BAM in this corpus
     * reaches one line of either tool and stops. The four groups here are the four answers
     * `passesRSEMFilter` gives:
     *
     *   - `PAIR:1` is a proper pair of single-`M` reads, which passes, and it carries a pair of
     *     SECONDARY alignments whose mate positions point at each other, which is the one shape
     *     `groupSecondaryReads` keeps;
     *   - `PAIR:2`'s second read is unmapped, which is the `notBothMapped` count;
     *   - `PAIR:3`'s first read has an insertion in its cigar, which is the `unsupportedCigar`
     *     count: RSEM takes one `M` element and nothing else;
     *   - and `PAIR:4` is a first-of-pair with no second, which warns and is dropped.
     *
     * A group holding only a SECOND-of-pair is deliberately absent: it dereferences null in the
     * reference and would end every row of both arrays at the same line.
     *
     * There is no index. A queryname-sorted BAM cannot have one, which is also why the writer is
     * not asked for it here.
     */
    static void queryNameSorted(final Path bam) {
        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        dictionary.addSequence(new SAMSequenceRecord("chr1", 100000));
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.queryname);
        final SAMReadGroupRecord group = new SAMReadGroupRecord("rg1");
        group.setSample("sample1");
        group.setLibrary("lib1");
        group.setPlatformUnit("unit1");
        group.setPlatform("ILLUMINA");
        header.addReadGroup(group);
        try (final SAMFileWriter writer =
                     new SAMFileWriterFactory().makeBAMWriter(header, true, bam.toFile())) {
            // PAIR:1, the group that passes: two primaries and two secondaries.
            writer.addAlignment(mate(header, "PAIR:1", 100, 300, "10M", true, false, false));
            writer.addAlignment(mate(header, "PAIR:1", 500, 700, "10M", true, true, false));
            writer.addAlignment(mate(header, "PAIR:1", 300, 100, "10M", false, false, false));
            writer.addAlignment(mate(header, "PAIR:1", 700, 500, "10M", false, true, false));
            // PAIR:2, whose second read is unmapped.
            writer.addAlignment(mate(header, "PAIR:2", 1000, 1200, "10M", true, false, false));
            writer.addAlignment(mate(header, "PAIR:2", 1200, 1000, "10M", false, false, true));
            // PAIR:3, whose first read carries an insertion.
            writer.addAlignment(mate(header, "PAIR:3", 2000, 2200, "5M1I4M", true, false, false));
            writer.addAlignment(mate(header, "PAIR:3", 2200, 2000, "10M", false, false, false));
            // PAIR:4, a first of pair with no second.
            writer.addAlignment(mate(header, "PAIR:4", 3000, 3200, "10M", true, false, false));
        }
    }

    /**
     * The amplicon corpus `AnalyzeSaturationMutagenesis` reads: a single-contig reference whose
     * contig is an ORF between two UTRs, and reads over it that land in every report type.
     *
     * `amplicon.fasta` is 150 bases: a 12-base 5' UTR, an ORF from 13 to 132 (ATG, 38 codons with
     * no stop, TAA) and an 18-base 3' UTR, so both `--orf 13-132` and the two-exon
     * `--orf 13-60,64-132` (codon 17 spliced out) parse without an upstream stop.
     * `amplicon_alt.fasta` is the same contig with two bases changed, at 40 (GAA to CAA) and 140,
     * so every read disagrees with it there and the variant table is a different one.
     *
     * `asm.bam` is unsorted, with the mates adjacent, which paired mode needs; each group
     * of three is there so the default `--min-variant-obs 3` reports it:
     *  - wt: overlapping pairs with no variant; snvA: overlapping pairs sharing a missense at 75;
     *    inc: a pair whose mates disagree at 75; del: pairs whose second read deletes codon 30;
     *  - ins and fs: unpaired reads with a three-base and a one-base insertion; syn: a synonymous
     *    change at 30; lqv: a change at 44 whose base quality is 20, so `--min-q 20` counts it;
     *    nb: an N call; mq: a change at 110 on MAPQ 20 reads, which `--min-mapq 30` rejects;
     *  - dis: disjoint pairs with a change in each mate, so `--dont-ignore-disjoint-pairs` decides
     *    whether one variant or two is counted; nf: a change one base into the read, which has no
     *    flank; edge: a change four bases in, which `--min-flanking-length 5` rejects;
     *  - clip: a leading soft clip treated as a match; ld: a primary alignment whose SA tag names
     *    the rest of the read 35 bases further on, which `--find-large-deletions` joins into one
     *    alignment and `--min-alt-length 40` leaves alone; trimq: a read whose best high-quality run
     *    is 20 bases, which `--min-length 30` rejects;
     *  - short: a proper pair whose TLEN is shorter than the reads; unm, dup, qc: reads rejected as
     *    unmapped; half: a pair whose second read is unmapped; orph: a paired read with no mate;
     *    sec: a secondary alignment, which the tool's stream drops.
     * `asm_coord.bam` holds the same records coordinate-sorted, which paired mode refuses.
     */
    static final String AMPLICON =
            "GCTAGCCGACTTATGGCTAAAGACCTGGTTCGCAAGTTCGAAACCCAGGGTATCTACCCAGAGCACTGGATGAACCGTGCAGTCC"
            + "TCAAGGATTCGCCTGGAATCTTTCACGCGAAAGTGCTGACCGAGTAAGGATCCATTGCAGTCGAC";

    static void saturationMutagenesis(final Path dir) throws Exception {
        for (final String[] fasta : new String[][] {{"amplicon.fasta", AMPLICON},
                {"amplicon_alt.fasta", substitute(substitute(AMPLICON, 40, 'C'), 140, 'A')}}) {
            try (final htsjdk.samtools.reference.FastaReferenceWriter writer =
                         new htsjdk.samtools.reference.FastaReferenceWriterBuilder()
                                 .setFastaFile(dir.resolve(fasta[0]))
                                 .setMakeFaiOutput(true)
                                 .setMakeDictOutput(true)
                                 .build()) {
                writer.startSequence("amp").appendBases(fasta[1]);
            }
        }
        Files.writeString(dir.resolve("amplicon_plus.dict"),
                "@HD\tVN:1.6\n@SQ\tSN:amp\tLN:150\n@SQ\tSN:ampExtra\tLN:1000\n", StandardCharsets.UTF_8);

        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        dictionary.addSequence(new SAMSequenceRecord("amp", AMPLICON.length()));
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.unsorted);
        final SAMReadGroupRecord group = new SAMReadGroupRecord("rg1");
        group.setSample("sample1");
        header.addReadGroup(group);

        final List<SAMRecord> records = new ArrayList<>();
        final String withSnv75 = substitute(AMPLICON, 75, 'G');
        for (int i = 1; i <= 3; i++) {
            records.addAll(pair(header, "wt" + i, AMPLICON, 1, "80M", AMPLICON, 71, "80M", 150));
        }
        for (int i = 1; i <= 4; i++) {
            records.addAll(pair(header, "snvA" + i, withSnv75, 1, "80M", withSnv75, 71, "80M", 150));
        }
        records.addAll(pair(header, "inc1", withSnv75, 1, "80M", AMPLICON, 71, "80M", 150));
        final String deleted = AMPLICON.substring(0, 99) + AMPLICON.substring(102);
        for (int i = 1; i <= 3; i++) {
            final List<SAMRecord> mates = pair(header, "del" + i, AMPLICON, 1, "80M", AMPLICON, 71, "80M", 150);
            final SAMRecord second = mates.get(1);
            second.setReadString(deleted.substring(70, 147));
            second.setBaseQualityString("I".repeat(77));
            second.setCigarString("29M3D48M");
            records.addAll(mates);
        }
        for (int i = 1; i <= 3; i++) {
            records.add(single(header, "ins" + i, 21,
                    AMPLICON.substring(20, 60) + "GGC" + AMPLICON.substring(60, 87), "40M3I27M", null, 60));
            records.add(single(header, "fs" + i, 51,
                    AMPLICON.substring(50, 90) + "T" + AMPLICON.substring(90, 119), "40M1I29M", null, 60));
            records.add(single(header, "syn" + i, 11,
                    substitute(AMPLICON, 30, 'C').substring(10, 80), "70M", null, 60));
            final SAMRecord lowVariant = single(header, "lqv" + i, 11,
                    substitute(AMPLICON, 44, 'G').substring(10, 80), "70M", null, 60);
            lowVariant.setBaseQualityString("I".repeat(33) + "5" + "I".repeat(36));
            records.add(lowVariant);
            records.add(single(header, "mq" + i, 71,
                    substitute(AMPLICON, 110, 'T').substring(70, 140), "70M", null, 20));
            records.addAll(pair(header, "dis" + i, substitute(AMPLICON, 20, 'T'), 1, "60M",
                    substitute(AMPLICON, 120, 'A'), 91, "60M", 150));
            records.add(single(header, "nf" + i, 21,
                    substitute(AMPLICON, 22, 'T').substring(20, 90), "70M", null, 60));
            records.add(single(header, "edge" + i, 21,
                    substitute(AMPLICON, 24, 'A').substring(20, 90), "70M", null, 60));
            records.add(single(header, "clip" + i, 6,
                    substitute(AMPLICON, 3, 'A').substring(0, 70), "5S65M", null, 60));
            records.add(single(header, "ld" + i, 1,
                    AMPLICON.substring(0, 35) + AMPLICON.substring(70, 105), "35M35S",
                    "amp,71,+,35S35M,60,0;", 60));
            final SAMRecord supplementary = single(header, "ld" + i, 71,
                    AMPLICON.substring(0, 35) + AMPLICON.substring(70, 105), "35S35M",
                    "amp,1,+,35M35S,60,0;", 60);
            supplementary.setSupplementaryAlignmentFlag(true);
            records.add(supplementary);
        }
        final SAMRecord lowQuality = single(header, "lowq1", 11, AMPLICON.substring(10, 80), "70M", null, 60);
        lowQuality.setBaseQualityString("+".repeat(70));
        records.add(lowQuality);
        final SAMRecord withN = single(header, "nb1", 11, substitute(AMPLICON, 50, 'N').substring(10, 80), "70M", null, 60);
        records.add(withN);
        final SAMRecord trimmed = single(header, "trimq1", 11, AMPLICON.substring(10, 80), "70M", null, 60);
        trimmed.setBaseQualityString("I".repeat(20) + "+".repeat(10) + "I".repeat(20) + "+".repeat(20));
        records.add(trimmed);
        final List<SAMRecord> shortPair = pair(header, "short1", AMPLICON, 21, "60M", AMPLICON, 11, "60M", 50);
        records.addAll(shortPair);
        final List<SAMRecord> unmapped = pair(header, "unm1", AMPLICON, 1, "80M", AMPLICON, 71, "80M", 0);
        for (final SAMRecord record : unmapped) {
            record.setReadUnmappedFlag(true);
            record.setMateUnmappedFlag(true);
            record.setProperPairFlag(false);
            record.setReferenceIndex(SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX);
            record.setAlignmentStart(SAMRecord.NO_ALIGNMENT_START);
            record.setMateReferenceIndex(SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX);
            record.setMateAlignmentStart(SAMRecord.NO_ALIGNMENT_START);
            record.setCigarString("*");
            record.setMappingQuality(0);
            record.setInferredInsertSize(0);
            record.setReadNegativeStrandFlag(false);
            record.setMateNegativeStrandFlag(false);
        }
        records.addAll(unmapped);
        final SAMRecord duplicate = single(header, "dup1", 11, AMPLICON.substring(10, 80), "70M", null, 60);
        duplicate.setDuplicateReadFlag(true);
        records.add(duplicate);
        final SAMRecord failed = single(header, "qc1", 11, AMPLICON.substring(10, 80), "70M", null, 60);
        failed.setReadFailsVendorQualityCheckFlag(true);
        records.add(failed);
        final List<SAMRecord> half = pair(header, "half1", AMPLICON, 1, "80M", AMPLICON, 71, "80M", 0);
        final SAMRecord halfMate = half.get(1);
        halfMate.setReadUnmappedFlag(true);
        halfMate.setAlignmentStart(1);
        halfMate.setCigarString("*");
        halfMate.setMappingQuality(0);
        halfMate.setReadNegativeStrandFlag(false);
        halfMate.setInferredInsertSize(0);
        half.get(0).setMateUnmappedFlag(true);
        half.get(0).setMateAlignmentStart(1);
        half.get(0).setMateNegativeStrandFlag(false);
        half.get(0).setProperPairFlag(false);
        half.get(0).setInferredInsertSize(0);
        halfMate.setProperPairFlag(false);
        records.addAll(half);
        final SAMRecord orphan = pair(header, "orph1", AMPLICON, 1, "80M", AMPLICON, 71, "80M", 150).get(0);
        records.add(orphan);
        final SAMRecord secondary = single(header, "sec1", 11, AMPLICON.substring(10, 80), "70M", null, 60);
        secondary.setSecondaryAlignment(true);
        records.add(secondary);

        try (final SAMFileWriter writer =
                     new SAMFileWriterFactory().makeBAMWriter(header, true, dir.resolve("asm.bam").toFile())) {
            records.forEach(writer::addAlignment);
        }
        final SAMFileHeader coordinate = header.clone();
        coordinate.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        try (final SAMFileWriter writer = new SAMFileWriterFactory()
                .makeBAMWriter(coordinate, false, dir.resolve("asm_coord.bam").toFile())) {
            records.forEach(writer::addAlignment);
        }
    }

    /**
     * The corpus `LocalAssembler` assembles: a 3000-base contig `la` and reads over 1000-2400 that
     * give each of its arguments something to decide.
     *
     * The contig is drawn from a linear congruential generator whose state carries forward, as the
     * conformance dump's is: a periodic sequence repeats every 31-mer and the graph collapses.
     * `la.bam` is coordinate-sorted and indexed, since the tool requires intervals:
     *  - p, v, q: pairs over 1000-1359, five of them (v) with a substitution at 1150, so the graph
     *    has a bubble and the reads' transits phase it;
     *  - lq: five reads at 1320 whose bases are all at quality 30, which `--q-min 35` drops;
     *  - thin: two reads at 1600, a contig `--min-thin-observations 2` keeps and 4 removes;
     *  - w and sv: reads over 1650-1810, five of them (sv) deleting 60 bases, a bubble whose two
     *    paths differ by more than `--min-sv-size 50` and by less than 100;
     *  - n: five reads at 1800 with an `N` at their fiftieth base, a gap `--min-gapfill-count 3`
     *    fills and 6 does not;
     *  - ov: five pairs whose mates both start at 2000 with ten bases of adapter past the fragment,
     *    which `trimOverruns` hard-clips away;
     *  - far: five pairs at 1450 whose mate lies at 2800, outside every padded interval, so each
     *    first read is left in the pair buffer and assembled unpaired at the end;
     *  - d: five duplicates at 2300, which only `--disable-tool-default-read-filters` lets in; and
     *    one secondary alignment, which the same argument lets through as an unpaired read.
     * `la2.bam` is the same reads without the two bubbles (v, sv). `la_plus.dict` adds a contig.
     */
    static void localAssembler(final Path dir) throws Exception {
        final StringBuilder bases = new StringBuilder(3000);
        long state = 20260930L;
        for (int i = 0; i < 3000; i++) {
            state = state * 6364136223846793005L + 1442695040888963407L;
            bases.append("ACGT".charAt((int) ((state >>> 33) & 3L)));
        }
        final String ref = bases.toString();
        try (final htsjdk.samtools.reference.FastaReferenceWriter writer =
                     new htsjdk.samtools.reference.FastaReferenceWriterBuilder()
                             .setFastaFile(dir.resolve("la_ref.fasta"))
                             .setMakeFaiOutput(true)
                             .setMakeDictOutput(true)
                             .build()) {
            writer.startSequence("la").appendBases(ref);
        }
        Files.writeString(dir.resolve("la_plus.dict"),
                "@HD\tVN:1.6\n@SQ\tSN:la\tLN:3000\n@SQ\tSN:laExtra\tLN:1000\n", StandardCharsets.UTF_8);

        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        dictionary.addSequence(new SAMSequenceRecord("la", ref.length()));
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        final SAMReadGroupRecord group = new SAMReadGroupRecord("rg1");
        group.setSample("sample1");
        header.addReadGroup(group);

        final String snv = substitute(ref, 1150, ref.charAt(1149) == 'A' ? 'C' : 'A');
        final String deleted = ref.substring(0, 1699) + ref.substring(1759);
        final List<SAMRecord> records = new ArrayList<>();
        final List<SAMRecord> bubbles = new ArrayList<>();
        for (int i = 1; i <= 6; i++) {
            records.addAll(laPair(header, "p" + i, ref, 1000, ref, 1100, 100));
        }
        for (int i = 1; i <= 5; i++) {
            bubbles.addAll(laPair(header, "v" + i, snv, 1000, snv, 1100, 100));
            records.addAll(laPair(header, "q" + i, ref, 1180, ref, 1260, 100));
            final SAMRecord lowQuality = laRead(header, "lq" + i, 1320, ref.substring(1319, 1419), "100M");
            lowQuality.setBaseQualityString("?".repeat(100));
            records.add(lowQuality);
            records.add(laRead(header, "w" + i, 1650, ref.substring(1649, 1749), "100M"));
            records.add(laRead(header, "wb" + i, 1720, ref.substring(1719, 1819), "100M"));
            bubbles.add(laRead(header, "sv" + i, 1650,
                    ref.substring(1649, 1699) + ref.substring(1759, 1809), "50M60D50M"));
            final char[] withN = ref.substring(1799, 1899).toCharArray();
            withN[49] = 'N';
            records.add(laRead(header, "n" + i, 1800, new String(withN), "100M"));
            final List<SAMRecord> overrun = laPair(header, "ov" + i, ref, 2000, ref, 2000, 90);
            overrun.get(0).setReadString(ref.substring(1999, 2089) + "ACGTTGCAAC");
            overrun.get(0).setBaseQualityString("I".repeat(100));
            overrun.get(0).setCigarString("90M10S");
            overrun.get(1).setReadString("GTTGCAACGT" + ref.substring(1999, 2089));
            overrun.get(1).setBaseQualityString("I".repeat(100));
            overrun.get(1).setCigarString("10S90M");
            records.addAll(overrun);
            records.addAll(laPair(header, "far" + i, ref, 1450, ref, 2800, 100));
            final SAMRecord duplicate = laRead(header, "d" + i, 2300, ref.substring(2299, 2399), "100M");
            duplicate.setDuplicateReadFlag(true);
            records.add(duplicate);
        }
        for (int i = 1; i <= 2; i++) {
            records.add(laRead(header, "thin" + i, 1600, ref.substring(1599, 1699), "100M"));
        }
        final SAMRecord secondary = laRead(header, "sec1", 2200, ref.substring(2199, 2299), "100M");
        secondary.setSecondaryAlignment(true);
        records.add(secondary);

        final List<SAMRecord> all = new ArrayList<>(records);
        all.addAll(bubbles);
        for (final String[] output : new String[][] {{"la.bam", "all"}, {"la2.bam", "plain"}}) {
            try (final SAMFileWriter writer = new SAMFileWriterFactory()
                    .setCreateIndex(true)
                    .makeBAMWriter(header, false, dir.resolve(output[0]).toFile())) {
                (output[1].equals("all") ? all : records).forEach(writer::addAlignment);
            }
        }
    }

    /** A read of {@link #localAssembler} on `la`, every base at quality 40. */
    static SAMRecord laRead(final SAMFileHeader header, final String name, final int start,
                            final String bases, final String cigar) {
        final SAMRecord record = new SAMRecord(header);
        record.setReadName(name);
        record.setReadString(bases);
        record.setBaseQualityString("I".repeat(bases.length()));
        record.setAttribute("RG", "rg1");
        record.setReferenceName("la");
        record.setAlignmentStart(start);
        record.setCigarString(cigar);
        record.setMappingQuality(60);
        return record;
    }

    /** A forward first read and a reverse second read of {@link #localAssembler}, mates set. */
    static List<SAMRecord> laPair(final SAMFileHeader header, final String name,
                                  final String firstSequence, final int firstStart,
                                  final String secondSequence, final int secondStart, final int length) {
        final SAMRecord first = laRead(header, name, firstStart,
                firstSequence.substring(firstStart - 1, firstStart - 1 + length), length + "M");
        final SAMRecord second = laRead(header, name, secondStart,
                secondSequence.substring(secondStart - 1, secondStart - 1 + length), length + "M");
        second.setReadNegativeStrandFlag(true);
        for (final SAMRecord record : List.of(first, second)) {
            record.setReadPairedFlag(true);
            record.setProperPairFlag(true);
        }
        first.setFirstOfPairFlag(true);
        second.setSecondOfPairFlag(true);
        htsjdk.samtools.SamPairUtil.setMateInfo(first, second, true);
        return new ArrayList<>(List.of(first, second));
    }

    /** The sequence with its 1-based position {@code position} replaced by {@code base}. */
    static String substitute(final String sequence, final int position, final char base) {
        if (sequence.charAt(position - 1) == base) {
            throw new IllegalArgumentException("not a substitution at " + position);
        }
        return sequence.substring(0, position - 1) + base + sequence.substring(position);
    }

    /** An unpaired read of {@link #saturationMutagenesis}, every base at quality 40. */
    static SAMRecord single(final SAMFileHeader header, final String name, final int start,
                            final String bases, final String cigar, final String sa, final int mapq) {
        final SAMRecord record = new SAMRecord(header);
        record.setReadName(name);
        record.setReadString(bases);
        record.setBaseQualityString("I".repeat(bases.length()));
        record.setAttribute("RG", "rg1");
        record.setReferenceName("amp");
        record.setAlignmentStart(start);
        record.setCigarString(cigar);
        record.setMappingQuality(mapq);
        if (sa != null) {
            record.setAttribute("SA", sa);
        }
        return record;
    }

    /**
     * A forward first read and a reverse second read of one molecule, each cut from its own copy
     * of the amplicon, with the mate fields htsjdk's pairing utility sets and the TLEN given.
     */
    static List<SAMRecord> pair(final SAMFileHeader header, final String name,
                                final String firstSequence, final int firstStart, final String firstCigar,
                                final String secondSequence, final int secondStart, final String secondCigar,
                                final int templateLength) {
        final int firstLength = Integer.parseInt(firstCigar.substring(0, firstCigar.length() - 1));
        final int secondLength = Integer.parseInt(secondCigar.substring(0, secondCigar.length() - 1));
        final SAMRecord first = single(header, name, firstStart,
                firstSequence.substring(firstStart - 1, firstStart - 1 + firstLength), firstCigar, null, 60);
        final SAMRecord second = single(header, name, secondStart,
                secondSequence.substring(secondStart - 1, secondStart - 1 + secondLength), secondCigar, null, 60);
        second.setReadNegativeStrandFlag(true);
        for (final SAMRecord record : List.of(first, second)) {
            record.setReadPairedFlag(true);
            record.setProperPairFlag(true);
        }
        first.setFirstOfPairFlag(true);
        second.setSecondOfPairFlag(true);
        htsjdk.samtools.SamPairUtil.setMateInfo(first, second, true);
        first.setInferredInsertSize(templateLength);
        second.setInferredInsertSize(-templateLength);
        return new ArrayList<>(List.of(first, second));
    }

    /** One record of {@link #queryNameSorted}, with the flags the group it belongs to needs. */
    static SAMRecord mate(final SAMFileHeader header, final String name, final int start,
                          final int mateStart, final String cigar, final boolean first,
                          final boolean secondary, final boolean unmapped) {
        final SAMRecord record = new SAMRecord(header);
        record.setReadName(name);
        record.setReadString("ACGTACGTAC");
        record.setBaseQualityString("IIIIIIIIII");
        record.setAttribute("RG", "rg1");
        record.setReadPairedFlag(true);
        record.setFirstOfPairFlag(first);
        record.setSecondOfPairFlag(!first);
        if (unmapped) {
            record.setReadUnmappedFlag(true);
            record.setMateReferenceName("chr1");
            record.setMateAlignmentStart(mateStart);
            return record;
        }
        record.setReferenceName("chr1");
        record.setAlignmentStart(start);
        record.setCigarString(cigar);
        record.setMappingQuality(60);
        record.setMateReferenceName("chr1");
        record.setMateAlignmentStart(mateStart);
        record.setProperPairFlag(!secondary);
        record.setSecondaryAlignment(secondary);
        return record;
    }

    /**
     * The unmapped, query-name sorted file `TransferReadTags` copies tags FROM.
     *
     * One record per query name of {@link #queryNameSorted}, each carrying `RX` and none carrying
     * `MI`: the tool asks for the tags named on its command line and refuses a read whose value is
     * absent, so the pair of tag names is a row that answers and a row that refuses.
     *
     * The names are a SUPERSET of the aligned file's on purpose. The traversal plays this file
     * forward until it catches up with the aligned read, so a name here that the aligned file does
     * not carry is skipped, while the reverse is the tool's `IllegalStateException`.
     */
    /**
     * Reads grouped by molecule as fgbio leaves them, for `DownsampleByDuplicateSet`: `MI` is
     * `<molecule>/<strand>`, the file is ordered by molecule and its header says unsorted, so the
     * writer keeps the order it is given. Molecule 1 has two reads, one per strand; 2 has four; 3
     * has three, which the walker rejects as unpaired; 4 has two reads on one strand, which a
     * per-strand minimum of one rejects; 5..9 have two each, so the seeded draws have something to
     * keep and drop; and 10, the last, has three, which escapes every rule because the last set is
     * never asked. With `backwards` the molecules 4 and 5 swap places, which the walker refuses.
     */
    static void moleculeGroups(final Path bam, final boolean backwards) {
        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        dictionary.addSequence(new SAMSequenceRecord("chr1", 100000));
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.unsorted);
        final SAMReadGroupRecord group = new SAMReadGroupRecord("rg1");
        group.setSample("sample1");
        header.addReadGroup(group);
        final String[][] molecules = {
                {"1", "A", "B"}, {"2", "A", "A", "B", "B"}, {"3", "A", "B", "A"}, {"4", "A", "A"},
                {"5", "A", "B"}, {"6", "A", "B"}, {"7", "B", "A"}, {"8", "A", "B"}, {"9", "A", "B"},
                {"10", "A", "B", "B"}};
        if (backwards) {
            final String[] fourth = molecules[3];
            molecules[3] = molecules[4];
            molecules[4] = fourth;
        }
        try (final SAMFileWriter writer =
                     new SAMFileWriterFactory().makeBAMWriter(header, true, bam.toFile())) {
            int serial = 0;
            for (final String[] molecule : molecules) {
                for (int i = 1; i < molecule.length; i++) {
                    final SAMRecord record = new SAMRecord(header);
                    record.setReadName("read" + (serial++));
                    record.setReferenceName("chr1");
                    record.setAlignmentStart(1000 + 10 * Integer.parseInt(molecule[0]));
                    record.setMappingQuality(60);
                    record.setCigarString("10M");
                    record.setReadString("ACGTACGTAC");
                    record.setBaseQualityString("IIIIIIIIII");
                    record.setAttribute("RG", "rg1");
                    record.setAttribute("MI", molecule[0] + "/" + molecule[i]);
                    writer.addAlignment(record);
                }
            }
        }
    }

    /**
     * Reads over four sites for `ASEReadCounter`, on `reference.fasta`, whose base at position p is
     * "ACGT"[(p - 1) % 4]. Every read is ten bases from four before its site, the reference's own
     * bases except the one AT the site. At 1001 (ref A, alt G): two reads of A and two of G, one A
     * at mapping quality 10, one G at base quality 2, a C that is neither allele, a proper pair
     * whose mates agree on A and one whose mates disagree (A and G), and an improper pair. 1102
     * (ref C, alt T) carries three reads; 1203 is multiallelic and 1304 homozygous in the VCF.
     */
    static void aseBam(final Path bam) {
        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        dictionary.addSequence(new SAMSequenceRecord("chr1", 100000));
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        final SAMReadGroupRecord group = new SAMReadGroupRecord("rg1");
        group.setSample("sample1");
        header.addReadGroup(group);
        // name, site, base at the site, mapping quality, base quality at the site, pairing
        // (0 unpaired, 1 proper first, 2 proper second, 3 improper first)
        final Object[][] reads = {
                {"a1", 1001, 'A', 60, 30, 0}, {"a2", 1001, 'A', 60, 30, 0},
                {"g1", 1001, 'G', 60, 30, 0}, {"g2", 1001, 'G', 60, 30, 0},
                {"lowmq", 1001, 'A', 10, 30, 0}, {"lowbq", 1001, 'G', 60, 2, 0},
                {"other", 1001, 'C', 60, 30, 0},
                {"pairsame", 1001, 'A', 60, 30, 1}, {"pairsame", 1001, 'A', 60, 25, 2},
                {"pairdiff", 1001, 'A', 60, 30, 1}, {"pairdiff", 1001, 'G', 60, 25, 2},
                {"improper", 1001, 'G', 60, 30, 3},
                {"c1", 1102, 'C', 60, 30, 0}, {"t1", 1102, 'T', 60, 30, 0},
                {"t2", 1102, 'T', 60, 30, 0},
                {"m1", 1203, 'A', 60, 30, 0}, {"h1", 1304, 'C', 60, 30, 0}};
        final List<SAMRecord> records = new ArrayList<>();
        for (final Object[] read : reads) {
            final int site = (Integer) read[1];
            final int start = site - 4;
            final StringBuilder bases = new StringBuilder();
            final StringBuilder quals = new StringBuilder();
            for (int p = start; p < start + 10; p++) {
                bases.append(p == site ? (char) (Character) read[2] : "ACGT".charAt((p - 1) % 4));
                quals.append(p == site ? (char) (33 + (Integer) read[4]) : 'I');
            }
            final SAMRecord record = new SAMRecord(header);
            record.setReadName((String) read[0]);
            record.setReferenceName("chr1");
            record.setAlignmentStart(start);
            record.setCigarString("10M");
            record.setMappingQuality((Integer) read[3]);
            record.setReadString(bases.toString());
            record.setBaseQualityString(quals.toString());
            record.setAttribute("RG", "rg1");
            final int pairing = (Integer) read[5];
            if (pairing != 0) {
                record.setReadPairedFlag(true);
                record.setProperPairFlag(pairing != 3);
                record.setFirstOfPairFlag(pairing != 2);
                record.setSecondOfPairFlag(pairing == 2);
                record.setMateReferenceName("chr1");
                record.setMateAlignmentStart(start);
                record.setMateNegativeStrandFlag(pairing == 1);
                record.setReadNegativeStrandFlag(pairing == 2);
            }
            records.add(record);
        }
        records.sort(Comparator.comparingInt(SAMRecord::getAlignmentStart));
        try (final SAMFileWriter writer =
                     new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header, true,
                             bam.toFile())) {
            records.forEach(writer::addAlignment);
        }
    }

    static void umi(final Path bam) {
        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        dictionary.addSequence(new SAMSequenceRecord("chr1", 100000));
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.queryname);
        final SAMReadGroupRecord group = new SAMReadGroupRecord("rg1");
        group.setSample("sample1");
        group.setLibrary("lib1");
        group.setPlatformUnit("unit1");
        group.setPlatform("ILLUMINA");
        header.addReadGroup(group);
        try (final SAMFileWriter writer =
                     new SAMFileWriterFactory().makeBAMWriter(header, true, bam.toFile())) {
            final String[] names = {"PAIR:1", "PAIR:2", "PAIR:3", "PAIR:4", "PAIR:5"};
            for (final String name : names) {
                for (final boolean first : new boolean[] {true, false}) {
                    final SAMRecord record = new SAMRecord(header);
                    record.setReadName(name);
                    record.setReadUnmappedFlag(true);
                    record.setMateUnmappedFlag(true);
                    record.setReadPairedFlag(true);
                    record.setFirstOfPairFlag(first);
                    record.setSecondOfPairFlag(!first);
                    record.setReadString("ACGTACGTAC");
                    record.setBaseQualityString("IIIIIIIIII");
                    record.setAttribute("RG", "rg1");
                    record.setAttribute("RX", "ACG-TGC");
                    writer.addAlignment(record);
                }
            }
        }
    }

    /**
     * `reads.bam`'s eight reads, at the same positions and under the same NAMES, with a different
     * quality array.
     *
     * `CompareBaseQualities` walks two files in lockstep and refuses the pair as soon as two reads
     * disagree by name, so a comparison needs two files that hold the same reads. Every other pair
     * in this corpus differs by name on the first record, which is one refusal on every row and no
     * comparison at all. The qualities here are `I` where reads.bam has `I` on six bases and `#` on
     * four, so the matrix has off-diagonal entries: the tool returns 1 rather than 0, and
     * `--throw-on-diff` turns that into a refusal.
     */
    static void requalified(final Path bam) {
        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        dictionary.addSequence(new SAMSequenceRecord("chr1", 100000));
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        final SAMReadGroupRecord group = new SAMReadGroupRecord("rg1");
        group.setSample("sample1");
        group.setLibrary("lib1");
        group.setPlatformUnit("unit1");
        group.setPlatform("ILLUMINA");
        header.addReadGroup(group);
        try (final SAMFileWriter writer =
                     new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header, true,
                             bam.toFile())) {
            for (int index = 0; index < 8; index++) {
                final SAMRecord record = new SAMRecord(header);
                record.setReadName("HWI:1:FC:1:1:" + (index + 1) + ":" + (index + 1));
                record.setFlags(index == 7 ? 0x400 : 0);
                record.setReferenceName("chr1");
                record.setAlignmentStart(100 + index * 700);
                record.setCigarString("10M");
                record.setMappingQuality(60);
                record.setReadString("ACGTACGTAC");
                record.setBaseQualityString("IIIIII####");
                record.setAttribute("RG", "rg1");
                writer.addAlignment(record);
            }
        }
    }

    static void pairs(final Path bam) {
        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        dictionary.addSequence(new SAMSequenceRecord("chr1", 100000));
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        final SAMReadGroupRecord group = new SAMReadGroupRecord("rg3");
        group.setSample("sample3");
        group.setLibrary("lib3");
        group.setPlatformUnit("unit3");
        group.setPlatform("ILLUMINA");
        header.addReadGroup(group);
        // start, mate start: near, far, and far again. The writer is PRESORTED, so the six
        // records are built first and written in coordinate order rather than pair by pair.
        final int[][] pairs = {{100, 300}, {1000, 60000}, {2000, 90000}};
        final java.util.List<SAMRecord> records = new java.util.ArrayList<>();
        for (int pair = 0; pair < pairs.length; pair++) {
            for (int end = 0; end < 2; end++) {
                final SAMRecord record = new SAMRecord(header);
                record.setReadName("PAIR:" + (pair + 1));
                record.setReferenceName("chr1");
                record.setAlignmentStart(pairs[pair][end]);
                record.setMateReferenceName("chr1");
                record.setMateAlignmentStart(pairs[pair][1 - end]);
                record.setCigarString("10M");
                record.setMappingQuality(60);
                record.setReadString("ACGTACGTAC");
                record.setBaseQualityString("IIIIIIIIII");
                record.setAttribute("RG", "rg3");
                record.setReadPairedFlag(true);
                record.setProperPairFlag(pair == 0);
                record.setMateUnmappedFlag(false);
                record.setFirstOfPairFlag(end == 0);
                record.setSecondOfPairFlag(end == 1);
                records.add(record);
            }
        }
        records.sort(java.util.Comparator.comparingInt(SAMRecord::getAlignmentStart));
        try (final SAMFileWriter writer =
                     new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header, true,
                             bam.toFile())) {
            records.forEach(writer::addAlignment);
        }
    }

    /**
     * The samtools mpileup files `CheckPileup` compares GATK's own pileup against.
     *
     * The truth is not written by hand: it is the REFERENCE's own `Pileup` output, converted line
     * by line into samtools' six columns. The two tools share their five default read filters and
     * `reads.bam` carries no pairs, so nothing between them changes a base or a quality, and a
     * file built any other way would be a guess about the traversal rather than a record of it.
     *
     * Two files, because one is a value and not a covered argument: `truth.pileup` agrees with the
     * traversal at every locus and `wrong.pileup` disagrees at the first, so `--pileup` has a row
     * that validates and a row that is refused.
     *
     * Each is indexed the way the tool's own message tells the user to. A `FeatureInput` is queried
     * by interval, so without an index every run dies before it reads a locus.
     */
    static void pileups(final Path dir) throws Exception {
        final Path raw = dir.resolve("pileup.txt");
        new org.broadinstitute.hellbender.tools.walkers.qc.Pileup().instanceMain(new String[] {
                "--input", dir.resolve("reads.bam").toString(),
                "--reference", dir.resolve("reference.fasta").toString(),
                "--output", raw.toString(),
        });
        final List<String> lines = new ArrayList<>();
        for (final String line : Files.readAllLines(raw, StandardCharsets.UTF_8)) {
            if (line.isBlank()) {
                continue;
            }
            // `contig position referenceBase bases quals`, which is the same five fields samtools
            // writes with the DEPTH inserted before the bases.
            final String[] fields = line.split(" ");
            lines.add(String.join("\t", fields[0], fields[1], fields[2],
                    String.valueOf(fields[3].length()), fields[3], fields[4]));
        }
        Files.write(dir.resolve("truth.pileup"), lines, StandardCharsets.UTF_8);
        // One locus disagreeing, which is a `Bases not equal` and not a size or a location: the
        // three comparisons are ordered, and the one the array should reach is the deepest.
        final List<String> wrong = new ArrayList<>(lines);
        final String[] first = wrong.get(0).split("\t");
        first[4] = first[4].replace('A', 'T').replace('C', 'G');
        wrong.set(0, String.join("\t", first));
        Files.write(dir.resolve("wrong.pileup"), wrong, StandardCharsets.UTF_8);
        Files.delete(raw);
        for (final String label : new String[] {"truth", "wrong"}) {
            new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                    .instanceMain(new String[] {"-I", dir.resolve(label + ".pileup").toString()});
        }
    }

    public static void main(final String[] args) throws Exception {
        // The deflater is pinned exactly as the oracle contract pins it for goldens: a fixture
        // that is not byte-reproducible would make a coverage measurement unrepeatable.
        BlockCompressedOutputStream.setDefaultDeflaterFactory(new DeflaterFactory());
        final Path dir = Paths.get(args[0]);
        Files.createDirectories(dir);
        // First, while htsjdk's defaults are still its own: the tools run in-process further down
        // set the BGZF level and deflater globally, and picard-rs builds these files without them.
        Picard.write(dir.resolve("picard").toFile());
        Files.writeString(dir.resolve("reads.vcf"), vcf(), StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("regions.bed"), bed(), StandardCharsets.UTF_8);
        try (final OutputStream out =
                     new BlockCompressedOutputStream(dir.resolve("reads.vcf.gz").toFile())) {
            out.write(vcf().getBytes(StandardCharsets.UTF_8));
        }
        // The tabix index of that block-compressed VCF, which is the only `.tbi` in the corpus and
        // the only thing `DumpTabixIndex` can be given that it does not refuse. It is written by
        // the reference's own `IndexFeatureFile` rather than here, so what the array reads is an
        // index GATK produced.
        new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                .instanceMain(new String[] {"-I", dir.resolve("reads.vcf.gz").toString()});
        // The same sites with no genotypes, the only records PrintVariantsSpark's Kryo can carry
        // to the writer, so that tool's array measures what it writes as well as its refusals.
        final String sites = vcf().replace(
                "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n", "")
                .replace("\tFORMAT\tsample1", "").replace("\tGT\t0/1", "");
        Files.writeString(dir.resolve("sites.vcf"), sites, StandardCharsets.UTF_8);
        new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                .instanceMain(new String[] {"-I", dir.resolve("sites.vcf").toString()});
        try (final OutputStream out =
                     new BlockCompressedOutputStream(dir.resolve("sites.vcf.gz").toFile())) {
            out.write(sites.getBytes(StandardCharsets.UTF_8));
        }
        new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                .instanceMain(new String[] {"-I", dir.resolve("sites.vcf.gz").toString()});
        // A file NAMED like a tabix index and not gzipped at all. `DumpTabixIndex` checks the name
        // before it opens anything, so a `.vcf` handed to it is refused for its name and never
        // reaches the gzip layer; this one gets past the name and fails inside `java.util.zip`,
        // which is the second of the two refusals in the dump-tabix-index golden.
        Files.writeString(dir.resolve("plain.tbi"), vcf(), StandardCharsets.UTF_8);
        // The known sites `BaseRecalibrator` reads, as a BED naming the same loci the population
        // VCF does. Both formats are registered for that argument and the reference's own two runs
        // over them produce the same table, so the pair is what makes the argument's two values
        // comparable rather than merely different.
        final StringBuilder bed = new StringBuilder();
        for (int position = 100; position <= 4300; position += 700) {
            // A BED is half-open and zero-based, so the same one-based locus starts one lower.
            bed.append("chr1\t").append(position - 1).append('\t').append(position).append('\n');
        }
        Files.writeString(dir.resolve("known.bed"), bed.toString(), StandardCharsets.UTF_8);
        // Indexed, because `--known-sites` is QUERIED by interval: an unindexed file is refused
        // with `must support random access to enable queries by interval`, and a corpus that
        // carried one would compare two refusals rather than two tables.
        new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                .instanceMain(new String[] {"-I", dir.resolve("known.bed").toString()});
        // The annotation `GtfToBed` reads, which is the gtf-to-bed golden's own: the
        // reference's Gencode codec refuses anything less than a full one -- a hand-written
        // file of gene and transcript lines is `Decoded feature is not valid: null`, because
        // every transcript needs its exon line and its type, name and havana attributes.
        Files.writeString(dir.resolve("annotation.gtf"),
                "chr1\tHAVANA\tgene\t100\t200\t.\t+\t.\tgene_id \"GENE_B.1\"; gene_type \"protein_coding\"; gene_name \"beta\"; level 2; havana_gene \"OTTHUMG00000000001.1\";\n"
                        + "chr1\tHAVANA\ttranscript\t50\t250\t.\t+\t.\tgene_id \"GENE_B.1\"; transcript_id \"TX_B1.1\"; gene_type \"protein_coding\"; gene_name \"beta\"; transcript_type \"protein_coding\"; transcript_name \"TX_B1.1\"; level 2; tag \"basic\"; havana_gene \"OTTHUMG00000000001.1\";\n"
                        + "chr1\tHAVANA\texon\t50\t250\t.\t+\t.\tgene_id \"GENE_B.1\"; transcript_id \"TX_B1.1\"; gene_type \"protein_coding\"; gene_name \"beta\"; transcript_type \"protein_coding\"; transcript_name \"TX_B1.1\"; exon_number 1; exon_id \"TX_B1.1.1\"; level 2;\n"
                        + "chr1\tHAVANA\ttranscript\t120\t180\t.\t+\t.\tgene_id \"GENE_B.1\"; transcript_id \"TX_B2.1\"; gene_type \"protein_coding\"; gene_name \"beta\"; transcript_type \"protein_coding\"; transcript_name \"TX_B2.1\"; level 2; havana_gene \"OTTHUMG00000000001.1\";\n"
                        + "chr1\tHAVANA\texon\t120\t180\t.\t+\t.\tgene_id \"GENE_B.1\"; transcript_id \"TX_B2.1\"; gene_type \"protein_coding\"; gene_name \"beta\"; transcript_type \"protein_coding\"; transcript_name \"TX_B2.1\"; exon_number 1; exon_id \"TX_B2.1.1\"; level 2;\n"
                        + "chr1\tHAVANA\tgene\t300\t400\t.\t+\t.\tgene_id \"GENE_A.1\"; gene_type \"protein_coding\"; gene_name \"alpha\"; level 2; havana_gene \"OTTHUMG00000000001.1\";\n"
                        + "chr1\tHAVANA\ttranscript\t300\t400\t.\t+\t.\tgene_id \"GENE_A.1\"; transcript_id \"TX_A1.1\"; gene_type \"protein_coding\"; gene_name \"alpha\"; transcript_type \"protein_coding\"; transcript_name \"TX_A1.1\"; level 2; tag \"basic\"; tag \"basic\"; havana_gene \"OTTHUMG00000000001.1\";\n"
                        + "chr1\tHAVANA\texon\t300\t400\t.\t+\t.\tgene_id \"GENE_A.1\"; transcript_id \"TX_A1.1\"; gene_type \"protein_coding\"; gene_name \"alpha\"; transcript_type \"protein_coding\"; transcript_name \"TX_A1.1\"; exon_number 1; exon_id \"TX_A1.1.1\"; level 2;\n"
                        + "chr1\tHAVANA\tgene\t300\t400\t.\t+\t.\tgene_id \"GENE_C.1\"; gene_type \"protein_coding\"; gene_name \"gamma\"; level 2; havana_gene \"OTTHUMG00000000001.1\";\n"
                        + "chr1\tHAVANA\ttranscript\t300\t500\t.\t+\t.\tgene_id \"GENE_C.1\"; transcript_id \"TX_C1.1\"; gene_type \"protein_coding\"; gene_name \"gamma\"; transcript_type \"protein_coding\"; transcript_name \"TX_C1.1\"; level 2; havana_gene \"OTTHUMG00000000001.1\";\n"
                        + "chr1\tHAVANA\texon\t300\t500\t.\t+\t.\tgene_id \"GENE_C.1\"; transcript_id \"TX_C1.1\"; gene_type \"protein_coding\"; gene_name \"gamma\"; transcript_type \"protein_coding\"; transcript_name \"TX_C1.1\"; exon_number 1; exon_id \"TX_C1.1.1\"; level 2;\n"
                        + "chr2\tHAVANA\tgene\t10\t20\t.\t+\t.\tgene_id \"GENE_D.1\"; gene_type \"protein_coding\"; gene_name \"delta\"; level 2; havana_gene \"OTTHUMG00000000001.1\";\n"
                        + "chr2\tHAVANA\ttranscript\t10\t20\t.\t+\t.\tgene_id \"GENE_D.1\"; transcript_id \"TX_D1.1\"; gene_type \"protein_coding\"; gene_name \"delta\"; transcript_type \"protein_coding\"; transcript_name \"TX_D1.1\"; level 2; havana_gene \"OTTHUMG00000000001.1\";\n"
                        + "chr2\tHAVANA\texon\t10\t20\t.\t+\t.\tgene_id \"GENE_D.1\"; transcript_id \"TX_D1.1\"; gene_type \"protein_coding\"; gene_name \"delta\"; transcript_type \"protein_coding\"; transcript_name \"TX_D1.1\"; exon_number 1; exon_id \"TX_D1.1.1\"; level 2;\n",
                StandardCharsets.UTF_8);
        // The dictionary that annotation is sorted by, which is the golden's: both contigs,
        // so the corpus's own matching.dict is the value that refuses the chr2 gene.
        Files.writeString(dir.resolve("gtf.dict"),
                "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1040\n@SQ\tSN:chr2\tLN:1040\n",
                StandardCharsets.UTF_8);
        bam(dir.resolve("reads.bam"));
        bamTwo(dir.resolve("reads2.bam"));
        duplicateGroups(dir.resolve("dup_a.bam"), false);
        duplicateGroups(dir.resolve("dup_marks.bam"), true);
        markingFixture(dir.resolve("marking.bam"), SAMFileHeader.SortOrder.coordinate, "");
        markingFixture(dir.resolve("marking_names.bam"), SAMFileHeader.SortOrder.queryname, "");
        markingFixture(dir.resolve("marking_one.bam"), SAMFileHeader.SortOrder.coordinate, "one-library");
        markingFixture(dir.resolve("marking_three.bam"), SAMFileHeader.SortOrder.coordinate, "three");
        markingFixture(dir.resolve("marking_collision.bam"), SAMFileHeader.SortOrder.queryname, "collision");
        markingFixture(dir.resolve("marking_no_group.bam"), SAMFileHeader.SortOrder.queryname, "no-read-group");
        insertSizePairs(dir.resolve("insert_pairs.bam"), 0);
        insertSizePairs(dir.resolve("insert_pairs2.bam"), 15);
        bamWithOriginalQualities(dir.resolve("reads_oq.bam"));
        indels(dir.resolve("indels.bam"));
        twoGroups(dir.resolve("groups.bam"));
        tumorAndNormal(dir.resolve("tumor_normal.bam"));
        f1r2Reads(dir.resolve("f1r2.bam"));
        ponFixtures(dir);
        deep(dir.resolve("deep.bam"));
        spliced(dir.resolve("spliced.bam"));
        methylation(dir.resolve("methyl.bam"));
        // The `-XF` file `ClipReads` reads: a FASTA of sequences to clip, which is a different
        // argument from `-X` and takes its names from the records rather than numbering them.
        Files.writeString(dir.resolve("clip.fasta"),
                ">adapterOne\nACGTACGT\n>adapterTwo\nTTTTGGGG\n", StandardCharsets.UTF_8);
        pairs(dir.resolve("pairs.bam"));
        queryNameSorted(dir.resolve("qname.bam"));
        saturationMutagenesis(dir);
        localAssembler(dir);
        umi(dir.resolve("umi.bam"));
        aseBam(dir.resolve("ase.bam"));
        moleculeGroups(dir.resolve("molecules.bam"), false);
        moleculeGroups(dir.resolve("molecules_backwards.bam"), true);
        requalified(dir.resolve("requal.bam"));
        // The indel VCF, INDEXED: a variant walker refuses `-L` over an input with no random
        // access, so an unindexed one would answer a refusal on every interval row.
        final Path indels = dir.resolve("indels.vcf");
        Files.writeString(indels, indelVcf(), StandardCharsets.UTF_8);
        htsjdk.tribble.index.IndexFactory.createDynamicIndex(
                        indels, new htsjdk.variant.vcf.VCFCodec(),
                        htsjdk.tribble.index.IndexFactory.IndexBalanceApproach.FOR_SEEK_TIME)
                .write(dir.resolve("indels.vcf.idx"));
        // The same VCF with a Tribble index beside it. A feature walker refuses `-L` against an
        // input with no random access, so an array whose only VCF were unindexed would compare two
        // refusals on every interval row and never reach a traversal.
        // The two-sample VCF, indexed for the same reason: a variant walker refuses `-L` over an
        // input with no random access.
        Files.writeString(dir.resolve("segments.cr.seg"), copyRatioSegments(),
                StandardCharsets.UTF_8);
        final Path duo = dir.resolve("duo.vcf");
        Files.writeString(duo, duoVcf(), StandardCharsets.UTF_8);
        htsjdk.tribble.index.IndexFactory.createDynamicIndex(
                        duo, new htsjdk.variant.vcf.VCFCodec(),
                        htsjdk.tribble.index.IndexFactory.IndexBalanceApproach.FOR_SEEK_TIME)
                .write(dir.resolve("duo.vcf.idx"));
        // The mixing fractions `AnnotateVcfWithExpectedAlleleFraction` reads, produced by the
        // REFERENCE's own `CalculateMixingFractions` over the two-sample VCF and the corpus's
        // reads. The chain is the point: one tool's output is the other's input, so the second is
        // measured on a table the first really writes.
        new org.broadinstitute.hellbender.tools.walkers.validation.CalculateMixingFractions()
                .instanceMain(new String[] {
                        "--variant", dir.resolve("duo.vcf").toString(),
                        "--input", dir.resolve("reads.bam").toString(),
                        "--intervals", "chr1:1-6000",
                        "--output", dir.resolve("mixing.table").toString(),
                });
        // A GVCF: two reference BLOCKS with an `END` and a variant between them, all carrying
        // `<NON_REF>`. `ValidateVariants --validate-GVCF` needs one, and it needs the blocks to
        // stop short of the contig: the coverage check counts every locus no record covers, so a
        // file over chr1:1-1000 and an interval of chr1:1-6000 leave a gap the message names.
        // The reference bases are the corpus's own repeat, so the REF check passes on every row.
        final Path blocks = dir.resolve("blocks.g.vcf");
        Files.writeString(blocks,
                "##fileformat=VCFv4.2\n"
                        + "##contig=<ID=chr1,length=100000>\n"
                        + "##ALT=<ID=NON_REF,Description=\"Represents any possible alternative allele\">\n"
                        + "##INFO=<ID=END,Number=1,Type=Integer,Description=\"Stop position of the interval\">\n"
                        + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                        + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n"
                        + "chr1\t1\t.\tA\t<NON_REF>\t.\t.\tEND=500\tGT\t0/0\n"
                        + "chr1\t501\t.\tA\tC,<NON_REF>\t50\t.\t.\tGT\t0/1\n"
                        + "chr1\t502\t.\tC\t<NON_REF>\t.\t.\tEND=1000\tGT\t0/0\n",
                StandardCharsets.UTF_8);
        htsjdk.tribble.index.IndexFactory.createDynamicIndex(
                        blocks, new htsjdk.variant.vcf.VCFCodec(),
                        htsjdk.tribble.index.IndexFactory.IndexBalanceApproach.FOR_SEEK_TIME)
                .write(dir.resolve("blocks.g.vcf.idx"));
        // Indels that can MOVE. The corpus reference is `ACGT` repeated, so a deletion or an
        // insertion of one whole repeat unit is equivalent at every offset of the repeat, and
        // `LeftAlignAndTrimVariants` walks it left as far as its window allows. The corpus's own
        // indels.vcf cannot show that: its alleles do not match the reference, so nothing moves and
        // an array over it measures the traversal rather than the alignment.
        //
        // Five records, and each is a different branch: a deletion that walks, an insertion that
        // walks, a second deletion close behind the first so that the distance to the record
        // already written is what bounds it, a deletion longer than the default
        // `--max-indel-length` which is written untouched and still bounds the next, and a SNV,
        // which the alignment returns before it reads a base.
        final StringBuilder shiftable = new StringBuilder();
        shiftable.append("##fileformat=VCFv4.2\n")
                .append("##contig=<ID=chr1,length=100000>\n")
                .append("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n")
                .append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n");
        shiftable.append(shiftableRecord(2005, referenceBases(2005, 5), referenceBases(2005, 1)));
        shiftable.append(shiftableRecord(2020, referenceBases(2020, 1),
                referenceBases(2020, 1) + referenceBases(2021, 4)));
        shiftable.append(shiftableRecord(2024, referenceBases(2024, 5), referenceBases(2024, 1)));
        shiftable.append(shiftableRecord(5000, referenceBases(5000, 301), referenceBases(5000, 1)));
        shiftable.append(shiftableRecord(6000, referenceBases(6000, 1),
                referenceBases(6000, 1).equals("A") ? "C" : "A"));
        final Path shifts = dir.resolve("shiftable.vcf");
        Files.writeString(shifts, shiftable.toString(), StandardCharsets.UTF_8);
        htsjdk.tribble.index.IndexFactory.createDynamicIndex(
                        shifts, new htsjdk.variant.vcf.VCFCodec(),
                        htsjdk.tribble.index.IndexFactory.IndexBalanceApproach.FOR_SEEK_TIME)
                .write(dir.resolve("shiftable.vcf.idx"));
        // The pair `Concordance` walks: a truth callset and an evaluation of it, arranged so that
        // every one of the five concordance states happens once.
        //
        //   chr1:1001  called and agreeing                       true positive
        //   chr1:2001  called with another alternate             false positive AND false negative
        //   chr1:3001  called at a truth locus and FILTERED      filtered false negative
        //   chr1:4001  in truth and not called at all            false negative
        //   chr1:5001  called nowhere near truth and FILTERED    filtered true negative
        //   chr1:6001  called nowhere near truth, unfiltered     false positive
        //
        // The filtered true negative carries TWO filters, so neither of them is unique to it: the
        // filter-analysis table counts uniqueness per RECORD, not per filter.
        final String truthBody =
                concordanceRecord(1001, "A", "C", ".")
                        + concordanceRecord(2001, "A", "ACGT", ".")
                        + concordanceRecord(3001, "A", "C", ".")
                        + concordanceRecord(4001, "A", "C", ".");
        final String evalBody =
                concordanceRecord(1001, "A", "C", "PASS")
                        + concordanceRecord(2001, "A", "AG", "PASS")
                        + concordanceRecord(3001, "A", "C", "LOW_QUAL")
                        + concordanceRecord(5001, "A", "C", "ARTIFACT;LOW_QUAL")
                        + concordanceRecord(6001, "A", "C", "PASS");
        final String vcfHeader = "##fileformat=VCFv4.2\n"
                + "##contig=<ID=chr1,length=100000>\n"
                + "##FILTER=<ID=LOW_QUAL,Description=\"Low quality\">\n"
                + "##FILTER=<ID=ARTIFACT,Description=\"Artifact\">\n"
                + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n";
        for (final String[] pair : new String[][] {{"truth.vcf", truthBody}, {"calls.vcf", evalBody}}) {
            final Path path = dir.resolve(pair[0]);
            Files.writeString(path, vcfHeader + pair[1], StandardCharsets.UTF_8);
            htsjdk.tribble.index.IndexFactory.createDynamicIndex(
                            path, new htsjdk.variant.vcf.VCFCodec(),
                            htsjdk.tribble.index.IndexFactory.IndexBalanceApproach.FOR_SEEK_TIME)
                    .write(dir.resolve(pair[0] + ".idx"));
        }
        // The discovery callset `ValidateBasicSomaticShortMutations` validates, written against
        // `tumor_normal.bam`: the calls are at the two sites that BAM carries an alternate at, and
        // the genotype carries the AD the validator needs. A call with no AD is SKIPPED, which is a
        // judgment of its own and the only one a callset without depths can produce.
        Files.writeString(dir.resolve("somatic.vcf"),
                "##fileformat=VCFv4.2\n"
                        + "##contig=<ID=chr1,length=100000>\n"
                        + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                        + "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n"
                        + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ttumor\n"
                        + "chr1\t101\t.\tA\tC\t50\tPASS\t.\tGT:AD\t0/1:4,2\n"
                        + "chr1\t121\t.\tA\tG\t50\tPASS\t.\tGT:AD\t0/1:5,1\n"
                        + "chr1\t141\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\n",
                StandardCharsets.UTF_8);
        htsjdk.tribble.index.IndexFactory.createDynamicIndex(
                        dir.resolve("somatic.vcf"), new htsjdk.variant.vcf.VCFCodec(),
                        htsjdk.tribble.index.IndexFactory.IndexBalanceApproach.FOR_SEEK_TIME)
                .write(dir.resolve("somatic.vcf.idx"));
        final Path indexed = dir.resolve("indexed.vcf");
        Files.writeString(indexed, vcf(), StandardCharsets.UTF_8);
        htsjdk.tribble.index.IndexFactory.createDynamicIndex(
                        indexed, new htsjdk.variant.vcf.VCFCodec(),
                        htsjdk.tribble.index.IndexFactory.IndexBalanceApproach.FOR_SEEK_TIME)
                .write(dir.resolve("indexed.vcf.idx"));
        // A reference, with the .fai and .dict beside it that GATK requires: the writer names all
        // three, so the naming is htsjdk's rather than this harness's.
        try (final htsjdk.samtools.reference.FastaReferenceWriter reference =
                     new htsjdk.samtools.reference.FastaReferenceWriterBuilder()
                             .setFastaFile(dir.resolve("reference.fasta"))
                             .setMakeFaiOutput(true)
                             .setMakeDictOutput(true)
                             .build()) {
            final StringBuilder bases = new StringBuilder();
            for (int i = 0; i < 100000; i++) {
                bases.append("ACGT".charAt(i % 4));
            }
            reference.startSequence("chr1").appendBases(bases.toString());
        }
        // A second reference on a contig the corpus does not carry, so `--reference` has a value
        // that agrees with the reads and a value that does not.
        try (final htsjdk.samtools.reference.FastaReferenceWriter other =
                     new htsjdk.samtools.reference.FastaReferenceWriterBuilder()
                             .setFastaFile(dir.resolve("other.fasta"))
                             .setMakeFaiOutput(true)
                             .setMakeDictOutput(true)
                             .build()) {
            final StringBuilder bases = new StringBuilder();
            for (int i = 0; i < 1000; i++) {
                bases.append("ACGT".charAt(i % 4));
            }
            other.startSequence("chrOther").appendBases(bases.toString());
        }
        // The same bases as `other.fasta` under a different contig name. `CompareReferences` keys
        // its table by the sequence's MD5 and not by its name, so this reference and that one land
        // on ONE row carrying two names, which is the DIFFER_IN_SEQUENCE_NAMES answer. Without it
        // every accepted row of that tool's array produced the same table: the pair
        // reference/other has nothing in common, and a reference compared with itself is refused.
        try (final htsjdk.samtools.reference.FastaReferenceWriter renamed =
                     new htsjdk.samtools.reference.FastaReferenceWriterBuilder()
                             .setFastaFile(dir.resolve("renamed.fasta"))
                             .setMakeFaiOutput(true)
                             .setMakeDictOutput(true)
                             .build()) {
            final StringBuilder bases = new StringBuilder();
            for (int i = 0; i < 1000; i++) {
                bases.append("ACGT".charAt(i % 4));
            }
            renamed.startSequence("chrRenamed").appendBases(bases.toString());
        }
        // The reads again, under `reference.fasta`'s own dictionary: the one input in this corpus
        // whose `@SQ` line carries an M5, which is the only way a command line reaches
        // `CheckReferenceCompatibility`'s MD5 path.
        md5Bam(dir.resolve("md5header.bam"), dir.resolve("reference.fasta"));
        md5Bam(dir.resolve("sq_tags.bam"), dir.resolve("reference.fasta"), "file:/work/fixtures/reference.fasta");
        splitCram(dir);
        mutectFixtures(dir);
        givenAllelesFixtures(dir);
        resourceFixtures(dir);
        ploidyRegionFixtures(dir);
        contaminationFixtures(dir);
        germlineFixtures(dir);
        calibrationFixtures(dir);
        geneExpressionFixtures(dir);
        flowFixtures(dir);
        flowCallsFixtures(dir);
        mutectPairedFixtures(dir);
        flowSnvFixtures(dir);
        groundTruthFixtures(dir);
        haplotypeRecallerFixtures(dir);
        // The archives `LearnReadOrientationModel` reads, written by the reference's own
        // `CollectF1R2Counts`: the tumour/normal pair over the random reference, two samples in one
        // archive, and the one-sample F1R2 corpus over the ACGT repeat.
        new org.broadinstitute.hellbender.tools.walkers.readorientation.CollectF1R2Counts().instanceMain(new String[] {
                "--input", dir.resolve("mutect_tn.bam").toString(),
                "--reference", dir.resolve("mutect_ref.fasta").toString(),
                "--output", dir.resolve("f1r2_tn.tar.gz").toString(),
        });
        new org.broadinstitute.hellbender.tools.walkers.readorientation.CollectF1R2Counts().instanceMain(new String[] {
                "--input", dir.resolve("f1r2.bam").toString(),
                "--reference", dir.resolve("reference.fasta").toString(),
                "--output", dir.resolve("f1r2_counts.tar.gz").toString(),
        });
        // FilterMutectCalls' three model inputs over the same reads, each the reference's own: the
        // orientation priors LearnReadOrientationModel fits to the tumour/normal archive, and the
        // contamination table and tumour segmentation CalculateContamination writes from the
        // tumour's pileups at the germline resource's first three sites, every frequency let through
        // (the resource's `AF=.` record further on is a NumberFormatException to GetPileupSummaries).
        // That estimate is 0.0, the default, so a second table says the tumour is a tenth
        // contaminated and the normal, which the filter skips, a fifth.
        new org.broadinstitute.hellbender.tools.walkers.readorientation.LearnReadOrientationModel().instanceMain(new String[] {
                "--input", dir.resolve("f1r2_tn.tar.gz").toString(),
                "--output", dir.resolve("mutect_priors.tar.gz").toString(),
        });
        new org.broadinstitute.hellbender.tools.walkers.contamination.GetPileupSummaries().instanceMain(new String[] {
                "--input", dir.resolve("mutect_t.bam").toString(),
                "--variant", dir.resolve("m2_germline.vcf").toString(),
                "--intervals", "chr1:1-1300",
                "--minimum-population-allele-frequency", "0.0",
                "--maximum-population-allele-frequency", "1.0",
                "--output", dir.resolve("mutect_summaries.table").toString(),
        });
        new org.broadinstitute.hellbender.tools.walkers.contamination.CalculateContamination().instanceMain(new String[] {
                "--input", dir.resolve("mutect_summaries.table").toString(),
                "--tumor-segmentation", dir.resolve("mutect_segments.table").toString(),
                "--output", dir.resolve("mutect_contamination.table").toString(),
        });
        Files.writeString(dir.resolve("mutect_contaminated.table"),
                "sample\tcontamination\terror\ntumor\t0.1\t0.01\nnormal\t0.2\t0.01\n", StandardCharsets.UTF_8);
        // A decimation matrix for `ComposeSTRTableFile`, with a comment line, a blank line and a row
        // that keeps one site in two of every period-one repeat of length three.
        Files.writeString(dir.resolve("decimation.txt"), "# period by repeat\n0\n0 0 0 1 2\n\n0 0 1\n",
                StandardCharsets.UTF_8);

        // Two sequence dictionaries for `--sequence-dictionary`: one that agrees with the corpus's
        // own contig and one that shares nothing with it, so the argument has a row that is
        // accepted and a row that is refused.
        Files.writeString(dir.resolve("matching.dict"),
                "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100000\n", StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("other.dict"),
                "@HD\tVN:1.6\n@SQ\tSN:chrOther\tLN:1000\n", StandardCharsets.UTF_8);
        // A recalibration table, produced by the REFERENCE rather than written here: ApplyBQSR
        // reads one and nothing else in the corpus can make a valid one. BaseRecalibrator is a
        // GATK tool like any other, so it is run the way the array runs a tool.
        final int status = new org.broadinstitute.hellbender.tools.walkers.bqsr.BaseRecalibrator()
                .instanceMain(new String[] {
                        "--input", dir.resolve("reads.bam").toString(),
                        "--reference", dir.resolve("reference.fasta").toString(),
                        // The INDEXED copy: known sites are queried by interval, so an
                        // unindexed VCF is refused before a read is looked at.
                        "--known-sites", dir.resolve("indexed.vcf").toString(),
                        "--output", dir.resolve("recal.table").toString(),
                }) == null ? 1 : 0;
        System.out.println("recalibrator status " + status);
        // A second table over the second BAM, for the same reason `reads2.bam` exists: with one
        // value `--bqsr-recal-file` is held at it and the argument is present rather than covered.
        final int otherStatus =
                new org.broadinstitute.hellbender.tools.walkers.bqsr.BaseRecalibrator()
                        .instanceMain(new String[] {
                                "--input", dir.resolve("reads2.bam").toString(),
                                "--reference", dir.resolve("reference.fasta").toString(),
                                "--known-sites", dir.resolve("indexed.vcf").toString(),
                                "--output", dir.resolve("recal2.table").toString(),
                        }) == null ? 1 : 0;
        System.out.println("second recalibrator status " + otherStatus);
        pileups(dir);
        // The population VCF, indexed: a `FeatureInput` is queried by interval, so an unindexed
        // one is refused before the traversal starts.
        final Path population = dir.resolve("population.vcf");
        Files.writeString(population, populationVcf(), StandardCharsets.UTF_8);
        new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                .instanceMain(new String[] {"-I", population.toString()});
        // The same population VCF with its frequencies moved, indexed like the rest: a feature
        // input is queried by interval, so an unindexed one is refused before the traversal.
        final Path shifted = dir.resolve("shifted.vcf");
        Files.writeString(shifted, shiftedPopulationVcf(), StandardCharsets.UTF_8);
        new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                .instanceMain(new String[] {"-I", shifted.toString()});
        // SelectVariants' pedigree, Mendelian and concordance arguments: a trio on reference.fasta's
        // chr1, its PED, and a comparison track that agrees with it at some sites and not others.
        Files.writeString(dir.resolve("sv_trio.ped"),
                "fam1\tkid\tdad\tmom\t1\t0\nfam1\tdad\t0\t0\t1\t0\nfam1\tmom\t0\t0\t2\t0\n",
                StandardCharsets.UTF_8);
        for (final String[] file : new String[][] {
                // pos, QUAL, dad, kid, mom, kid's GQ
                {"sv_trio.vcf",
                        "101 100 0/0 0/1 0/0 40", // de novo
                        "201 100 0/1 0/1 0/0 40", // inherited
                        "301 30 1/1 0/0 0/0 40", // hom-ref child of a hom-var father
                        "401 100 0/0 0/1 0/0 10", // de novo under a quality threshold
                        "501 100 ./. 1/1 0/0 40", // a no-called parent, which complete trios only never judge
                        "601 100 0/1 1/1 0/1 40", // inherited
                        "701 100 0/0 ./. 0/0 40", // child no-called
                        "801 100 0/0 0/0 0/0 40"},
                {"sv_trio_comp.vcf",
                        "101 100 0/0 0/1 0/0 40", // agrees
                        "201 100 0/1 0/0 0/0 40", // the child disagrees
                        "301 30 1/1 0/0 0/0 40", // agrees
                        "451 100 0/1 0/1 0/1 40", // a site the trio does not have
                        "601 100 0/1 1/1 0/1 40"}}) { // agrees
            final StringBuilder text = new StringBuilder("##fileformat=VCFv4.2\n");
            text.append("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
            text.append("##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n");
            text.append("##contig=<ID=chr1,length=100000>\n");
            text.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tdad\tkid\tmom\n");
            for (int row = 1; row < file.length; row++) {
                final String[] f = file[row].split(" ");
                text.append("chr1\t").append(f[0]).append("\t.\tA\tC\t").append(f[1])
                        .append("\tPASS\t.\tGT:GQ\t").append(f[2]).append(":40\t")
                        .append(f[3]).append(':').append(f[5]).append('\t')
                        .append(f[4]).append(":40\n");
            }
            final Path path = dir.resolve(file[0]);
            Files.writeString(path, text.toString(), StandardCharsets.UTF_8);
            new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                    .instanceMain(new String[] {"-I", path.toString()});
        }

        // CalculateGenotypePosteriors' family priors: the same trio with likelihoods, over the
        // corpus's chr1 like duo.vcf. The sites reach every branch of FamilyLikelihoods: a de novo
        // het the default prior overturns, an inherited het, a hom-ref child with neither GQ nor
        // depth (the "no data" no-call), a no-called child (the trio is left alone), a no-called
        // parent (a pair), a triallelic site (never a family site), a child whose input PP the
        // reference keeps over the one it computes, and a hom-var child of het parents.
        // cgp_trio_haploid.vcf gives the child two PLs, which the family priors refuse.
        for (final String[] file : new String[][] {
                // pos, ALT, dad, kid, mom; each GT:GQ:DP:PL, or with a PP after it
                {"cgp_trio.vcf",
                        "101 C 0/0:30:20:0,30,300 0/1:99:20:200,0,200 0/0:30:20:0,30,300",
                        "201 C 0/1:99:20:250,0,250 0/1:99:20:200,0,200 0/0:40:20:0,40,400",
                        "301 C 0/0:40:20:0,40,400 0/0:0:0:0,0,0 0/0:40:20:0,40,400",
                        "401 C 0/0:40:20:0,40,400 ./.:.:.:. 0/1:99:20:300,0,300",
                        "501 C ./.:.:.:. 1/1:60:20:600,60,0 0/1:99:20:300,0,300",
                        "601 C,G 0/1:99:20:300,0,300,300,300,300 0/2:99:20:300,300,300,0,300,300 0/0:40:20:0,40,400,40,400,400",
                        "701 C 0/1:99:20:300,0,300 0/1:50:20:50,0,500:7,0,40 0/0:40:20:0,40,400",
                        "801 C 0/1:99:20:300,0,300 1/1:30:20:300,30,0 0/1:99:20:300,0,300"},
                {"cgp_trio_haploid.vcf",
                        "101 C 0/0:30:20:0,30,300 0:57:19:0,57 0/0:30:20:0,30,300"}}) {
            final StringBuilder text = new StringBuilder("##fileformat=VCFv4.2\n");
            text.append("##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">\n");
            text.append("##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n");
            text.append("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
            text.append("##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Phred-scaled genotype likelihoods\">\n");
            text.append("##FORMAT=<ID=PP,Number=G,Type=Integer,Description=\"Phred-scaled Posterior Genotype Probabilities\">\n");
            text.append("##contig=<ID=chr1,length=100000>\n");
            text.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tdad\tkid\tmom\n");
            for (int row = 1; row < file.length; row++) {
                final String[] f = file[row].split(" ");
                final boolean withPp = f[3].split(":").length == 5;
                text.append("chr1\t").append(f[0]).append("\t.\tA\t").append(f[1])
                        .append("\t100\tPASS\t.\t").append(withPp ? "GT:GQ:DP:PL:PP" : "GT:GQ:DP:PL");
                for (int sample = 2; sample <= 4; sample++) {
                    final String genotype = f[sample];
                    text.append('\t').append(withPp && genotype.split(":").length == 4 ? genotype + ":." : genotype);
                }
                text.append('\n');
            }
            final Path path = dir.resolve(file[0]);
            Files.writeString(path, text.toString(), StandardCharsets.UTF_8);
            new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                    .instanceMain(new String[] {"-I", path.toString()});
        }
        // VariantAnnotator's PossibleDeNovo: va.vcf's three samples as one trio.
        Files.writeString(dir.resolve("va_trio.ped"),
                "vafam\ts1\ts2\ts3\t1\t0\nvafam\ts2\t0\t0\t1\t0\nvafam\ts3\t0\t0\t2\t0\n",
                StandardCharsets.UTF_8);

        // The bins as an interval LIST, which is the only way one `-L` value can name more than
        // one of them. `FilterIntervals` intersects the requested intervals with its inputs' by
        // list equality and then removes a contig's only survivor, so a window naming a single bin
        // always ends with nothing: the file names four, and a second file names two.
        Files.writeString(dir.resolve("bins.interval_list"),
                "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100000\n"
                        + "chr1\t1\t1000\t+\t.\n"
                        + "chr1\t2001\t3000\t+\t.\n"
                        + "chr1\t4001\t5000\t+\t.\n"
                        + "chr1\t6001\t7000\t+\t.\n",
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("bins2.interval_list"),
                "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100000\n"
                        + "chr1\t1\t1000\t+\t.\n"
                        + "chr1\t2001\t3000\t+\t.\n",
                StandardCharsets.UTF_8);

        // The two files `FilterIntervals` reads, produced by the REFERENCE's own tools: the
        // annotated intervals `AnnotateIntervals` writes and the counts `CollectReadCounts` writes.
        // Both need the copy-number interval rule, which is why they carry it here: those tools
        // refuse anything but OVERLAPPING_ONLY.
        new org.broadinstitute.hellbender.tools.copynumber.AnnotateIntervals()
                .instanceMain(new String[] {
                        "--reference", dir.resolve("reference.fasta").toString(),
                        // FOUR windows rather than one: `FilterIntervals` removes a contig's only
                        // surviving interval, so a table of one row filters to none and the run is
                        // then refused for having nothing left.
                        "--intervals", "chr1:1-1000",
                        "--intervals", "chr1:2001-3000",
                        "--intervals", "chr1:4001-5000",
                        "--intervals", "chr1:6001-7000",
                        "--interval-merging-rule", "OVERLAPPING_ONLY",
                        "--output", dir.resolve("annotated.tsv").toString(),
                });
        new org.broadinstitute.hellbender.tools.copynumber.CollectReadCounts()
                .instanceMain(new String[] {
                        "--input", dir.resolve("reads.bam").toString(),
                        "--reference", dir.resolve("reference.fasta").toString(),
                        "--intervals", "chr1:1-1000",
                        "--intervals", "chr1:2001-3000",
                        "--intervals", "chr1:4001-5000",
                        "--intervals", "chr1:6001-7000",
                        "--interval-merging-rule", "OVERLAPPING_ONLY",
                        "--format", "TSV",
                        "--output", dir.resolve("counts.tsv").toString(),
                });
        // The same table under the name the SV codec recognises. `SimpleCountCodec.canDecode` tests
        // for the extension `.counts.tsv`, and a file called exactly `counts.tsv` does not have it:
        // `PrintReadCounts` refuses it for having no suitable codec, which is a name away from the
        // file it was written to read.
        Files.copy(dir.resolve("counts.tsv"), dir.resolve("sv.counts.tsv"),
                java.nio.file.StandardCopyOption.REPLACE_EXISTING);

        // A panel of normals for `CreateReadCountPanelOfNormals`: eight samples over forty bins,
        // written in `SimpleCountCollection`'s TSV layout. The corpus's reads give four windows
        // of two counts or fewer, which leaves the percentile filters nothing to tell apart, so
        // the counts are made here, in integer arithmetic so they are the same on any machine.
        // Each filter has something to take: bin 17 is a low-median bin, bin 5 has two zero
        // samples, sample 7 is zero on every fourth bin, and sample 8 alternates between half
        // and one and a half times its depth. `pon_shifted` moves every start by one, which the
        // tool refuses as intervals that do not match, and `pon_annotated.tsv` is the GC content
        // `--annotated-intervals` corrects by, over the same bins.
        int[] ponDepth = {100, 130, 80, 110, 90, 125, 70, 105};
        String ponDictionary = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100000\n";
        for (int s = 0; s <= ponDepth.length; s++) {
            boolean ponShifted = s == ponDepth.length;
            String sample = ponShifted ? "pon_shifted" : "pon_s" + (s + 1);
            StringBuilder table = new StringBuilder(ponDictionary)
                    .append("@RG\tID:GATKCopyNumber\tSM:").append(sample).append('\n')
                    .append("CONTIG\tSTART\tEND\tCOUNT\n");
            int depthOf = ponShifted ? 0 : s;
            for (int i = 0; i < 40; i++) {
                int base = 200 + (i * 37) % 61 + (i % 7) * 13;
                int wiggle = 100 + (i * 13 + depthOf * 29) % 17 - 8;
                int v = base * ponDepth[depthOf] * wiggle / 10000;
                if (i == 5 && (depthOf == 1 || depthOf == 4)) v = 0;
                if (i == 17) v = v / 40;
                if (depthOf == 6 && i % 4 == 0) v = 0;
                if (depthOf == 7) v = i % 2 == 1 ? v * 16 / 10 : v / 2;
                table.append("chr1\t").append(i * 2000 + (ponShifted ? 2 : 1)).append('\t')
                        .append(i * 2000 + 1000).append('\t').append(v).append('\n');
            }
            Files.writeString(dir.resolve(sample + ".counts.tsv"), table.toString(),
                    StandardCharsets.UTF_8);
        }
        StringBuilder ponAnnotated = new StringBuilder(ponDictionary)
                .append("CONTIG\tSTART\tEND\tGC_CONTENT\n");
        for (int i = 0; i < 40; i++) {
            ponAnnotated.append("chr1\t").append(i * 2000 + 1).append('\t').append(i * 2000 + 1000)
                    .append("\t0.").append(30 + (i * 37) % 40).append('\n');
        }
        Files.writeString(dir.resolve("pon_annotated.tsv"), ponAnnotated.toString(),
                StandardCharsets.UTF_8);

        // The same counts in HDF5, each written by the REFERENCE's own HDF5 writer, so the port reads
        // the layout the HDF5 C library produces rather than its own: `counts.hdf5` by
        // `CollectReadCounts --format HDF5` over the four windows, and each `pon_sN.counts.hdf5` by
        // `SimpleCountCollection.writeHDF5` from its TSV twin.
        new org.broadinstitute.hellbender.tools.copynumber.CollectReadCounts()
                .instanceMain(new String[] {
                        "--input", dir.resolve("reads.bam").toString(),
                        "--reference", dir.resolve("reference.fasta").toString(),
                        "--intervals", "chr1:1-1000",
                        "--intervals", "chr1:2001-3000",
                        "--intervals", "chr1:4001-5000",
                        "--intervals", "chr1:6001-7000",
                        "--interval-merging-rule", "OVERLAPPING_ONLY",
                        "--format", "HDF5",
                        "--output", dir.resolve("counts.hdf5").toString(),
                });
        for (int s = 1; s <= ponDepth.length; s++) {
            org.broadinstitute.hellbender.tools.copynumber.formats.collections.SimpleCountCollection
                    .read(dir.resolve("pon_s" + s + ".counts.tsv").toFile())
                    .writeHDF5(dir.resolve("pon_s" + s + ".counts.hdf5").toFile());
        }
        // Three panels for `DenoiseReadCounts`, each made by the reference's own
        // `CreateReadCountPanelOfNormals` over the eight TSVs: one plain, one that carries the GC
        // content the sample is then corrected by, and one of a single sample, which stores no
        // eigensamples at all.
        String[][] panels = {
            {"pon.hdf5", "8", null},
            {"pon_gc.hdf5", "8", dir.resolve("pon_annotated.tsv").toString()},
            {"pon_one.hdf5", "1", null},
        };
        // The tool is a Spark program, and Spark reads JDK internals this JVM was not opened to, so
        // each panel is built in a child JVM opened the way Spark's own launcher opens it.
        String[] sparkOpens = {"java.lang", "java.lang.invoke", "java.lang.reflect", "java.io",
            "java.net", "java.nio", "java.util", "java.util.concurrent",
            "java.util.concurrent.atomic", "sun.nio.ch", "sun.nio.cs", "sun.security.action",
            "sun.util.calendar"};
        for (String[] panel : panels) {
            List<String> panelArgs = new ArrayList<>();
            panelArgs.add(Paths.get(System.getProperty("java.home"), "bin", "java").toString());
            for (String module : sparkOpens) {
                panelArgs.add("--add-opens=java.base/" + module + "=ALL-UNNAMED");
            }
            panelArgs.add("-cp");
            panelArgs.add(System.getProperty("java.class.path"));
            panelArgs.add("org.broadinstitute.hellbender.Main");
            panelArgs.add("CreateReadCountPanelOfNormals");
            for (int s = 1; s <= Integer.parseInt(panel[1]); s++) {
                panelArgs.add("--input");
                panelArgs.add(dir.resolve("pon_s" + s + ".counts.tsv").toString());
            }
            if (panel[2] != null) {
                panelArgs.add("--annotated-intervals");
                panelArgs.add(panel[2]);
            }
            panelArgs.add("--output");
            panelArgs.add(dir.resolve(panel[0]).toString());
            Process child = new ProcessBuilder(panelArgs).inheritIO().start();
            if (child.waitFor() != 0) {
                throw new IllegalStateException("CreateReadCountPanelOfNormals failed for " + panel[0]);
            }
        }

        // Two depth-evidence files for `CondenseDepthEvidence`, written in the codec's own layout:
        // a header of column names and zero-based half-open bins. The first is a run of ten
        // adjacent hundred-base bins, a one-base gap, two more, and a contig change, so every
        // maximum and minimum in the array cuts it somewhere different. The second has three
        // samples, fifty-base bins, and a count above 2^31, which `Integer.parseUnsignedInt` reads
        // and the merge then sums as a wrapped int.
        final StringBuilder depth = new StringBuilder("#Chr\tStart\tEnd\tsA\tsB\n");
        for (int i = 0; i < 10; i++) {
            depth.append(String.format("chr1\t%d\t%d\t%d\t%d%n", i * 100, (i + 1) * 100, i + 1, 100 - i));
        }
        depth.append("chr1\t1001\t1101\t11\t90\n");
        depth.append("chr1\t1101\t1201\t12\t89\n");
        depth.append("chr2\t1201\t1301\t13\t88\n");
        Files.writeString(dir.resolve("depth.rd.txt"), depth.toString(), StandardCharsets.UTF_8);
        final StringBuilder depth2 = new StringBuilder("#Chr\tStart\tEnd\tzulu\talpha\tmike\n");
        for (int i = 0; i < 16; i++) {
            depth2.append(String.format("chr1\t%d\t%d\t%d\t%d\t%s%n",
                    i * 50, (i + 1) * 50, i, 2 * i, i == 3 ? "3000000000" : Integer.toString(7 * i)));
        }
        depth2.append("chr2\t0\t50\t1\t2\t3\n");
        Files.writeString(dir.resolve("depth2.rd.txt"), depth2.toString(), StandardCharsets.UTF_8);
        // For `PrintSVEvidence`: a third file naming one more sample at three of depth2's bins, so
        // a row that merges the two widens those bins rather than interleaving them; the pair is
        // named by a `.list`, which Barclay expands for a collection argument. A second `.list`
        // names samples for `--sample-names`, one of them twice and one that no file carries. And
        // a dictionary naming both contigs the depth files use, since the corpus's own name one.
        Files.writeString(dir.resolve("depth3.rd.txt"),
                "#Chr\tStart\tEnd\tbravo\n"
                        + "chr1\t0\t50\t101\n"
                        + "chr1\t100\t150\t102\n"
                        + "chr2\t0\t50\t103\n",
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("evidence.list"),
                // The paths the ROWS see: the corpus is written here and read under /work/fixtures.
                "/work/fixtures/depth2.rd.txt\n/work/fixtures/depth3.rd.txt\n",
                StandardCharsets.UTF_8);
        // The same pair with depth2 named twice, which `FeatureManager` keeps as one input.
        Files.writeString(dir.resolve("evidence_twice.list"),
                "/work/fixtures/depth2.rd.txt\n/work/fixtures/depth3.rd.txt\n"
                        + "/work/fixtures/depth2.rd.txt\n",
                StandardCharsets.UTF_8);
        // Read names as a file of them holds them: bare, and with `@` and a mate suffix to come off.
        Files.writeString(dir.resolve("read_names.txt"), "HWI:1:FC:1:1:1:1\n@HWI:1:FC:1:1:3:3/1\n");
        Files.writeString(dir.resolve("read_names2.txt"), "HWI:1:FC:1:1:2:2/2\nnobody\n");
        Files.writeString(dir.resolve("samples.list"), "zulu\nbravo\nnobody\nzulu\n",
                StandardCharsets.UTF_8);
        // `-L` from a GATK interval file whose last line is `unmapped`, the way
        // `reads_data_source_test1_unmapped2.intervals` in GATK's own tests names it.
        Files.writeString(dir.resolve("unmapped.intervals"), "chr1:1-6000\nunmapped\n",
                StandardCharsets.UTF_8);
        // For `SiteDepthtoBAF`: allele depths for two samples at four chr1 sites and one chr2 site,
        // zero-based on disk, and two sites VCFs over the same loci, the second with every ref and
        // alt swapped, so the same depths give each sample the other fraction. Each VCF also holds
        // an indel between two sites, which `BAFSiteIterator` skips, and declares the two contigs
        // `sv.dict` does, since the tool asserts the VCF's dictionary is the walk's. The depths are
        // chosen so each threshold in the array keeps a different set: one site fails the
        // chi-squared test, one has a total under 30, and one has samples far enough apart that a
        // tight --max-std drops the whole locus.
        final String sdA = "chr1\t99\ts1\t10\t12\t0\t0\n"
                + "chr1\t199\ts1\t0\t0\t30\t2\n"
                + "chr1\t299\ts1\t8\t0\t9\t0\n"
                + "chr1\t399\ts1\t0\t40\t0\t35\n"
                + "chr2\t99\ts1\t20\t0\t0\t21\n";
        final String sdB = "chr1\t99\ts2\t14\t9\t0\t0\n"
                + "chr1\t299\ts2\t11\t0\t12\t1\n"
                + "chr1\t399\ts2\t0\t20\t0\t60\n"
                + "chr2\t99\ts2\t30\t0\t0\t25\n";
        Files.writeString(dir.resolve("depth.sd.txt"), sdA, StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("depth2.sd.txt"), sdB, StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sd.list"),
                "/work/fixtures/depth.sd.txt\n/work/fixtures/depth2.sd.txt\n",
                StandardCharsets.UTF_8);
        final String[][] snps = {
                {"chr1", "100", "A", "C"}, {"chr1", "150", "AC", "A"}, {"chr1", "200", "G", "T"},
                {"chr1", "300", "A", "G"}, {"chr1", "400", "C", "T"}, {"chr2", "100", "A", "T"}};
        for (final boolean swapped : new boolean[] {false, true}) {
            final StringBuilder vcf = new StringBuilder("##fileformat=VCFv4.2\n"
                    + "##contig=<ID=chr1,length=100000>\n##contig=<ID=chr2,length=100000>\n"
                    + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
            for (final String[] snp : snps) {
                final boolean swap = swapped && snp[2].length() == 1;
                vcf.append(snp[0]).append('\t').append(snp[1]).append("\t.\t")
                        .append(swap ? snp[3] : snp[2]).append('\t')
                        .append(swap ? snp[2] : snp[3]).append("\t.\t.\t.\n");
            }
            Files.writeString(dir.resolve(swapped ? "baf_sites2.vcf" : "baf_sites.vcf"),
                    vcf.toString(), StandardCharsets.UTF_8);
        }
        Files.writeString(dir.resolve("sv.dict"),
                "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100000\n@SQ\tSN:chr2\tLN:100000\n",
                StandardCharsets.UTF_8);

        // The pileup summaries `CalculateContamination` reads, produced by the REFERENCE's own
        // `GetPileupSummaries` over the corpus. The chain is the point: one tool's output is the
        // other's input, so the second tool is measured on a table the first really writes rather
        // than on one this harness invented. A second table over `reads2.bam` gives
        // `--matched-normal` a value that is not the input.
        for (final String[] pair : new String[][] {
                {"reads.bam", "summaries.table"}, {"reads2.bam", "summaries2.table"}}) {
            new org.broadinstitute.hellbender.tools.walkers.contamination.GetPileupSummaries()
                    .instanceMain(new String[] {
                            "--input", dir.resolve(pair[0]).toString(),
                            "--variant", population.toString(),
                            "--intervals", "chr1:1-60000",
                            "--output", dir.resolve(pair[1]).toString(),
                    });
        }
        // The three Mutect gathers. `GatherPileupSummaries` gets the REFERENCE's own summaries of
        // one sample over three windows: two holding sites and one holding none, named by a
        // `.list` out of order, so the gather has to sort them by their first record and drop the
        // empty one. The population's sites sit below 5000, so the windows split there. A second
        // `.list` adds the first window again under another sample's name, which the gather
        // refuses: the corpus's two BAMs carry the same sample, so the name is rewritten here.
        for (final String[] window : new String[][] {
                {"chr1:2001-60000", "summaries_b.table"}, {"chr1:1-2000", "summaries_a.table"},
                {"chr1:90001-100000", "summaries_empty.table"}}) {
            new org.broadinstitute.hellbender.tools.walkers.contamination.GetPileupSummaries()
                    .instanceMain(new String[] {
                            "--input", dir.resolve("reads.bam").toString(),
                            "--variant", population.toString(),
                            "--intervals", window[0],
                            "--output", dir.resolve(window[1]).toString(),
                    });
        }
        Files.writeString(dir.resolve("pileups.list"),
                "/work/fixtures/summaries_b.table\n/work/fixtures/summaries_empty.table\n"
                        + "/work/fixtures/summaries_a.table\n",
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("summaries_other.table"),
                Files.readString(dir.resolve("summaries_a.table"))
                        .replace("SAMPLE=sample1", "SAMPLE=other"),
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("mixed_pileups.list"),
                "/work/fixtures/summaries_b.table\n/work/fixtures/summaries_other.table\n",
                StandardCharsets.UTF_8);
        // `GatherNormalArtifactData` gets the reference's own tables for each sample of
        // `tumor_normal.bam` taken as the normal, so the two shards hold different records.
        for (final String sample : new String[] {"normal", "tumor"}) {
            new org.broadinstitute.hellbender.tools.walkers.mutect.GetNormalArtifactData()
                    .instanceMain(new String[] {
                            "--input", dir.resolve("tumor_normal.bam").toString(),
                            "--reference", dir.resolve("reference.fasta").toString(),
                            "--normal-sample", sample,
                            "--output", dir.resolve("artifact_" + sample + ".table").toString(),
                    });
        }
        // `tumor` as the normal finds nothing, so its table is a header alone. A third table in the
        // writer's own layout (ints, a double as `Double.toString` writes it, the type's name)
        // gives the gather two shards with records, so their order shows in the output.
        Files.writeString(dir.resolve("artifact_extra.table"),
                "normal_alt\tnormal_dp\ttumor_alt\ttumor_dp\tdownsampling\ttype\n"
                        + "0\t10\t3\t12\t0.5\tSNV\n",
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("artifacts.list"),
                "/work/fixtures/artifact_extra.table\n/work/fixtures/artifact_tumor.table\n"
                        + "/work/fixtures/artifact_normal.table\n",
                StandardCharsets.UTF_8);
        // `MergeMutectStats` reads the two-column table Mutect2 writes. The `.list` names one
        // shard twice, which the tool's `LinkedHashSet` reads once, and the second `.list` adds a
        // shard carrying a statistic the aggregation map does not hold.
        Files.writeString(dir.resolve("a.stats"), "statistic\tvalue\ncallable\t1000.0\n",
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("b.stats"), "statistic\tvalue\ncallable\t2.5E7\n",
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("odd.stats"),
                "statistic\tvalue\ncallable\t3.0\nrejected\t1.0\n", StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("stats.list"),
                "/work/fixtures/a.stats\n/work/fixtures/b.stats\n/work/fixtures/a.stats\n",
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("odd_stats.list"),
                "/work/fixtures/a.stats\n/work/fixtures/odd.stats\n", StandardCharsets.UTF_8);
        // Segment files for the copy-number utilities, which the codec reads only under a `.seg`,
        // `.maf` or `.maf.annotated` name: `regions.tsv` holds the same rows and is refused by
        // its name alone. `regions.seg` is unsorted, overlaps itself in a chain, abuts, and has a
        // chr2 row that a chr1-only dictionary sorts last; `regions2.seg` uses another spelling of
        // the locatable columns and carries comments. `tumour.seg` and `normal.seg` are called
        // segments: the normal amplification shares both breakpoints of one tumour segment within
        // a few bases and reciprocally overlaps another, and its deletion matches nothing.
        final String regions = "CONTIG\tSTART\tEND\tname\tvalue\tCALL\n"
                + "chr1\t300\t400\tc\t1.5\t-\n"
                + "chr1\t1\t100\ta\t0.5\t+\n"
                + "chr1\t50\t150\tb\t0.5\t+\n"
                + "chr1\t120\t200\tb\t0.7\t+\n"
                + "chr1\t401\t500\td\t1.5\t-\n"
                + "chr2\t1\t100\te\t2.0\t0\n";
        Files.writeString(dir.resolve("regions.seg"), regions, StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("regions.tsv"), regions, StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("regions2.seg"),
                "#a note\nChromosome\tStart_Position\tEnd_Position\tname\tCALL\n"
                        + "chr1\t10\t60\tx\t+\n"
                        + "chr1\t61\t90\ty\t+\n"
                        + "chr1\t500\t900\tz\t-\n",
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("annotations.list"), "CALL\nname\n", StandardCharsets.UTF_8);
        // A reference naming both contigs the segment files use, for the tools that require one:
        // under `reference.fasta` alone a file with a chr2 row is refused by the dictionary sort.
        try (final htsjdk.samtools.reference.FastaReferenceWriter both =
                     new htsjdk.samtools.reference.FastaReferenceWriterBuilder()
                             .setFastaFile(dir.resolve("two_contigs.fasta"))
                             .setMakeFaiOutput(true)
                             .setMakeDictOutput(true)
                             .build()) {
            final StringBuilder bases = new StringBuilder();
            for (int i = 0; i < 30000; i++) {
                bases.append("ACGT".charAt(i % 4));
            }
            both.startSequence("chr1").appendBases(bases.toString());
            both.startSequence("chr2").appendBases(bases.toString());
        }
        // The CRAMs `CRAMIssue8768Detector` reads, written against that reference.
        cramIssueFixtures(dir);
        Files.writeString(dir.resolve("tumour.seg"),
                "CONTIG\tSTART\tEND\tCALL\tMEAN\n"
                        + "chr1\t1\t1000\t+\t0.9\n"
                        + "chr1\t1001\t5000\t0\t0.0\n"
                        + "chr1\t5001\t8000\t+\t0.8\n"
                        + "chr1\t8001\t9000\t-\t-0.9\n",
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("normal.seg"),
                "CONTIG\tSTART\tEND\tCALL\n"
                        + "chr1\t5\t995\t+\n"
                        + "chr1\t5200\t8100\t+\n"
                        + "chr1\t20000\t21000\t-\n",
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("normal2.seg"),
                "CONTIG\tSTART\tEND\tCALL\n"
                        + "chr1\t8001\t9000\t-\n",
                StandardCharsets.UTF_8);
        // Tranche shards for `GatherTranches`, in the VQSLOD layout of version 6: two shards at
        // the same four levels, a third with a level the others lack, and one of version 5, which
        // the reader refuses by its version line. A `.list` names the first three, and another
        // names the requested sensitivities, out of order, since the tool sorts them in place.
        final String trancheHeader = "# Variant quality score tranches file\n# Version number 6\n"
                + "requestedVQSLOD,numKnown,numNovel,knownTiTv,novelTiTv,minVQSLod,filterName,model,"
                + "accessibleTruthSites,callsAtTruthSites,truthSensitivity\n";
        Files.writeString(dir.resolve("shard1.tranches"), trancheHeader
                + "4.0000,100,20,2.0000,1.5000,4.0000,VQSRTranche,SNP,1000,500,0.5000\n"
                + "2.0000,200,50,2.1000,1.6000,2.0000,VQSRTranche,SNP,1000,800,0.8000\n"
                + "0.0000,300,90,2.2000,1.7000,0.0000,VQSRTranche,SNP,1000,950,0.9500\n"
                + "-2.0000,400,150,2.3000,1.8000,-2.0000,VQSRTranche,SNP,1000,990,0.9900\n",
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("shard2.tranches"), trancheHeader
                + "4.0000,60,10,1.8000,1.4000,4.0000,VQSRTranche,SNP,1000,450,0.4500\n"
                + "2.0000,130,30,1.9000,1.5000,2.0000,VQSRTranche,SNP,1000,780,0.7800\n"
                + "0.0000,220,70,2.0000,1.6000,0.0000,VQSRTranche,SNP,1000,940,0.9400\n"
                + "-2.0000,330,120,2.1000,1.7000,-2.0000,VQSRTranche,SNP,1000,985,0.9850\n",
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("shard3.tranches"), trancheHeader
                + "4.0000,10,2,2.0000,1.5000,4.0000,VQSRTranche,SNP,1000,400,0.4000\n"
                + "1.0000,90,25,2.0000,1.5000,1.0000,VQSRTranche,SNP,1000,700,0.7000\n",
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("old.tranches"),
                trancheHeader.replace("Version number 6", "Version number 5")
                        + "4.0000,10,2,2.0000,1.5000,4.0000,VQSRTranche,SNP,1000,400,0.4000\n",
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("tranches.list"),
                "/work/fixtures/shard1.tranches\n/work/fixtures/shard2.tranches\n"
                        + "/work/fixtures/shard3.tranches\n",
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("levels.list"), "90.0\n99.0\n95.0\n", StandardCharsets.UTF_8);
        // Mutect2-shaped calls for the mitochondrial filters: `AD` per allele, `AF` per alternate,
        // and the `AS_FilterStatus` a filtered Mutect2 VCF carries, one entry per alternate. Five
        // unfiltered sites sit below the low-heteroplasmy fraction of 0.1, which is past the
        // default allowance of three; one filtered low site does not count; the multi-allelic
        // record has one deep and one shallow alternate, so an allele filter splits it. The
        // second file is the same calls without `AS_FilterStatus`, which the filters' merge
        // refuses the moment anything is filtered.
        final String mtHeader = "##fileformat=VCFv4.2\n"
                + "##FILTER=<ID=PASS,Description=\"All filters passed\">\n"
                + "##FILTER=<ID=weak_evidence,Description=\"Mutation does not meet likelihood threshold\">\n"
                + "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n"
                + "##FORMAT=<ID=AF,Number=A,Type=Float,Description=\"Allele fractions\">\n"
                + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                + "##INFO=<ID=AS_FilterStatus,Number=A,Type=String,Description=\"Filter status for each allele\">\n"
                + "##contig=<ID=chr1,length=100000>\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n";
        final String[][] calls = {
                {"100", "A", "C", "PASS", "SITE", "0/1", "190,10", "0.05"},
                {"200", "C", "G", "PASS", "SITE", "0/1", "180,9", "0.048"},
                {"300", "G", "T", "PASS", "SITE", "0/1", "150,40", "0.21"},
                {"400", "T", "A", "PASS", "SITE", "0/1", "200,8", "0.038"},
                {"500", "A", "G", "weak_evidence", "weak_evidence", "0/1", "300,5", "0.016"},
                {"600", "C", "T", "PASS", "SITE", "0/1", "100,6", "0.057"},
                {"700", "G", "A", "PASS", "SITE", "0/1", "120,7", "0.055"},
                {"800", "T", "C,G", "PASS", "SITE|SITE", "0/1/2", "90,45,4", "0.33,0.03"}};
        final StringBuilder mt = new StringBuilder(mtHeader);
        final StringBuilder mtPlain = new StringBuilder(mtHeader);
        for (final String[] call : calls) {
            final String prefix = "chr1\t" + call[0] + "\t.\t" + call[1] + "\t" + call[2] + "\t.\t" + call[3] + "\t";
            final String sample = "\tGT:AD:AF\t" + call[5] + ":" + call[6] + ":" + call[7] + "\n";
            mt.append(prefix).append("AS_FilterStatus=").append(call[4]).append(sample);
            mtPlain.append(prefix).append(".").append(sample);
        }
        Files.writeString(dir.resolve("mito.vcf"), mt.toString(), StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("mito_plain.vcf"), mtPlain.toString(), StandardCharsets.UTF_8);
        // For `CalculateAverageCombinedAnnotations`: sites as GenomicsDB leaves them, with
        // `RAW_GT_COUNT` (hom-ref, het, hom-var) and two summed annotations. One site's divisor is
        // zero, so it is written through untouched; one carries only one of the sums. The second
        // file drops `RAW_GT_COUNT` from its third site, which the tool refuses where it reaches it.
        final String sumsHeader = "##fileformat=VCFv4.2\n"
                + "##INFO=<ID=MQ_SUM,Number=1,Type=Float,Description=\"Summed mapping quality\">\n"
                + "##INFO=<ID=QD_SUM,Number=1,Type=Float,Description=\"Summed quality by depth\">\n"
                + "##INFO=<ID=RAW_GT_COUNT,Number=3,Type=Integer,Description=\"Genotype counts\">\n"
                + "##contig=<ID=chr1,length=100000>\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        final String[] sumsRows = {
                "chr1\t100\t.\tA\tC\t50\tPASS\tMQ_SUM=180.0;QD_SUM=33.3;RAW_GT_COUNT=4,2,1\n",
                "chr1\t200\t.\tC\tG\t50\tPASS\tMQ_SUM=60.0;QD_SUM=10.0;RAW_GT_COUNT=7,0,0\n",
                "chr1\t300\t.\tG\tT\t50\tPASS\tQD_SUM=7.25;RAW_GT_COUNT=1,3,0\n",
                "chr1\t400\t.\tT\tA\t50\tPASS\tMQ_SUM=240.5;QD_SUM=41.0;RAW_GT_COUNT=0,1,3\n"};
        Files.writeString(dir.resolve("summed.vcf"), sumsHeader + String.join("", sumsRows),
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("summed_missing.vcf"), sumsHeader + sumsRows[0] + sumsRows[1]
                        + sumsRows[2].replace(";RAW_GT_COUNT=1,3,0", "") + sumsRows[3],
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sums.list"), "QD_SUM\nMQ_SUM\nABSENT_SUM\n",
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sums_two.list"), "MQ_SUM\nQD_SUM\n", StandardCharsets.UTF_8);
        // For `FilterVariantTranches`: calls scored in `CNN_2D`, one unscored, one already filtered,
        // two indels, and resources that share their sites. The indel resource spells the deletion
        // at 600 with one more reference base, so the match goes through `isAlleleInList`'s
        // extension of the shorter reference; the second resource file carries the indels only.
        final String cnnHeader = "##fileformat=VCFv4.2\n"
                + "##FILTER=<ID=LowQual,Description=\"Low quality\">\n"
                + "##INFO=<ID=CNN_2D,Number=1,Type=Float,Description=\"2D CNN score\">\n"
                + "##contig=<ID=chr1,length=100000>\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        Files.writeString(dir.resolve("cnn.vcf"), cnnHeader
                + "chr1\t100\t.\tA\tC\t50\t.\tCNN_2D=2.5\n"
                + "chr1\t200\t.\tC\tT\t50\t.\tCNN_2D=-1.0\n"
                + "chr1\t300\t.\tG\tA\t50\tPASS\tCNN_2D=0.5\n"
                + "chr1\t400\t.\tT\tG\t50\t.\tCNN_2D=1.8\n"
                + "chr1\t500\t.\tA\tAT\t50\t.\tCNN_2D=-0.5\n"
                + "chr1\t600\t.\tCTG\tC\t50\t.\tCNN_2D=1.2\n"
                + "chr1\t700\t.\tG\tC\t50\t.\t.\n"
                + "chr1\t800\t.\tT\tC\t50\tLowQual\tCNN_2D=-2.0\n",
                StandardCharsets.UTF_8);
        final String resourceHeader = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100000>\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        Files.writeString(dir.resolve("snp_truth.vcf"), resourceHeader
                + "chr1\t100\t.\tA\tC\t.\t.\t.\n"
                + "chr1\t200\t.\tC\tT\t.\t.\t.\n"
                + "chr1\t300\t.\tG\tA,T\t.\t.\t.\n"
                + "chr1\t400\t.\tT\tG\t.\t.\t.\n"
                + "chr1\t500\t.\tA\tAT\t.\t.\t.\n"
                + "chr1\t800\t.\tT\tA\t.\t.\t.\n",
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("indel_truth.vcf"), resourceHeader
                + "chr1\t500\t.\tA\tAT\t.\t.\t.\n"
                + "chr1\t600\t.\tCTGG\tCG\t.\t.\t.\n",
                StandardCharsets.UTF_8);
        // A resource is queried by interval, which needs an index.
        for (final String truth : new String[] {"snp_truth.vcf", "indel_truth.vcf"}) {
            new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                    .instanceMain(new String[] {"-I", dir.resolve(truth).toString()});
        }
        Files.writeString(dir.resolve("truth.list"),
                "/work/fixtures/snp_truth.vcf\n/work/fixtures/indel_truth.vcf\n",
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("snp_tranches.list"), "99.0\n90.0\n99.0\n",
                StandardCharsets.UTF_8);
        vqsrFixtures(dir);
        variantRecalibratorFixtures(dir);
        filterAlignmentArtifactsFixtures(dir);
        svStratifyFixtures(dir);
        svConcordanceFixtures(dir);
        svClusterFixtures(dir);
        svAnnotateFixtures(dir);
        referenceBlockFixtures(dir);
        combineGvcfsFixtures(dir);
        vcfComparatorFixtures(dir);
        // `FilterFuncotations`: a Funcotated VCF whose records match each filter once (ClinVar,
        // LoF, LMM, an autosomal recessive compound het pair and a hom-var, nothing at all, and a
        // multiallelic site), and the same records under a header with no FUNCOTATION line.
        final String funcotationHeader = "##fileformat=VCFv4.2\n"
                + "##FILTER=<ID=LowQual,Description=\"Low quality\">\n"
                + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                + "##contig=<ID=chr1,length=100000>\n";
        final String funcotationLine = "##INFO=<ID=FUNCOTATION,Number=A,Type=String,Description=\"Functional annotation from the Funcotator tool.  Funcotation fields are: Gencode_19_hugoSymbol|Gencode_19_annotationTranscript|Gencode_19_variantClassification|ClinVar_VCF_CLNSIG|ACMG_recommendation_Disease_Name|ACMGLMMLof_LOF_Mechanism|LMMKnown_LMM_FLAGGED|ExAC_AC_AFR|ExAC_AN_AFR|gnomAD_exome_AF_afr|gnomAD_exome_FILTER\">\n";
        final String funcotationRecords = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
                + "chr1\t100\t.\tA\tG\t50\tPASS\tFUNCOTATION=[GENE1|TX1|MISSENSE|Pathogenic|Cancer|||1|1000|0.001|PASS]\tGT\t0/1\n" + "chr1\t200\t.\tC\tT\t50\tPASS\tFUNCOTATION=[GENE2|TX2|NONSENSE|||YES||0|0|0.0|PASS]#[GENE2|TX2b|INTRON||||||||]\tGT\t0/1\n" + "chr1\t300\t.\tG\tA\t50\tPASS\tFUNCOTATION=[GENE3|TX3|SILENT||||true|5|10|0.5|AC0]\tGT\t0/1\n" + "chr1\t400\t.\tT\tC\t50\tPASS\tFUNCOTATION=[MUTYH|TX4|MISSENSE||||||||]\tGT\t0/1\n" + "chr1\t500\t.\tA\tT\t50\tPASS\tFUNCOTATION=[MUTYH|TX4|MISSENSE||||||||]\tGT\t0/1\n" + "chr1\t600\t.\tG\tC\t50\tPASS\tFUNCOTATION=[ATP7B|TX5|MISSENSE||||||||]\tGT\t1/1\n" + "chr1\t700\t.\tC\tG\t50\tLowQual\tFUNCOTATION=[GENE7|TX7|INTRON||||||||]\tGT\t0/1\n" + "chr1\t800\t.\tA\tC,G\t50\t.\tFUNCOTATION=[GENE8|TX8|NONSENSE|||YES||200|1000|0.2|PASS],[GENE8|TX8|MISSENSE|Likely_pathogenic|Heart|||1|2000|0.0005|PASS]\tGT\t1/2\n";
        Files.writeString(dir.resolve("funcotated.vcf"),
                funcotationHeader + funcotationLine + funcotationRecords, StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("unfuncotated.vcf"),
                funcotationHeader + funcotationRecords, StandardCharsets.UTF_8);
        // `MergeMutect2CallsWithMC3`: an MC3 call set with CENTERS and read counts, and Mutect2 calls
        // at the same sites and others, one filtered, one multiallelic, with and without the
        // `##tumor_sample` line the tool reads its sample from.
        final String mc3Header = "##fileformat=VCFv4.2\n"
                + "##INFO=<ID=CENTERS,Number=.,Type=String,Description=\"Centers\">\n"
                + "##INFO=<ID=NREF,Number=1,Type=Integer,Description=\"Ref count\">\n"
                + "##INFO=<ID=NALT,Number=1,Type=Integer,Description=\"Alt count\">\n"
                + "##contig=<ID=chr1,length=100000>\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        Files.writeString(dir.resolve("mc3.vcf"), mc3Header
                + "chr1\t100\tmc3_tp\tA\tC\t.\tPASS\tCENTERS=MUSE,VARSCAN;NREF=20;NALT=5\n"
                + "chr1\t200\tmc3_fn\tG\tT\t.\tPASS\tCENTERS=MUSE;NREF=30;NALT=3\n"
                + "chr1\t300\tmc3_ffn\tC\tA\t.\t.\tNREF=12;NALT=4\n"
                + "chr1\t400\tmc3_disc\tT\tG\t.\tPASS\tCENTERS=MUSE;NREF=9;NALT=1\n",
                StandardCharsets.UTF_8);
        final String m2Header = "##fileformat=VCFv4.2\n"
                + "##FILTER=<ID=weak_evidence,Description=\"Weak\">\n"
                + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                + "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n"
                + "##contig=<ID=chr1,length=100000>\n";
        final String m2Records = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\tNORMAL\n"
                + "chr1\t100\t.\tA\tC\t.\tPASS\t.\tGT:AD\t0/1:18,6\t0/0:25,0\n"
                + "chr1\t150\t.\tA\tG,T\t.\tPASS\t.\tGT:AD\t0/1:10,4,2\t0/0:20,0,0\n"
                + "chr1\t300\t.\tC\tA\t.\tweak_evidence\t.\tGT:AD\t0/1:11,2\t0/0:15,0\n"
                + "chr1\t350\t.\tG\tC\t.\tweak_evidence\t.\tGT:AD\t0/1:8,1\t0/0:10,0\n"
                + "chr1\t400\t.\tT\tA\t.\tPASS\t.\tGT:AD\t0/1:7,3\t0/0:12,0\n";
        Files.writeString(dir.resolve("m2.vcf"),
                m2Header + "##tumor_sample=TUMOR\n##normal_sample=NORMAL\n" + m2Records,
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("m2_no_tumor.vcf"), m2Header + m2Records, StandardCharsets.UTF_8);
        // `CombineSegmentBreakpoints` takes exactly two segment files and, optionally, two labels, so
        // each value is a .list of two; a third segment file carries a SAM header whose dictionary
        // the tool merges instead of asking for a reference.
        Files.writeString(dir.resolve("csb_header.seg"),
                "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:30000\n@SQ\tSN:chr2\tLN:30000\n"
                + "CONTIG\tSTART\tEND\tCALL\tSEGMENT_MEAN\n"
                + "chr1\t500\t2000\t-\t-0.5\nchr1\t6000\t7000\t+\t0.4\nchr2\t100\t900\t0\t0.0\n",
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("csb_pair.list"),
                "/work/fixtures/tumour.seg\n/work/fixtures/normal.seg\n", StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("csb_pair_header.list"),
                "/work/fixtures/tumour.seg\n/work/fixtures/csb_header.seg\n", StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("csb_labels.list"), "T\nN\n", StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("csb_columns.list"), "CALL\nMEAN\n", StandardCharsets.UTF_8);
        // The sites `ASEReadCounter` reads, with one sample's genotypes, indexed because the
        // walker queries them by locus; and the same file without its index, which it refuses.
        final String aseSites = "##fileformat=VCFv4.2\n"
                + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                + "##contig=<ID=chr1,length=100000>\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n"
                + "chr1\t1001\trs1\tA\tG\t.\t.\t.\tGT\t0/1\n"
                + "chr1\t1102\trs2\tC\tT\t.\t.\t.\tGT\t0/1\n"
                + "chr1\t1203\trs3\tG\tA,T\t.\t.\t.\tGT\t1/2\n"
                + "chr1\t1304\t.\tT\tC\t.\t.\t.\tGT\t1/1\n";
        Files.writeString(dir.resolve("ase_sites.vcf"), aseSites, StandardCharsets.UTF_8);
        new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                .instanceMain(new String[] {"-I", dir.resolve("ase_sites.vcf").toString()});
        Files.writeString(dir.resolve("ase_sites_unindexed.vcf"), aseSites, StandardCharsets.UTF_8);
        // A SAM TEXT donor for ConvertHeaderlessHadoopBamShardToBam, whose header is read by
        // SamReaderFactory rather than the engine. The version is 1.5 because that tool keeps it,
        // and the record after the header is where SAMTextReader stops reading it.
        Files.writeString(dir.resolve("donor.sam"),
                "@HD\tVN:1.5\tSO:queryname\n"
                + "@SQ\tSN:chr1\tLN:100000\n"
                + "@SQ\tSN:chr2\tLN:50000\n"
                + "@RG\tID:donor\tSM:donor\tPL:ILLUMINA\n"
                + "@CO\tdonated header\n"
                + "r1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t####\n"
                + "@CO\tafter the first record, so not header\n",
                StandardCharsets.UTF_8);
        pathSeqTaxonomy(dir);
        modelSegments(dir);
        interpreterTools(dir);
        genomicsDbInputs(dir);
        funcotatorDownloaderFixtures(dir);
        funcotatorFixtures(dir);
        bwaIndexImage(dir);
        structuralVariantDiscovererFixtures(dir);
        System.out.println("wrote " + dir);
        // GenomicsDBImport leaves threads behind that instanceMain, unlike main, does not exit past.
        System.exit(0);
    }

    /**
     * One alignment of an assembled contig, as BWA would write it: the contig bases it covers
     * (1-based, inclusive), where they land, and the record kind (0 primary, 1 supplementary with
     * hard clips, 2 secondary, 3 unmapped). {@code middle} is the cigar of the aligned part along
     * the contig, and {@code score} its AS.
     */
    static final class SvAlignment {
        final String chrom;
        final int start;
        final boolean reverse;
        final int from;
        final int to;
        final int mq;
        final String middle;
        final int kind;
        final int score;

        SvAlignment(final String chrom, final int start, final boolean reverse, final int from,
                    final int to, final int mq, final String middle, final int kind,
                    final int score) {
            this.chrom = chrom;
            this.start = start;
            this.reverse = reverse;
            this.from = from;
            this.to = to;
            this.mq = mq;
            this.middle = middle;
            this.kind = kind;
            this.score = score;
        }

        static SvAlignment of(final String chrom, final int start, final boolean reverse,
                              final int from, final int to, final int mq, final int kind) {
            return new SvAlignment(chrom, start, reverse, from, to, mq, null, kind, to - from + 1);
        }
    }

    static String reverseComplement(final String bases) {
        final byte[] copy = bases.getBytes(StandardCharsets.US_ASCII);
        htsjdk.samtools.util.SequenceUtil.reverseComplement(copy);
        return new String(copy, StandardCharsets.US_ASCII);
    }

    /** The record BWA would write for one alignment of a contig whose sequence is {@code contig}. */
    static SAMRecord svRecord(final SAMFileHeader header, final String name, final String contig,
                              final SvAlignment alignment, final String group) {
        final int length = contig.length();
        final SAMRecord record = new SAMRecord(header);
        record.setReadName(name);
        if (group != null) {
            record.setAttribute("RG", group);
        }
        if (alignment.kind == 3) {
            record.setReadUnmappedFlag(true);
            record.setReadString(contig);
            record.setBaseQualityString("I".repeat(length));
            return record;
        }
        final boolean hard = alignment.kind == 1;
        final htsjdk.samtools.CigarOperator clip =
                hard ? htsjdk.samtools.CigarOperator.H : htsjdk.samtools.CigarOperator.S;
        final int left = alignment.from - 1;
        final int right = length - alignment.to;
        final String middle = alignment.middle != null ? alignment.middle
                : (alignment.to - alignment.from + 1) + "M";
        final List<htsjdk.samtools.CigarElement> along = new ArrayList<>();
        if (left > 0) {
            along.add(new htsjdk.samtools.CigarElement(left, clip));
        }
        along.addAll(htsjdk.samtools.TextCigarCodec.decode(middle).getCigarElements());
        if (right > 0) {
            along.add(new htsjdk.samtools.CigarElement(right, clip));
        }
        String bases = contig;
        if (alignment.reverse) {
            java.util.Collections.reverse(along);
            bases = reverseComplement(contig);
        }
        if (hard) {
            final int recordLeft = alignment.reverse ? right : left;
            final int recordRight = alignment.reverse ? left : right;
            bases = bases.substring(recordLeft, length - recordRight);
        }
        record.setReferenceName(alignment.chrom);
        record.setAlignmentStart(alignment.start);
        record.setCigar(new htsjdk.samtools.Cigar(along));
        record.setReadNegativeStrandFlag(alignment.reverse);
        record.setMappingQuality(alignment.mq);
        record.setSupplementaryAlignmentFlag(hard);
        record.setSecondaryAlignment(alignment.kind == 2);
        record.setReadString(bases);
        record.setBaseQualityString("I".repeat(bases.length()));
        record.setAttribute("NM", 0);
        record.setAttribute("AS", alignment.score);
        return record;
    }

    static void writeSvBam(final Path path, final SAMFileHeader header,
                           final List<SAMRecord> records, final boolean index) {
        final SAMFileWriterFactory factory = new SAMFileWriterFactory().setCreateIndex(index);
        try (final SAMFileWriter writer = factory.makeBAMWriter(header, false, path.toFile())) {
            records.forEach(writer::addAlignment);
        }
    }

    /**
     * What `StructuralVariantDiscoverer` reads. `svd_ref.fasta` is random bases on chr1 (10000,
     * with a 50-base tandem repeat at 3551-3650), chr2 (3000) and chrUn_alt (300), the last being
     * the deleted haplotype of one contig. `svd.bam` is queryname-sorted assembled contigs with
     * their primary, supplementary and secondary lines as BWA writes them: a deletion (twice,
     * from two contigs), an insertion, a tandem duplication, a replacement long enough for a
     * linked DEL and INS, both strand switches, an inter-chromosome and a reference-order-swap
     * breakend pair, a deletion on the reverse strand, one at MQ 25, one inside a single gapped
     * alignment, a tandem contraction, a small duplication with inserted bases, a deletion whose
     * contig maps whole to chrUn_alt, one with a secondary line, an unmapped contig and an
     * insertion whose middle maps at MQ 5. `svd2.bam` is another read group with three contigs and
     * no breakend, which is what the copy-number calls can annotate (a breakend refuses them),
     * `svd_coord.bam` the same coordinate-sorted and indexed, and `svd_norg.bam` the same with no
     * read group.
     */
    static void structuralVariantDiscovererFixtures(final Path dir) throws Exception {
        final java.util.Random random = new java.util.Random(20261001L);
        final StringBuilder first = new StringBuilder();
        for (int i = 0; i < 10000; i++) {
            first.append("ACGT".charAt(random.nextInt(4)));
        }
        for (int i = 0; i < 50; i++) {
            first.setCharAt(3550 + i, first.charAt(3600 + i));
        }
        final StringBuilder second = new StringBuilder();
        for (int i = 0; i < 3000; i++) {
            second.append("ACGT".charAt(random.nextInt(4)));
        }
        final String chr1 = first.toString();
        final String chr2 = second.toString();
        final String alt = chr1.substring(8000, 8150) + chr1.substring(8650, 8800);
        final java.util.Map<String, String> genome = new java.util.LinkedHashMap<>();
        genome.put("chr1", chr1);
        genome.put("chr2", chr2);
        genome.put("chrUn_alt", alt);
        // `svd_other.fasta` is the same genome with chr2 cut to 2900 bases: a dictionary the reads
        // disagree with, and still every base a call in this corpus asks for.
        for (final Object[] fasta : new Object[][] {{"svd_ref.fasta", 3000}, {"svd_other.fasta", 2900}}) {
            try (final htsjdk.samtools.reference.FastaReferenceWriter writer =
                         new htsjdk.samtools.reference.FastaReferenceWriterBuilder()
                                 .setFastaFile(dir.resolve((String) fasta[0]))
                                 .setMakeFaiOutput(true)
                                 .setMakeDictOutput(true)
                                 .build()) {
                for (final java.util.Map.Entry<String, String> contig : genome.entrySet()) {
                    final String bases = contig.getKey().equals("chr2")
                            ? chr2.substring(0, (Integer) fasta[1]) : contig.getValue();
                    writer.addSequence(new htsjdk.samtools.reference.ReferenceSequence(
                            contig.getKey(), 0, bases.getBytes(StandardCharsets.US_ASCII)));
                }
            }
        }
        final java.util.function.BiFunction<String, int[], String> ref =
                (chrom, span) -> genome.get(chrom).substring(span[0] - 1, span[1]);
        final StringBuilder novel = new StringBuilder();
        for (int i = 0; i < 300; i++) {
            novel.append("ACGT".charAt(random.nextInt(4)));
        }
        final String n80 = novel.substring(0, 80);
        final String n60 = novel.substring(80, 140);
        final String n40 = novel.substring(140, 180);

        // name, sequence, alignments
        final List<Object[]> contigs = new ArrayList<>();
        final String del = ref.apply("chr1", new int[] {1001, 1150}) + ref.apply("chr1", new int[] {1651, 1800});
        contigs.add(new Object[] {"ctg01_del", del, new SvAlignment[] {
                SvAlignment.of("chr1", 1001, false, 1, 150, 60, 0),
                SvAlignment.of("chr1", 1651, false, 151, 300, 60, 1)}});
        contigs.add(new Object[] {"ctg01_del_b", del, new SvAlignment[] {
                SvAlignment.of("chr1", 1001, false, 1, 150, 60, 0),
                SvAlignment.of("chr1", 1651, false, 151, 300, 50, 1)}});
        contigs.add(new Object[] {"ctg02_ins",
                ref.apply("chr1", new int[] {2001, 2150}) + n80 + ref.apply("chr1", new int[] {2151, 2300}),
                new SvAlignment[] {
                        SvAlignment.of("chr1", 2001, false, 1, 150, 60, 0),
                        SvAlignment.of("chr1", 2151, false, 231, 380, 60, 1)}});
        contigs.add(new Object[] {"ctg03_dup",
                ref.apply("chr1", new int[] {3001, 3200}) + ref.apply("chr1", new int[] {3101, 3300}),
                new SvAlignment[] {
                        SvAlignment.of("chr1", 3001, false, 1, 200, 60, 0),
                        SvAlignment.of("chr1", 3101, false, 201, 400, 60, 1)}});
        contigs.add(new Object[] {"ctg04_rpl",
                ref.apply("chr1", new int[] {4001, 4150}) + n60 + ref.apply("chr1", new int[] {4701, 4850}),
                new SvAlignment[] {
                        SvAlignment.of("chr1", 4001, false, 1, 150, 60, 0),
                        SvAlignment.of("chr1", 4701, false, 211, 360, 60, 1)}});
        contigs.add(new Object[] {"ctg05_inv55",
                ref.apply("chr1", new int[] {5001, 5150})
                        + reverseComplement(ref.apply("chr1", new int[] {5401, 5550})),
                new SvAlignment[] {
                        SvAlignment.of("chr1", 5001, false, 1, 150, 60, 0),
                        SvAlignment.of("chr1", 5401, true, 151, 300, 60, 1)}});
        contigs.add(new Object[] {"ctg06_inter",
                ref.apply("chr1", new int[] {6001, 6150}) + ref.apply("chr2", new int[] {1001, 1150}),
                new SvAlignment[] {
                        SvAlignment.of("chr1", 6001, false, 1, 150, 60, 0),
                        SvAlignment.of("chr2", 1001, false, 151, 300, 60, 1)}});
        contigs.add(new Object[] {"ctg07_revdel",
                reverseComplement(ref.apply("chr1", new int[] {7351, 7500}))
                        + reverseComplement(ref.apply("chr1", new int[] {7001, 7150})),
                new SvAlignment[] {
                        SvAlignment.of("chr1", 7351, true, 1, 150, 60, 0),
                        SvAlignment.of("chr1", 7001, true, 151, 300, 60, 1)}});
        contigs.add(new Object[] {"ctg08_lowmq",
                ref.apply("chr1", new int[] {500, 649}) + ref.apply("chr1", new int[] {850, 999}),
                new SvAlignment[] {
                        SvAlignment.of("chr1", 500, false, 1, 150, 25, 0),
                        SvAlignment.of("chr1", 850, false, 151, 300, 25, 1)}});
        contigs.add(new Object[] {"ctg09_gapped",
                ref.apply("chr1", new int[] {9001, 9150}) + ref.apply("chr1", new int[] {9351, 9500}),
                new SvAlignment[] {
                        new SvAlignment("chr1", 9001, false, 1, 300, 60, "150M200D150M", 0, 290)}});
        contigs.add(new Object[] {"ctg10_contraction",
                ref.apply("chr1", new int[] {3401, 3600}) + ref.apply("chr1", new int[] {3651, 3800}),
                new SvAlignment[] {
                        SvAlignment.of("chr1", 3401, false, 1, 200, 60, 0),
                        SvAlignment.of("chr1", 3601, false, 151, 350, 60, 1)}});
        contigs.add(new Object[] {"ctg11_smalldup",
                ref.apply("chr1", new int[] {9601, 9750}) + n40 + ref.apply("chr1", new int[] {9721, 9870}),
                new SvAlignment[] {
                        SvAlignment.of("chr1", 9601, false, 1, 150, 60, 0),
                        SvAlignment.of("chr1", 9721, false, 191, 340, 60, 1)}});
        contigs.add(new Object[] {"ctg12_noncanon", alt, new SvAlignment[] {
                SvAlignment.of("chrUn_alt", 1, false, 1, 300, 60, 0),
                SvAlignment.of("chr1", 8001, false, 1, 150, 60, 1),
                SvAlignment.of("chr1", 8651, false, 151, 300, 60, 1)}});
        contigs.add(new Object[] {"ctg13_swap",
                ref.apply("chr1", new int[] {2601, 2750}) + ref.apply("chr1", new int[] {2401, 2550}),
                new SvAlignment[] {
                        SvAlignment.of("chr1", 2601, false, 1, 150, 60, 0),
                        SvAlignment.of("chr1", 2401, false, 151, 300, 60, 1)}});
        contigs.add(new Object[] {"ctg14_inv33",
                reverseComplement(ref.apply("chr1", new int[] {5801, 5950}))
                        + ref.apply("chr1", new int[] {5601, 5750}),
                new SvAlignment[] {
                        SvAlignment.of("chr1", 5801, true, 1, 150, 60, 0),
                        SvAlignment.of("chr1", 5601, false, 151, 300, 60, 1)}});
        contigs.add(new Object[] {"ctg15_secondary",
                ref.apply("chr2", new int[] {2001, 2150}) + ref.apply("chr2", new int[] {2401, 2550}),
                new SvAlignment[] {
                        SvAlignment.of("chr2", 2001, false, 1, 150, 60, 0),
                        SvAlignment.of("chr2", 2401, false, 151, 300, 60, 1),
                        SvAlignment.of("chr2", 101, false, 1, 150, 60, 2)}});
        contigs.add(new Object[] {"ctg16_unmapped", novel.substring(0, 300), new SvAlignment[] {
                SvAlignment.of("chr1", 0, false, 1, 300, 0, 3)}});
        contigs.add(new Object[] {"ctg17_insmap",
                ref.apply("chr2", new int[] {1201, 1350}) + ref.apply("chr1", new int[] {51, 200})
                        + ref.apply("chr2", new int[] {1351, 1500}),
                new SvAlignment[] {
                        SvAlignment.of("chr2", 1201, false, 1, 150, 60, 0),
                        SvAlignment.of("chr1", 51, false, 151, 300, 5, 1),
                        SvAlignment.of("chr2", 1351, false, 301, 450, 60, 1)}});
        final List<Object[]> others = new ArrayList<>();
        others.add(contigs.get(0));
        others.add(contigs.get(3));
        others.add(new Object[] {"ctg20_del2",
                ref.apply("chr2", new int[] {2601, 2750}) + ref.apply("chr2", new int[] {2851, 3000}),
                new SvAlignment[] {
                        SvAlignment.of("chr2", 2601, false, 1, 150, 60, 0),
                        SvAlignment.of("chr2", 2851, false, 151, 300, 60, 1)}});

        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        for (final java.util.Map.Entry<String, String> contig : genome.entrySet()) {
            dictionary.addSequence(new SAMSequenceRecord(contig.getKey(), contig.getValue().length()));
        }
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.queryname);
        final SAMFileHeader bare = header.clone();
        final SAMReadGroupRecord group = new SAMReadGroupRecord("rg1");
        group.setSample("sample1");
        group.setPlatform("ILLUMINA");
        header.addReadGroup(group);
        final SAMFileHeader other = bare.clone();
        final SAMReadGroupRecord otherGroup = new SAMReadGroupRecord("rg2");
        otherGroup.setSample("sample1");
        otherGroup.setPlatform("ILLUMINA");
        other.addReadGroup(otherGroup);
        final java.util.function.BiFunction<SAMFileHeader, List<Object[]>, List<SAMRecord>> records =
                (target, list) -> {
                    final List<SAMRecord> out = new ArrayList<>();
                    final String rg = target.getReadGroups().isEmpty() ? null
                            : target.getReadGroups().get(0).getId();
                    for (final Object[] contig : list) {
                        for (final SvAlignment alignment : (SvAlignment[]) contig[2]) {
                            out.add(svRecord(target, (String) contig[0], (String) contig[1], alignment, rg));
                        }
                    }
                    return out;
                };
        writeSvBam(dir.resolve("svd.bam"), header, records.apply(header, contigs), false);
        writeSvBam(dir.resolve("svd2.bam"), other, records.apply(other, others), false);
        writeSvBam(dir.resolve("svd_norg.bam"), bare, records.apply(bare, others), false);
        final SAMFileHeader coordinate = other.clone();
        coordinate.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        writeSvBam(dir.resolve("svd_coord.bam"), coordinate, records.apply(coordinate, others), true);

        // The external copy-number calls, one sample each, over the reads' own dictionary.
        final StringBuilder cnv = new StringBuilder("##fileformat=VCFv4.2\n");
        cnv.append("##ALT=<ID=DEL,Description=\"Deletion\">\n");
        cnv.append("##ALT=<ID=DUP,Description=\"Duplication\">\n");
        cnv.append("##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n");
        cnv.append("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
        cnv.append("##FORMAT=<ID=CN,Number=1,Type=Integer,Description=\"Copy number\">\n");
        cnv.append("##FORMAT=<ID=CNQ,Number=1,Type=Float,Description=\"Copy number quality\">\n");
        for (final java.util.Map.Entry<String, String> contig : genome.entrySet()) {
            cnv.append("##contig=<ID=").append(contig.getKey()).append(",length=")
                    .append(contig.getValue().length()).append(">\n");
        }
        for (final String sample : new String[] {"sample1", "other"}) {
            final String text = cnv
                    + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + sample + "\n"
                    + "chr1\t1100\tcnv_del1\tN\t<DEL>\t.\tPASS\tEND=1700\tGT:CN:CNQ\t0/1:1:45.5\n"
                    + "chr1\t3050\tcnv_dup1\tN\t<DUP>\t.\tPASS\tEND=3350\tGT:CN:CNQ\t0/1:3:30\n"
                    + "chr1\t4100\tcnv_del2\tN\t<DEL>\t.\tPASS\tEND=4800\tGT:CN:CNQ\t1/1:0:99\n";
            Files.writeString(dir.resolve(sample.equals("sample1") ? "svd_cnv.vcf" : "svd_cnv_other.vcf"),
                    text, StandardCharsets.UTF_8);
        }
        Files.writeString(dir.resolve("svd_noncanonical.txt"), "chrUn_alt\n", StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("svd_noncanonical_other.txt"), "chrUn_missing\nchr9\n",
                StandardCharsets.UTF_8);
    }

    /**
     * The FASTAs `BwaMemIndexImageCreator` is handed. The image is BWA's, built through JNI, and
     * its addresses are masked by `run_array.py`; everything else in it is a function of the FASTA,
     * so the inputs are chosen to reach every part of the layout: two contigs, one with a comment,
     * a run of `N`, an IUPAC code and a lower-case stretch (the `.amb` holes, and the bases BWA
     * replaces with `lrand48`), and a one-contig `.fa` of another length. The refusals are a FASTA
     * with no header line, one that is not there, and a name with neither extension.
     */
    static void bwaIndexImage(final Path dir) throws java.io.IOException {
        final java.util.Random random = new java.util.Random(20260930L);
        final String bases = "ACGT";
        final StringBuilder first = new StringBuilder();
        for (int i = 0; i < 1500; i++) {
            first.append(bases.charAt(random.nextInt(4)));
        }
        first.replace(400, 412, "NNNNNNNNNNNN");
        first.setCharAt(700, 'R');
        final String lower = first.substring(900, 1000).toLowerCase();
        first.replace(900, 1000, lower);
        final StringBuilder second = new StringBuilder();
        for (int i = 0; i < 777; i++) {
            second.append(bases.charAt(random.nextInt(4)));
        }
        final StringBuilder small = new StringBuilder();
        for (int i = 0; i < 230; i++) {
            small.append(bases.charAt(random.nextInt(4)));
        }
        Files.writeString(dir.resolve("bwa_ref.fasta"),
                ">chrA assembled contig\n" + wrapped(first) + ">chrB\n" + wrapped(second),
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("bwa_small.fa"), ">only\n" + wrapped(small),
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("bwa_noheader.fasta"), wrapped(small), StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("bwa_ref.fa.gz"), ">chrA\n" + wrapped(small),
                StandardCharsets.UTF_8);
    }

    static String wrapped(final CharSequence sequence) {
        final StringBuilder text = new StringBuilder();
        for (int at = 0; at < sequence.length(); at += 60) {
            text.append(sequence, at, Math.min(at + 60, sequence.length())).append('\n');
        }
        return text.toString();
    }

    /**
     * The header every `CombineGVCFs` input carries: the lines a HaplotypeCaller GVCF over
     * `mutect_tn.bam` writes, less its command line, its GQ bands and its contig, with the two
     * contigs of `cgv_ref.fasta` in their place.
     */
    static final String COMBINE_GVCFS_HEADER = "##fileformat=VCFv4.2\n"
            + "##ALT=<ID=NON_REF,Description=\"Represents any possible alternative allele not already represented at this location by REF and ALT\">\n"
            + "##FILTER=<ID=LowQual,Description=\"Low quality\">\n"
            + "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths for the ref and alt alleles in the order listed\">\n"
            + "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth (reads with MQ=255 or with bad mates are filtered)\">\n"
            + "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">\n"
            + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
            + "##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"Minimum DP observed within the GVCF block\">\n"
            + "##FORMAT=<ID=PGT,Number=1,Type=String,Description=\"Physical phasing haplotype information, describing how the alternate alleles are phased in relation to one another; will always be heterozygous and is not intended to describe called alleles\">\n"
            + "##FORMAT=<ID=PID,Number=1,Type=String,Description=\"Physical phasing ID information, where each unique ID within a given sample (but not across samples) connects records within a phasing group\">\n"
            + "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Normalized, Phred-scaled likelihoods for genotypes as defined in the VCF specification\">\n"
            + "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phasing set (typically the position of the first variant in the set)\">\n"
            + "##FORMAT=<ID=SB,Number=4,Type=Integer,Description=\"Per-sample component statistics which comprise the Fisher's Exact Test to detect strand bias.\">\n"
            + "##INFO=<ID=AS_InbreedingCoeff,Number=A,Type=Float,Description=\"Allele-specific inbreeding coefficient as estimated from the genotype likelihoods per-sample when compared against the Hardy-Weinberg expectation\">\n"
            + "##INFO=<ID=AS_QD,Number=A,Type=Float,Description=\"Allele-specific Variant Confidence/Quality by Depth\">\n"
            + "##INFO=<ID=AS_RAW_BaseQRankSum,Number=1,Type=String,Description=\"raw data for allele specific rank sum test of base qualities\">\n"
            + "##INFO=<ID=AS_RAW_MQ,Number=1,Type=String,Description=\"Allele-specfic raw data for RMS Mapping Quality\">\n"
            + "##INFO=<ID=AS_RAW_MQRankSum,Number=1,Type=String,Description=\"Allele-specfic raw data for Mapping Quality Rank Sum\">\n"
            + "##INFO=<ID=AS_RAW_ReadPosRankSum,Number=1,Type=String,Description=\"allele specific raw data for rank sum test of read position bias\">\n"
            + "##INFO=<ID=AS_SB_TABLE,Number=1,Type=String,Description=\"Allele-specific forward/reverse read counts for strand bias tests. Includes the reference and alleles separated by |.\">\n"
            + "##INFO=<ID=BaseQRankSum,Number=1,Type=Float,Description=\"Z-score from Wilcoxon rank sum test of Alt Vs. Ref base qualities\">\n"
            + "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth; some reads may have been filtered\">\n"
            + "##INFO=<ID=END,Number=1,Type=Integer,Description=\"Stop position of the interval\">\n"
            + "##INFO=<ID=ExcessHet,Number=1,Type=Float,Description=\"Phred-scaled p-value for exact test of excess heterozygosity\">\n"
            + "##INFO=<ID=InbreedingCoeff,Number=1,Type=Float,Description=\"Inbreeding coefficient as estimated from the genotype likelihoods per-sample when compared against the Hardy-Weinberg expectation\">\n"
            + "##INFO=<ID=MLEAC,Number=A,Type=Integer,Description=\"Maximum likelihood expectation (MLE) for the allele counts (not necessarily the same as the AC), for each ALT allele, in the same order as listed\">\n"
            + "##INFO=<ID=MLEAF,Number=A,Type=Float,Description=\"Maximum likelihood expectation (MLE) for the allele frequency (not necessarily the same as the AF), for each ALT allele, in the same order as listed\">\n"
            + "##INFO=<ID=MQRankSum,Number=1,Type=Float,Description=\"Z-score From Wilcoxon rank sum test of Alt vs. Ref read mapping qualities\">\n"
            + "##INFO=<ID=RAW_MQandDP,Number=2,Type=Integer,Description=\"Raw data (sum of squared MQ and total depth) for improved RMS Mapping Quality calculation. Incompatible with deprecated RAW_MQ formulation.\">\n"
            + "##INFO=<ID=ReadPosRankSum,Number=1,Type=Float,Description=\"Z-score from Wilcoxon rank sum test of Alt vs. Ref read position bias\">\n"
            + "##contig=<ID=chr1,length=3000>\n"
            + "##contig=<ID=chr2,length=500>\n";

    /** The FORMAT of a diploid variant site, and of one HaplotypeCaller phased with its neighbour. */
    static final String CG_FORMAT = "GT:AD:DP:GQ:PL:SB";
    static final String CG_PHASED_FORMAT = "GT:AD:DP:GQ:PGT:PID:PL:PS:SB";

    /**
     * What `CombineGVCFs` merges: GVCFs over a two-contig reference, whose reference blocks and
     * variant sites overlap in every way the merger tells apart, and two inputs it refuses.
     *
     * `cgv_ref.fasta` is `mutect_ref.fasta`'s chr1 (the same seeded draws) and a fixed 500-base chr2,
     * so the REF of every block is a real base and the merger's reference checks pass. `cg_a` is a
     * diploid sample with a known deletion at chr1:100, a multiallelic SNP at 140, a phased pair at
     * 210 and 211 (PGT, PID and PS), a zero-depth block at 250 and a hom-var SNP on chr2. `cg_b` cuts
     * the same stretch into other blocks at other GQs: a block runs into `cg_a`'s deletion, a known SNP
     * at 102 sits under it (a spanning deletion), an insertion at 140 meets `cg_a`'s two SNPs, and one
     * block covers all of chr2. `cg_c` is HAPLOID, with a longer deletion at 100 that outlasts the
     * others and a SNP at 210 against `cg_a`'s phased one, so the merged sites mix ploidies. All three
     * carry the allele-specific raw annotations, so the default annotation groups and `-G
     * AS_StandardAnnotation` each have something to combine. `cg_mnp` holds an MNP, which `apply`
     * refuses, and `cg_nonref` a variant with no `<NON_REF>`, which the merger refuses. Each file is
     * indexed: a variant walker refuses `--intervals` over an input with no random access. The
     * `.list` files group them into the sets one row merges, and `cg_dbsnp.vcf` is the `--dbsnp`.
     */
    static void combineGvcfsFixtures(final Path dir) throws Exception {
        final java.util.Random random = new java.util.Random(20260923L);
        final StringBuilder first = new StringBuilder();
        for (int i = 0; i < 3000; i++) {
            first.append("ACGT".charAt(random.nextInt(4)));
        }
        final String chr1 = first.toString();
        final String chr2 = "GCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCGCTTAAGGGTTAAGTAAGTGTGATGCATACGCCTTTACTTG"
                + "CTGTGTCCACCCCATCGGACTGGCATTTTTATTACACTCAGAAACAGAACTCGGGTAATTTTGACAGGTCACGCAGAGGCGCGCCCTCCTGAAGTGCGTG"
                + "GACACTCGCTATGAATCTCTGATTTACCCACTCTGCCAAACTCCAGCGCGGTCAGTTCCATCACCCTAAGTAACCGAATAATGCGTTCGCTCTATTGACT"
                + "ACGACGCGCTCATTCCCTTGTCGGAGAGTTATGGAACAAGGACGCTGTCTGAGACTAGAAGACAGATAGTGCACACGACCGGCGTCGGAGAAACTCTATT"
                + "TGCCGCCTGACAAGTCAATGCGATCCGTAGGGGCAGCGCAGTATGCCAAGACTATAGGCACTGTCGCATCACAAACGATTAACTGATAAATGAGCCCTTT";
        try (final htsjdk.samtools.reference.FastaReferenceWriter reference =
                     new htsjdk.samtools.reference.FastaReferenceWriterBuilder()
                             .setFastaFile(dir.resolve("cgv_ref.fasta"))
                             .setMakeFaiOutput(true)
                             .setMakeDictOutput(true)
                             .build()) {
            reference.startSequence("chr1").appendBases(chr1);
            reference.startSequence("chr2").appendBases(chr2);
        }
        // `VariantEval --ancestral-alignments`: chr1 with every third base swapped for its transition
        // partner, so an ancestral allele is sometimes the reference and sometimes not, and chr2 in
        // lower case, which the evaluators upper-case before comparing.
        try (final htsjdk.samtools.reference.FastaReferenceWriter ancestral =
                     new htsjdk.samtools.reference.FastaReferenceWriterBuilder()
                             .setFastaFile(dir.resolve("ve_ancestral.fasta"))
                             .setMakeFaiOutput(true)
                             .setMakeDictOutput(true)
                             .build()) {
            final StringBuilder swapped = new StringBuilder(chr1);
            for (int i = 0; i < swapped.length(); i += 3) {
                swapped.setCharAt(i, "GTAC".charAt("ACGT".indexOf(swapped.charAt(i))));
            }
            ancestral.startSequence("chr1").appendBases(swapped.toString());
            ancestral.startSequence("chr2").appendBases(chr2.toLowerCase());
        }
        final java.util.Map<String, String> bases = java.util.Map.of("chr1", chr1, "chr2", chr2);
        // chr2:21 is a hom-var SNP to whichever base the reference does not hold there.
        final String chr2Ref = chr2.substring(20, 21);
        final String[][] files = {
                {"cg_a.g.vcf", "sA",
                        cgBlock(bases, "chr1", 90, 99, 45),
                        cgVariant("chr1", 100, "rs100", "GGC", "G", "120.5", CG_FORMAT,
                                "0/1:11,10,0:21:99:230,0,260,263,290,553:6,5,5,5"),
                        cgBlock(bases, "chr1", 103, 139, 45),
                        cgVariant("chr1", 140, ".", "G", "A,C", "120.5", CG_FORMAT,
                                "1/2:1,9,8,0:21:99:400,300,290,310,0,320,420,330,340,600:6,5,5,5"),
                        cgBlock(bases, "chr1", 141, 209, 45),
                        cgVariant("chr1", 210, ".", "T", "C", "120.5", CG_PHASED_FORMAT,
                                "0|1:10,11,0:21:99:0|1:210_T_C:250,0,240,280,270,550:210:6,5,5,5"),
                        cgVariant("chr1", 211, ".", "C", "A", "120.5", CG_PHASED_FORMAT,
                                "0|1:10,11,0:21:99:0|1:210_T_C:250,0,240,280,270,550:210:6,5,5,5"),
                        cgBlock(bases, "chr1", 212, 249, 45),
                        cgBlock(bases, "chr1", 250, 260, "0/0:0:0:0:0,0,0"),
                        cgBlock(bases, "chr1", 261, 300, 45),
                        cgBlock(bases, "chr2", 1, 20, 45),
                        cgVariant("chr2", 21, ".", chr2Ref, chr2Ref.equals("T") ? "A" : "T", "600.3",
                                CG_FORMAT, "1/1:0,20,0:21:99:600,60,0,600,60,600:6,5,5,5"),
                        cgBlock(bases, "chr2", 22, 60, 45)},
                {"cg_b.g.vcf", "sB",
                        cgBlock(bases, "chr1", 90, 101, 30),
                        cgVariant("chr1", 102, "rs102", "C", "T", "120.5", CG_FORMAT,
                                "0/1:12,9,0:21:99:200,0,280,236,307,543:6,5,5,5"),
                        cgBlock(bases, "chr1", 103, 139, 30),
                        cgVariant("chr1", 140, ".", "G", "GA", "120.5", CG_FORMAT,
                                "0/1:12,8,0:21:99:180,0,300,216,324,540:6,5,5,5"),
                        cgBlock(bases, "chr1", 141, 249, 33),
                        cgBlock(bases, "chr1", 250, 300, "0/0:0:0:0:0,0,0"),
                        cgBlock(bases, "chr2", 1, 60, 25)},
                {"cg_c.g.vcf", "sC",
                        cgBlock(bases, "chr1", 90, 99, "0:20:90:20:0,90"),
                        "chr1\t100\t.\tGGCT\tG,<NON_REF>\t300.2\t.\tDP=9;ExcessHet=3.0103;MLEAC=1,0;"
                                + "MLEAF=1.00,0.00;RAW_MQandDP=32400,9;BaseQRankSum=0.842\t"
                                + "GT:AD:DP:GQ:PL\t1:0,8,0:8:99:300,0,320",
                        cgBlock(bases, "chr1", 104, 209, "0:20:90:20:0,90"),
                        "chr1\t210\t.\tT\tC,<NON_REF>\t250.1\t.\tDP=12;ExcessHet=3.0103;MLEAC=1,0;"
                                + "MLEAF=1.00,0.00;RAW_MQandDP=43200,12;BaseQRankSum=-1.1\t"
                                + "GT:AD:DP:GQ:PL\t1:0,12,0:12:99:260,0,270",
                        cgBlock(bases, "chr1", 211, 300, "0:20:90:20:0,90")},
                {"cg_mnp.g.vcf", "sD",
                        cgBlock(bases, "chr1", 90, 99, 45),
                        "chr1\t100\t.\tGG\tTT,<NON_REF>\t50\t.\tDP=5\tGT:AD:DP:GQ:PL\t"
                                + "0/1:3,2,0:5:50:50,0,60,60,70,130",
                        cgBlock(bases, "chr1", 102, 120, 45)},
                {"cg_nonref.g.vcf", "sE",
                        cgBlock(bases, "chr1", 90, 99, 45),
                        "chr1\t100\t.\tG\tA\t50\t.\tDP=5\tGT:AD:DP:GQ:PL\t0/1:3,2:5:50:50,0,60",
                        cgBlock(bases, "chr1", 101, 120, 45)},
        };
        for (final String[] file : files) {
            final StringBuilder text = new StringBuilder(COMBINE_GVCFS_HEADER)
                    .append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t")
                    .append(file[1]).append('\n');
            for (int i = 2; i < file.length; i++) {
                text.append(file[i]).append('\n');
            }
            Files.writeString(dir.resolve(file[0]), text.toString(), StandardCharsets.UTF_8);
            new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                    .instanceMain(new String[] {"-I", dir.resolve(file[0]).toString()});
        }
        // `--variant` is a collection, and a covering array gives each argument one value per row,
        // so the inputs a row merges together are one `.list` value: the three that merge, and
        // `cg_a` beside each of the two the tool refuses.
        for (final String[] list : new String[][] {
                {"cg_abc.list", "cg_a", "cg_b", "cg_c"},
                {"cg_ab.list", "cg_a", "cg_b"},
                {"cg_bc.list", "cg_b", "cg_c"},
                {"cg_mnp_pair.list", "cg_a", "cg_mnp"},
                {"cg_nonref_pair.list", "cg_a", "cg_nonref"}}) {
            final StringBuilder paths = new StringBuilder();
            for (int i = 1; i < list.length; i++) {
                paths.append("/work/fixtures/").append(list[i]).append(".g.vcf\n");
            }
            Files.writeString(dir.resolve(list[0]), paths.toString(), StandardCharsets.UTF_8);
        }
        // A dbSNP over the same reference, at sites the inputs call and one they do not. The
        // merger never reads its records; what it changes is the header, which gains the DB line.
        // Indexed, because a feature input is queried by interval under `--intervals`.
        Files.writeString(dir.resolve("cg_dbsnp.vcf"), "##fileformat=VCFv4.2\n"
                + "##contig=<ID=chr1,length=3000>\n"
                + "##contig=<ID=chr2,length=500>\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                + "chr1\t102\trs9102\tC\tT\t.\t.\t.\n"
                + "chr1\t140\trs9140\tG\tA\t.\t.\t.\n"
                + "chr1\t500\trs9500\t" + chr1.charAt(499) + "\t" + (chr1.charAt(499) == 'A' ? "C" : "A")
                + "\t.\t.\t.\n"
                + "chr2\t21\trs9021\t" + chr2Ref + "\t" + (chr2Ref.equals("T") ? "A" : "T")
                + "\t.\t.\t.\n",
                StandardCharsets.UTF_8);
        new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                .instanceMain(new String[] {"-I", dir.resolve("cg_dbsnp.vcf").toString()});
        // What `GenotypeGVCFs` reads beside the single-sample files: the three merged by the
        // reference's own `CombineGVCFs`, so a site holds a spanning deletion, a haploid sample
        // beside two diploid ones, and blocks cut at every other sample's edges. Written with its
        // Tribble index, which `--intervals` needs.
        new org.broadinstitute.hellbender.tools.walkers.CombineGVCFs().instanceMain(new String[] {
                "-V", dir.resolve("cg_a.g.vcf").toString(),
                "-V", dir.resolve("cg_b.g.vcf").toString(),
                "-V", dir.resolve("cg_c.g.vcf").toString(),
                "-R", dir.resolve("cgv_ref.fasta").toString(),
                "-O", dir.resolve("cg_combined.g.vcf").toString(),
                "--add-output-vcf-command-line", "false"});
        // The same three imported, which the three callers that read GenomicsDB take as
        // `gendb:///work/fixtures/cg_ws`. The import's command line in its header records this
        // directory and the time, and both sides of a row read the one copy. A shard rebuilds the
        // fixtures into the same directory for each suite that needs them, hence the overwrite.
        new org.broadinstitute.hellbender.Main().instanceMain(new String[] {"GenomicsDBImport",
                "-V", dir.resolve("cg_a.g.vcf").toString(),
                "-V", dir.resolve("cg_b.g.vcf").toString(),
                "-V", dir.resolve("cg_c.g.vcf").toString(),
                "-L", "chr1", "-L", "chr2",
                "--overwrite-existing-genomicsdb-workspace", "true",
                "--genomicsdb-workspace-path", dir.resolve("cg_ws").toString()});
        // The `--dbsnp` of `GenotypeGVCFs`, at the sites it calls on cg_combined: at chr1:100
        // (GGCT to GT,G) the pair its split trims to GGC>G, and the untrimmed GGCT>GT, which
        // matches nothing; two records at chr1:102, one without an ID; a two-alternate record at
        // chr1:140; a filtered one at chr1:210; another alternate at chr1:211. The copy with no
        // index is refused at the first site the annotation engine queries it.
        final String ggDbsnp = "##fileformat=VCFv4.2\n"
                + "##FILTER=<ID=q10,Description=\"Quality below 10\">\n"
                + "##contig=<ID=chr1,length=3000>\n"
                + "##contig=<ID=chr2,length=500>\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                + "chr1\t100\trs9100\tGGC\tG\t.\t.\t.\n"
                + "chr1\t100\trs9101\tGGCT\tGT\t.\t.\t.\n"
                + "chr1\t102\trs9102\tC\tT\t.\t.\t.\n"
                + "chr1\t102\t.\tC\tT\t.\t.\t.\n"
                + "chr1\t140\trs9140\tG\tC,T\t.\t.\t.\n"
                + "chr1\t210\trs9210\tT\tC\t.\tq10\t.\n"
                + "chr1\t211\trs9211\tC\tG\t.\t.\t.\n"
                + "chr2\t21\trs9021\tA\tT\t.\tPASS\t.\n";
        Files.writeString(dir.resolve("gg_dbsnp.vcf"), ggDbsnp, StandardCharsets.UTF_8);
        new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                .instanceMain(new String[] {"-I", dir.resolve("gg_dbsnp.vcf").toString()});
        Files.writeString(dir.resolve("gg_dbsnp_noidx.vcf"), ggDbsnp, StandardCharsets.UTF_8);
        reblockGvcfFixtures(dir, chr1);
        gnarlyGenotyperFixtures(dir);
        variantEvalFixtures(dir, chr1);
        alleleFrequencyQCFixtures(dir, chr1);
        variantAnnotatorFixtures(dir);
        jointGermlineCnvFixtures(dir);
        SvBreakpointFixtures.fixtures(dir);
    }

    /**
     * What `VariantEval` reads. `ve_eval.vcf` is the reference's own `GenotypeGVCFs` over
     * `cg_combined.g.vcf` with `gg_dbsnp.vcf`: three samples, one of them haploid, a spanning
     * deletion, a mixed site and rsIDs. `ve_eval2.vcf` is written by hand over the same reference
     * with two diploid samples: a SNP shared with the first file, a LowQual SNP, a deletion, an
     * insertion, an MNP, an AC0 site, a doubly filtered triallelic SNP, a mixed site, a symbolic
     * deletion, a phased chr2 SNP and a 20-base chr2 deletion. Both are indexed, because `-L`
     * queries them. `ve_strat.bed` (indexed) is what `IntervalStratification` queries, and
     * `ve_strat_noidx.bed` the copy it refuses at its first query; `ve_cnv.bed` (indexed) is what
     * `VariantSummary` queries for a CNV with no comp.
     */
    static void variantEvalFixtures(final Path dir, final String chr1) throws Exception {
        final String reference = dir.resolve("cgv_ref.fasta").toString();
        new org.broadinstitute.hellbender.tools.walkers.GenotypeGVCFs().instanceMain(new String[] {
                "-R", reference,
                "-V", dir.resolve("cg_combined.g.vcf").toString(),
                "--dbsnp", dir.resolve("gg_dbsnp.vcf").toString(),
                "-O", dir.resolve("ve_eval.vcf").toString(),
                "--add-output-vcf-command-line", "false"});
        final java.util.function.BiFunction<Integer, Integer, String> ref =
                (position, length) -> chr1.substring(position - 1, position - 1 + length);
        final java.util.function.Function<String, String> other =
                base -> base.equals("A") ? "C" : "A";
        final String chr2 = new String(java.nio.file.Files.readAllBytes(dir.resolve("cgv_ref.fasta")),
                StandardCharsets.UTF_8).split(">chr2")[1].split("\n", 2)[1].replace("\n", "");
        final String snp102 = ref.apply(102, 1);
        final String text = "##fileformat=VCFv4.2\n"
                + "##ALT=<ID=DEL,Description=\"Deletion\">\n"
                + "##FILTER=<ID=LowQual,Description=\"Low quality\">\n"
                + "##FILTER=<ID=q10,Description=\"Quality below 10\">\n"
                + "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">\n"
                + "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">\n"
                + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                + "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n"
                + "##INFO=<ID=END,Number=1,Type=Integer,Description=\"Stop position of the interval\">\n"
                + "##INFO=<ID=QD,Number=1,Type=Float,Description=\"Quality by depth\">\n"
                + "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of structural variant\">\n"
                + "##contig=<ID=chr1,length=3000>\n"
                + "##contig=<ID=chr2,length=500>\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsA\tsB\n"
                + "chr1\t102\trs9102\t" + snp102 + "\t" + (snp102.equals("T") ? "A" : "T")
                + "\t300.00\tPASS\tDP=40;QD=7.50\tGT:GQ:DP\t0/1:99:20\t1/1:60:20\n"
                + "chr1\t300\t.\t" + ref.apply(300, 1) + "\t" + other.apply(ref.apply(300, 1))
                + "\t20.00\tLowQual\tDP=12;QD=1.67\tGT:GQ:DP\t0/1:20:6\t0/0:15:6\n"
                + "chr1\t310\trs9310\t" + ref.apply(310, 4) + "\t" + ref.apply(310, 1)
                + "\t150.00\tPASS\tDP=30;QD=5.00\tGT:GQ:DP\t0/1:80:15\t0/1:70:15\n"
                + "chr1\t320\t.\t" + ref.apply(320, 1) + "\t" + ref.apply(320, 1) + "TG"
                + "\t90.00\t.\tDP=18;QD=5.00\tGT:GQ:DP\t1/1:30:9\t./.:.:.\n"
                + "chr1\t330\t.\t" + ref.apply(330, 2) + "\t" + other.apply(ref.apply(330, 1))
                + other.apply(ref.apply(331, 1))
                + "\t120.00\tPASS\tDP=25;QD=4.80\tGT:GQ:DP\t0/1:50:12\t0/0:40:13\n"
                + "chr1\t340\t.\t" + ref.apply(340, 1) + "\t" + other.apply(ref.apply(340, 1))
                + "\t10.00\tPASS\tDP=20;QD=0.50\tGT:GQ:DP\t0/0:30:10\t0/0:30:10\n"
                + "chr1\t350\trs9350\t" + ref.apply(350, 1) + "\t" + other.apply(ref.apply(350, 1)) + ",G"
                + "\t8.00\tLowQual;q10\tDP=16;QD=0.50\tGT:GQ:DP\t1/2:10:8\t0/1:12:8\n"
                + "chr1\t360\t.\t" + ref.apply(360, 3) + "\t" + ref.apply(360, 1) + ","
                + other.apply(ref.apply(360, 1)) + ref.apply(361, 2)
                + "\t200.00\tPASS\tDP=30;QD=6.67\tGT:GQ:DP\t0/1:60:15\t0/2:50:15\n"
                + "chr1\t370\t.\t" + ref.apply(370, 1) + "\t<DEL>\t60.00\tPASS\tEND=380;SVTYPE=DEL\tGT:GQ:DP\t0/1:40:10\t0/0:30:10\n"
                + "chr2\t30\trs9030\t" + chr2.charAt(29) + "\t" + other.apply(String.valueOf(chr2.charAt(29)))
                + "\t250.00\tPASS\tDP=28;QD=8.93\tGT:GQ:DP\t0|1:70:14\t1|1:45:14\n"
                + "chr2\t40\t.\t" + chr2.substring(39, 60) + "\t" + chr2.charAt(39)
                + "\t180.00\tPASS\tDP=22;QD=8.18\tGT:GQ:DP\t0/1:60:11\t0/1:55:11\n";
        Files.writeString(dir.resolve("ve_eval2.vcf"), text, StandardCharsets.UTF_8);
        new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                .instanceMain(new String[] {"-I", dir.resolve("ve_eval2.vcf").toString()});
        // VariantEval's pedigree arguments: a trio, a father/child pair and an unrelated sample over
        // the same reference, and their PED. The sites walk every bucket MendelianViolation counts:
        // each kind of violation, an inherited het, a low-GQ child (counted under one threshold and
        // not the other), a no-called child, a no-called parent and a triallelic site it skips.
        // sv_trio.ped names the trio only, so STRICT validation refuses this file with it.
        Files.writeString(dir.resolve("ve_families.ped"),
                "fam1\tkid\tdad\tmom\t1\t0\nfam1\tdad\t0\t0\t1\t0\nfam1\tmom\t0\t0\t2\t0\n"
                        + "fam2\tchild2\tdad2\t0\t2\t0\nfam2\tdad2\t0\t0\t1\t0\n"
                        + "fam3\tloner\t0\t0\t0\t0\n",
                StandardCharsets.UTF_8);
        final StringBuilder trio = new StringBuilder("##fileformat=VCFv4.2\n"
                + "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">\n"
                + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                + "##contig=<ID=chr1,length=3000>\n"
                + "##contig=<ID=chr2,length=500>\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tdad\tkid\tmom\tdad2\tchild2\tloner\n");
        // pos, then dad, kid, mom, dad2, child2 and loner; the kid's GQ is the last field.
        for (final String row : new String[] {
                "110 0/0 0/1 0/0 0/0 0/0 0/0 60", // hom-ref parents, het child
                "120 0/0 1/1 0/0 0/0 1/1 0/0 60", // hom-var children of hom-ref parents
                "130 0/1 1/1 0/1 0/1 0/1 0/0 60", // inherited
                "140 1/1 0/0 0/0 1/1 0/0 0/0 60", // hom-ref children of a hom-var father
                "150 1/1 0/1 1/1 0/0 0/0 0/1 60", // het child of hom-var parents
                "160 0/1 0/1 0/0 0/0 0/0 0/0 20", // inherited, under a GQ threshold of 50
                "170 0/0 ./. 0/0 0/0 0/0 0/0 60", // child no-called
                "180 ./. 0/1 0/0 0/0 0/1 0/0 60", // a no-called father: a pair
                "200 0/0 0/0 0/0 0/0 0/0 0/0 60",
                "210 0/1 0/0 1/1 0/1 1/1 0/0 60"}) { // hom-ref child of het and hom-var parents
            final String[] f = row.split(" ");
            final int position = Integer.parseInt(f[0]);
            final String base = ref.apply(position, 1);
            trio.append("chr1\t").append(position).append("\t.\t").append(base).append('\t')
                    .append(other.apply(base)).append("\t100.00\tPASS\t.\tGT:GQ");
            for (int sample = 1; sample <= 6; sample++) {
                trio.append('\t').append(f[sample]).append(':').append(sample == 2 ? f[7] : "60");
            }
            trio.append('\n');
        }
        final String base190 = ref.apply(190, 1);
        trio.append("chr1\t190\t.\t").append(base190).append('\t').append(other.apply(base190))
                .append(",G\t100.00\tPASS\t.\tGT:GQ\t0/1:60\t1/2:60\t0/2:60\t0/0:60\t0/0:60\t0/0:60\n");
        final String[] lines = trio.toString().split("\n");
        // The triallelic site is written last above; put it back in position order.
        final StringBuilder sorted = new StringBuilder();
        for (final String line : lines) {
            if (line.startsWith("#")) {
                sorted.append(line).append('\n');
            }
        }
        java.util.Arrays.stream(lines).filter(line -> !line.startsWith("#"))
                .sorted(java.util.Comparator.comparingInt(line -> Integer.parseInt(line.split("\t")[1])))
                .forEach(line -> sorted.append(line).append('\n'));
        Files.writeString(dir.resolve("ve_trio.vcf"), sorted.toString(), StandardCharsets.UTF_8);
        new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                .instanceMain(new String[] {"-I", dir.resolve("ve_trio.vcf").toString()});
        final String strat = "chr1\t90\t150\nchr1\t305\t345\nchr2\t0\t35\n";
        Files.writeString(dir.resolve("ve_strat.bed"), strat, StandardCharsets.UTF_8);
        new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                .instanceMain(new String[] {"-I", dir.resolve("ve_strat.bed").toString()});
        Files.writeString(dir.resolve("ve_strat_noidx.bed"), strat, StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("ve_cnv.bed"), "chr1\t95\t105\tcnvA\nchr1\t300\t375\tcnvB\n",
                StandardCharsets.UTF_8);
        new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                .instanceMain(new String[] {"-I", dir.resolve("ve_cnv.bed").toString()});
    }

    /**
     * What `AlleleFrequencyQC` reads, over `cgv_ref.fasta`. `afqc_eval.vcf` is a call set of two
     * diploid samples carrying the `##sampleAlias` line the tool takes its sample from: SNPs whose
     * genotypes put the observed frequency near the expected one in some bins and far from it in
     * others, an AC0 site, a LowQual site the `called` filter drops, a site the comparison sets do
     * not carry and a chr2 SNP with a no-call. `afqc_eval_noalias.vcf` is the same file without the
     * alias. `afqc_1kg.vcf` and `afqc_1kg2.vcf` are sites-only sets with an `AF` over the same
     * alleles, spread across the logarithmic ladder, the second with other frequencies, a site the
     * call set lacks and one it has that the first omits. All four are indexed, because `-L`
     * queries them.
     */
    static void alleleFrequencyQCFixtures(final Path dir, final String chr1) throws Exception {
        final java.util.function.Function<Integer, String> ref =
                position -> chr1.substring(position - 1, position);
        final java.util.function.Function<String, String> other =
                base -> base.equals("A") ? "C" : "A";
        final String chr2 = new String(java.nio.file.Files.readAllBytes(dir.resolve("cgv_ref.fasta")),
                StandardCharsets.UTF_8).split(">chr2")[1].split("\n", 2)[1].replace("\n", "");
        final int[] positions = {400, 410, 420, 430, 440, 450, 460, 470, 480, 490};
        final String[][] genotypes = {
                {"0/1", "0/1"}, {"0/1", "0/0"}, {"0/0", "0/0"}, {"0/1", "0/0"}, {"1/1", "0/1"},
                {"1/1", "1/1"}, {"0/1", "0/0"}, {"0/1", "0/1"}, null, {"1/1", "0/0"}};
        final String[] filters = {"PASS", "PASS", "PASS", "LowQual", "PASS", ".", "PASS", "PASS",
                null, "PASS"};
        final String[] expected = {"0.5", "0.3", "0.1", "0.02", "0.8", "0.97", "0.003", null,
                "0.0005", null};
        final String[] expected2 = {"0.45", "0.05", "0.2", "0.02", "0.6", "0.99", null, "0.4",
                "0.001", "0.25"};
        final String head = "##fileformat=VCFv4.2\n"
                + "##FILTER=<ID=LowQual,Description=\"Low quality\">\n"
                + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                + "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">\n"
                + "##contig=<ID=chr1,length=3000>\n"
                + "##contig=<ID=chr2,length=500>\n";
        final StringBuilder calls = new StringBuilder();
        final StringBuilder sites = new StringBuilder();
        final StringBuilder sites2 = new StringBuilder();
        for (int i = 0; i < positions.length; i++) {
            final String base = ref.apply(positions[i]);
            final String alleles = "chr1\t" + positions[i] + "\t.\t" + base + "\t" + other.apply(base);
            if (genotypes[i] != null) {
                calls.append(alleles).append("\t100.00\t").append(filters[i]).append("\t.\tGT\t")
                        .append(genotypes[i][0]).append("\t").append(genotypes[i][1]).append("\n");
            }
            if (expected[i] != null) {
                sites.append(alleles).append("\t.\tPASS\tAF=").append(expected[i]).append("\n");
            }
            if (expected2[i] != null) {
                sites2.append(alleles).append("\t.\tPASS\tAF=").append(expected2[i]).append("\n");
            }
        }
        final String chr2Site = "chr2\t50\t.\t" + chr2.charAt(49) + "\t"
                + other.apply(String.valueOf(chr2.charAt(49)));
        calls.append(chr2Site).append("\t60.00\tPASS\t.\tGT\t0/1\t./.\n");
        sites.append(chr2Site).append("\t.\tPASS\tAF=0.25\n");
        sites2.append(chr2Site).append("\t.\tPASS\tAF=0.3\n");
        final String columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsA\tsB\n";
        final java.util.Map<String, String> files = new java.util.LinkedHashMap<>();
        files.put("afqc_eval.vcf", head + "##sampleAlias=NA12878\n" + columns + calls);
        files.put("afqc_eval_noalias.vcf", head + columns + calls);
        files.put("afqc_1kg.vcf", head + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" + sites);
        files.put("afqc_1kg2.vcf", head + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" + sites2);
        for (final java.util.Map.Entry<String, String> file : files.entrySet()) {
            Files.writeString(dir.resolve(file.getKey()), file.getValue(), StandardCharsets.UTF_8);
            new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                    .instanceMain(new String[] {"-I", dir.resolve(file.getKey()).toString()});
        }
    }

    /**
     * What `VariantAnnotator` reads, over `va_ref.fasta`: two thousand random bases on chr1 with an
     * `AC` repeat at 501-520 and an `N` at 700. `va.vcf` has three samples, written out of order
     * (s2, s1, s3), and a SNP, a three-base deletion, a two-base insertion, a deletion of one
     * repeat unit, a triallelic SNP, an MNP, a SNP over the `N`, a filtered SNP with an rsID, a
     * record with no alternate and a SNP no read reaches, with FORMAT columns that are not in
     * sorted order and some without `AD`; every called genotype carries PLs except over the `N`,
     * where `ExcessHet` refuses a GQ with none unless the reference skips the site. `va_noidx.vcf` is the same file with no index.
     * `va.bam` tiles 60-base reads of the three samples every three bases from 240 to 1100 with the
     * alternates in per-sample proportions: varied mapping and base qualities, soft clips at either
     * end, duplicates, QC failures, secondary and supplementary lines, reads that start inside the
     * deletion, and pairs with varied fragment lengths. `va2.bam` is s1 and s2 alone, at 40 bases
     * every five. `va_dbsnp.vcf` (and `va_dbsnp_noidx.vcf`, unindexed) and `va_comp.vcf` match some
     * of those sites and miss others; `va_res.vcf` and `va_res2.vcf` are the resources the
     * expressions read, with per-allele, per-genotype, flag and unbounded INFO fields, a
     * multiallelic record in the other order, a discordant insertion, two records at one position
     * and, in the second file, a record with no alternate.
     */
    static void variantAnnotatorFixtures(final Path dir) throws Exception {
        final java.util.Random random = new java.util.Random(20260924L);
        final StringBuilder sequence = new StringBuilder();
        for (int i = 0; i < 2000; i++) {
            sequence.append("ACGT".charAt(random.nextInt(4)));
        }
        for (int i = 500; i < 520; i++) {
            sequence.setCharAt(i, "AC".charAt(i % 2));
        }
        sequence.setCharAt(699, 'N');
        final String chr1 = sequence.toString();
        try (final htsjdk.samtools.reference.FastaReferenceWriter reference =
                     new htsjdk.samtools.reference.FastaReferenceWriterBuilder()
                             .setFastaFile(dir.resolve("va_ref.fasta"))
                             .setMakeFaiOutput(true)
                             .setMakeDictOutput(true)
                             .build()) {
            reference.addSequence(new htsjdk.samtools.reference.ReferenceSequence("chr1", 0,
                    chr1.getBytes(StandardCharsets.US_ASCII)));
        }
        final java.util.function.BiFunction<Integer, Integer, String> ref =
                (position, length) -> chr1.substring(position - 1, position - 1 + length);
        final java.util.function.Function<String, String> other =
                base -> base.equals("A") ? "C" : "A";
        final java.util.function.Function<String, String> third =
                base -> base.equals("G") ? "T" : "G";
        final String r300 = ref.apply(300, 1);
        final String r600 = ref.apply(600, 1);
        final String r750 = ref.apply(750, 1);
        final String r1500 = ref.apply(1500, 1);
        final String mnp = other.apply(ref.apply(650, 1)) + other.apply(ref.apply(651, 1));

        // The reads: one sample per read in turn, each site's alternate in its own proportions.
        final SAMFileHeader header = new SAMFileHeader();
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
        dictionary.addSequence(new SAMSequenceRecord("chr1", 2000));
        header.setSequenceDictionary(dictionary);
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        for (final String sample : new String[] {"s1", "s2", "s3"}) {
            final SAMReadGroupRecord group = new SAMReadGroupRecord("rg" + sample);
            group.setSample(sample);
            group.setLibrary("lib" + sample);
            group.setPlatform("ILLUMINA");
            header.addReadGroup(group);
        }
        for (final Object[] bam : new Object[][] {
                {"va.bam", new String[] {"s1", "s2", "s3"}, 60, 3},
                {"va2.bam", new String[] {"s1", "s2"}, 40, 5}}) {
            final String[] samples = (String[]) bam[1];
            final int length = (Integer) bam[2];
            final int step = (Integer) bam[3];
            final SAMFileHeader own = header.clone();
            own.setReadGroups(new ArrayList<>());
            for (final String sample : samples) {
                own.addReadGroup(header.getReadGroup("rg" + sample));
            }
            final java.util.Map<String, Integer> seen = new java.util.HashMap<>();
            final List<SAMRecord> records = new ArrayList<>();
            int counter = 0;
            for (int start = 240; start <= 1100; start += step) {
                final String sample = samples[counter % samples.length];
                final boolean reverse = (counter / samples.length) % 2 == 1;
                final StringBuilder bases = new StringBuilder();
                final StringBuilder quals = new StringBuilder();
                final List<htsjdk.samtools.CigarElement> cigar = new ArrayList<>();
                final java.util.function.BiConsumer<htsjdk.samtools.CigarOperator, Integer> add =
                        (operator, count) -> {
                            final int last = cigar.size() - 1;
                            if (last >= 0 && cigar.get(last).getOperator() == operator) {
                                cigar.set(last, new htsjdk.samtools.CigarElement(
                                        cigar.get(last).getLength() + count, operator));
                            } else {
                                cigar.add(new htsjdk.samtools.CigarElement(count, operator));
                            }
                        };
                final int clip = counter % 7 == 3 ? 4 : 0;
                final int tailClip = counter % 11 == 5 ? 4 : 0;
                if (clip > 0) {
                    bases.append("GGGG");
                    add.accept(htsjdk.samtools.CigarOperator.S, clip);
                }
                int position = start;
                while (bases.length() < length - tailClip && position <= 2000) {
                    final String key = sample + position;
                    String base = ref.apply(position, 1);
                    if (position == 400 || position == 450 || position == 504 || position == 300
                            || position == 600 || position == 650 || position == 750) {
                        final int count = seen.merge(key, 1, Integer::sum);
                        final boolean s1 = sample.equals("s1");
                        final boolean s2 = sample.equals("s2");
                        final boolean s3 = sample.equals("s3");
                        final int room = length - tailClip - bases.length();
                        if (position == 400 && room > 1 && ((s1 && count % 3 == 0) || (s2 && count % 2 == 0))) {
                            bases.append(base);
                            add.accept(htsjdk.samtools.CigarOperator.M, 1);
                            add.accept(htsjdk.samtools.CigarOperator.D, 3);
                            position += 4;
                            continue;
                        }
                        if (position == 504 && room > 1 && ((s1 && count % 2 == 0) || (s3 && count % 4 == 0))) {
                            bases.append(base);
                            add.accept(htsjdk.samtools.CigarOperator.M, 1);
                            add.accept(htsjdk.samtools.CigarOperator.D, 2);
                            position += 3;
                            continue;
                        }
                        if (position == 450 && room > 3 && ((s2 && count % 2 == 1) || (s3 && count % 3 == 0))) {
                            bases.append(base).append("TT");
                            add.accept(htsjdk.samtools.CigarOperator.M, 1);
                            add.accept(htsjdk.samtools.CigarOperator.I, 2);
                            position += 1;
                            continue;
                        }
                        if (position == 300 && ((s1 && count % 2 == 0) || s3)) {
                            base = other.apply(base);
                        }
                        if (position == 600 && ((s1 && count % 3 == 0) || (s2 && count % 2 == 0))) {
                            base = other.apply(base);
                        } else if (position == 600 && s1 && count % 3 == 1) {
                            base = third.apply(base);
                        }
                        if (position == 650 && !s1 && count % 2 == 0) {
                            base = mnp.substring(0, 1);
                        }
                        if (position == 750 && count % 4 == 0) {
                            base = other.apply(base);
                        }
                    }
                    if (position == 651 && start <= 650 && !sample.equals("s1") && seen.getOrDefault(sample + 650, 0) % 2 == 0) {
                        base = mnp.substring(1, 2);
                    }
                    bases.append(base);
                    add.accept(htsjdk.samtools.CigarOperator.M, 1);
                    position++;
                }
                if (tailClip > 0) {
                    bases.append("TTTT");
                    add.accept(htsjdk.samtools.CigarOperator.S, tailClip);
                }
                for (int i = 0; i < bases.length(); i++) {
                    char quality = 'I';
                    if ((counter + i) % 9 == 0) {
                        quality = '+';
                    } else if ((counter + i) % 13 == 0) {
                        quality = '5';
                    } else if ((counter + i) % 17 == 0) {
                        quality = '(';
                    }
                    quals.append(quality);
                }
                final SAMRecord record = new SAMRecord(own);
                record.setReadName(sample + ":" + start + ":" + counter);
                record.setReferenceName("chr1");
                record.setAlignmentStart(start);
                record.setCigar(new htsjdk.samtools.Cigar(cigar));
                record.setMappingQuality(new int[] {60, 60, 29, 0, 60, 45, 60, 12}[counter % 8]);
                record.setReadPairedFlag(true);
                record.setProperPairFlag(true);
                record.setFirstOfPairFlag(counter % 2 == 0);
                record.setSecondOfPairFlag(counter % 2 == 1);
                record.setReadNegativeStrandFlag(reverse);
                record.setMateReferenceName("chr1");
                record.setMateAlignmentStart(reverse ? Math.max(1, start - 200) : start + 200);
                record.setMateNegativeStrandFlag(!reverse);
                record.setInferredInsertSize((reverse ? -1 : 1) * (260 + counter % 7));
                record.setDuplicateReadFlag(counter % 13 == 5);
                record.setReadFailsVendorQualityCheckFlag(counter % 17 == 3);
                record.setSecondaryAlignment(counter % 19 == 7);
                record.setSupplementaryAlignmentFlag(counter % 23 == 11);
                record.setReadString(bases.toString());
                record.setBaseQualityString(quals.toString());
                record.setAttribute("RG", "rg" + sample);
                if (counter % 10 == 4) {
                    record.setAttribute("OA", "chr1," + (start + 1000) + ",+,60M,30,0;");
                }
                records.add(record);
                counter++;
            }
            try (final SAMFileWriter writer = new SAMFileWriterFactory().setCreateIndex(true)
                    .makeBAMWriter(own, true, dir.resolve((String) bam[0]).toFile())) {
                records.forEach(writer::addAlignment);
            }
        }

        final String contig = "##contig=<ID=chr1,length=2000>\n";
        final String columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        final String variants = "##fileformat=VCFv4.2\n"
                + "##FILTER=<ID=LowQual,Description=\"Low quality\">\n"
                + "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths for the ref and alt alleles in the order listed\">\n"
                + "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth (reads with MQ=255 or with bad mates are filtered)\">\n"
                + "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">\n"
                + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                + "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Normalized, Phred-scaled likelihoods for genotypes as defined in the VCF specification\">\n"
                + "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes, for each ALT allele, in the same order as listed\">\n"
                + "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele Frequency, for each ALT allele, in the same order as listed\">\n"
                + "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes\">\n"
                + "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n"
                + contig
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts2\ts1\ts3\n"
                + "chr1\t300\t.\t" + r300 + "\t" + other.apply(r300)
                + "\t250.50\tPASS\tAC=3;AF=0.500;AN=6;DP=60\tGT:GQ:AD:DP:PL\t0/0:40:20,0:20:0,40,400\t0/1:60:10,10:20:60,0,90\t1/1:30:0,20:20:300,30,0\n"
                + "chr1\t400\t.\t" + ref.apply(400, 4) + "\t" + ref.apply(400, 1)
                + "\t120.00\t.\tAC=2;AF=0.333;AN=6;DP=58\tGT:GQ:AD:DP:PL\t0/1:50:12,8:20:50,0,120\t0/1:45:14,6:20:45,0,150\t0/0:30:18,0:18:0,30,300\n"
                + "chr1\t450\t.\t" + ref.apply(450, 1) + "\t" + ref.apply(450, 1) + "TT"
                + "\t80.25\t.\tAC=2;AF=0.333;AN=6\tGT:GQ:PL\t0/1:40:40,0,200\t0/0:50:0,50,500\t0/1:35:35,0,150\n"
                + "chr1\t504\t.\tCAC\tC\t60.00\tPASS\tAC=2;AF=0.333;AN=6;DP=55\tGT:GQ:AD:DP:PL\t0/0:20:18,0:18:0,20,200\t0/1:40:10,9:19:40,0,120\t0/1:25:14,4:18:25,0,90\n"
                + "chr1\t600\t.\t" + r600 + "\t" + other.apply(r600) + "," + third.apply(r600)
                + "\t400.00\tPASS\tAC=2,1;AF=0.333,0.167;AN=6;DP=60\tGT:AD:DP:GQ:PL\t0/1:10,10,0:20:60:200,0,150,230,180,400\t1/2:7,7,6:20:50:300,120,200,90,0,210\t0/0:20,0,0:20:60:0,60,600,60,600,600\n"
                + "chr1\t650\t.\t" + ref.apply(650, 2) + "\t" + mnp
                + "\t33.00\tPASS\tAC=2;AF=0.500;AN=4;DP=40\tGT:GQ:AD:DP:PL\t0/1:33:10,10:20:33,0,99\t0/0:20:20,0:20:0,20,200\t./.:.:.:.:.\n"
                + "chr1\t700\t.\tA\tC\t50.00\tPASS\tAC=1;AF=0.167;AN=6\tGT:GQ\t0/1:50\t0/0:30\t0/0:30\n"
                + "chr1\t750\trs750\t" + r750 + "\t" + other.apply(r750)
                + "\t10.00\tLowQual\tAC=1;AF=0.167;AN=6;DP=60\tGT\t0/1\t0/0\t0/0\n"
                + "chr1\t850\t.\t" + ref.apply(850, 1) + "\t.\t.\t.\tAN=6;DP=60\tGT:DP\t0/0:20\t0/0:20\t0/0:20\n"
                + "chr1\t1500\t.\t" + r1500 + "\t" + other.apply(r1500)
                + "\t99.00\tPASS\tAC=1;AF=0.500;AN=2\tGT:GQ\t./.:.\t1:99\t./.:.\n";
        Files.writeString(dir.resolve("va.vcf"), variants, StandardCharsets.UTF_8);
        new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                .instanceMain(new String[] {"-I", dir.resolve("va.vcf").toString()});
        Files.writeString(dir.resolve("va_noidx.vcf"), variants, StandardCharsets.UTF_8);

        final String dbsnp = "##fileformat=VCFv4.2\n" + contig + columns
                + "chr1\t300\trs300\t" + r300 + "\t" + other.apply(r300) + "\t.\t.\t.\n"
                + "chr1\t400\trs400\t" + ref.apply(400, 4) + "\t" + ref.apply(400, 1) + "\t.\t.\t.\n"
                + "chr1\t450\trs450a\t" + ref.apply(450, 1) + "\t" + ref.apply(450, 1) + "GG\t.\t.\t.\n"
                + "chr1\t450\trs450b\t" + ref.apply(450, 1) + "\t" + ref.apply(450, 1) + "TT\t.\t.\t.\n"
                + "chr1\t600\trs600\t" + r600 + "\t" + third.apply(r600) + "\t.\t.\t.\n"
                + "chr1\t650\trs650\t" + ref.apply(650, 2) + "\t" + mnp + "\t.\tFAIL\t.\n"
                + "chr1\t750\trs750\t" + r750 + "\t" + other.apply(r750) + "\t.\t.\t.\n"
                + "chr1\t1500\trs1500\t" + r1500 + "\t" + other.apply(r1500) + "\t.\t.\t.\n";
        Files.writeString(dir.resolve("va_dbsnp.vcf"), dbsnp, StandardCharsets.UTF_8);
        new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                .instanceMain(new String[] {"-I", dir.resolve("va_dbsnp.vcf").toString()});
        Files.writeString(dir.resolve("va_dbsnp_noidx.vcf"), dbsnp, StandardCharsets.UTF_8);

        final String comp = "##fileformat=VCFv4.2\n" + contig + columns
                + "chr1\t300\tc300\t" + r300 + "\t" + other.apply(r300) + "\t.\t.\t.\n"
                + "chr1\t504\tc504\tCAC\tC\t.\t.\t.\n"
                + "chr1\t600\tc600\t" + r600 + "\t" + other.apply(r600) + "\t.\t.\t.\n"
                + "chr1\t1500\tc1500\t" + r1500 + "\t" + third.apply(r1500) + "\t.\t.\t.\n";
        Files.writeString(dir.resolve("va_comp.vcf"), comp, StandardCharsets.UTF_8);
        new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                .instanceMain(new String[] {"-I", dir.resolve("va_comp.vcf").toString()});

        final String resource = "##fileformat=VCFv4.2\n"
                + "##FILTER=<ID=lowq,Description=\"Low quality\">\n"
                + "##FILTER=<ID=other,Description=\"Another filter\">\n"
                + "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count\">\n"
                + "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency in the resource\">\n"
                + "##INFO=<ID=CNT,Number=.,Type=Integer,Description=\"Counts\",Source=\"va\",Version=\"1\">\n"
                + "##INFO=<ID=FLAGX,Number=0,Type=Flag,Description=\"A flag\">\n"
                + "##INFO=<ID=GC,Number=G,Type=Integer,Description=\"Per genotype\">\n"
                + "##INFO=<ID=NOTE,Number=1,Type=String,Description=\"A note\">\n"
                + "##INFO=<ID=QD,Number=1,Type=Float,Description=\"Never carried\">\n"
                + "##INFO=<ID=RC,Number=R,Type=Integer,Description=\"Reference and alternate counts\">\n"
                + contig + columns
                + "chr1\t300\trsR300\t" + r300 + "\t" + other.apply(r300)
                + "\t.\tPASS\tAC=5;AF=0.25;CNT=1,2,3;FLAGX;GC=1,2,3;NOTE=first;RC=10,5\n"
                + "chr1\t400\t.\t" + ref.apply(400, 4) + "\t" + ref.apply(400, 1) + "," + ref.apply(400, 4) + "G"
                + "\t.\t.\tAC=1,2;AF=0.1,0.2;RC=3,1,2\n"
                + "chr1\t450\trsR450\t" + ref.apply(450, 1) + "\t" + ref.apply(450, 1) + "GG"
                + "\t.\t.\tAC=4;AF=0.5;NOTE=discordant;RC=4,4\n"
                + "chr1\t504\t.\tCACAC\tCAC\t.\t.\tAC=6;AF=0.6;RC=4,6\n"
                + "chr1\t600\trsR600\t" + r600 + "\t" + third.apply(r600) + "," + other.apply(r600)
                + "\t.\t.\tAC=3,4;AF=0.3,0.4;CNT=7;GC=1,2,3,4,5,6;RC=1,3,4\n"
                + "chr1\t650\t.\t" + ref.apply(650, 2) + "\t" + mnp
                + "\t.\tlowq;other\tAF=0.05;FLAGX;NOTE=mnp\n"
                + "chr1\t700\trsR700\tA\tC\t.\tPASS\tAF=0.7\n"
                + "chr1\t750\trsR750a\t" + r750 + "\t" + other.apply(r750) + "\t.\t.\tAF=0.75;NOTE=firstof2\n"
                + "chr1\t750\trsR750b\t" + r750 + "\t" + third.apply(r750) + "\t.\t.\tAF=0.76;NOTE=secondof2\n"
                + "chr1\t1500\t.\t" + r1500 + "\t" + other.apply(r1500) + "\t.\t.\tAC=9;AF=0.9;RC=1,9\n";
        Files.writeString(dir.resolve("va_res.vcf"), resource, StandardCharsets.UTF_8);
        new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                .instanceMain(new String[] {"-I", dir.resolve("va_res.vcf").toString()});
        final String resource2 = "##fileformat=VCFv4.2\n"
                + "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in the second resource\">\n"
                + contig + columns
                + "chr1\t300\trsS300\t" + r300 + "\t" + other.apply(r300) + "\t.\t.\tAC=7\n"
                + "chr1\t600\t.\t" + r600 + "\t" + other.apply(r600) + "," + third.apply(r600) + "\t.\t.\tAC=1,2\n"
                + "chr1\t850\trsS850\t" + ref.apply(850, 1) + "\t.\t.\t.\tAC=0\n";
        Files.writeString(dir.resolve("va_res2.vcf"), resource2, StandardCharsets.UTF_8);
        new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                .instanceMain(new String[] {"-I", dir.resolve("va_res2.vcf").toString()});
    }

    /**
     * What `GnarlyGenotyper` reads: a combined GVCF of three reblocked samples in the shape
     * GenomicsDB exports, with `QUALapprox`, `VarDP`, `RAW_GT_COUNT` and `RAW_MQandDP` merged.
     * A SNP over the floor of 60; one under it; an indel between the two floors; an indel with the
     * allele-specific raw keys; a triallelic SNP; a spanning deletion beside a SNP; a site with no
     * `QUALapprox`; a site with no concrete alternate; a site with DP=0; a site with no
     * `RAW_GT_COUNT`, a call on `<NON_REF>` and a GenomicsDB no-call; and a chr2 hom-var beside a
     * GQ-0, DP-0 reference call.
     */
    static void gnarlyGenotyperFixtures(final Path dir) throws Exception {
        final String text = "##fileformat=VCFv4.2\n"
                + "##ALT=<ID=NON_REF,Description=\"Represents any possible alternative allele not already represented at this location by REF and ALT\">\n"
                + "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths for the ref and alt alleles in the order listed\">\n"
                + "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth (reads with MQ=255 or with bad mates are filtered)\">\n"
                + "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype Quality\">\n"
                + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                + "##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"Minimum DP observed within the GVCF block\">\n"
                + "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Normalized, Phred-scaled likelihoods for genotypes as defined in the VCF specification\">\n"
                + "##FORMAT=<ID=SB,Number=4,Type=Integer,Description=\"Per-sample component statistics which comprise the Fisher's Exact Test to detect strand bias.\">\n"
                + "##GVCFBlock0-20=minGQ=0(inclusive),maxGQ=20(exclusive)\n"
                + "##INFO=<ID=AS_QUALapprox,Number=1,Type=String,Description=\"Allele-specific QUAL approximations\">\n"
                + "##INFO=<ID=AS_RAW_BaseQRankSum,Number=1,Type=String,Description=\"raw data for allele specific rank sum test of base qualities\">\n"
                + "##INFO=<ID=AS_RAW_MQ,Number=1,Type=String,Description=\"Allele-specfic raw data for RMS Mapping Quality\">\n"
                + "##INFO=<ID=AS_RAW_MQRankSum,Number=1,Type=String,Description=\"Allele-specfic raw data for Mapping Quality Rank Sum\">\n"
                + "##INFO=<ID=AS_RAW_ReadPosRankSum,Number=1,Type=String,Description=\"allele specific raw data for rank sum test of read position bias\">\n"
                + "##INFO=<ID=AS_SB_TABLE,Number=1,Type=String,Description=\"Allele-specific forward/reverse read counts for strand bias tests. Includes the reference and alleles separated by |.\">\n"
                + "##INFO=<ID=AS_VarDP,Number=1,Type=String,Description=\"Allele-specific (informative) depth over variant genotypes -- including ref, RAW format\">\n"
                + "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth; some reads may have been filtered\">\n"
                + "##INFO=<ID=END,Number=1,Type=Integer,Description=\"Stop position of the interval\">\n"
                + "##INFO=<ID=QUALapprox,Number=1,Type=Integer,Description=\"Sum of PL[0] values; used to approximate the QUAL score\">\n"
                + "##INFO=<ID=RAW_GT_COUNT,Number=3,Type=Integer,Description=\"Counts of genotypes w.r.t. the reference allele in the following order: 0/0, 0/*, */*, i.e. all alts lumped together; for use in calculating excess heterozygosity\">\n"
                + "##INFO=<ID=RAW_MQandDP,Number=2,Type=Integer,Description=\"Raw data (sum of squared MQ and total depth) for improved RMS Mapping Quality calculation. Incompatible with deprecated RAW_MQ formulation.\">\n"
                + "##INFO=<ID=VarDP,Number=1,Type=Integer,Description=\"(informative) depth over variant genotypes\">\n"
                + "##contig=<ID=chr1,length=3000>\n"
                + "##contig=<ID=chr2,length=500>\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsA\tsB\tsC\n"
                + "chr1\t100\t.\tA\tG,<NON_REF>\t.\t.\tDP=40;QUALapprox=900;RAW_GT_COUNT=0,1,1;RAW_MQandDP=108000,30;VarDP=30\tGT:AD:DP:GQ:MIN_DP:PL:SB\t0/1:10,8,0:18:99:.:300,0,400,330,420,700:5,5,4,4\t1/1:0,12,0:12:60:.:600,60,0,610,70,620:0,0,6,6\t0/0:.:10:20:9:0,20,200,20,200,200:.\n"
                + "chr1\t110\t.\tC\tT,<NON_REF>\t.\t.\tDP=20;QUALapprox=40;RAW_GT_COUNT=0,1,0;RAW_MQandDP=36000,10;VarDP=10\tGT:AD:DP:GQ:MIN_DP:PL:SB\t0/1:5,5,0:10:40:.:40,0,90,55,100,150:3,2,3,2\t0/0:.:10:20:9:0,20,200,20,200,200:.\t0/0:.:10:20:9:0,20,200,20,200,200:.\n"
                + "chr1\t120\t.\tA\tAT,<NON_REF>\t.\t.\tDP=20;QUALapprox=65;RAW_GT_COUNT=0,1,0;RAW_MQandDP=36000,10;VarDP=10\tGT:AD:DP:GQ:MIN_DP:PL:SB\t0/1:5,5,0:10:65:.:65,0,90,80,100,170:3,2,3,2\t0/0:.:10:20:9:0,20,200,20,200,200:.\t0/0:.:10:20:9:0,20,200,20,200,200:.\n"
                + "chr1\t130\t.\tG\tGTT,<NON_REF>\t.\t.\tAS_QUALapprox=|200|0;AS_RAW_BaseQRankSum=|-0.5,1|;AS_RAW_MQ=39600.00|36000.00|0.00;AS_RAW_MQRankSum=|0.0,1|;AS_RAW_ReadPosRankSum=|1.3,1|;AS_SB_TABLE=6,5|5,5|0,0;AS_VarDP=5|8|0;DP=30;QUALapprox=200;RAW_GT_COUNT=0,1,0;RAW_MQandDP=75600,21;VarDP=13\tGT:AD:DP:GQ:MIN_DP:PL:SB\t0/0:.:10:20:9:0,20,200,20,200,200:.\t0/1:5,8,0:13:99:.:200,0,150,215,170,380:6,5,5,5\t0/0:.:10:20:9:0,20,200,20,200,200:.\n"
                + "chr1\t140\t.\tT\tG,C,<NON_REF>\t.\t.\tDP=45;QUALapprox=700;RAW_GT_COUNT=0,1,1;RAW_MQandDP=144000,40;VarDP=35\tGT:AD:DP:GQ:MIN_DP:PL:SB\t1/2:0,9,8,0:17:99:.:500,300,290,310,0,320,520,330,340,600:4,4,5,4\t0/1:10,10,0,0:20:99:.:200,0,250,260,280,540,260,280,540,540:5,5,5,5\t0/0:.:8:15:8:0,15,150,15,150,150,15,150,150,150:.\n"
                + "chr1\t150\t.\tA\t*,C,<NON_REF>\t.\t.\tDP=30;QUALapprox=300;RAW_GT_COUNT=0,1,1;RAW_MQandDP=108000,30;VarDP=25\tGT:AD:DP:GQ:MIN_DP:PL:SB\t1/1:0,10,0,0:10:30:.:300,30,0,310,40,320,330,50,340,360:.\t0/2:6,0,9,0:15:99:.:250,260,280,0,290,300,270,300,310,560:.\t0/0:.:10:20:9:0,20,200,20,200,200,20,200,200,200:.\n"
                + "chr1\t160\t.\tC\tT,<NON_REF>\t.\t.\tDP=20;RAW_MQandDP=36000,10;VarDP=10\tGT:AD:DP:GQ:MIN_DP:PL:SB\t0/1:5,5,0:10:99:.:200,0,190,215,205,420:3,2,3,2\t0/0:.:10:20:9:0,20,200,20,200,200:.\t0/0:.:10:20:9:0,20,200,20,200,200:.\n"
                + "chr1\t170\t.\tG\t<NON_REF>\t.\t.\tDP=20;RAW_MQandDP=36000,10\tGT:AD:DP:GQ:MIN_DP:PL:SB\t0/0:.:10:20:9:0,20,200,20,200,200:.\t0/0:.:10:20:9:0,20,200,20,200,200:.\t0/0:.:10:20:9:0,20,200,20,200,200:.\n"
                + "chr1\t180\t.\tT\tA,<NON_REF>\t.\t.\tDP=0;QUALapprox=300;RAW_GT_COUNT=0,1,0;RAW_MQandDP=36000,10;VarDP=10\tGT:AD:DP:GQ:MIN_DP:PL:SB\t0/1:5,5,0:10:99:.:300,0,190,315,205,520:3,2,3,2\t0/0:.:10:20:9:0,20,200,20,200,200:.\t0/0:.:10:20:9:0,20,200,20,200,200:.\n"
                + "chr1\t190\t.\tC\tG,<NON_REF>\t.\t.\tDP=30;QUALapprox=500;RAW_MQandDP=90000,25;VarDP=25\tGT:AD:DP:GQ:MIN_DP:PL:SB\t0/2:10,0,5:15:30:.:300,330,600,0,280,290:.\t1/1:0,10,0:10:30:.:500,30,0,510,40,520:4,6,4,6\t./.:.:.:.:.:.:.\n"
                + "chr2\t20\t.\tA\tC,<NON_REF>\t.\t.\tDP=15;QUALapprox=300;RAW_GT_COUNT=0,0,1;RAW_MQandDP=54000,15;VarDP=15\tGT:AD:DP:GQ:MIN_DP:PL:SB\t1/1:0,15,0:15:45:.:300,45,0,320,50,330:0,0,8,7\t0/0:.:0:0:0:0,0,0,0,0,0:.\t0/0:.:10:20:9:0,20,200,20,200,200:.\n";
        Files.writeString(dir.resolve("gn_sites.g.vcf"), text, StandardCharsets.UTF_8);
        new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                .instanceMain(new String[] {"-I", dir.resolve("gn_sites.g.vcf").toString()});
        // The same samples through the reference's own ReblockGVCF and CombineGVCFs, whose merge
        // keeps one sample's RAW_GT_COUNT as a single value: the engine refuses the first site.
        final String reference = dir.resolve("cgv_ref.fasta").toString();
        for (final String sample : new String[] {"rb_s", "cg_a", "cg_c"}) {
            new org.broadinstitute.hellbender.tools.walkers.variantutils.ReblockGVCF().instanceMain(
                    new String[] {"-R", reference, "-V", dir.resolve(sample + ".g.vcf").toString(),
                            "-O", dir.resolve("gn_" + sample + ".g.vcf").toString(), "-do-qual-approx",
                            "--add-output-vcf-command-line", "false"});
        }
        new org.broadinstitute.hellbender.tools.walkers.CombineGVCFs().instanceMain(new String[] {
                "-R", reference,
                "-V", dir.resolve("gn_rb_s.g.vcf").toString(),
                "-V", dir.resolve("gn_cg_a.g.vcf").toString(),
                "-V", dir.resolve("gn_cg_c.g.vcf").toString(),
                "-O", dir.resolve("gn_combined.g.vcf").toString(),
                "--add-output-vcf-command-line", "false"});
    }

    /**
     * What `ReblockGVCF` rewrites: one sample, `sR`, over `cgv_ref.fasta`, in two shards.
     *
     * `rb_s.g.vcf` (chr1) walks every branch `regenotypeVC` takes. Blocks at GQ 45, 25 and 10 meet
     * the bands; a het SNP at 120 with PL[0]=5 is demoted under `--rgq-threshold-to-no-call`; a 0/0
     * call with an alternate at 130 is turned into a block against its best alternate; at 140 a
     * deletion and a padded SNP where the genotype calls only the SNP, so the deletion is dropped,
     * the reference trimmed and the gap filled with a block; a no-call at 160 is called from its
     * PLs; a block at 161 has a GQ and no PL; a LowQual SNP at 170; a GQ0 block at 190; a SNP at
     * 200 with `TREE_SCORE`, an unrecognised `EXTRA`, an A-length `AFA` and a FORMAT `SPARE`; a
     * hom-var at 221 with `MQ` and no `RAW_MQandDP`; a deletion at 230 and a spanning deletion at
     * 231 under it. `rb_s2.g.vcf` is chr2, the second shard, and `rb_shards.list` names both;
     * `rb_missing.g.vcf` has a block with neither GQ nor PL.
     */
    static void reblockGvcfFixtures(final Path dir, final String chr1) throws Exception {
        final java.util.Map<String, String> bases = java.util.Map.of("chr1", chr1);
        final java.util.function.BiFunction<Integer, Integer, String> ref =
                (position, length) -> chr1.substring(position - 1, position - 1 + length);
        final java.util.function.Function<String, String> other =
                base -> base.equals("A") ? "C" : "A";
        final String header = COMBINE_GVCFS_HEADER.replace("##fileformat=VCFv4.2\n",
                "##fileformat=VCFv4.2\n"
                        + "##FILTER=<ID=q10,Description=\"Quality below 10\">\n"
                        + "##FORMAT=<ID=SPARE,Number=1,Type=Integer,Description=\"An unrecognised format key\">\n"
                        + "##INFO=<ID=AFA,Number=A,Type=Float,Description=\"An allele-length key\">\n"
                        + "##INFO=<ID=EXTRA,Number=1,Type=String,Description=\"An unrecognised annotation\">\n"
                        + "##INFO=<ID=MQ,Number=1,Type=Float,Description=\"RMS Mapping Quality\">\n"
                        + "##INFO=<ID=TREE_SCORE,Number=1,Type=Float,Description=\"Score from single sample filtering with random forest model.\">\n")
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsR\n";
        final String snp120 = other.apply(ref.apply(120, 1));
        final String snp130 = other.apply(ref.apply(130, 1));
        final String padded140 = other.apply(ref.apply(140, 1)) + ref.apply(141, 3);
        final String snp160 = other.apply(ref.apply(160, 1));
        final String snp170 = other.apply(ref.apply(170, 1));
        final String snp200 = other.apply(ref.apply(200, 1));
        final String snp221 = other.apply(ref.apply(221, 1));
        final String snp231 = other.apply(ref.apply(231, 1));
        final String rbInfo = "DP=12;ExcessHet=3.0103;MLEAC=1,0;MLEAF=0.500,0.00;RAW_MQandDP=43200,12";
        final String[] chr1Records = {
                cgBlock(bases, "chr1", 90, 99, 45),
                cgBlock(bases, "chr1", 100, 109, 25),
                cgBlock(bases, "chr1", 110, 119, 10),
                cgVariant("chr1", 120, ".", ref.apply(120, 1), snp120, "3.2", CG_FORMAT,
                        "0/1:6,2,0:8:5:5,0,200,23,206,229:3,3,1,1"),
                cgBlock(bases, "chr1", 121, 129, 12),
                cgVariant("chr1", 130, ".", ref.apply(130, 1), snp130, "0", CG_FORMAT,
                        "0/0:9,0,0:9:30:0,30,300,30,300,300:4,5,0,0"),
                cgBlock(bases, "chr1", 131, 139, 33),
                cgVariant("chr1", 140, "rs140", ref.apply(140, 4), ref.apply(140, 1) + "," + padded140,
                        "180.1", CG_FORMAT,
                        "0/2:5,1,6,0:12:99:300,200,400,0,350,500,310,410,510,900:3,2,3,4"),
                cgBlock(bases, "chr1", 144, 159, 45),
                "chr1\t160\t.\t" + ref.apply(160, 1) + "\t" + snp160 + ",<NON_REF>\t38.2\t.\t" + rbInfo
                        + "\tGT:AD:DP:GQ:PL\t./.:3,4,0:7:40:40,0,300,60,320,400",
                "chr1\t161\t.\t" + ref.apply(161, 1) + "\t<NON_REF>\t.\t.\tEND=169\tGT:DP:GQ:MIN_DP\t0/0:15:22:15",
                "chr1\t170\t.\t" + ref.apply(170, 1) + "\t" + snp170 + ",<NON_REF>\t42.5\tLowQual\t" + rbInfo
                        + "\tGT:AD:DP:GQ:PL\t0/1:6,6,0:12:70:70,0,90,88,108,196",
                cgBlock(bases, "chr1", 171, 189, "0/0:30:99:28:0,99,990"),
                cgBlock(bases, "chr1", 190, 199, "0/0:0:0:0:0,0,0"),
                "chr1\t200\t.\t" + ref.apply(200, 1) + "\t" + snp200 + ",<NON_REF>\t150.3\t.\t"
                        + "AFA=0.5,0;DP=10;EXTRA=note;RAW_MQandDP=36000,10;TREE_SCORE=0.5"
                        + "\tGT:AD:DP:GQ:PL:SB:SPARE\t0/1:5,5,0:10:99:150,0,160,165,175,340:3,2,3,2:7",
                cgBlock(bases, "chr1", 201, 220, 45),
                "chr1\t221\t.\t" + ref.apply(221, 1) + "\t" + snp221 + ",<NON_REF>\t400.6\t.\t"
                        + "DP=12;MQ=58.5\tGT:AD:DP:GQ:PL\t1/1:0,12,0:12:36:400,36,0,410,40,450",
                cgBlock(bases, "chr1", 222, 229, 45),
                cgVariant("chr1", 230, ".", ref.apply(230, 3), ref.apply(230, 1), "200.4", CG_FORMAT,
                        "0/1:5,6,0:11:99:200,0,210,215,225,440:3,2,3,3"),
                "chr1\t231\t.\t" + ref.apply(231, 1) + "\t*," + snp231 + ",<NON_REF>\t300.2\t.\t"
                        + "DP=11;RAW_MQandDP=39600,11\tGT:AD:DP:GQ:PL\t1/2:0,5,6,0:11:99:"
                        + "400,300,350,200,0,420,410,310,330,700",
                cgBlock(bases, "chr1", 233, 300, 45)};
        final String[][] files = {
                {"rb_s.g.vcf", String.join("\n", chr1Records)},
                {"rb_s2.g.vcf", "chr2\t1\t.\tG\t<NON_REF>\t.\t.\tEND=30\tGT:DP:GQ:MIN_DP:PL\t0/0:20:45:19:0,45,675\n"
                        + "chr2\t31\t.\tG\t<NON_REF>\t.\t.\tEND=60\tGT:DP:GQ:MIN_DP:PL\t0/0:21:50:20:0,50,750"},
                {"rb_missing.g.vcf", cgBlock(bases, "chr1", 90, 99, 45) + "\n"
                        + "chr1\t100\t.\t" + ref.apply(100, 1) + "\t<NON_REF>\t.\t.\tEND=120\tGT:DP\t0/0:15\n"
                        + cgBlock(bases, "chr1", 121, 140, 45)}};
        for (final String[] file : files) {
            Files.writeString(dir.resolve(file[0]), header + file[1] + "\n", StandardCharsets.UTF_8);
            new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                    .instanceMain(new String[] {"-I", dir.resolve(file[0]).toString()});
        }
        Files.writeString(dir.resolve("rb_shards.list"),
                "/work/fixtures/rb_s.g.vcf\n/work/fixtures/rb_s2.g.vcf\n", StandardCharsets.UTF_8);
    }

    /** A diploid hom-ref block at the given GQ, one read short of MIN_DP, with its PL from the GQ. */
    static String cgBlock(final java.util.Map<String, String> bases, final String contig,
                          final int start, final int end, final int quality) {
        return cgBlock(bases, contig, start, end,
                "0/0:19:" + quality + ":18:0," + quality + "," + quality * 15);
    }

    /** A reference block from `start` to `end`, its REF read from the reference. */
    static String cgBlock(final java.util.Map<String, String> bases, final String contig,
                          final int start, final int end, final String sample) {
        return contig + "\t" + start + "\t.\t" + bases.get(contig).charAt(start - 1)
                + "\t<NON_REF>\t.\t.\tEND=" + end + "\tGT:DP:GQ:MIN_DP:PL\t" + sample;
    }

    /**
     * A diploid variant site with the INFO a HaplotypeCaller GVCF writes, the allele-specific raw
     * annotations carrying one entry per alternate and none for `<NON_REF>`.
     */
    static String cgVariant(final String contig, final int position, final String id,
                            final String reference, final String alternates, final String quality,
                            final String format, final String sample) {
        final int count = alternates.split(",").length;
        final String each = String.join(",", java.util.Collections.nCopies(count, "1"));
        final String frequencies = String.join(",", java.util.Collections.nCopies(count, "0.500"));
        final String info = "AS_RAW_BaseQRankSum=|" + cgRepeat("-0.5,1", count) + "|NaN"
                + ";AS_RAW_MQ=39600.00|" + cgRepeat("36000.00", count) + "|0.00"
                + ";AS_RAW_MQRankSum=|" + cgRepeat("0.0,1", count) + "|NaN"
                + ";AS_RAW_ReadPosRankSum=|" + cgRepeat("1.3,1", count) + "|NaN"
                + ";AS_SB_TABLE=6,5|" + cgRepeat("5,5", count) + "|0,0"
                + ";BaseQRankSum=-0.524;DP=21;ExcessHet=3.0103;MLEAC=" + each + ",0;MLEAF="
                + frequencies + ",0.00;MQRankSum=0.000;RAW_MQandDP=75600,21;ReadPosRankSum=1.253";
        return contig + "\t" + position + "\t" + id + "\t" + reference + "\t" + alternates
                + ",<NON_REF>\t" + quality + "\t.\t" + info + "\t" + format + "\t" + sample;
    }

    static String cgRepeat(final String value, final int count) {
        return String.join("|", java.util.Collections.nCopies(count, value));
    }

    /**
     * What `ReferenceBlockConcordance` compares: two single-sample GVCFs whose reference blocks cut
     * the same stretch differently and at different confidences, each with a variant site the
     * hom-ref filter drops, and a two-sample GVCF the length extraction refuses.
     */
    /**
     * What `VCFComparator` compares: a single-sample GVCF pair and a two-sample VCF pair, each
     * actual one difference away from its expected per site, in position order, so the tolerances
     * peel the complaints off one at a time.
     *
     * The GVCF actual changes, in order: the QUAL at 100, `ReadPosRankSum` at 200, the PLs (and
     * with them the GQ) at 400, the genotype DP at 500, the phasing at 600, the dbSNP id at 700, a
     * variant with a GQ of zero at 800 that actual does not have at all, the alleles at 900 (a
     * `1/2` becomes `0/1`) and the filter at 1000. The deletion at 300 is identical on both sides
     * and trims from `TAC/TC` to `TA/T`. No site calls fewer alternates than it carries, which is
     * the path whose annotations the port does not subset.
     *
     * The two-sample actual changes the site DP at 200, `InbreedingCoeff` at 300, `QD` at 400, the
     * `AC` of a multiallelic site at 500 and the first sample's GQ at 600. `vcfc_same.g.vcf` is
     * the expected GVCF again, and `vcfc_plain.vcf` a single-sample VCF with no `<NON_REF>`.
     */
    static void vcfComparatorFixtures(final Path dir) throws Exception {
        final String gvcfHeader = "##fileformat=VCFv4.2\n"
                + "##ALT=<ID=NON_REF,Description=\"Any other allele\">\n"
                + "##FILTER=<ID=LowQual,Description=\"Low quality\">\n"
                + "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n"
                + "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n"
                + "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n"
                + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                + "##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"Minimum depth\">\n"
                + "##FORMAT=<ID=PGT,Number=1,Type=String,Description=\"Physical phasing\">\n"
                + "##FORMAT=<ID=PID,Number=1,Type=String,Description=\"Phasing id\">\n"
                + "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Likelihoods\">\n"
                + "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\">\n"
                + "##INFO=<ID=BaseQRankSum,Number=1,Type=Float,Description=\"BaseQRankSum\">\n"
                + "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n"
                + "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n"
                + "##INFO=<ID=ExcessHet,Number=1,Type=Float,Description=\"ExcessHet\">\n"
                + "##INFO=<ID=MLEAC,Number=A,Type=Integer,Description=\"MLEAC\">\n"
                + "##INFO=<ID=MLEAF,Number=A,Type=Float,Description=\"MLEAF\">\n"
                + "##INFO=<ID=MQRankSum,Number=1,Type=Float,Description=\"MQRankSum\">\n"
                + "##INFO=<ID=RAW_MQandDP,Number=2,Type=Integer,Description=\"RAW_MQandDP\">\n"
                + "##INFO=<ID=ReadPosRankSum,Number=1,Type=Float,Description=\"ReadPosRankSum\">\n"
                + "##contig=<ID=chr1,length=100000>\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n";
        final String block = "\t.\t.\tEND=%d\tGT:DP:GQ:MIN_DP:PL\t0/0:30:90:28:0,90,900\n";
        final String[][] expected = {
                {"chr1\t1\t.\tA\t<NON_REF>" + String.format(block, 99)},
                {"chr1\t100\t.\tT\tC,<NON_REF>\t250.64\t.\tBaseQRankSum=0.500;DP=30;"
                        + "ExcessHet=3.0103;MLEAC=1,0;MLEAF=0.500,0.00;MQRankSum=0.000;"
                        + "RAW_MQandDP=108000,30;ReadPosRankSum=-0.300\tGT:AD:DP:GQ:PL\t"
                        + "0/1:15,15,0:30:99:279,0,300,324,345,669\n",
                 "chr1\t100\t.\tT\tC,<NON_REF>\t251.64\t.\tBaseQRankSum=0.500;DP=30;"
                        + "ExcessHet=3.0103;MLEAC=1,0;MLEAF=0.500,0.00;MQRankSum=0.000;"
                        + "RAW_MQandDP=108000,30;ReadPosRankSum=-0.300\tGT:AD:DP:GQ:PL\t"
                        + "0/1:15,15,0:30:99:279,0,300,324,345,669\n"},
                {"chr1\t101\t.\tA\t<NON_REF>" + String.format(block, 199)},
                {"chr1\t200\t.\tT\tG,<NON_REF>\t900.77\t.\tDP=25;ExcessHet=3.0103;MLEAC=2,0;"
                        + "MLEAF=1.00,0.00;RAW_MQandDP=90000,25;ReadPosRankSum=1.200\t"
                        + "GT:AD:DP:GQ:PL\t1/1:0,25,0:25:75:914,75,0,914,75,914\n",
                 "chr1\t200\t.\tT\tG,<NON_REF>\t900.77\t.\tDP=25;ExcessHet=3.0103;MLEAC=2,0;"
                        + "MLEAF=1.00,0.00;RAW_MQandDP=90000,25;ReadPosRankSum=1.500\t"
                        + "GT:AD:DP:GQ:PL\t1/1:0,25,0:25:75:914,75,0,914,75,914\n"},
                {"chr1\t201\t.\tA\t<NON_REF>" + String.format(block, 299)},
                {"chr1\t300\t.\tTAC\tTC,<NON_REF>\t400.60\t.\tDP=22;MLEAC=1,0;"
                        + "MLEAF=0.500,0.00\tGT:AD:DP:GQ:PL\t0/1:10,12,0:22:99:408,0,300,438,336,774\n"},
                {"chr1\t303\t.\tT\t<NON_REF>" + String.format(block, 399)},
                {"chr1\t400\t.\tT\tA,<NON_REF>\t300.60\t.\tDP=28;MLEAC=1,0;MLEAF=0.500,0.00\t"
                        + "GT:AD:DP:GQ:PL\t0/1:14,14,0:28:60:60,0,80,150,170,230\n",
                 "chr1\t400\t.\tT\tA,<NON_REF>\t300.60\t.\tDP=28;MLEAC=1,0;MLEAF=0.500,0.00\t"
                        + "GT:AD:DP:GQ:PL\t0/1:14,14,0:28:50:50,0,80,150,170,230\n"},
                {"chr1\t401\t.\tA\t<NON_REF>" + String.format(block, 499)},
                {"chr1\t500\t.\tT\tC,<NON_REF>\t320.00\t.\tDP=26;MLEAC=1,0;MLEAF=0.500,0.00\t"
                        + "GT:AD:DP:GQ:PL\t0/1:13,13,0:26:99:330,0,330,370,370,740\n",
                 "chr1\t500\t.\tT\tC,<NON_REF>\t320.00\t.\tDP=26;MLEAC=1,0;MLEAF=0.500,0.00\t"
                        + "GT:AD:DP:GQ:PL\t0/1:13,13,0:27:99:330,0,330,370,370,740\n"},
                {"chr1\t501\t.\tA\t<NON_REF>" + String.format(block, 599)},
                {"chr1\t600\t.\tT\tG,<NON_REF>\t350.00\t.\tDP=24;MLEAC=1,0;MLEAF=0.500,0.00\t"
                        + "GT:AD:DP:GQ:PGT:PID:PL:PS\t0|1:12,12,0:24:99:0|1:600_T_G:360,0,360,400,400,800:600\n",
                 "chr1\t600\t.\tT\tG,<NON_REF>\t350.00\t.\tDP=24;MLEAC=1,0;MLEAF=0.500,0.00\t"
                        + "GT:AD:DP:GQ:PL\t0/1:12,12,0:24:99:360,0,360,400,400,800\n"},
                {"chr1\t601\t.\tA\t<NON_REF>" + String.format(block, 699)},
                {"chr1\t700\trs700\tT\tC,<NON_REF>\t310.00\t.\tDP=23;MLEAC=1,0;MLEAF=0.500,0.00\t"
                        + "GT:AD:DP:GQ:PL\t0/1:11,12,0:23:99:320,0,300,350,340,690\n",
                 "chr1\t700\t.\tT\tC,<NON_REF>\t310.00\t.\tDP=23;MLEAC=1,0;MLEAF=0.500,0.00\t"
                        + "GT:AD:DP:GQ:PL\t0/1:11,12,0:23:99:320,0,300,350,340,690\n"},
                {"chr1\t701\t.\tA\t<NON_REF>" + String.format(block, 799)},
                {"chr1\t800\t.\tT\tA,<NON_REF>\t30.00\t.\tDP=5;MLEAC=1,0;MLEAF=0.500,0.00\t"
                        + "GT:AD:DP:GQ:PL\t0/1:3,2,0:5:0:0,0,40,9,46,55\n", ""},
                {"chr1\t801\t.\tA\t<NON_REF>" + String.format(block, 899)},
                {"chr1\t900\t.\tT\tC,G,<NON_REF>\t500.00\t.\tDP=30;MLEAC=1,1,0;"
                        + "MLEAF=0.500,0.500,0.00\tGT:AD:DP:GQ:PL\t"
                        + "1/2:0,15,15,0:30:99:900,450,450,450,0,450,900,450,450,900\n",
                 "chr1\t900\t.\tT\tC,<NON_REF>\t500.00\t.\tDP=30;MLEAC=1,0;"
                        + "MLEAF=0.500,0.00\tGT:AD:DP:GQ:PL\t0/1:15,15,0:30:99:450,0,450,500,500,950\n"},
                {"chr1\t901\t.\tA\t<NON_REF>" + String.format(block, 999)},
                {"chr1\t1000\t.\tT\tA,<NON_REF>\t280.00\tPASS\tDP=20;MLEAC=1,0;MLEAF=0.500,0.00\t"
                        + "GT:AD:DP:GQ:PL\t0/1:10,10,0:20:99:290,0,290,320,320,610\n",
                 "chr1\t1000\t.\tT\tA,<NON_REF>\t280.00\tLowQual\tDP=20;MLEAC=1,0;MLEAF=0.500,0.00\t"
                        + "GT:AD:DP:GQ:PL\t0/1:10,10,0:20:99:290,0,290,320,320,610\n"},
                {"chr1\t1001\t.\tA\t<NON_REF>" + String.format(block, 2000)},
        };
        final StringBuilder expectedText = new StringBuilder(gvcfHeader);
        final StringBuilder actualText = new StringBuilder(gvcfHeader);
        for (final String[] site : expected) {
            expectedText.append(site[0]);
            actualText.append(site.length > 1 ? site[1] : site[0]);
        }
        // Actual has no record at 800 at all: the blocks either side of it already stop short.
        final String actualGvcf = actualText.toString();
        Files.writeString(dir.resolve("vcfc_expected.g.vcf"), expectedText.toString(),
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("vcfc_same.g.vcf"), expectedText.toString(),
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("vcfc_actual.g.vcf"), actualGvcf, StandardCharsets.UTF_8);

        final String vcfHeader = "##fileformat=VCFv4.2\n"
                + "##FILTER=<ID=LowQual,Description=\"Low quality\">\n"
                + "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n"
                + "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n"
                + "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n"
                + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                + "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"Likelihoods\">\n"
                + "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count\">\n"
                + "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">\n"
                + "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Allele number\">\n"
                + "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n"
                + "##INFO=<ID=InbreedingCoeff,Number=1,Type=Float,Description=\"Inbreeding\">\n"
                + "##INFO=<ID=QD,Number=1,Type=Float,Description=\"Quality by depth\">\n"
                + "##contig=<ID=chr1,length=100000>\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n";
        final String het = "0/1:15,15:30:99:300,0,300";
        final String[][] sites = {
                {"chr1\t100\t.\tT\tC\t500.30\tPASS\tAC=2;AF=0.500;AN=4;DP=60;"
                        + "InbreedingCoeff=-0.3333;QD=8.34\tGT:AD:DP:GQ:PL\t" + het + "\t"
                        + "0/1:14,16:30:99:320,0,280\n"},
                {"chr1\t200\t.\tT\tG\t400.00\tPASS\tAC=1;AF=0.250;AN=4;DP=50;QD=8.00\t"
                        + "GT:AD:DP:GQ:PL\t" + het + "\t0/0:20,0:20:60:0,60,900\n",
                 "chr1\t200\t.\tT\tG\t400.00\tPASS\tAC=1;AF=0.250;AN=4;DP=52;QD=8.00\t"
                        + "GT:AD:DP:GQ:PL\t" + het + "\t0/0:20,0:20:60:0,60,900\n"},
                {"chr1\t300\t.\tT\tA\t350.00\tPASS\tAC=1;AF=0.250;AN=4;DP=40;"
                        + "InbreedingCoeff=-0.1000;QD=8.75\tGT:AD:DP:GQ:PL\t" + het
                        + "\t0/0:10,0:10:30:0,30,450\n",
                 "chr1\t300\t.\tT\tA\t350.00\tPASS\tAC=1;AF=0.250;AN=4;DP=40;"
                        + "InbreedingCoeff=-0.1100;QD=8.75\tGT:AD:DP:GQ:PL\t" + het
                        + "\t0/0:10,0:10:30:0,30,450\n"},
                {"chr1\t400\t.\tT\tC\t300.00\tPASS\tAC=1;AF=0.250;AN=4;DP=30;QD=10.00\t"
                        + "GT:AD:DP:GQ:PL\t" + het + "\t0/0:12,0:12:36:0,36,500\n",
                 "chr1\t400\t.\tT\tC\t300.00\tPASS\tAC=1;AF=0.250;AN=4;DP=30;QD=12.00\t"
                        + "GT:AD:DP:GQ:PL\t" + het + "\t0/0:12,0:12:36:0,36,500\n"},
                {"chr1\t500\t.\tT\tC,G\t600.00\tPASS\tAC=1,1;AF=0.250,0.250;AN=4;DP=60\t"
                        + "GT:AD:DP:GQ:PL\t0/1:15,15,0:30:99:300,0,300,345,345,690\t"
                        + "0/2:15,0,15:30:99:300,345,690,0,345,300\n",
                 "chr1\t500\t.\tT\tC,G\t600.00\tPASS\tAC=1;AF=0.250,0.250;AN=4;DP=60\t"
                        + "GT:AD:DP:GQ:PL\t0/1:15,15,0:30:99:300,0,300,345,345,690\t"
                        + "0/2:15,0,15:30:99:300,345,690,0,345,300\n"},
                {"chr1\t600\t.\tT\tA\t250.00\tPASS\tAC=1;AF=0.250;AN=4;DP=40\t"
                        + "GT:AD:DP:GQ:PL\t0/1:12,13:25:70:70,0,300\t0/0:15,0:15:45:0,45,600\n",
                 "chr1\t600\t.\tT\tA\t250.00\tPASS\tAC=1;AF=0.250;AN=4;DP=40\t"
                        + "GT:AD:DP:GQ:PL\t0/1:12,13:25:55:55,0,300\t0/0:15,0:15:45:0,45,600\n"},
        };
        final StringBuilder vcfExpected = new StringBuilder(vcfHeader);
        final StringBuilder vcfActual = new StringBuilder(vcfHeader);
        for (final String[] site : sites) {
            vcfExpected.append(site[0]);
            vcfActual.append(site.length > 1 ? site[1] : site[0]);
        }
        Files.writeString(dir.resolve("vcfc_expected.vcf"), vcfExpected.toString(),
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("vcfc_actual.vcf"), vcfActual.toString(),
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("vcfc_plain.vcf"), vcfHeader.replace("\ts2\n", "\n")
                + "chr1\t100\t.\tT\tC\t500.30\tPASS\tAC=1;AF=0.500;AN=2;DP=30\t"
                + "GT:AD:DP:GQ:PL\t" + het + "\n", StandardCharsets.UTF_8);
        // A GVCF pair whose every variant calls one alternate of two, so the trim drops the other
        // and the record's annotations go through the engine: actual differs in DP at 100 (claimed
        // by Coverage), in ReadPosRankSum at 200, in the dropped allele's AS_RAW_MQ at 300 (subset
        // away) and in a called allele's AS_SB_TABLE at 400 (claimed by AS_StrandOddsRatio).
        final String trimHeader = gvcfHeader.replace("##INFO=<ID=BaseQRankSum",
                "##INFO=<ID=AS_RAW_MQ,Number=1,Type=String,Description=\"AS_RAW_MQ\">\n"
                + "##INFO=<ID=AS_SB_TABLE,Number=1,Type=String,Description=\"AS_SB_TABLE\">\n"
                + "##INFO=<ID=BaseQRankSum");
        final String trimGenotype = "\tGT:AD:DP:GQ:PL\t0/1:15,15,0,0:30:99:"
                + "300,0,300,345,345,690,345,345,690,690\n";
        final String[][] trim = {
                {"chr1\t1\t.\tA\t<NON_REF>" + String.format(block, 99)},
                {"chr1\t100\t.\tT\tC,G,<NON_REF>\t300.00\t.\tDP=30;MLEAC=1,0,0" + trimGenotype,
                 "chr1\t100\t.\tT\tC,G,<NON_REF>\t300.00\t.\tDP=32;MLEAC=1,0,0" + trimGenotype},
                {"chr1\t101\t.\tA\t<NON_REF>" + String.format(block, 199)},
                {"chr1\t200\t.\tT\tA,G,<NON_REF>\t300.00\t.\tDP=30;ReadPosRankSum=1.200" + trimGenotype,
                 "chr1\t200\t.\tT\tA,G,<NON_REF>\t300.00\t.\tDP=30;ReadPosRankSum=1.500" + trimGenotype},
                {"chr1\t201\t.\tA\t<NON_REF>" + String.format(block, 299)},
                {"chr1\t300\t.\tT\tC,A,<NON_REF>\t300.00\t.\tAS_RAW_MQ=54000.00|54000.00|100.00|0.00;DP=30"
                        + trimGenotype,
                 "chr1\t300\t.\tT\tC,A,<NON_REF>\t300.00\t.\tAS_RAW_MQ=54000.00|54000.00|900.00|0.00;DP=30"
                        + trimGenotype},
                {"chr1\t301\t.\tA\t<NON_REF>" + String.format(block, 399)},
                {"chr1\t400\t.\tT\tG,C,<NON_REF>\t300.00\t.\tAS_SB_TABLE=8,7|8,7|0,0|0,0;DP=30" + trimGenotype,
                 "chr1\t400\t.\tT\tG,C,<NON_REF>\t300.00\t.\tAS_SB_TABLE=8,7|5,10|0,0|0,0;DP=30" + trimGenotype},
                {"chr1\t401\t.\tA\t<NON_REF>" + String.format(block, 2000)},
        };
        final StringBuilder trimExpected = new StringBuilder(trimHeader);
        final StringBuilder trimActual = new StringBuilder(trimHeader);
        for (final String[] site : trim) {
            trimExpected.append(site[0]);
            trimActual.append(site.length > 1 ? site[1] : site[0]);
        }
        Files.writeString(dir.resolve("vcfc_trim_expected.g.vcf"), trimExpected.toString(),
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("vcfc_trim_actual.g.vcf"), trimActual.toString(),
                StandardCharsets.UTF_8);
        for (final String name : new String[] {"vcfc_expected.g.vcf", "vcfc_same.g.vcf",
                "vcfc_actual.g.vcf", "vcfc_expected.vcf", "vcfc_actual.vcf", "vcfc_plain.vcf",
                "vcfc_trim_expected.g.vcf", "vcfc_trim_actual.g.vcf"}) {
            htsjdk.tribble.index.IndexFactory.createDynamicIndex(
                            dir.resolve(name), new htsjdk.variant.vcf.VCFCodec(),
                            htsjdk.tribble.index.IndexFactory.IndexBalanceApproach.FOR_SEEK_TIME)
                    .write(dir.resolve(name + ".idx"));
        }
    }

    static void referenceBlockFixtures(final Path dir) throws Exception {
        final String header = "##fileformat=VCFv4.2\n"
                + "##ALT=<ID=NON_REF,Description=\"Any other allele\">\n"
                + "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n"
                + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                + "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n"
                + "##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"Minimum depth\">\n"
                + "##contig=<ID=chr1,length=100000>\n"
                + "##contig=<ID=chr2,length=100000>\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
        Files.writeString(dir.resolve("rbc_truth.g.vcf"), header + "\tS1\n"
                + "chr1\t1\t.\tA\t<NON_REF>\t.\t.\tEND=100\tGT:GQ:MIN_DP\t0/0:40:10\n"
                + "chr1\t101\t.\tA\tC,<NON_REF>\t50\t.\t.\tGT:GQ\t0/1:50\n"
                + "chr1\t102\t.\tC\t<NON_REF>\t.\t.\tEND=300\tGT:GQ:MIN_DP\t0/0:60:20\n"
                + "chr1\t301\t.\tG\t<NON_REF>\t.\t.\tEND=301\tGT:GQ:MIN_DP\t0/0:99:30\n"
                + "chr2\t10\t.\tT\t<NON_REF>\t.\t.\tEND=50\tGT:GQ:MIN_DP\t0/0:20:5\n",
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("rbc_eval.g.vcf"), header + "\tS1\n"
                + "chr1\t1\t.\tA\t<NON_REF>\t.\t.\tEND=50\tGT:GQ:MIN_DP\t0/0:30:10\n"
                + "chr1\t51\t.\tT\t<NON_REF>\t.\t.\tEND=200\tGT:GQ:MIN_DP\t0/0:45:12\n"
                + "chr1\t201\t.\tA\tG,<NON_REF>\t60\t.\t.\tGT:GQ\t1/1:60\n"
                + "chr1\t202\t.\tC\t<NON_REF>\t.\t.\tEND=301\tGT:GQ:MIN_DP\t0/0:99:25\n"
                + "chr2\t20\t.\tT\t<NON_REF>\t.\t.\tEND=40\tGT:GQ:MIN_DP\t0/0:20:5\n",
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("rbc_multi.g.vcf"), header + "\tS1\tS2\n"
                + "chr1\t1\t.\tA\t<NON_REF>\t.\t.\tEND=100\tGT:GQ\t0/0:40\t0/0:30\n",
                StandardCharsets.UTF_8);
    }

    /**
     * What `SVAnnotate` reads: SVs of every type the rules tell apart, a protein-coding GTF and a
     * non-coding BED.
     *
     * `sv_genes.gtf` holds `alpha` on the plus strand, two exons with CDS, start and stop codons and
     * UTRs, and `beta` on the minus strand, one exon and a CDS, in the GENCODE form the codec
     * accepts. `sv_noncoding.bed` has an enhancer and a silencer. `sv_annotate.vcf` places a
     * deletion in a CDS, a duplication in a UTR, a deletion in the enhancer far from both genes, a
     * duplication spanning `beta`, an insertion in an intron, an inversion spanning `alpha`, a
     * breakend pair short enough for `--max-breakend-as-cnv-length`, a multiallelic CNV, a complex
     * `dupINV` and a translocation.
     */
    static void svAnnotateFixtures(final Path dir) throws Exception {
        Files.writeString(dir.resolve("sv_genes.gtf"), "chr1\tHAVANA\tgene\t1000\t3000\t.\t+\t.\tgene_id \"GA.1\"; gene_type \"protein_coding\"; gene_name \"alpha\"; level 2; havana_gene \"OTTHUMG1.1\";\n" + "chr1\tHAVANA\ttranscript\t1000\t3000\t.\t+\t.\tgene_id \"GA.1\"; transcript_id \"TA.1\"; gene_type \"protein_coding\"; gene_name \"alpha\"; transcript_type \"protein_coding\"; transcript_name \"TA.1\"; level 2; tag \"basic\"; havana_gene \"OTTHUMG1.1\";\n" + "chr1\tHAVANA\texon\t1000\t1200\t.\t+\t.\tgene_id \"GA.1\"; transcript_id \"TA.1\"; gene_type \"protein_coding\"; gene_name \"alpha\"; transcript_type \"protein_coding\"; transcript_name \"TA.1\"; level 2; exon_number 1; exon_id \"TA.1.1\";\n" + "chr1\tHAVANA\texon\t2000\t3000\t.\t+\t.\tgene_id \"GA.1\"; transcript_id \"TA.1\"; gene_type \"protein_coding\"; gene_name \"alpha\"; transcript_type \"protein_coding\"; transcript_name \"TA.1\"; level 2; exon_number 2; exon_id \"TA.1.2\";\n" + "chr1\tHAVANA\tCDS\t1100\t1200\t.\t+\t.\tgene_id \"GA.1\"; transcript_id \"TA.1\"; gene_type \"protein_coding\"; gene_name \"alpha\"; transcript_type \"protein_coding\"; transcript_name \"TA.1\"; level 2; exon_number 1; exon_id \"TA.1.1\";\n" + "chr1\tHAVANA\tCDS\t2000\t2800\t.\t+\t.\tgene_id \"GA.1\"; transcript_id \"TA.1\"; gene_type \"protein_coding\"; gene_name \"alpha\"; transcript_type \"protein_coding\"; transcript_name \"TA.1\"; level 2; exon_number 2; exon_id \"TA.1.2\";\n" + "chr1\tHAVANA\tstart_codon\t1100\t1102\t.\t+\t.\tgene_id \"GA.1\"; transcript_id \"TA.1\"; gene_type \"protein_coding\"; gene_name \"alpha\"; transcript_type \"protein_coding\"; transcript_name \"TA.1\"; level 2; exon_number 1; exon_id \"TA.1.1\";\n" + "chr1\tHAVANA\tstop_codon\t2798\t2800\t.\t+\t.\tgene_id \"GA.1\"; transcript_id \"TA.1\"; gene_type \"protein_coding\"; gene_name \"alpha\"; transcript_type \"protein_coding\"; transcript_name \"TA.1\"; level 2; exon_number 2; exon_id \"TA.1.2\";\n" + "chr1\tHAVANA\tUTR\t1000\t1099\t.\t+\t.\tgene_id \"GA.1\"; transcript_id \"TA.1\"; gene_type \"protein_coding\"; gene_name \"alpha\"; transcript_type \"protein_coding\"; transcript_name \"TA.1\"; level 2; exon_number 1; exon_id \"TA.1.1\";\n" + "chr1\tHAVANA\tUTR\t2801\t3000\t.\t+\t.\tgene_id \"GA.1\"; transcript_id \"TA.1\"; gene_type \"protein_coding\"; gene_name \"alpha\"; transcript_type \"protein_coding\"; transcript_name \"TA.1\"; level 2; exon_number 2; exon_id \"TA.1.2\";\n" + "chr1\tHAVANA\tgene\t10000\t12000\t.\t-\t.\tgene_id \"GB.1\"; gene_type \"protein_coding\"; gene_name \"beta\"; level 2; havana_gene \"OTTHUMG2.1\";\n" + "chr1\tHAVANA\ttranscript\t10000\t12000\t.\t-\t.\tgene_id \"GB.1\"; transcript_id \"TB.1\"; gene_type \"protein_coding\"; gene_name \"beta\"; transcript_type \"protein_coding\"; transcript_name \"TB.1\"; level 2; tag \"basic\"; havana_gene \"OTTHUMG2.1\";\n" + "chr1\tHAVANA\texon\t10000\t12000\t.\t-\t.\tgene_id \"GB.1\"; transcript_id \"TB.1\"; gene_type \"protein_coding\"; gene_name \"beta\"; transcript_type \"protein_coding\"; transcript_name \"TB.1\"; level 2; exon_number 1; exon_id \"TB.1.1\";\n" + "chr1\tHAVANA\tCDS\t10200\t11800\t.\t-\t.\tgene_id \"GB.1\"; transcript_id \"TB.1\"; gene_type \"protein_coding\"; gene_name \"beta\"; transcript_type \"protein_coding\"; transcript_name \"TB.1\"; level 2; exon_number 1; exon_id \"TB.1.1\";\n", StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sv_noncoding.bed"),
                "chr1\t4000\t4500\tenhancer\t.\t+\nchr1\t20000\t20100\tsilencer\t.\t-\n",
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sv_annotate.vcf"), "##fileformat=VCFv4.2\n"
                + "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">\n"
                + "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Length\">\n"
                + "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n"
                + "##INFO=<ID=CHR2,Number=1,Type=String,Description=\"Second contig\">\n"
                + "##INFO=<ID=END2,Number=1,Type=Integer,Description=\"Second end\">\n"
                + "##INFO=<ID=STRANDS,Number=1,Type=String,Description=\"Strands\">\n"
                + "##INFO=<ID=CPX_TYPE,Number=1,Type=String,Description=\"Complex type\">\n"
                + "##INFO=<ID=CPX_INTERVALS,Number=.,Type=String,Description=\"Complex intervals\">\n"
                + "##contig=<ID=chr1,length=100000>\n"
                + "##contig=<ID=chr2,length=100000>\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                + "chr1\t1150\tdel_cds\tN\t<DEL>\t.\tPASS\tEND=1180;SVTYPE=DEL;SVLEN=31\n"
                + "chr1\t1300\tins_intron\tN\t<INS:ME>\t.\tPASS\tEND=1301;SVTYPE=INS;SVLEN=300\n"
                + "chr1\t2850\tdup_utr\tN\t<DUP>\t.\tPASS\tEND=2900;SVTYPE=DUP;SVLEN=51\n"
                + "chr1\t4100\tdel_enh\tN\t<DEL>\t.\tPASS\tEND=4200;SVTYPE=DEL;SVLEN=101\n"
                + "chr1\t500\tinv_span\tN\t<INV>\t.\tPASS\tEND=3500;SVTYPE=INV;SVLEN=3001\n"
                + "chr1\t9000\tdup_span\tN\t<DUP>\t.\tPASS\tEND=13000;SVTYPE=DUP;SVLEN=4001\n"
                + "chr1\t10500\tcnv\tN\t<CNV>\t.\tPASS\tEND=10800;SVTYPE=CNV;SVLEN=301\n"
                + "chr1\t11500\tbnd_short\tN\tN[chr1:11900[\t.\tPASS\tSVTYPE=BND;CHR2=chr1;END2=11900;STRANDS=+-;SVLEN=400\n"
                + "chr1\t15000\tcpx\tN\t<CPX>\t.\tPASS\tEND=16000;SVTYPE=CPX;SVLEN=1000;CPX_TYPE=dupINV;CPX_INTERVALS=DUP_chr1:2500-2700,INV_chr1:2700-16000\n"
                + "chr1\t20050\tctx\tN\t<CTX>\t.\tPASS\tEND=20050;SVTYPE=CTX;CHR2=chr2;END2=500\n",
                StandardCharsets.UTF_8);
    }

    /**
     * What `SVCluster` reads: a reference the SV calls fit on, calls that group, and ploidies.
     *
     * `sv_reference.fasta` names chr1 and chr2 at 100 kb, the lengths the SV fixtures' headers
     * declare. `sv_cluster_input.vcf` holds three overlapping deletions (two with split-read or
     * paired-end evidence and one depth-only, which the breakpoints ignore), two duplications, two
     * insertions of different mobile-element subtypes, an inversion, two breakends to the same far
     * end, and a depth-only deletion and duplication that only `--enable-cnv` groups into a CNV.
     * Every genotype carries `ECN`, which carrier counting requires. `sv_ploidy.tsv` gives both
     * samples a ploidy of two; `sv_ploidy_haploid.tsv` gives `s2` one on chr1, which only a sample
     * `--fast-mode` dropped ever reads.
     */
    static void svClusterFixtures(final Path dir) throws Exception {
        try (final htsjdk.samtools.reference.FastaReferenceWriter writer =
                     new htsjdk.samtools.reference.FastaReferenceWriterBuilder()
                             .setFastaFile(dir.resolve("sv_reference.fasta"))
                             .setMakeFaiOutput(true)
                             .setMakeDictOutput(true)
                             .build()) {
            final StringBuilder bases = new StringBuilder();
            for (int i = 0; i < 100000; i++) {
                bases.append("ACGT".charAt(i % 4));
            }
            writer.startSequence("chr1").appendBases(bases.toString());
            writer.startSequence("chr2").appendBases(bases.toString());
        }
        final String header = "##fileformat=VCFv4.2\n"
                + "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">\n"
                + "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Length\">\n"
                + "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n"
                + "##INFO=<ID=ALGORITHMS,Number=.,Type=String,Description=\"Algorithms\">\n"
                + "##INFO=<ID=EVIDENCE,Number=.,Type=String,Description=\"Evidence\">\n"
                + "##INFO=<ID=CHR2,Number=1,Type=String,Description=\"Second contig\">\n"
                + "##INFO=<ID=END2,Number=1,Type=Integer,Description=\"Second end\">\n"
                + "##INFO=<ID=STRANDS,Number=1,Type=String,Description=\"Strands\">\n"
                + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                + "##FORMAT=<ID=ECN,Number=1,Type=Integer,Description=\"Expected copy number\">\n"
                + "##contig=<ID=chr1,length=100000>\n"
                + "##contig=<ID=chr2,length=100000>\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n";
        Files.writeString(dir.resolve("sv_cluster_input.vcf"), header
                + "chr1\t1000\td1\tN\t<DEL>\t.\tPASS\tEND=2000;SVTYPE=DEL;ALGORITHMS=manta;EVIDENCE=PE,SR\tGT:ECN\t0/1:2\t0/0:2\n"
                + "chr1\t1050\td2\tN\t<DEL>\t.\tPASS\tEND=2050;SVTYPE=DEL;ALGORITHMS=wham;EVIDENCE=PE\tGT:ECN\t0/0:2\t0/1:2\n"
                + "chr1\t1100\td3\tN\t<DEL>\t.\tLowQual\tEND=1990;SVTYPE=DEL;ALGORITHMS=depth;EVIDENCE=RD\tGT:ECN\t0/1:2\t0/1:2\n"
                + "chr1\t5000\tu1\tN\t<DUP>\t.\tPASS\tEND=8000;SVTYPE=DUP;ALGORITHMS=depth\tGT:ECN\t0/1:2\t0/0:2\n"
                + "chr1\t5100\tu2\tN\t<DUP>\t.\tPASS\tEND=8100;SVTYPE=DUP;ALGORITHMS=depth\tGT:ECN\t0/0:2\t0/1:2\n"
                + "chr1\t20000\ti1\tN\t<INS:ME:ALU>\t.\tPASS\tEND=20001;SVTYPE=INS;SVLEN=300;ALGORITHMS=manta;STRANDS=+-\tGT:ECN\t1/1:2\t0/0:2\n"
                + "chr1\t20020\ti2\tN\t<INS:ME:LINE1>\t.\tPASS\tEND=20021;SVTYPE=INS;SVLEN=310;ALGORITHMS=melt;STRANDS=+-\tGT:ECN\t0/0:2\t0/1:2\n"
                + "chr1\t40000\tv1\tN\t<INV>\t.\tPASS\tEND=42000;SVTYPE=INV;ALGORITHMS=manta;STRANDS=++\tGT:ECN\t0/1:2\t0/0:2\n"
                + "chr2\t3000\tb1\tN\t<BND>\t.\tPASS\tSVTYPE=BND;CHR2=chr2;END2=60000;STRANDS=+-;ALGORITHMS=manta\tGT:ECN\t0/1:2\t0/0:2\n"
                + "chr2\t3010\tb2\tN\t<BND>\t.\tPASS\tSVTYPE=BND;CHR2=chr2;END2=60010;STRANDS=+-;ALGORITHMS=wham\tGT:ECN\t0/0:2\t0/1:2\n"
                + "chr2\t9000\tc1\tN\t<DEL>\t.\tPASS\tEND=9500;SVTYPE=DEL;ALGORITHMS=depth\tGT:ECN\t0/1:2\t0/0:2\n"
                + "chr2\t9020\tc2\tN\t<DUP>\t.\tPASS\tEND=9510;SVTYPE=DUP;ALGORITHMS=depth\tGT:ECN\t0/0:2\t0/1:2\n",
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sv_ploidy.tsv"),
                "SAMPLE\tchr1\tchr2\ns1\t2\t2\ns2\t2\t2\n", StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sv_ploidy_haploid.tsv"),
                "SAMPLE\tchr1\tchr2\ns1\t2\t2\ns2\t1\t2\n", StandardCharsets.UTF_8);
        // What `GroupedSVCluster` adds to them: a track over the deletions and the insertions, the
        // strata to group by, and the thresholds per group, in full and with one group missing,
        // which `onTraversalStart` refuses after the writer exists.
        Files.writeString(dir.resolve("sv_grp_track.bed"),
                "chr1\t899\t2100\nchr1\t19989\t20030\n", StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sv_grp_strata.tsv"),
                "NAME\tSVTYPE\tMIN_SIZE\tMAX_SIZE\tTRACKS\n"
                + "DEL_small\tDEL\t50\t5000\tNA\n"
                + "DEL_large\tDEL\t5000\tNA\tNA\n"
                + "DUP_all\tDUP\tNA\tNA\tNA\n"
                + "INS_tr\tINS\tNA\tNA\tTR\n"
                + "BND_all\tBND\tNA\tNA\tNA\n", StandardCharsets.UTF_8);
        final String clustering = "NAME\tRECIPROCAL_OVERLAP\tSIZE_SIMILARITY\tBREAKEND_WINDOW\tSAMPLE_OVERLAP\n"
                + "DEL_small\t0.5\t0.0\t500\t0.0\n"
                + "DEL_large\t0.8\t0.0\t1000\t0.0\n"
                + "DUP_all\t0.8\t0.0\t1000\t0.0\n"
                + "INS_tr\t0.1\t0.0\t100\t0.0\n";
        Files.writeString(dir.resolve("sv_grp_clustering.tsv"),
                clustering + "BND_all\t0.0\t0.0\t50\t0.0\n", StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sv_grp_clustering_short.tsv"), clustering,
                StandardCharsets.UTF_8);
    }

    /**
     * What `SVConcordance` compares: a truth and an evaluation SV callset sharing one sample.
     *
     * Each eval record sits near a truth record of its type, except one deletion with nothing near
     * it (a false positive) and a CNV, whose copy numbers are compared instead of its genotypes.
     * `s1` is in both files and `s2`, `s3` in one each, so only `s1` is annotated. The truth
     * insertion carries AC, AF and AN, which are copied rather than recounted. `sv_eval_sites.vcf`
     * is the eval file without samples, which gets no allele counts of its own.
     */
    static void svConcordanceFixtures(final Path dir) throws Exception {
        final String lines = "##fileformat=VCFv4.2\n"
                + "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">\n"
                + "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Length\">\n"
                + "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n"
                + "##INFO=<ID=ALGORITHMS,Number=.,Type=String,Description=\"Algorithms\">\n"
                + "##INFO=<ID=CHR2,Number=1,Type=String,Description=\"Second contig\">\n"
                + "##INFO=<ID=END2,Number=1,Type=Integer,Description=\"Second end\">\n"
                + "##INFO=<ID=STRANDS,Number=1,Type=String,Description=\"Strands\">\n"
                + "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count\">\n"
                + "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">\n"
                + "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Allele number\">\n"
                + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                + "##FORMAT=<ID=CN,Number=1,Type=Integer,Description=\"Copy number\">\n"
                + "##contig=<ID=chr1,length=100000>\n"
                + "##contig=<ID=chr2,length=100000>\n";
        final String columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
        Files.writeString(dir.resolve("sv_truth.vcf"), lines + columns + "\ts1\ts2\n"
                + "chr1\t1000\tt_del\tN\t<DEL>\t.\tPASS\tEND=1300;SVTYPE=DEL;ALGORITHMS=manta\tGT\t0/1\t1/1\n"
                + "chr1\t5000\tt_dup\tN\t<DUP>\t.\tPASS\tEND=6000;SVTYPE=DUP;ALGORITHMS=depth\tGT\t0/1\t0/0\n"
                + "chr1\t30000\tt_ins\tN\t<INS>\t.\tPASS\tEND=30001;SVTYPE=INS;SVLEN=400;ALGORITHMS=manta;AC=3;AF=0.75;AN=4\tGT\t1/1\t0/1\n"
                + "chr1\t40000\tt_cnv\tN\t<DEL>,<DUP>\t.\tPASS\tEND=45000;SVTYPE=CNV;ALGORITHMS=depth\tGT:CN\t./.:1\t./.:3\n"
                + "chr2\t2000\tt_bnd\tN\t<BND>\t.\tPASS\tSVTYPE=BND;CHR2=chr2;END2=9000;STRANDS=+-;ALGORITHMS=manta\tGT\t0/1\t0/0\n",
                StandardCharsets.UTF_8);
        final String evalRecords =
                "chr1\t1010\te_del\tN\t<DEL>\t.\tPASS\tEND=1290;SVTYPE=DEL;SVLEN=-280;ALGORITHMS=manta"
                + "\tchr1\t5100\te_dup\tN\t<DUP>\t.\t.\tEND=6100;SVTYPE=DUP;ALGORITHMS=depth"
                + "\tchr1\t20000\te_fp\tN\t<DEL>\t.\tPASS\tEND=21000;SVTYPE=DEL;ALGORITHMS=manta"
                + "\tchr1\t30050\te_ins\tN\t<INS>\t.\tPASS\tEND=30051;SVTYPE=INS;SVLEN=380;ALGORITHMS=manta"
                + "\tchr1\t40100\te_cnv\tN\t<DEL>,<DUP>\t.\tPASS\tEND=45100;SVTYPE=CNV;ALGORITHMS=depth"
                + "\tchr2\t2010\te_bnd\tN\t<BND>\t.\tPASS\tSVTYPE=BND;CHR2=chr2;END2=9005;STRANDS=+-;ALGORITHMS=manta";
        final String[] records = evalRecords.split("\t(?=chr[12]\t)");
        final String[] genotypes = {"GT\t0/1\t0/0", "GT\t1/1\t./.", "GT\t0/1\t0/1", "GT\t1/1\t0/1",
                "GT:CN\t./.:1\t./.:2", "GT\t0/1\t0/0"};
        final StringBuilder eval = new StringBuilder(lines + columns + "\ts1\ts3\n");
        final StringBuilder sites = new StringBuilder(lines + columns.replace("\tFORMAT", "") + "\n");
        for (int i = 0; i < records.length; i++) {
            eval.append(records[i]).append('\t').append(genotypes[i]).append('\n');
            sites.append(records[i]).append('\n');
        }
        Files.writeString(dir.resolve("sv_eval.vcf"), eval.toString(), StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sv_eval_sites.vcf"), sites.toString(), StandardCharsets.UTF_8);
    }

    /**
     * What `SVStratify` reads: SV calls of every type the engine tells apart, two BED tracks, and
     * two stratification tables.
     *
     * `sv_calls.vcf` has a small and a large deletion, a duplication, an insertion with a length and
     * one without, an inversion and a breakend to chr2. `sv_bad.vcf` is the same header over a
     * deletion with no `ALGORITHMS`, which `SVCallRecordUtils.create` refuses inside `apply`.
     * `sv_rm.bed` covers the small deletion, the insertion and the breakend's far end; `sv_sd.bed`
     * part of the large deletion and the inversion. `sv_strata.tsv` names only the RM track and its
     * strata are mutually exclusive; `sv_overlap.tsv` names both tracks and has two deletion strata
     * one record can match at once, which only `--allow-multiple-matches` lets through. The two
     * `.list` files expand `--track-name` and `--track-intervals` to both tracks.
     */
    static void svStratifyFixtures(final Path dir) throws Exception {
        final String header = "##fileformat=VCFv4.2\n"
                + "##ALT=<ID=DEL,Description=\"Deletion\">\n"
                + "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">\n"
                + "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Length\">\n"
                + "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n"
                + "##INFO=<ID=ALGORITHMS,Number=.,Type=String,Description=\"Algorithms\">\n"
                + "##INFO=<ID=EVIDENCE,Number=.,Type=String,Description=\"Evidence\">\n"
                + "##INFO=<ID=CHR2,Number=1,Type=String,Description=\"Second contig\">\n"
                + "##INFO=<ID=END2,Number=1,Type=Integer,Description=\"Second end\">\n"
                + "##INFO=<ID=STRANDS,Number=1,Type=String,Description=\"Strands\">\n"
                + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                + "##contig=<ID=chr1,length=100000>\n"
                + "##contig=<ID=chr2,length=100000>\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n";
        Files.writeString(dir.resolve("sv_calls.vcf"), header
                + "chr1\t1000\tdel_small\tN\t<DEL>\t.\tPASS\tEND=1300;SVTYPE=DEL;SVLEN=-300;ALGORITHMS=manta;EVIDENCE=PE,SR\tGT\t0/1\n"
                + "chr1\t5000\tdel_large\tN\t<DEL>\t.\tPASS\tEND=15000;SVTYPE=DEL;ALGORITHMS=depth;EVIDENCE=RD\tGT\t0/1\n"
                + "chr1\t20000\tdup1\tN\t<DUP>\t.\tPASS\tEND=22000;SVTYPE=DUP;ALGORITHMS=depth\tGT\t0/1\n"
                + "chr1\t30000\tins1\tN\t<INS>\t.\tPASS\tEND=30001;SVTYPE=INS;SVLEN=400;ALGORITHMS=manta;STRANDS=+-\tGT\t1/1\n"
                + "chr1\t40000\tinv1\tN\t<INV>\t.\tPASS\tEND=41000;SVTYPE=INV;ALGORITHMS=manta;STRANDS=++\tGT\t0/1\n"
                + "chr1\t50000\tbnd1\tN\t<BND>\t.\tPASS\tSVTYPE=BND;CHR2=chr2;END2=7000;ALGORITHMS=manta;STRANDS=+-\tGT\t0/1\n"
                + "chr2\t8000\tins_undef\tN\t<INS>\t.\tPASS\tSVTYPE=INS;SVLEN=-1;ALGORITHMS=melt\tGT\t0/1\n",
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sv_bad.vcf"), header
                + "chr1\t1000\tdel_small\tN\t<DEL>\t.\tPASS\tEND=1300;SVTYPE=DEL;ALGORITHMS=manta\tGT\t0/1\n"
                + "chr1\t5000\tno_algorithms\tN\t<DEL>\t.\tPASS\tEND=15000;SVTYPE=DEL\tGT\t0/1\n",
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sv_rm.bed"),
                "chr1\t899\t1400\nchr1\t29989\t30010\nchr2\t6989\t7010\n", StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sv_sd.bed"),
                "chr1\t4999\t10000\nchr1\t39999\t41000\n", StandardCharsets.UTF_8);
        final String columns = "NAME\tSVTYPE\tMIN_SIZE\tMAX_SIZE\tTRACKS\n";
        Files.writeString(dir.resolve("sv_strata.tsv"), columns
                + "DEL_small\tDEL\t50\t5000\tNA\n"
                + "DEL_large\tDEL\t5000\tNA\tNA\n"
                + "DUP_any\tDUP\tNA\tNA\tNA\n"
                + "INS_rm\tINS\tNA\tNA\tRM\n"
                + "INV_any\tINV\t-1\t-1\t-1\n"
                + "BND_rm\tBND\tNA\tNA\tRM\n", StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sv_overlap.tsv"), columns
                + "DEL_any\tDEL\tNA\tNA\tNA\n"
                + "DEL_rm\tDEL\tNA\tNA\tRM\n"
                + "INV_sd\tINV\tNA\tNA\tSD\n"
                + "INS_rm\tINS\tNA\tNA\tRM,SD\n", StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sv_track_names.list"), "RM\nSD\n", StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sv_track_files.list"),
                "/work/fixtures/sv_rm.bed\n/work/fixtures/sv_sd.bed\n", StandardCharsets.UTF_8);
    }

    /**
     * What `FilterAlignmentArtifacts` reads: a reference with its BWA-MEM image, reads, and calls.
     *
     * `faa_ref.fasta` is two random contigs, and `faa.img` is the reference's own
     * `BwaMemIndexImageCreator` over it. `faa.bam` (sample `tumor`) and `faa2.bam` (sample
     * `normal`) tile both contigs with reads that copy the reference base for base, all `M`, so
     * that NO read supports any call: the tool's realignment (the Mutect2 assembler, the PairHMM
     * and BWA-MEM over the unitigs) then has nothing to realign, and what a row measures is the
     * walker around it: which calls are read, which are skipped as filtered, and what the output
     * carries. `faa.vcf` and `faa2.vcf` hold SNPs, insertions, deletions and a two-allele SNP,
     * some of them `LowQual`, on both contigs, indexed for `-L`.
     */
    static void filterAlignmentArtifactsFixtures(final Path dir) throws Exception {
        final java.util.Random random = new java.util.Random(31415L);
        final String bases = "ACGT";
        final String[] names = {"chr1", "chr2"};
        final int[] lengths = {6000, 3000};
        final String[] sequences = new String[2];
        try (final htsjdk.samtools.reference.FastaReferenceWriter reference =
                     new htsjdk.samtools.reference.FastaReferenceWriterBuilder()
                             .setFastaFile(dir.resolve("faa_ref.fasta"))
                             .setMakeFaiOutput(true)
                             .setMakeDictOutput(true)
                             .build()) {
            for (int c = 0; c < 2; c++) {
                final StringBuilder sequence = new StringBuilder();
                for (int i = 0; i < lengths[c]; i++) {
                    sequence.append(bases.charAt(random.nextInt(4)));
                }
                sequences[c] = sequence.toString();
                reference.startSequence(names[c]).appendBases(sequences[c]);
            }
        }
        new org.broadinstitute.hellbender.tools.BwaMemIndexImageCreator().instanceMain(new String[] {
                "-I", dir.resolve("faa_ref.fasta").toString(), "-O", dir.resolve("faa.img").toString()});

        for (final String[] bam : new String[][] {{"faa.bam", "tumor", "37"}, {"faa2.bam", "normal", "53"}}) {
            final SAMFileHeader header = new SAMFileHeader();
            final SAMSequenceDictionary dictionary = new SAMSequenceDictionary();
            for (int c = 0; c < 2; c++) {
                dictionary.addSequence(new SAMSequenceRecord(names[c], lengths[c]));
            }
            header.setSequenceDictionary(dictionary);
            header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
            final SAMReadGroupRecord group = new SAMReadGroupRecord("rg_" + bam[1]);
            group.setSample(bam[1]);
            group.setLibrary("lib_" + bam[1]);
            group.setPlatform("ILLUMINA");
            header.addReadGroup(group);
            final int step = Integer.parseInt(bam[2]);
            try (final SAMFileWriter writer = new SAMFileWriterFactory().setCreateIndex(true)
                    .makeBAMWriter(header, true, dir.resolve(bam[0]).toFile())) {
                int n = 0;
                for (int c = 0; c < 2; c++) {
                    for (int start = 1; start + 100 <= lengths[c]; start += step) {
                        final SAMRecord record = new SAMRecord(header);
                        record.setReadName(bam[1] + ":" + (n++));
                        record.setReferenceName(names[c]);
                        record.setAlignmentStart(start);
                        record.setCigarString("100M");
                        record.setMappingQuality(60);
                        record.setReadString(sequences[c].substring(start - 1, start + 99));
                        record.setBaseQualityString("I".repeat(100));
                        record.setAttribute("RG", "rg_" + bam[1]);
                        writer.addAlignment(record);
                    }
                }
            }
        }

        final String header = "##fileformat=VCFv4.2\n"
                + "##FILTER=<ID=LowQual,Description=\"Low quality\">\n"
                + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                + "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n"
                + "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n"
                + "##contig=<ID=chr1,length=6000>\n##contig=<ID=chr2,length=3000>\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ttumor\n";
        for (final String[] calls : new String[][] {{"faa.vcf", "1"}, {"faa2.vcf", "2"}}) {
            final java.util.Random draw = new java.util.Random(Long.parseLong(calls[1]) * 7919L);
            final StringBuilder text = new StringBuilder(header);
            for (int c = 0; c < 2; c++) {
                for (int position = 250 + 37 * Integer.parseInt(calls[1]); position < lengths[c] - 250;
                     position += 180 + draw.nextInt(160)) {
                    final char ref = sequences[c].charAt(position - 1);
                    final char next = sequences[c].charAt(position);
                    final char alt = bases.charAt((bases.indexOf(ref) + 1 + draw.nextInt(3)) % 4);
                    final double kind = draw.nextDouble();
                    String refAllele = String.valueOf(ref);
                    String altAllele;
                    if (kind < 0.6) {
                        altAllele = String.valueOf(alt);
                    } else if (kind < 0.75) {
                        altAllele = ref + String.valueOf(alt);
                    } else if (kind < 0.9) {
                        refAllele = ref + String.valueOf(next);
                        altAllele = String.valueOf(ref);
                    } else {
                        altAllele = alt + "," + bases.charAt((bases.indexOf(alt) + 1) % 4 == bases.indexOf(ref)
                                ? (bases.indexOf(alt) + 2) % 4 : (bases.indexOf(alt) + 1) % 4);
                    }
                    final String filter = draw.nextDouble() < 0.2 ? "LowQual" : "PASS";
                    final String genotype = altAllele.contains(",") ? "1/2" : "0/1";
                    final String depths = altAllele.contains(",") ? "10,5,4" : "12,7";
                    text.append(String.join("\t", names[c], Integer.toString(position), ".", refAllele,
                            altAllele, Integer.toString(40 + draw.nextInt(400)), filter,
                            "DP=" + (20 + draw.nextInt(40)), "GT:AD", genotype + ":" + depths)).append('\n');
                }
            }
            Files.writeString(dir.resolve(calls[0]), text.toString(), StandardCharsets.UTF_8);
            new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                    .instanceMain(new String[] {"-I", dir.resolve(calls[0]).toString()});
        }
    }

    /**
     * What `VariantRecalibrator` trains on: two call sets large enough for a Gaussian mixture, and
     * the resources that label them.
     *
     * `vr_calls.vcf` and `vr_calls2.vcf` are drawn from one `java.util.Random` each, so the corpus
     * is the same on every run. Three quarters of the records are drawn from a "good" cluster and
     * the rest from a "bad" one, over QD, MQ, FS, SOR, MQRankSum (absent on some records, which is
     * what the marginalised evaluation reads) and a per-allele AS_QD. Some FS values are exactly
     * 0 and some MQ values exactly 60, which is where the tool jitters; a few records are filtered
     * `LowQual` or `LowDepth`. The kinds are SNPs, indels, two-allele SNPs, MIXED sites and SNPs
     * beside a spanning deletion, on two contigs.
     *
     * `vr_train.vcf` holds most good records (and one filtered), `vr_known.vcf` half of all records
     * with a genotype column in which some are `0/0`, which `--trust-all-polymorphic` decides,
     * `vr_bad.vcf` a handful of bad records for a `bad=true` set, and `vr_aggregate.vcf` extra
     * annotated records for `--aggregate`. Every resource is indexed, since the tool queries it.
     * `vr_model.report` is the reference's own `--output-model` over QD, MQ, FS and SOR, which
     * `--input-model` reads back.
     */
    static void variantRecalibratorFixtures(final Path dir) throws Exception {
        final String header = "##fileformat=VCFv4.2\n"
                + "##FILTER=<ID=LowQual,Description=\"Low quality\">\n"
                + "##FILTER=<ID=LowDepth,Description=\"Low depth\">\n"
                + "##FILTER=<ID=Fail,Description=\"Failed\">\n"
                + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                + "##INFO=<ID=AS_QD,Number=A,Type=Float,Description=\"Allele-specific QD\">\n"
                + "##INFO=<ID=FS,Number=1,Type=Float,Description=\"Fisher strand\">\n"
                + "##INFO=<ID=MQ,Number=1,Type=Float,Description=\"RMS mapping quality\">\n"
                + "##INFO=<ID=MQRankSum,Number=1,Type=Float,Description=\"MQ rank sum\">\n"
                + "##INFO=<ID=QD,Number=1,Type=Float,Description=\"Quality by depth\">\n"
                + "##INFO=<ID=SOR,Number=1,Type=Float,Description=\"Strand odds ratio\">\n"
                + "##contig=<ID=chr1,length=2000000>\n"
                + "##contig=<ID=chr2,length=600000>\n";
        final String columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n";
        final List<String[]> calls = vrCalls(new java.util.Random(20260930L), 2600, 0);
        final List<String[]> calls2 = vrCalls(new java.util.Random(19700101L), 2200, 1);
        final StringBuilder one = new StringBuilder(header).append(columns);
        final StringBuilder two = new StringBuilder(header).append(columns);
        final StringBuilder train = new StringBuilder(header).append(columns);
        final StringBuilder known = new StringBuilder(header).append(columns);
        final StringBuilder bad = new StringBuilder(header).append(columns);
        final StringBuilder aggregate = new StringBuilder(header).append(columns);
        final java.util.Random pick = new java.util.Random(4242L);
        int trained = 0;
        for (final String[] call : calls) {
            one.append(call[0]);
            final boolean good = call[1].equals("good");
            if (good && pick.nextDouble() < 0.6) {
                // One training record is filtered, which the resource check skips.
                train.append(trained++ == 7 ? call[0].replaceFirst("\tPASS\t", "\tFail\t") : call[0]);
            }
            if (pick.nextDouble() < 0.5) {
                known.append(pick.nextDouble() < 0.2 ? call[0].replaceFirst("\t[01]/[12]\n$", "\t0/0\n") : call[0]);
            }
            if (!good && pick.nextDouble() < 0.1) {
                bad.append(call[0]);
            }
        }
        for (final String[] call : calls2) {
            two.append(call[0]);
            if (call[1].equals("good") && pick.nextDouble() < 0.6) {
                // The second call set's own training records go into the same resource, so both
                // inputs are labelled by one file; the resource stays coordinate sorted below.
                train.append(call[0]);
            }
        }
        final List<String[]> extra = vrCalls(new java.util.Random(31337L), 300, 0);
        for (final String[] call : extra) {
            aggregate.append(call[0]);
        }
        Files.writeString(dir.resolve("vr_calls.vcf"), one.toString(), StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("vr_calls2.vcf"), two.toString(), StandardCharsets.UTF_8);
        // The call sets are indexed too, so `-L` can query them.
        for (final String callSet : new String[] {"vr_calls.vcf", "vr_calls2.vcf"}) {
            new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                    .instanceMain(new String[] {"-I", dir.resolve(callSet).toString()});
        }
        for (final String[] resource : new String[][] {
                {"vr_train.vcf", sortVcf(train.toString())}, {"vr_known.vcf", known.toString()},
                {"vr_bad.vcf", bad.toString()}, {"vr_aggregate.vcf", aggregate.toString()}}) {
            Files.writeString(dir.resolve(resource[0]), resource[1], StandardCharsets.UTF_8);
            new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                    .instanceMain(new String[] {"-I", dir.resolve(resource[0]).toString()});
        }
        new org.broadinstitute.hellbender.tools.walkers.vqsr.VariantRecalibrator().instanceMain(new String[] {
                "-V", dir.resolve("vr_calls.vcf").toString(),
                "--resource:train,known=false,training=true,truth=true,prior=15.0",
                dir.resolve("vr_train.vcf").toString(),
                "-an", "QD", "-an", "MQ", "-an", "FS", "-an", "SOR", "--mode", "SNP",
                "--max-gaussians", "4",
                "--output-model", dir.resolve("vr_model.report").toString(),
                "--add-output-vcf-command-line", "false",
                "--create-output-variant-index", "false",
                "-O", dir.resolve("vr_model_run.recal").toString(),
                "--tranches-file", dir.resolve("vr_model_run.tranches").toString()});
        // A reference holding chr2 alone: the call sets' dictionary is a strict superset of its
        // own, so the recal file's `##contig` lines say whose dictionary the header was built
        // from (the driving variants', `getBestAvailableSequenceDictionary`), the reference only
        // naming the `assembly=`. The tool reads no base of it.
        pathSeqReference(dir.resolve("vr_ref.fasta"), new String[][] {{"chr2", "600000"}});
    }

    /** A VCF's body lines sorted by contig and position, the header kept in front. */
    static String sortVcf(final String text) {
        final List<String> head = new ArrayList<>();
        final List<String> body = new ArrayList<>();
        for (final String line : text.split("\n")) {
            (line.startsWith("#") ? head : body).add(line);
        }
        body.sort(Comparator.comparing((String line) -> line.split("\t")[0])
                .thenComparingInt(line -> Integer.parseInt(line.split("\t")[1])));
        return String.join("\n", head) + "\n" + String.join("\n", body) + "\n";
    }

    /** `n` annotated calls over chr1 then chr2, each as {line, "good" or "bad"}, on positions of one parity. */
    static List<String[]> vrCalls(final java.util.Random random, final int n, final int parity) {
        final String bases = "ACGT";
        final List<String[]> calls = new ArrayList<>();
        int position = 100;
        String contig = "chr1";
        for (int i = 0; i < n; i++) {
            if (i == n * 5 / 6) {
                contig = "chr2";
                position = 100;
            }
            position += 150 + random.nextInt(450);
            // The two call sets sit on positions of different parity, so the one training file
            // that labels both never holds two records at one position.
            position += (position - parity) % 2;
            final char ref = bases.charAt(random.nextInt(4));
            final char transition = "GTAC".charAt(bases.indexOf(ref));
            final boolean good = random.nextDouble() < 0.75;
            final double kind = random.nextDouble();
            String refAllele = String.valueOf(ref);
            final List<String> alts = new ArrayList<>();
            final List<Character> transversions = new ArrayList<>();
            for (final char base : bases.toCharArray()) {
                if (base != ref && base != transition) {
                    transversions.add(base);
                }
            }
            final char snp = random.nextDouble() < (good ? 0.68 : 0.45)
                    ? transition : transversions.get(random.nextInt(2));
            final char other = snp == transition ? transversions.get(0) : transition;
            if (kind < 0.70) {
                alts.add(String.valueOf(snp));
            } else if (kind < 0.80) {
                alts.add(ref + String.valueOf(bases.charAt(random.nextInt(4))));
            } else if (kind < 0.88) {
                refAllele = ref + String.valueOf(bases.charAt(random.nextInt(4)));
                alts.add(String.valueOf(ref));
            } else if (kind < 0.93) {
                alts.add(String.valueOf(snp));
                alts.add(String.valueOf(other));
            } else if (kind < 0.97) {
                alts.add(String.valueOf(snp));
                alts.add(ref + "T");
            } else {
                alts.add(String.valueOf(snp));
                alts.add("*");
            }
            final double qd = good ? 18 + 5 * random.nextGaussian() : 5 + 3 * random.nextGaussian();
            final double mq = good
                    ? (random.nextDouble() < 0.4 ? 60.0 : Math.min(60.0, 58.5 + 1.2 * random.nextGaussian()))
                    : Math.max(5.0, Math.min(60.0, 42 + 9 * random.nextGaussian()));
            final double fs = good ? (random.nextDouble() < 0.12 ? 0.0 : Math.abs(1.5 * random.nextGaussian()))
                    : Math.abs(14 + 9 * random.nextGaussian());
            final double sor = good ? Math.abs(0.7 + 0.25 * random.nextGaussian())
                    : Math.abs(2.4 + 0.9 * random.nextGaussian());
            final StringBuilder info = new StringBuilder("AS_QD=");
            for (int a = 0; a < alts.size(); a++) {
                info.append(a == 0 ? "" : ",").append(String.format("%.2f",
                        alts.get(a).equals("*") ? 0.0 : qd + (a == 0 ? 0.0 : -2.0 + random.nextGaussian())));
            }
            info.append(String.format(";FS=%.3f;MQ=%.2f", fs, mq));
            if (random.nextDouble() < 0.85) {
                info.append(String.format(";MQRankSum=%.3f", good ? 0.2 * random.nextGaussian() : -2.0 + random.nextGaussian()));
            }
            info.append(String.format(";QD=%.2f;SOR=%.3f", qd, sor));
            final double f = random.nextDouble();
            final String filter = f < 0.03 ? "LowQual" : f < 0.05 ? "LowDepth" : "PASS";
            final String genotype = alts.size() > 1 ? "1/2" : random.nextDouble() < 0.3 ? "1/1" : "0/1";
            final String line = String.join("\t", contig, Integer.toString(position), ".", refAllele,
                    String.join(",", alts), Integer.toString(30 + random.nextInt(900)), filter,
                    info.toString(), "GT", genotype) + "\n";
            calls.add(new String[] {line, good ? "good" : "bad"});
        }
        return calls;
    }

    /**
     * What `ApplyVQSR` reads: variants, the recal file `VariantRecalibrator` would have written for
     * them, and a tranches file per mode.
     *
     * The variants cover every class the mode test and the allele-specific path tell apart: SNPs,
     * an insertion, a deletion, a MIXED site, a multiallelic SNP, a SNP beside a spanning deletion,
     * and a SNP already filtered `LowQual`. The SITE recal file carries one record per site, ending
     * where the variant ends; the ALLELE recal file one per alternate, which is what `-AS` matches
     * on, and a site-mode run over it takes the first record at the right end. The site file is
     * written a second time without its index, which the first query refuses.
     *
     * `vqsr_snp_applied.vcf` is the REFERENCE's own first pass, `-AS` in SNP mode at 99.0, so a row
     * reading it is a second run: its header carries SNP tranche filters, which
     * `checkForPreviousApplyRecalRun` finds, and its records carry the lists an INDEL run copies.
     */
    static void vqsrFixtures(final Path dir) throws Exception {
        final String contig = "##contig=<ID=chr1,length=100000>\n";
        final String info = "##INFO=<ID=VQSLOD,Number=1,Type=Float,Description=\"Log odds\">\n"
                + "##INFO=<ID=culprit,Number=1,Type=String,Description=\"Culprit\">\n"
                + "##INFO=<ID=POSITIVE_TRAIN_SITE,Number=0,Type=Flag,Description=\"Positive\">\n"
                + "##INFO=<ID=NEGATIVE_TRAIN_SITE,Number=0,Type=Flag,Description=\"Negative\">\n"
                + "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n";
        final String input = "##fileformat=VCFv4.2\n"
                + "##FILTER=<ID=LowQual,Description=\"Low quality\">\n"
                + "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n"
                + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                + contig
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n"
                + "chr1\t100\trs100\tA\tG\t50\tPASS\tDP=10\tGT\t0/1\n"
                + "chr1\t200\t.\tC\tT\t40\t.\tDP=8\tGT\t1/1\n"
                + "chr1\t300\t.\tG\tGA\t30\tPASS\tDP=5\tGT\t0/1\n"
                + "chr1\t400\t.\tT\tC,TA\t20\tPASS\tDP=7\tGT\t1/2\n"
                + "chr1\t500\t.\tA\tC\t10\tLowQual\tDP=3\tGT\t0/1\n"
                + "chr1\t600\t.\tCA\tC\t60\t.\tDP=12\tGT\t0/1\n"
                + "chr1\t700\t.\tG\tA,T\t45\tPASS\tDP=9\tGT\t1/2\n"
                + "chr1\t800\t.\tA\tC,*\t35\tPASS\tDP=6\tGT\t1/2\n";
        Files.writeString(dir.resolve("vqsr_input.vcf"), input, StandardCharsets.UTF_8);

        final String recalHeader = "##fileformat=VCFv4.2\n" + info + contig
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        final String sites = recalHeader
                + "chr1\t100\t.\tA\t<VQSR>\t.\t.\tEND=100;POSITIVE_TRAIN_SITE;VQSLOD=5.21;culprit=QD\n"
                + "chr1\t200\t.\tC\t<VQSR>\t.\t.\tEND=200;VQSLOD=-2.40;culprit=FS\n"
                + "chr1\t300\t.\tG\t<VQSR>\t.\t.\tEND=300;VQSLOD=1.50;culprit=MQ\n"
                + "chr1\t400\t.\tT\t<VQSR>\t.\t.\tEND=400;VQSLOD=0.80;culprit=QD\n"
                + "chr1\t500\t.\tA\t<VQSR>\t.\t.\tEND=500;VQSLOD=2.00;culprit=SOR\n"
                + "chr1\t600\t.\tCA\t<VQSR>\t.\t.\tEND=601;NEGATIVE_TRAIN_SITE;VQSLOD=-4.10;culprit=FS\n"
                + "chr1\t700\t.\tG\t<VQSR>\t.\t.\tEND=700;VQSLOD=3.10;culprit=MQRankSum\n"
                + "chr1\t800\t.\tA\t<VQSR>\t.\t.\tEND=800;VQSLOD=0.20;culprit=QD\n";
        final String alleles = recalHeader
                + "chr1\t100\t.\tA\tG\t.\t.\tEND=100;POSITIVE_TRAIN_SITE;VQSLOD=5.21;culprit=QD\n"
                + "chr1\t200\t.\tC\tT\t.\t.\tEND=200;VQSLOD=-2.40;culprit=FS\n"
                + "chr1\t300\t.\tG\tGA\t.\t.\tEND=300;VQSLOD=1.50;culprit=MQ\n"
                + "chr1\t400\t.\tT\tC\t.\t.\tEND=400;VQSLOD=0.80;culprit=QD\n"
                + "chr1\t400\t.\tT\tTA\t.\t.\tEND=400;VQSLOD=-0.50;culprit=FS\n"
                + "chr1\t500\t.\tA\tC\t.\t.\tEND=500;VQSLOD=2.00;culprit=SOR\n"
                + "chr1\t600\t.\tCA\tC\t.\t.\tEND=601;NEGATIVE_TRAIN_SITE;VQSLOD=-4.10;culprit=FS\n"
                + "chr1\t700\t.\tG\tA\t.\t.\tEND=700;VQSLOD=3.10;culprit=MQRankSum\n"
                + "chr1\t700\t.\tG\tT\t.\t.\tEND=700;VQSLOD=-1.50;culprit=QD\n"
                + "chr1\t800\t.\tA\tC\t.\t.\tEND=800;VQSLOD=0.20;culprit=QD\n";
        for (final String[] recal : new String[][] {
                {"vqsr_sites.recal.vcf", sites}, {"vqsr_alleles.recal.vcf", alleles}}) {
            Files.writeString(dir.resolve(recal[0]), recal[1], StandardCharsets.UTF_8);
            new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                    .instanceMain(new String[] {"-I", dir.resolve(recal[0]).toString()});
        }
        Files.writeString(dir.resolve("vqsr_unindexed.recal.vcf"), sites, StandardCharsets.UTF_8);

        final String columns = "targetTruthSensitivity,numKnown,numNovel,knownTiTv,novelTiTv,minVQSLod,"
                + "filterName,model,accessibleTruthSites,callsAtTruthSites,truthSensitivity\n";
        for (final String model : new String[] {"SNP", "INDEL"}) {
            final String name = "VQSRTranche" + model;
            Files.writeString(dir.resolve(model.toLowerCase() + ".tranches"),
                    "# Variant quality score tranches file\n# Version number 5\n" + columns
                    + "90.00,0,3,0.0000,2.0000,4.0000," + name + "0.00to90.00," + model + ",10,9,0.9000\n"
                    + "99.00,0,4,0.0000,2.0000,1.0000," + name + "90.00to99.00," + model + ",10,9,0.9900\n"
                    + "99.90,0,5,0.0000,2.0000,-1.0000," + name + "99.00to99.90," + model + ",10,9,0.9990\n"
                    + "100.00,0,6,0.0000,2.0000,-3.0000," + name + "99.90to100.00," + model + ",10,10,1.0000\n",
                    StandardCharsets.UTF_8);
        }

        new org.broadinstitute.hellbender.tools.walkers.vqsr.ApplyVQSR().instanceMain(new String[] {
                "-V", dir.resolve("vqsr_input.vcf").toString(),
                "--recal-file", dir.resolve("vqsr_alleles.recal.vcf").toString(),
                "--tranches-file", dir.resolve("snp.tranches").toString(),
                "--truth-sensitivity-filter-level", "99.0",
                "--use-allele-specific-annotations", "--mode", "SNP",
                "--add-output-vcf-command-line", "false",
                "--create-output-variant-index", "false",
                "-O", dir.resolve("vqsr_snp_applied.vcf").toString()});
    }

    /**
     * What `PathSeqBuildReferenceTaxonomy` reads: a reference whose contig names carry every form
     * the tool parses, a taxonomy dump as a tar.gz, and the two catalogs.
     *
     * The RefSeq catalog is gzipped and the GenBank one is NOT, because the tool gunzips a catalog
     * by its NAME and not by its bytes: the pair covers both branches of `makeReaderMaybeGzipped`.
     * The second reference drops the contigs only a catalog can place, so a row holding it and no
     * GenBank catalog still has taxa, and the second dump renames a species and adds a genus, so
     * the two dumps write different trees over the same contigs.
     */
    static void pathSeqTaxonomy(final Path dir) throws Exception {
        final String[][] contigs = {
                {"ref|NC_VIRUS.1|", "300"}, {"ref|NC_BACT.1|", "1000"}, {"ref|NC_SHORT.1|", "100"},
                {"taxid|562|", "800"}, {"ACC_PLAIN.1", "900"}, {"gi|9|ref|NC_BOTH.1|taxid|11234|", "700"}};
        pathSeqReference(dir.resolve("pathseq.fasta"), contigs);
        pathSeqKmerReference(dir.resolve("pathseq_kmers.fasta"));
        pathSeqReference(dir.resolve("pathseq2.fasta"), new String[][] {
                contigs[3], contigs[5], {"taxid|9606|", "600"}});

        final String names = String.join("\n",
                "1\t|\troot\t|\t\t|\tscientific name\t|",
                "2\t|\tBacteria\t|\t\t|\tscientific name\t|",
                "10239\t|\tViruses\t|\t\t|\tscientific name\t|",
                "562\t|\tEscherichia coli\t|\t\t|\tscientific name\t|",
                "11234\t|\tMeasles morbillivirus\t|\t\t|\tscientific name\t|",
                "9606\t|\tHomo sapiens\t|\t\t|\tscientific name\t|",
                "40674\t|\tMammalia\t|\t\t|\tscientific name\t|") + "\n";
        final String nodes = String.join("\n",
                "1\t|\t1\t|\tno rank\t|",
                "2\t|\t1\t|\tsuperkingdom\t|",
                "10239\t|\t1\t|\tsuperkingdom\t|",
                "562\t|\t2\t|\tspecies\t|",
                "11234\t|\t10239\t|\tspecies\t|",
                "40674\t|\t1\t|\tclass\t|",
                "9606\t|\t40674\t|\tspecies\t|") + "\n";
        taxdump(dir.resolve("taxdump.tar.gz"), names, nodes);
        taxdump(dir.resolve("taxdump2.tar.gz"),
                names.replace("Escherichia coli", "Escherichia coli K-12")
                        + "561\t|\tEscherichia\t|\t\t|\tscientific name\t|\n",
                nodes.replace("562\t|\t2\t|", "562\t|\t561\t|")
                        + "561\t|\t2\t|\tgenus\t|\n");

        try (final OutputStream out = new java.util.zip.GZIPOutputStream(
                Files.newOutputStream(dir.resolve("refseq.catalog.gz")))) {
            out.write(String.join("\n",
                    "11234\tsomething\tNC_VIRUS.1\tmore",
                    "562\tsomething\tNC_BACT.1\tmore",
                    "562\tsomething\tNC_SHORT.1\tmore").concat("\n")
                    .getBytes(StandardCharsets.UTF_8));
        }
        Files.writeString(dir.resolve("genbank.catalog"),
                "a\tACC_PLAIN.1\tc\td\te\tf\t9606\th\n", StandardCharsets.UTF_8);
        pathSeqFilterReads(dir);
        pathSeqScoreReads(dir);
        svEvidenceReads(dir);
        svContigReads(dir);
        bwaFixtures(dir);
    }

    /**
     * BwaSpark and its pipeline: a reference with its image, whose second contig repeats pieces of
     * the first and holds a run of N, and reads as a sequencer would leave them, queryname sorted
     * and unaligned. Some pairs are the same fragment twice, for the duplicate marking, and some
     * are chimeras, junk or too short to place.
     */
    static void bwaFixtures(final Path dir) throws Exception {
        final java.util.Random random = new java.util.Random(77L);
        final java.util.function.IntFunction<String> bases = length -> {
            final StringBuilder made = new StringBuilder(length);
            for (int i = 0; i != length; ++i) {
                made.append("ACGT".charAt(random.nextInt(4)));
            }
            return made.toString();
        };
        final String first = bases.apply(40000);
        final String second = bases.apply(6000) + first.substring(1000, 3500) + "N".repeat(50) + bases.apply(4000)
                + "R" + first.substring(9000, 11000) + bases.apply(5000);
        final java.util.function.BiFunction<String, String, String> contig = (name, sequence) -> {
            final StringBuilder lines = new StringBuilder(">" + name + "\n");
            for (int at = 0; at < sequence.length(); at += 60) {
                lines.append(sequence, at, Math.min(at + 60, sequence.length())).append('\n');
            }
            return lines.toString();
        };
        final Path fasta = dir.resolve("bwa.fasta");
        Files.writeString(fasta, contig.apply("bwa1", first) + contig.apply("bwa2", second), StandardCharsets.UTF_8);
        htsjdk.samtools.reference.FastaSequenceIndexCreator.create(fasta, true);
        Files.writeString(dir.resolve("bwa.dict"), "@HD\tVN:1.6\n@SQ\tSN:bwa1\tLN:" + first.length()
                + "\n@SQ\tSN:bwa2\tLN:" + second.length() + "\n", StandardCharsets.UTF_8);
        new org.broadinstitute.hellbender.Main().instanceMain(new String[] {"BwaMemIndexImageCreator",
                "-I", fasta.toString(), "-O", dir.resolve("bwa.fasta.img").toString()});
        Files.copy(dir.resolve("bwa.fasta.img"), dir.resolve("bwa_named.img"),
                java.nio.file.StandardCopyOption.REPLACE_EXISTING);
        Files.writeString(dir.resolve("bwa_not_image.img"), "not an image\n", StandardCharsets.UTF_8);
        Files.copy(fasta, dir.resolve("bwa_no_image.fasta"), java.nio.file.StandardCopyOption.REPLACE_EXISTING);
        Files.copy(dir.resolve("bwa.fasta.fai"), dir.resolve("bwa_no_image.fasta.fai"),
                java.nio.file.StandardCopyOption.REPLACE_EXISTING);
        Files.copy(dir.resolve("bwa.dict"), dir.resolve("bwa_no_image.dict"),
                java.nio.file.StandardCopyOption.REPLACE_EXISTING);

        final java.util.function.UnaryOperator<String> flip = sequence -> {
            final StringBuilder flipped = new StringBuilder(sequence.length());
            for (int at = sequence.length() - 1; at >= 0; --at) {
                flipped.append("TGCAN".charAt(Math.max("ACGTN".indexOf(sequence.charAt(at)), 0)));
            }
            return flipped.toString();
        };
        final java.util.function.UnaryOperator<String> noisy = sequence -> {
            final StringBuilder changed = new StringBuilder(sequence);
            for (int at = 0; at != changed.length(); ++at) {
                if (random.nextInt(60) == 0) {
                    changed.setCharAt(at, "ACGT".charAt(random.nextInt(4)));
                }
            }
            return changed.toString();
        };
        final List<String[]> pairs = new ArrayList<>();
        String[] last = null;
        for (int i = 0; i != 300; ++i) {
            final String template = random.nextInt(3) == 0 ? second.replace('N', 'A').replace('R', 'A') : first;
            final int length = 200 + random.nextInt(300);
            final int start = random.nextInt(template.length() - length);
            final String fragment = template.substring(start, start + length);
            final String[] pair;
            final int kind = random.nextInt(20);
            if (kind == 0) {
                pair = new String[] {bases.apply(101), bases.apply(101)};
            } else if (kind == 1) {
                pair = new String[] {noisy.apply(fragment.substring(0, 101)), bases.apply(101)};
            } else if (kind == 2) {
                final int other = random.nextInt(first.length() - 60);
                pair = new String[] {fragment.substring(0, 50) + flip.apply(first.substring(other, other + 60)),
                        flip.apply(fragment.substring(length - 101))};
            } else if (kind == 3) {
                pair = new String[] {fragment.substring(0, 15), flip.apply(fragment.substring(length - 18))};
            } else if (kind <= 6 && last != null) {
                pair = last;
            } else {
                pair = new String[] {noisy.apply(fragment.substring(0, 101)),
                        noisy.apply(flip.apply(fragment.substring(length - 101)))};
            }
            pairs.add(pair);
            last = pair;
        }
        bwaReadBam(dir.resolve("bwa_reads.bam"), pairs, SAMFileHeader.SortOrder.queryname, true, null);
        bwaReadBam(dir.resolve("bwa_reads_unsorted.bam"), pairs, SAMFileHeader.SortOrder.unsorted, true, null);
        bwaReadBam(dir.resolve("bwa_reads_no_group.bam"), pairs, SAMFileHeader.SortOrder.queryname, false, null);
        bwaReadBam(dir.resolve("bwa_reads_dictionary.bam"), pairs, SAMFileHeader.SortOrder.queryname, true,
                new String[] {"bwa1", String.valueOf(first.length()), "bwa2", String.valueOf(second.length())});
        bwaReadBam(dir.resolve("bwa_reads_other_dictionary.bam"), pairs, SAMFileHeader.SortOrder.queryname, true,
                new String[] {"bwa1", String.valueOf(first.length())});
        bwaReadBam(dir.resolve("bwa_empty.bam"), new ArrayList<>(), SAMFileHeader.SortOrder.queryname, true, null);
        final List<String[]> iupac = new ArrayList<>();
        for (final String[] pair : pairs.subList(0, 40)) {
            iupac.add(new String[] {pair[0].substring(0, 30) + "RYN" + pair[0].substring(33), pair[1]});
        }
        bwaReadBam(dir.resolve("bwa_iupac.bam"), iupac, SAMFileHeader.SortOrder.queryname, true, null);
        final List<String[]> noSequence = new ArrayList<>(pairs.subList(0, 6));
        noSequence.add(new String[] {"", pairs.get(7)[1]});
        noSequence.addAll(pairs.subList(8, 12));
        bwaReadBam(dir.resolve("bwa_no_sequence.bam"), noSequence, SAMFileHeader.SortOrder.queryname, true, null);

        final SAMFileHeader header = new SAMFileHeader();
        header.setSortOrder(SAMFileHeader.SortOrder.queryname);
        final SAMReadGroupRecord group = new SAMReadGroupRecord("rg1");
        group.setSample("s");
        header.addReadGroup(group);
        try (SAMFileWriter writer = new SAMFileWriterFactory().makeBAMWriter(header, true, dir.resolve("bwa_odd.bam"))) {
            for (int i = 0; i != 3; ++i) {
                writer.addAlignment(bwaRead(header, "odd", 77, pairs.get(i)[0], true));
            }
        }
        try (SAMFileWriter writer = new SAMFileWriterFactory().makeBAMWriter(header, true, dir.resolve("bwa_names.bam"))) {
            writer.addAlignment(bwaRead(header, "a", 77, pairs.get(0)[0], true));
            writer.addAlignment(bwaRead(header, "b", 141, pairs.get(0)[1], true));
        }
        try (SAMFileWriter writer = new SAMFileWriterFactory().makeBAMWriter(header, true, dir.resolve("bwa_no_qualities.bam"))) {
            for (int i = 0; i != 10; ++i) {
                writer.addAlignment(bwaRead(header, String.format("q%03d", i), 77, pairs.get(i)[0], false));
                writer.addAlignment(bwaRead(header, String.format("q%03d", i), 141, pairs.get(i)[1], false));
            }
        }

        // PathSeq's microbes are those contigs under names a taxonomy reads, one of them repeated
        // for alternate hits and one no read can reach; its host is the second contig alone.
        final String repeated = first.substring(20000, 24000) + bases.apply(1500);
        final String lonely = bases.apply(1500);
        final Path microbes = dir.resolve("ps_microbe.fasta");
        Files.writeString(microbes, contig.apply("taxid|562|", first) + contig.apply("taxid|1280|", second)
                + contig.apply("taxid|11234|", repeated) + contig.apply("unknown_contig", first.substring(30000, 32000))
                + contig.apply("taxid|300|", lonely), StandardCharsets.UTF_8);
        htsjdk.samtools.reference.FastaSequenceIndexCreator.create(microbes, true);
        Files.writeString(dir.resolve("ps_microbe.dict"), "@HD\tVN:1.6\n@SQ\tSN:taxid|562|\tLN:" + first.length()
                + "\n@SQ\tSN:taxid|1280|\tLN:" + second.length() + "\n@SQ\tSN:taxid|11234|\tLN:" + repeated.length()
                + "\n@SQ\tSN:unknown_contig\tLN:2000\n@SQ\tSN:taxid|300|\tLN:" + lonely.length() + "\n",
                StandardCharsets.UTF_8);
        new org.broadinstitute.hellbender.Main().instanceMain(new String[] {"BwaMemIndexImageCreator",
                "-I", microbes.toString(), "-O", dir.resolve("ps_microbe.img").toString()});
        final Path host = dir.resolve("ps_host.fasta");
        Files.writeString(host, contig.apply("host1", second), StandardCharsets.UTF_8);
        new org.broadinstitute.hellbender.Main().instanceMain(new String[] {"BwaMemIndexImageCreator",
                "-I", host.toString(), "-O", dir.resolve("ps_host.img").toString()});
        final String names = String.join("\n", "1\t|\troot\t|\t\t|\tscientific name\t|",
                "2\t|\tBacteria\t|\t\t|\tscientific name\t|", "10239\t|\tViruses\t|\t\t|\tscientific name\t|",
                "562\t|\tEscherichia coli\t|\t\t|\tscientific name\t|", "1280\t|\tStaphylococcus aureus\t|\t\t|\tscientific name\t|",
                "11234\t|\tMeasles morbillivirus\t|\t\t|\tscientific name\t|", "300\t|\tPseudomonas\t|\t\t|\tscientific name\t|") + "\n";
        final String nodes = String.join("\n", "1\t|\t1\t|\tno rank\t|", "2\t|\t1\t|\tsuperkingdom\t|",
                "10239\t|\t1\t|\tsuperkingdom\t|", "562\t|\t2\t|\tspecies\t|", "1280\t|\t2\t|\tspecies\t|",
                "11234\t|\t10239\t|\tspecies\t|", "300\t|\t1\t|\tno rank\t|") + "\n";
        try (final org.apache.commons.compress.archivers.tar.TarArchiveOutputStream tar =
                     new org.apache.commons.compress.archivers.tar.TarArchiveOutputStream(
                             new java.util.zip.GZIPOutputStream(Files.newOutputStream(dir.resolve("ps_taxa.tar.gz"))))) {
            for (final String[] entry : new String[][] {{"names.dmp", names}, {"nodes.dmp", nodes}}) {
                final byte[] bytes = entry[1].getBytes(StandardCharsets.UTF_8);
                final org.apache.commons.compress.archivers.tar.TarArchiveEntry made =
                        new org.apache.commons.compress.archivers.tar.TarArchiveEntry(entry[0]);
                made.setSize(bytes.length);
                made.setModTime(0L);
                tar.putArchiveEntry(made);
                tar.write(bytes);
                tar.closeArchiveEntry();
            }
        }
        Files.writeString(dir.resolve("rp_known.vcf"), "##fileformat=VCFv4.2\n##contig=<ID=bwa1,length=" + first.length()
                + ">\n##contig=<ID=bwa2,length=" + second.length() + ">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                + "bwa1\t5000\t.\t" + first.charAt(4999) + "\t" + (first.charAt(4999) == 'A' ? 'C' : 'A') + "\t.\t.\t.\n",
                StandardCharsets.UTF_8);
        new org.broadinstitute.hellbender.Main().instanceMain(new String[] {"IndexFeatureFile",
                "-I", dir.resolve("rp_known.vcf").toString()});
        try (final htsjdk.samtools.SamReader source = htsjdk.samtools.SamReaderFactory.makeDefault()
                .open(dir.resolve("bwa_reads.bam"))) {
            final SAMFileHeader platform = source.getFileHeader().clone();
            platform.getReadGroups().forEach(line -> line.setPlatform("ILLUMINA"));
            try (SAMFileWriter writer = new SAMFileWriterFactory().makeBAMWriter(platform, true,
                    dir.resolve("rp_reads.bam"))) {
                source.forEach(read -> {
                    read.setHeader(platform);
                    writer.addAlignment(read);
                });
            }
        }
        final SAMFileHeader singles = new SAMFileHeader();
        singles.setSortOrder(SAMFileHeader.SortOrder.queryname);
        final SAMReadGroupRecord singlesGroup = new SAMReadGroupRecord("rg1");
        singlesGroup.setSample("s");
        singlesGroup.setPlatform("ILLUMINA");
        singles.addReadGroup(singlesGroup);
        try (SAMFileWriter writer = new SAMFileWriterFactory().makeBAMWriter(singles, true, dir.resolve("rp_single.bam"))) {
            for (int i = 0; i != 60; ++i) {
                writer.addAlignment(bwaRead(singles, String.format("s%03d", i), 4, pairs.get(i)[0].substring(0, 60), true));
            }
        }
        Files.writeString(dir.resolve("ps_taxa.catalog"), "a\tNOTHING.1\tc\td\te\tf\t562\th\n", StandardCharsets.UTF_8);
        new org.broadinstitute.hellbender.Main().instanceMain(new String[] {"PathSeqBuildReferenceTaxonomy",
                "-R", microbes.toString(), "--tax-dump", dir.resolve("ps_taxa.tar.gz").toString(),
                "-O", dir.resolve("ps_taxa.db").toString(), "--genbank-catalog", dir.resolve("ps_taxa.catalog").toString(),
                "--min-non-virus-contig-length", "0"});
    }

    static void bwaReadBam(final Path bam, final List<String[]> pairs, final SAMFileHeader.SortOrder order,
                           final boolean grouped, final String[] dictionary) {
        final SAMFileHeader header = new SAMFileHeader();
        header.setSortOrder(order);
        if (grouped) {
            final SAMReadGroupRecord group = new SAMReadGroupRecord("rg1");
            group.setSample("s");
            group.setLibrary("l");
            header.addReadGroup(group);
        }
        if (dictionary != null) {
            for (int at = 0; at < dictionary.length; at += 2) {
                header.addSequence(new SAMSequenceRecord(dictionary[at], Integer.parseInt(dictionary[at + 1])));
            }
        }
        try (SAMFileWriter writer = new SAMFileWriterFactory().makeBAMWriter(header, true, bam)) {
            for (int i = 0; i != pairs.size(); ++i) {
                final String name = String.format("p%04d", i);
                writer.addAlignment(bwaRead(header, name, 77, pairs.get(i)[0], true));
                writer.addAlignment(bwaRead(header, name, 141, pairs.get(i)[1], true));
            }
        }
    }

    static SAMRecord bwaRead(final SAMFileHeader header, final String name, final int flags,
                             final String sequence, final boolean qualities) {
        final SAMRecord read = new SAMRecord(header);
        read.setReadName(name);
        read.setFlags(flags);
        read.setReadString(sequence.isEmpty() ? SAMRecord.NULL_SEQUENCE_STRING : sequence);
        if (qualities && !sequence.isEmpty()) {
            final byte[] scores = new byte[sequence.length()];
            for (int at = 0; at != scores.length; ++at) {
                scores[at] = (byte) (10 + (name.hashCode() + at * 7 & 0x1F));
            }
            read.setBaseQualities(scores);
        }
        if (!header.getReadGroups().isEmpty()) {
            read.setAttribute("RG", "rg1");
        }
        return read;
    }

    /**
     * What `DiscoverVariantsFromContigAlignmentsSAMSpark` reads: a reference, and assembled contigs
     * whose alignments carry each signature its interpreter tells apart.
     */
    static void svContigReads(final Path dir) throws Exception {
        final int[] lengths = {30000, 20000};
        final String[] names = {"chr1", "chr2"};
        final java.util.Random random = new java.util.Random(11L);
        final StringBuilder fasta = new StringBuilder();
        final StringBuilder index = new StringBuilder();
        final StringBuilder dictionary = new StringBuilder("@HD\tVN:1.6\n");
        final java.util.List<SAMSequenceRecord> sequences = new java.util.ArrayList<>();
        for (int contig = 0; contig < names.length; contig++) {
            final String line = ">" + names[contig] + "\n";
            fasta.append(line);
            index.append(names[contig]).append('\t').append(lengths[contig]).append('\t')
                    .append(fasta.length()).append("\t60\t61\n");
            for (int at = 0; at < lengths[contig]; at++) {
                fasta.append("ACGT".charAt(random.nextInt(4)));
                if (at % 60 == 59 || at == lengths[contig] - 1) {
                    fasta.append('\n');
                }
            }
            dictionary.append("@SQ\tSN:").append(names[contig]).append("\tLN:").append(lengths[contig]).append('\n');
            sequences.add(new SAMSequenceRecord(names[contig], lengths[contig]));
        }
        Files.writeString(dir.resolve("sv_contigs.fasta"), fasta.toString(), StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sv_contigs.fasta.fai"), index.toString(), StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sv_contigs.dict"), dictionary.toString(), StandardCharsets.UTF_8);

        // Name, then per alignment: flags, contig, start, cigar, mapping quality.
        final Object[][] contigs = {
            {"del", 0, "chr1", 1000, "100M100S", 60, 2048, "chr1", 2000, "100S100M", 60},
            {"del2", 0, "chr1", 1000, "100M100S", 60, 2048, "chr1", 2000, "100H100M", 60},
            {"delRev", 16, "chr1", 3000, "100M100S", 60, 2064, "chr1", 4000, "100S100M", 60},
            {"delHom", 0, "chr1", 5000, "105M95S", 60, 2048, "chr1", 6000, "100S100M", 60},
            {"delHomTie", 0, "chr1", 5000, "107M93S", 60, 2048, "chr1", 6002, "100S100M", 60},
            {"replace", 0, "chr1", 7000, "100M160S", 60, 2048, "chr1", 8000, "160S100M", 60},
            {"replaceShort", 0, "chr1", 9000, "100M110S", 60, 2048, "chr1", 9500, "110S100M", 60},
            {"ins", 0, "chr1", 10000, "100M160S", 60, 2048, "chr1", 10100, "160S100M", 60},
            {"insRev", 16, "chr1", 10500, "100M160S", 60, 2064, "chr1", 10600, "160S100M", 60},
            {"dup", 0, "chr1", 11000, "100M100S", 60, 2048, "chr1", 11080, "100S100M", 60},
            {"dupRev", 16, "chr1", 11500, "100M100S", 60, 2064, "chr1", 11580, "100S100M", 60},
            {"dupIns", 0, "chr1", 12000, "100M130S", 60, 2048, "chr1", 12080, "130S100M", 60},
            {"dupGap", 0, "chr1", 12500, "50M2I48M100S", 60, 2048, "chr1", 12580, "100S60M1D40M", 60},
            {"contract", 0, "chr1", 13000, "100M80S", 60, 2048, "chr1", 13100, "80S100M", 60},
            {"cpxUp", 0, "chr1", 14000, "100M90S", 60, 2048, "chr1", 14070, "90S100M", 60},
            {"cpxUpRev", 16, "chr1", 14500, "100M90S", 60, 2064, "chr1", 14570, "90S100M", 60},
            {"cpxDown", 0, "chr1", 15000, "100M70S", 60, 2048, "chr1", 15090, "70S100M", 60},
            {"inv55", 0, "chr1", 16000, "100M100S", 60, 2064, "chr1", 17000, "100M100S", 60},
            {"inv33", 16, "chr1", 18000, "100S100M", 60, 2048, "chr1", 19000, "100S100M", 60},
            {"inv55Ins", 0, "chr1", 20000, "100M120S", 60, 2064, "chr1", 21000, "100M120S", 60},
            {"inv33Hom", 16, "chr1", 22000, "95S105M", 60, 2048, "chr1", 23000, "100S100M", 60},
            {"mapped", 0, "chr1", 24000, "100M200S", 60, 2048, "chr2", 500, "100S100M100S", 20, 2048, "chr1", 25000, "200S100M", 60},
            {"threes", 0, "chr1", 26000, "100M200S", 60, 2048, "chr1", 26500, "100S100M100S", 60, 2048, "chr1", 27000, "200S100M", 60},
            {"gapped", 0, "chr2", 1000, "100M60D100M", 60},
            {"gappedIns", 0, "chr2", 2000, "100M60I100M", 60},
            {"gappedSmall", 0, "chr2", 3000, "100M10D100M", 60},
            {"gappedClip", 16, "chr2", 4000, "20S100M60D100M30S", 60},
            {"lowFirst", 0, "chr2", 5000, "100M100S", 10, 2048, "chr2", 6000, "100S100M", 60},
            {"lowEnd", 0, "chr2", 7000, "100M100S", 60, 2048, "chr2", 8000, "100S100M", 10},
            {"tooShort", 0, "chr2", 9000, "30M100S", 60, 2048, "chr2", 9500, "30S100M", 60},
            {"nextShort", 0, "chr2", 9800, "100M30S", 60, 2048, "chr2", 9950, "100S30M", 60},
            {"inter", 0, "chr1", 28000, "100M100S", 60, 2048, "chr2", 10000, "100S100M", 60},
            {"swap", 0, "chr2", 11000, "100M100S", 60, 2048, "chr2", 10500, "100S100M", 60},
            {"contained", 0, "chr2", 12000, "100M100S", 60, 2048, "chr2", 12020, "100S60M40S", 60},
            {"stitched", 0, "chr2", 13000, "100M100S", 60, 2048, "chr2", 13100, "100S100M", 60},
            {"single", 0, "chr2", 14000, "100M", 60},
            {"withSecondary", 0, "chr2", 15000, "100M100S", 60, 2048, "chr2", 16000, "100S100M", 60, 256, "chr2", 17000, "100M100S", 60},
        };
        svContigBam(dir.resolve("sv_contigs.bam"), sequences, "s", contigs, 12L);
        svContigBam(dir.resolve("sv_contigs_small.bam"), sequences, "s", new Object[][] {contigs[0], contigs[17]}, 13L);
        svContigBam(dir.resolve("sv_contigs_adjacent_reverse.bam"), sequences, "s", new Object[][] {
            contigs[0],
            {"adjacentReverse", 16, "chr2", 18000, "100M100S", 60, 2064, "chr2", 18100, "100S100M", 60}}, 14L);
        svContigBam(dir.resolve("sv_contigs_no_primary.bam"), sequences, "s", new Object[][] {
            {"orphan", 2048, "chr1", 1000, "100M100S", 60}}, 15L);
        svContigBam(dir.resolve("sv_contigs_hard_primary.bam"), sequences, "s", new Object[][] {
            {"hard", 0, "chr1", 1000, "100M100H", 60}}, 16L);
        svContigBam(dir.resolve("sv_contigs_no_sample.bam"), sequences, null, new Object[][] {contigs[0]}, 17L);
        svContigBam(dir.resolve("sv_contigs_two_samples.bam"), sequences, "s,t", new Object[][] {contigs[0]}, 18L);
        svAssemblyContigs(dir, sequences);
        svComplexCalls(dir);

        final StringBuilder vcfHead = new StringBuilder("##fileformat=VCFv4.2\n"
                + "##FORMAT=<ID=CN,Number=1,Type=Integer,Description=\"Copy number\">\n"
                + "##FORMAT=<ID=CNQ,Number=1,Type=Float,Description=\"Copy number quality\">\n"
                + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                + "##INFO=<ID=END,Number=1,Type=Integer,Description=\"Stop\">\n"
                + "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">\n");
        for (int contig = 0; contig < names.length; contig++) {
            vcfHead.append("##contig=<ID=").append(names[contig]).append(",length=").append(lengths[contig]).append(">\n");
        }
        final String columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
        final String calls = "chr1\t900\tcnvA\tN\t<DEL>\t.\t.\tEND=2500;SVTYPE=DEL\tGT:CN:CNQ\t0/1:1:40\n"
                + "chr1\t1500\tcnvB\tN\t<DEL>\t.\t.\tEND=4000;SVTYPE=DEL\tGT:CN:CNQ\t0/1:1:30.5\n"
                + "chr2\t1\tcnvC\tN\t<DUP>\t.\t.\tEND=9000;SVTYPE=DUP\tGT:CN:CNQ\t0/1:3:20\n";
        Files.writeString(dir.resolve("sv_cnv.vcf"), vcfHead + columns + "s\n" + calls, StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sv_cnv_other_sample.vcf"), vcfHead + columns + "t\n" + calls, StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sv_cnv_no_dictionary.vcf"),
                vcfHead.toString().replaceAll("##contig=[^\n]*\n", "") + columns + "s\n" + calls, StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sv_cnv_other_dictionary.vcf"),
                vcfHead.toString().replace("length=20000", "length=20001") + columns + "s\n" + calls, StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sv_cnv_two_samples.vcf"),
                vcfHead + columns + "s\tt\n" + calls.replace("\n", "\t0/1:1:40\n"), StandardCharsets.UTF_8);
        final String truthColumns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        Files.writeString(dir.resolve("sv_truth.vcf"),
                vcfHead + truthColumns
                        + "chr1\t1100\ttruthA\tN\t<DEL>\t.\t.\tEND=2000;SVTYPE=DEL\n"
                        + "chr2\t100\ttruthB\tN\t<INS>\t.\t.\tEND=100;SVTYPE=INS\n"
                        + "chr2\t200\ttruthC\tN\t.\t.\t.\tEND=200\n",
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sv_truth_near_start.vcf"),
                vcfHead + truthColumns + "chr2\t1\ttruthB\tN\t<INS>\t.\t.\tEND=1;SVTYPE=INS\n", StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sv_truth_unknown_type.vcf"),
                vcfHead + truthColumns + "chr2\t100\ttruthB\tN\t<INS>\t.\t.\tEND=100;SVTYPE=ODD\n", StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sv_truth_unknown_contig.vcf"),
                vcfHead + truthColumns + "chr9\t100\ttruthB\tN\t<INS>\t.\t.\tEND=100;SVTYPE=INS\n", StandardCharsets.UTF_8);
    }

    /**
     * What `SvDiscoverFromLocalAssemblyContigAlignmentsSpark` tells apart beyond two alignments: complex
     * contigs of zero, one and many reference segments, each kind of breakend and simple type, and the
     * contigs it cannot use. Every alignment carries its own `AS`, which picks the configuration.
     */
    static void svAssemblyContigs(final Path dir, final java.util.List<SAMSequenceRecord> sequences) throws Exception {
        final Object[][] contigs = {
            {"cpxMapped", 0, "chr1", 1000, "100M200S", 60, 2048, "chr2", 500, "100S100M100S", 60, 2048, "chr1", 1500, "200S100M", 60},
            {"cpxInverted", 0, "chr1", 2000, "100M200S", 60, 2064, "chr1", 2300, "100S100M100S", 60, 2048, "chr1", 2600, "200S100M", 60},
            {"cpxDuplicated", 0, "chr1", 3000, "100M200S", 60, 2048, "chr1", 3200, "100S100M100S", 60, 2048, "chr1", 3100, "200S300M", 60},
            {"cpxReverse", 16, "chr1", 5000, "200S100M", 60, 2064, "chr1", 4700, "100S100M100S", 60, 2064, "chr1", 4400, "100M200S", 60},
            {"cpxReverseFlip", 16, "chr1", 5900, "200S100M", 60, 2048, "chr1", 5600, "100S100M100S", 60, 2064, "chr1", 5300, "100M200S", 60},
            {"cpxGapped", 0, "chr1", 6000, "100M320S", 60, 2048, "chr1", 6400, "120S100M200S", 60, 2048, "chr1", 6900, "320S100M", 60},
            {"cpxOverlap", 0, "chr1", 8000, "110M200S", 60, 2048, "chr1", 8300, "100S110M100S", 60, 2048, "chr1", 8700, "200S110M", 60},
            {"cpxFour", 0, "chr1", 9500, "100M400S", 60, 2048, "chr1", 9800, "100S110M290S", 60, 2048, "chr1", 10200, "200S110M190S", 60, 2048, "chr1", 10800, "400S100M", 60},
            {"cpxFourSwitch", 0, "chr1", 11000, "100M400S", 60, 2048, "chr1", 11200, "100S110M290S", 60, 2064, "chr1", 11500, "200S110M190S", 60, 2048, "chr1", 11800, "400S100M", 60},
            {"cpxFourOther", 0, "chr1", 12000, "100M400S", 60, 2048, "chr2", 1100, "100S110M290S", 60, 2048, "chr1", 12300, "200S110M190S", 60, 2048, "chr1", 12800, "400S100M", 60},
            {"cpxClipDeletion", 0, "chr1", 13000, "100M3D10M200S", 60, 2048, "chr1", 13400, "100S10M3I100M100S", 60, 2048, "chr1", 13800, "210S103M", 60},
            {"cpxShared", 0, "chr1", 14000, "100M200S", 60, 2048, "chr2", 3000, "100S100M100S", 60, 2048, "chr1", 14099, "200S100M", 60},
            {"cpxSharedFlip", 0, "chr1", 14500, "100M250S", 60, 2064, "chr2", 3400, "130S100M120S", 60, 2048, "chr1", 14599, "250S100M", 60},
            {"cpxInvertedOne", 0, "chr1", 15000, "100M300S", 60, 2064, "chr1", 15099, "100S200M100S", 60, 2048, "chr1", 15298, "300S100M", 60},
            {"cpxInvertedOneWide", 0, "chr1", 15600, "100M500S", 60, 2064, "chr1", 15699, "200S200M200S", 60, 2048, "chr1", 15898, "500S100M", 60},
            {"cpxInvertedSmall", 0, "chr1", 16200, "100M240S", 60, 2064, "chr1", 16299, "100S20M220S", 60, 2048, "chr1", 16318, "240S100M", 60},
            {"cpxAsIsWide", 0, "chr1", 16600, "100M500S", 60, 2048, "chr1", 16699, "200S200M200S", 60, 2048, "chr1", 16898, "500S100M", 60},
            {"cpxAsIsFront", 0, "chr1", 17200, "100M400S", 60, 2048, "chr1", 17299, "200S200M100S", 60, 2048, "chr1", 17498, "400S100M", 60},
            {"cpxAsIsRear", 0, "chr1", 17800, "100M400S", 60, 2048, "chr1", 17899, "100S200M200S", 60, 2048, "chr1", 18098, "400S100M", 60},
            {"cpxAllAsIs", 0, "chr1", 18400, "100M700S", 60, 2048, "chr1", 18499, "200S150M450S", 60, 2048, "chr1", 18648, "350S150M300S", 60, 2048, "chr1", 18797, "600S100M100S", 60},
            {"cpxSegmentGone", 0, "chr1", 19200, "100M200S", 60, 2048, "chr1", 19400, "100S100M100S", 60, 2048, "chr1", 19700, "200S100M", 60},
            {"cpxLowMiddle", 0, "chr1", 20000, "100M400S", 60, 2048, "chr1", 20400, "100S200M200S", 30, 2048, "chr1", 20900, "400S100M", 60},
            {"cpxSmallGone", 0, "chr1", 21400, "100M300S", 60, 2048, "chr2", 2500, "100S200M100S", 30, 2048, "chr1", 21510, "300S100M", 60},
            {"cpxTiny", 0, "chr1", 21800, "100M200S", 60, 2048, "chr1", 21910, "100S100M100S", 60, 2048, "chr1", 22000, "200S100M", 60},
            {"incompleteContig", 0, "chr1", 22200, "100M200S", 60, 2048, "chr2", 6000, "100S100M100S", 60, 2048, "chr2", 6500, "200S100M", 60},
            {"incompleteStrand", 0, "chr1", 22400, "100M200S", 60, 2048, "chr1", 22600, "100S100M100S", 60, 2064, "chr1", 22800, "200S100M", 60},
            {"incompleteOrder", 0, "chr1", 23200, "100M200S", 60, 2048, "chr1", 23000, "100S100M100S", 60, 2048, "chr1", 22900, "200S100M", 60},
            {"incompleteMiddle", 0, "chr1", 23400, "100M200S", 60, 2048, "chr1", 23380, "100S100M100S", 60, 2048, "chr1", 23700, "200S100M", 60},
            {"uninformative", 0, "chr1", 24000, "200M", 60, 2048, "chr1", 24500, "50S100M50S", 30},
            {"ambiguous", 0, "chr1", 25000, "100M100S", 60, 2048, "chr2", 7000, "100M100S", 60, 2048, "chr1", 25500, "100S100M", 60},
            {"altTig", 0, "chr1", 26000, "100M100S", 60, 2048, "chr1", 26500, "100S100M", 60, 2048, "chr2", 8000, "200M", 60},
            {"manyLow", 0, "chr1", 27000, "100M1000S", 60, 2048, "chr1", 27200, "100S100M900S", 60, 2048, "chr1", 27400, "200S100M800S", 5,
                    2048, "chr1", 27600, "300S100M700S", 60, 2048, "chr1", 27800, "400S100M600S", 5, 2048, "chr1", 28000, "500S100M500S", 60,
                    2048, "chr1", 28200, "600S100M400S", 5, 2048, "chr1", 28400, "700S100M300S", 60, 2048, "chr1", 28600, "800S100M200S", 5,
                    2048, "chr1", 28800, "900S100M100S", 5, 2048, "chr1", 29000, "1000S100M", 60},
            {"gappedDropped", 0, "chr2", 1000, "100M60D100M100S", 60, 2048, "chr2", 1500, "150S50M100S", 60, 2048, "chr2", 1700, "200S100M", 60},
            {"cpxSplit", 0, "chr2", 2000, "100M60D100M200S", 60, 2048, "chr2", 2500, "200S100M100S", 60, 2048, "chr2", 2900, "300S100M", 60},
            {"interForward", 0, "chr1", 29200, "100M100S", 60, 2064, "chr2", 10000, "100M100S", 60},
            {"interForwardIns", 0, "chr1", 29400, "100M130S", 60, 2064, "chr2", 10200, "100M130S", 60},
            {"interReverse", 16, "chr1", 29600, "100S100M", 60, 2048, "chr2", 10400, "100S100M", 60},
            {"interReverseIns", 16, "chr2", 10600, "130S100M", 60, 2048, "chr1", 29800, "130S100M", 60},
            {"interSecond", 0, "chr2", 11000, "100M100S", 60, 2048, "chr1", 28800, "100S100M", 60},
            {"interSecondRev", 16, "chr1", 28400, "100M100S", 60, 2064, "chr2", 11200, "100S100M", 60},
            {"interFirstIns", 0, "chr1", 28200, "100M130S", 60, 2048, "chr2", 11400, "130S100M", 60},
            {"swapIns", 0, "chr2", 12000, "100M130S", 60, 2048, "chr2", 11700, "130S100M", 60},
            {"swapRev", 16, "chr2", 12300, "100M100S", 60, 2064, "chr2", 12600, "100S100M", 60},
            {"fatInsertion", 0, "chr2", 13000, "100M160S", 60, 2048, "chr2", 13120, "160S100M", 60},
            {"fatInsertionRev", 16, "chr2", 13400, "100M160S", 60, 2064, "chr2", 13520, "160S100M", 60},
            {"dupWide", 0, "chr2", 14000, "100M100S", 60, 2048, "chr2", 14040, "100S100M", 60},
            {"dupWideIns", 0, "chr2", 14300, "100M130S", 60, 2048, "chr2", 14340, "130S100M", 60},
            {"dupComplexWide", 0, "chr2", 14600, "100M90S", 60, 2048, "chr2", 14640, "90S100M", 60},
            {"dupComplexDown", 0, "chr2", 15000, "100M50S", 60, 2048, "chr2", 15040, "50S100M", 60},
            {"dupComplexShort", 0, "chr2", 15300, "100M90S", 60, 2048, "chr2", 15380, "90S100M", 60},
            {"weakPair", 0, "chr2", 16000, "100M100S", 15, 2048, "chr2", 16500, "100S100M", 60},
            {"shortPair", 0, "chr2", 16800, "20M100S", 60, 2048, "chr2", 17000, "20S100M", 60},
            {"lengthFiltered", 0, "chr2", 17300, "40M40S", 60, 2048, "chr2", 18000, "40S40M", 60},
            {"qualityFiltered", 0, "chr2", 18300, "100M100S", 25, 2048, "chr2", 19000, "100S100M", 25},
            {"normal", 0, "chr2", 19200, "100M", 60},
        };
        svContigBam(dir.resolve("sv_assembly.bam"), sequences, "s", contigs, 19L, true);
        final Object[][] tooMany = new Object[1][1 + 5 * 31];
        tooMany[0][0] = "tooMany";
        for (int at = 0; at < 31; at++) {
            tooMany[0][1 + 5 * at] = at == 0 ? 0 : 2048;
            tooMany[0][2 + 5 * at] = "chr1";
            tooMany[0][3 + 5 * at] = 100 + 300 * at;
            tooMany[0][4 + 5 * at] = at + "S20M" + (30 - at) + "S";
            tooMany[0][5 + 5 * at] = 60;
        }
        tooMany[0][4] = "20M30S";
        tooMany[0][154] = "30S20M";
        svContigBam(dir.resolve("sv_assembly_too_many.bam"), sequences, "s", tooMany, 20L, true);
        svContigBam(dir.resolve("sv_assembly_overlap_contained.bam"), sequences, "s", new Object[][] {
            {"halfOverlap", 0, "chr1", 1000, "100M400S", 60, 2048, "chr1", 1200, "90S210M200S", 60, 2048, "chr1", 1600, "200S120M180S", 60, 2048, "chr1", 2000, "400S100M", 60}}, 21L, true);
        // No breakend among its calls, or `--cnv-calls` stops on the first one's negative end.
        svContigBam(dir.resolve("sv_assembly_no_breakend.bam"), sequences, "s", new Object[][] {
            {"del", 0, "chr1", 1000, "100M100S", 60, 2048, "chr1", 2000, "100S100M", 60},
            {"ins", 0, "chr1", 10000, "100M160S", 60, 2048, "chr1", 10100, "160S100M", 60},
            {"dup", 0, "chr1", 11000, "100M100S", 60, 2048, "chr1", 11080, "100S100M", 60},
            {"cpxGapped", 0, "chr1", 6000, "100M320S", 60, 2048, "chr1", 6400, "120S100M200S", 60, 2048, "chr1", 6900, "320S100M", 60},
            {"cpxOverlap", 0, "chr1", 8000, "110M200S", 60, 2048, "chr1", 8300, "100S110M100S", 60, 2048, "chr1", 8700, "200S110M", 60},
            {"cpxFour", 0, "chr1", 12000, "100M400S", 60, 2048, "chr1", 12300, "100S110M290S", 60, 2048, "chr1", 12700, "200S110M190S", 60, 2048, "chr1", 13300, "400S100M", 60},
            {"cpxAsIsWide", 0, "chr1", 16600, "100M500S", 60, 2048, "chr1", 16699, "200S200M200S", 60, 2048, "chr1", 16898, "500S100M", 60}}, 22L, true);
        Files.writeString(dir.resolve("sv_alt_tigs.txt"), "chr2\n", StandardCharsets.UTF_8);

        // A read with no qualities, which the wellformed filter drops, beside one it keeps.
        final SAMFileHeader header = new SAMFileHeader();
        sequences.forEach(header::addSequence);
        final SAMReadGroupRecord group = new SAMReadGroupRecord("rg1");
        group.setSample("s");
        header.addReadGroup(group);
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        try (SAMFileWriter writer = new SAMFileWriterFactory().setCreateIndex(true)
                .makeBAMWriter(header, true, dir.resolve("sv_quality_missing.bam").toFile())) {
            for (int at = 0; at < 2; at++) {
                final htsjdk.samtools.SAMRecord read = new htsjdk.samtools.SAMRecord(header);
                read.setReadName("read" + at);
                read.setReferenceName("chr1");
                read.setAlignmentStart(100 + at);
                read.setCigarString("4M");
                read.setMappingQuality(60);
                read.setReadBases("ACGT".getBytes(StandardCharsets.US_ASCII));
                read.setBaseQualities(at == 0 ? new byte[] {30, 30, 30, 30} : htsjdk.samtools.SAMRecord.NULL_QUALS);
                read.setAttribute("RG", "rg1");
                writer.addAlignment(read);
            }
        }
    }

    /**
     * What `CpxVariantReInterpreterSpark` reads: `sv_assembly.bam`'s complex calls as the assembly
     * step wrote them, each haplotype reduced to its length, since the length is all it asks of one,
     * and five records of no contig's making: none or one segment, three contigs, one contig twice.
     */
    static void svComplexCalls(final Path dir) throws Exception {
        // Contig, start, end, contig names, segments, arrangement, haplotype length, qualities, longest.
        final Object[][] calls = {
            {"chr1", 1099, 1500, "cpxMapped", "chr1:1099-1500", "-chr2:500-599", 102, "60", 100},
            {"chr1", 2099, 2600, "cpxInverted", "chr1:2099-2300,chr1:2300-2399,chr1:2399-2600", "-2", 102, "60", 100},
            {"chr1", 3099, 3299, "cpxDuplicated", "chr1:3100-3200,chr1:3200-3299", "2,1,2", 301, "60", 100},
            {"chr1", 4499, 5000, "cpxReverse", "chr1:4499-4700,chr1:4700-4799,chr1:4799-5000", "2", 102, "60", 100},
            {"chr1", 5399, 5900, "cpxReverseFlip", "chr1:5399-5600,chr1:5600-5699,chr1:5699-5900", "-2", 102, "60", 100},
            {"chr1", 6099, 6900, "cpxGapped", "chr1:6099-6400,chr1:6400-6499,chr1:6499-6900", "UINS-20,2,UINS-100", 222, "60", 100},
            {"chr1", 8109, 8700, "cpxOverlap", "chr1:8109-8310,chr1:8310-8399,chr1:8399-8700", "2", 92, "60", 110},
            {"chr1", 9599, 10800, "cpxFour", "chr1:9599-9800,chr1:9800-9899,chr1:9899-10200,chr1:10200-10309,chr1:10309-10800", "2,4,UINS-90", 302, "60", 100},
            {"chr1", 11099, 11800, "cpxFourSwitch", "chr1:11099-11200,chr1:11200-11289,chr1:11289-11500,chr1:11500-11609,chr1:11609-11800", "2,-4,UINS-100", 302, "60", 100},
            {"chr1", 12099, 12800, "cpxFourOther", "chr1:12099-12300,chr1:12300-12409,chr1:12409-12800", "-chr2:1100-1199,2,UINS-90", 302, "60", 100},
            {"chr1", 13112, 13800, "cpxClipDeletion", "chr1:13112-13410,chr1:13410-13506,chr1:13506-13800", "UINS-3,2", 102, "60", 103},
            {"chr1", 14099, 14099, "cpxShared", "chr1:14099-14099", "1,chr2:3000-3099,1", 102, "60", 100},
            {"chr1", 14599, 14599, "cpxSharedFlip", "chr1:14599-14599", "1,UINS-20,-chr2:3400-3499,UINS-30,1", 152, "60", 100},
            {"chr1", 15099, 15298, "cpxInvertedOne", "chr1:15099-15298", "-1", 202, "60", 100},
            {"chr1", 15699, 15898, "cpxInvertedOneWide", "chr1:15699-15898", "UINS-100,-1,UINS-100", 402, "60", 100},
            {"chr1", 16299, 16318, "cpxInvertedSmall", "chr1:16299-16318", "UINS-120,-1", 142, "60", 100},
            {"chr1", 16699, 16898, "cpxAsIsWide", "chr1:16699-16898", "UINS-100,1,UINS-100", 402, "60", 100},
            {"chr1", 17299, 17498, "cpxAsIsFront", "chr1:17299-17498", "UINS-100,1", 302, "60", 100},
            {"chr1", 17899, 18098, "cpxAsIsRear", "chr1:17899-18098", "1,UINS-100", 302, "60", 100},
            {"chr1", 18499, 18797, "cpxAllAsIs", "chr1:18499-18648,chr1:18648-18797", "UINS-100,1,2,UINS-100", 502, "60", 100},
            {"chr1", 19299, 19700, "cpxSegmentGone", "chr1:19299-19400,chr1:19400-19499,chr1:19499-19700", "2", 102, "60", 100},
            {"chr1", 20099, 20900, "cpxLowMiddle", "chr1:20099-20400,chr1:20400-20599,chr1:20599-20900", "2,UINS-100", 302, "60", 100},
            {"chr1", 21499, 21510, "cpxSmallGone", "chr1:21499-21510", "-chr2:2500-2699", 202, "60", 100},
            {"chr1", 21899, 22009, "cpxTiny", "chr1:21899-21910,chr1:21910-22000,chr1:22000-22009", "2,3,3", 111, "60", 100},
            {"chr1", 25000, 25000, "zeroSegments", "", "UINS-100", 102, "60", 100},
            {"chr1", 25200, 25200, "zeroSegmentsShort", "", "UINS-10", 12, "60", 10},
            {"chr1", 25400, 25900, "oneSegmentDeleted", "chr1:25400-25900", "UINS-200", 200, "60", 100},
            {"chr1", 26000, 26300, "cpxFour,cpxFourOther,nobody", "chr1:26000-26100,chr1:26100-26300", "2,1", 300, "60,50,40", 120},
            {"chr1", 27099, 29000, "manyLow", "chr1:27099-27200,chr1:27200-27299,chr1:27299-27600,chr1:27600-27699,chr1:27699-28000,chr1:28000-28099,chr1:28099-28400,chr1:28400-28499,chr1:28499-29000", "2,UINS-100,4,UINS-100,6,UINS-100,8,UINS-200", 902, "60", 100},
            {"chr2", 2099, 2900, "cpxSplit", "chr2:2099-2160,chr2:2160-2259,chr2:2259-2500,chr2:2500-2599,chr2:2599-2900", "2,4", 202, "60", 100},
            {"chr2", 4000, 4600, "cpxGapped", "chr2:4000-4300,chr2:4300-4600", "-2,1", 600, "30", 80},
        };
        final StringBuilder lines = new StringBuilder("##fileformat=VCFv4.2\n");
        lines.append("##INFO=<ID=ALT_ARRANGEMENT,Number=.,Type=String,Description=\"For CPX variants only; specifies how reference segments given in SEGMENTS are re-arranged\">\n");
        lines.append("##INFO=<ID=CTG_NAMES,Number=.,Type=String,Description=\"Name of local assembly contigs supporting this variant\">\n");
        lines.append("##INFO=<ID=END,Number=1,Type=Integer,Description=\"Stop position of the interval\">\n");
        lines.append("##INFO=<ID=MAPPING_QUALITIES,Number=.,Type=Integer,Description=\"Mapping qualities of the contig alignments that support the variant\">\n");
        lines.append("##INFO=<ID=MAX_ALIGN_LENGTH,Number=1,Type=Integer,Description=\"Maximum of the values listed in ALIGN_LENGTHS\">\n");
        lines.append("##INFO=<ID=SEGMENTS,Number=.,Type=String,Description=\"For CPX variants only; segments of reference that are rearranged\">\n");
        lines.append("##INFO=<ID=SEQ_ALT_HAPLOTYPE,Number=A,Type=Character,Description=\"Alt haplotype sequence, one per alt allele\">\n");
        lines.append("##INFO=<ID=SVLEN,Number=.,Type=Integer,Description=\"Difference in length between REF and ALT alleles\">\n");
        lines.append("##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of structural variant\">\n");
        final String contigs = "##contig=<ID=chr1,length=30000>\n##contig=<ID=chr2,length=20000>\n";
        final String head = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        final StringBuilder records = new StringBuilder();
        for (final Object[] call : calls) {
            records.append(call[0]).append('\t').append(call[1]).append('\t')
                    .append("CPX_").append(call[0]).append(':').append(call[1]).append('-').append(call[2])
                    .append("\tN\t<CPX>\t.\t.\tALT_ARRANGEMENT=").append(call[5])
                    .append(";CTG_NAMES=").append(call[3]).append(";END=").append(call[2])
                    .append(";MAPPING_QUALITIES=").append(call[7]).append(";MAX_ALIGN_LENGTH=").append(call[8]);
            if (!((String) call[4]).isEmpty()) {
                records.append(";SEGMENTS=").append(call[4]);
            }
            records.append(";SEQ_ALT_HAPLOTYPE=").append("A".repeat((Integer) call[6]))
                    .append(";SVTYPE=CPX\n");
        }
        final String record = "chr1\t100\tbad\tN\t<CPX>\t.\t.\t";
        Files.writeString(dir.resolve("sv_cpx.vcf"), lines + contigs + head + records, StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sv_cpx_empty.vcf"), lines + contigs + head, StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sv_cpx_no_dictionary.vcf"), lines + head + records, StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sv_cpx_no_dictionary_one.vcf"),
                lines + head + records.substring(0, records.indexOf("\n") + 1), StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sv_cpx_sparse.vcf"), lines + contigs + head + record
                + "END=200;SEGMENTS=chr1:100-200;SVTYPE=CPX\n", StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sv_cpx_bad_segment.vcf"), lines + contigs + head + record
                + "ALT_ARRANGEMENT=1;CTG_NAMES=del;END=200;SEGMENTS=chr1:x-5;SEQ_ALT_HAPLOTYPE=AAA;SVTYPE=CPX\n",
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sv_cpx_whole_contig.vcf"), lines + contigs + head + record
                + "ALT_ARRANGEMENT=1;CTG_NAMES=del;END=200;SEGMENTS=chr1;SEQ_ALT_HAPLOTYPE=AAA;SVTYPE=CPX\n",
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("sv_cpx_bad_length.vcf"), lines + contigs + head + record
                + "ALT_ARRANGEMENT=1;CTG_NAMES=del;END=200;MAX_ALIGN_LENGTH=many;SEGMENTS=chr1:100-200;SEQ_ALT_HAPLOTYPE=AAA;SVTYPE=CPX\n",
                StandardCharsets.UTF_8);
    }

    static void svContigBam(final Path bam, final java.util.List<SAMSequenceRecord> sequences, final String sample,
                            final Object[][] contigs, final long seed) {
        svContigBam(bam, sequences, sample, contigs, seed, false);
    }

    static void svContigBam(final Path bam, final java.util.List<SAMSequenceRecord> sequences, final String sample,
                            final Object[][] contigs, final long seed, final boolean scoreEachAlignment) {
        final SAMFileHeader header = new SAMFileHeader();
        sequences.forEach(header::addSequence);
        final SAMReadGroupRecord group = new SAMReadGroupRecord("rg1");
        if (sample != null) {
            group.setSample(sample.split(",")[0]);
        }
        header.addReadGroup(group);
        if (sample != null && sample.contains(",")) {
            final SAMReadGroupRecord second = new SAMReadGroupRecord("rg2");
            second.setSample(sample.split(",")[1]);
            header.addReadGroup(second);
        }
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        final java.util.Random random = new java.util.Random(seed);
        try (SAMFileWriter writer = new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header, false, bam.toFile())) {
            final java.util.List<htsjdk.samtools.SAMRecord> reads = new java.util.ArrayList<>();
            for (final Object[] contig : contigs) {
                for (int at = 1; at < contig.length; at += 5) {
                    final htsjdk.samtools.SAMRecord read = new htsjdk.samtools.SAMRecord(header);
                    read.setReadName((String) contig[0]);
                    read.setFlags((Integer) contig[at]);
                    read.setReferenceName((String) contig[at + 1]);
                    read.setAlignmentStart((Integer) contig[at + 2]);
                    read.setCigarString((String) contig[at + 3]);
                    read.setMappingQuality((Integer) contig[at + 4]);
                    final int length = read.getCigar().getReadLength();
                    final byte[] bases = new byte[length];
                    final byte[] qualities = new byte[length];
                    for (int base = 0; base < length; base++) {
                        bases[base] = (byte) "ACGT".charAt(random.nextInt(4));
                        qualities[base] = 30;
                    }
                    read.setReadBases(bases);
                    read.setBaseQualities(qualities);
                    read.setAttribute("RG", "rg1");
                    if (at == 1 || scoreEachAlignment) {
                        read.setAttribute("NM", 2);
                        read.setAttribute("AS", scoreEachAlignment ? read.getCigar().getReferenceLength() : 90);
                    }
                    reads.add(read);
                }
            }
            reads.sort(new htsjdk.samtools.SAMRecordCoordinateComparator());
            reads.forEach(writer::addAlignment);
        }
    }

    /**
     * What `PathSeqScoreSpark` reads: the taxonomy of `pathseq2.fasta`, a queryname BAM of pairs on
     * its contigs and an unsorted BAM of lone reads over another dictionary, with alternate hits on
     * XA and SA, an accession the taxonomy does not know, and an identity that a stricter row drops.
     */
    /**
     * sv_evidence.bam: FR pairs at a steady template size in two libraries, over a pile deep enough to
     * reach the peak depth, with every kind of read ReadClassifier reports: clips with and without a
     * good SA tag, big indels, a mate unmapped, on another contig, on the same strand, facing away or
     * far off, and a run of long templates for the K-S test. The second BAM has other sizes, and
     * sv_evidence_lone.bam has an unpaired read, which ReadMetadata refuses.
     */
    static void svEvidenceReads(final Path dir) throws Exception {
        svEvidenceBam(dir.resolve("sv_evidence.bam"), 300, 1L, false);
        svEvidenceBam(dir.resolve("sv_evidence2.bam"), 450, 2L, false);
        svEvidenceBam(dir.resolve("sv_evidence_lone.bam"), 300, 3L, true);
        java.nio.file.Files.write(dir.resolve("sv_ignore.txt"), "alt\n".getBytes());
        java.nio.file.Files.write(dir.resolve("sv_ignore_bad.txt"), "nosuch\n".getBytes());
    }

    static void svEvidenceBam(final Path bam, final int template, final long seed, final boolean lone) {
        final SAMFileHeader header = new SAMFileHeader();
        header.addSequence(new SAMSequenceRecord("chr1", 30000));
        header.addSequence(new SAMSequenceRecord("chr2", 20000));
        header.addSequence(new SAMSequenceRecord("alt", 5000));
        for (final String[] group : new String[][] {{"rg1", "libA"}, {"rg2", "libB"}, {"rg3", null}}) {
            final SAMReadGroupRecord record = new SAMReadGroupRecord(group[0]);
            record.setSample("s");
            record.setLibrary(group[1]);
            header.addReadGroup(record);
        }
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        final java.util.Random random = new java.util.Random(seed);
        final java.util.List<htsjdk.samtools.SAMRecord> reads = new java.util.ArrayList<>();
        final String[] groups = {"rg1", "rg2", "rg3"};
        final java.util.function.BiFunction<String, Integer, htsjdk.samtools.SAMRecord> read = (name, flags) -> {
            final htsjdk.samtools.SAMRecord record = new htsjdk.samtools.SAMRecord(header);
            record.setReadName(name);
            record.setFlags(flags);
            record.setMappingQuality(60);
            final byte[] bases = new byte[100];
            final byte[] quals = new byte[100];
            for (int at = 0; at < 100; at++) {
                bases[at] = (byte) "ACGT".charAt(random.nextInt(4));
                quals[at] = 30;
            }
            record.setReadBases(bases);
            record.setBaseQualities(quals);
            record.setAttribute("RG", groups[random.nextInt(3)]);
            return record;
        };
        // One read at a place, with its mate's place and its template size.
        final java.util.function.Consumer<Object[]> add = row -> {
            final htsjdk.samtools.SAMRecord record = read.apply((String) row[0], (Integer) row[1]);
            record.setReferenceName((String) row[2]);
            record.setAlignmentStart((Integer) row[3]);
            record.setCigarString((String) row[4]);
            if (row[5] != null) {
                record.setMateReferenceName((String) row[5]);
                record.setMateAlignmentStart((Integer) row[6]);
            }
            record.setInferredInsertSize((Integer) row[7]);
            for (int at = 8; at + 1 < row.length; at += 2) {
                record.setAttribute((String) row[at], row[at + 1]);
            }
            reads.add(record);
        };
        // The steady pairs, two reads per 40 bases over both big contigs.
        for (final String contig : new String[] {"chr1", "chr2"}) {
            for (int start = 200; start < 15000; start += 40) {
                final int size = template + random.nextInt(41) - 20;
                final String name = contig + "p" + start;
                add.accept(new Object[] {name, 99, contig, start, "100M", contig, start + size - 100, size, "MC", "100M", "MQ", 60});
                add.accept(new Object[] {name, 147, contig, start + size - 100, "100M", contig, start, -size, "MC", "100M", "MQ", 60});
            }
        }
        // A pile to the peak depth, then a shallower shoulder against it.
        for (int copy = 0; copy < 120; copy++) {
            add.accept(new Object[] {"pile" + copy, 99, "chr1", 8000 + copy % 7, "100M", "chr1", 8200, 300});
        }
        for (int copy = 0; copy < 30; copy++) {
            add.accept(new Object[] {"shoulder" + copy, 99, "chr1", 8100 + copy, "100M", "chr1", 8300, 300});
        }
        // Long templates in one stretch, for the K-S windows.
        for (int start = 16000; start < 17000; start += 10) {
            final int size = template + 1500 + random.nextInt(50);
            add.accept(new Object[] {"long" + start, 99, "chr1", start, "100M", "chr1", start + size - 100, size});
        }
        // Clips: a good SA, two of them, a poor one, one on this very spot, and clips that do not count.
        add.accept(new Object[] {"clipA", 99, "chr1", 1000, "40S60M", "chr1", 1200, 300, "SA", "chr2,5000,+,60M40S,60,0;"});
        add.accept(new Object[] {"clipB", 83, "chr1", 1100, "60M40S", "chr1", 900, -300, "SA", "chr2,5100,-,40S60M,60,0;"});
        add.accept(new Object[] {"clipC", 99, "chr1", 1200, "35S65M", "chr1", 1400, 300, "SA", "chr2,5200,+,60M,60,0;alt,300,+,60M,60,0;"});
        add.accept(new Object[] {"clipD", 99, "chr1", 1300, "35S65M", "chr1", 1500, 300, "SA", "chr2,5300,+,60M,5,0;"});
        add.accept(new Object[] {"clipE", 99, "chr1", 1400, "35S65M", "chr1", 1600, 300, "SA", "chr1,1402,+,60M,60,0;"});
        add.accept(new Object[] {"clipF", 99, "chr1", 1500, "20S80M", "chr1", 1700, 300});
        add.accept(new Object[] {"clipG", 99, "chr1", 1600, "10H35S65M", "chr1", 1800, 300});
        add.accept(new Object[] {"clipH", 99, "chr1", 1700, "65M35S5H", "chr1", 1900, 300, "SA", "alt,400,-,35M,60,0;"});
        add.accept(new Object[] {"clipI", 99, "chr1", 1800, "32S36M32S", "chr1", 2000, 300});
        add.accept(new Object[] {"clipJ", 2147, "chr1", 1900, "40H100M", "chr1", 2100, 300, "SA", "chr1,1000,+,40M60S,60,0;"});
        final htsjdk.samtools.SAMRecord dull = read.apply("clipK", 99);
        dull.setReferenceName("chr1");
        dull.setAlignmentStart(1950);
        dull.setCigarString("40S60M");
        dull.setMateReferenceName("chr1");
        dull.setMateAlignmentStart(2150);
        dull.setInferredInsertSize(300);
        final byte[] poor = dull.getBaseQualities();
        java.util.Arrays.fill(poor, 12, 20, (byte) 5);
        dull.setBaseQualities(poor);
        reads.add(dull);
        // Indels big and small.
        add.accept(new Object[] {"insA", 99, "chr1", 2200, "30M50I20M", "chr1", 2400, 300});
        add.accept(new Object[] {"delA", 99, "chr1", 2300, "50M60D50M", "chr1", 2600, 400});
        add.accept(new Object[] {"delB", 99, "chr1", 2400, "50M20D50M", "chr1", 2700, 400});
        add.accept(new Object[] {"insB", 99, "chr1", 2500, "20M10N30M45I5M", "chr1", 2800, 300});
        // Discordant pairs.
        add.accept(new Object[] {"mateOff", 73, "chr1", 3000, "100M", null, 0, 0});
        add.accept(new Object[] {"mateOff2", 89, "chr1", 3100, "2M1I97M", null, 0, 0, "MD", "A1C97"});
        add.accept(new Object[] {"interA", 97, "chr1", 3200, "100M", "chr2", 6000, 0, "MC", "50M50S", "MQ", 60});
        add.accept(new Object[] {"interB", 81, "chr1", 3300, "100M", "chr2", 6100, 0, "MQ", 3});
        add.accept(new Object[] {"interC", 97, "chr1", 3400, "100M", "alt", 700, 0});
        add.accept(new Object[] {"interD", 97, "chr2", 15500, "100M", "chr1", 3500, 0});
        add.accept(new Object[] {"interE", 97, "alt", 800, "100M", "chr1", 3600, 0});
        add.accept(new Object[] {"sameA", 65, "chr1", 3700, "100M", "chr1", 4000, 400, "MD", "100"});
        add.accept(new Object[] {"sameB", 113, "chr1", 3800, "100M", "chr1", 4100, 400, "MD", "T^AC98"});
        add.accept(new Object[] {"outA", 97, "chr1", 4200, "100M", "chr1", 3900, -300, "MD", "97T1G0"});
        add.accept(new Object[] {"outB", 81, "chr1", 4300, "100M", "chr1", 4600, 400});
        add.accept(new Object[] {"farA", 99, "chr1", 4400, "100M", "chr1", 9000, 4700, "MQ", 60});
        add.accept(new Object[] {"farB", 147, "chr1", 4500, "100M", "chr1", 100, -4500});
        add.accept(new Object[] {"nearA", 99, "chr1", 4600, "100M", "chr1", 4610, 110});
        add.accept(new Object[] {"second", 355, "chr1", 4700, "100M", "chr1", 4900, 300});
        add.accept(new Object[] {"supp", 2195, "chr1", 4800, "100M", "chr1", 5000, 300});
        add.accept(new Object[] {"dup", 1123, "chr1", 4900, "40S60M", "chr1", 5100, 300});
        add.accept(new Object[] {"fail", 611, "chr1", 5000, "40S60M", "chr1", 5200, 300});
        add.accept(new Object[] {"unmapped", 77, "*", 0, "*", null, 0, 0});
        // Reads the filter's thresholds decide.
        final htsjdk.samtools.SAMRecord low = read.apply("lowMapq", 99);
        low.setReferenceName("chr1");
        low.setAlignmentStart(5100);
        low.setCigarString("40S60M");
        low.setMateReferenceName("chr1");
        low.setMateAlignmentStart(5300);
        low.setInferredInsertSize(300);
        low.setMappingQuality(30);
        reads.add(low);
        add.accept(new Object[] {"shortMatch", 99, "chr1", 5200, "50S50M", "chr1", 5400, 300, "SA", "chr2,5400,+,50M50S,60,0;"});
        add.accept(new Object[] {"altClip", 99, "alt", 900, "40S60M", "alt", 1100, 300, "SA", "chr1,5500,+,60M40S,60,0;"});
        if (lone) {
            add.accept(new Object[] {"alone", 0, "chr1", 5500, "100M", null, 0, 0});
        }
        // Mapped or not, a read with no mate place has its unmapped flags right.
        for (final htsjdk.samtools.SAMRecord record : reads) {
            if (record.getReadUnmappedFlag()) {
                record.setMappingQuality(0);
            }
            if (record.getReadPairedFlag() && record.getMateUnmappedFlag()) {
                record.setMateReferenceName(record.getReferenceName());
                record.setMateAlignmentStart(record.getAlignmentStart());
            }
        }
        try (SAMFileWriter writer = new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header, false, bam.toFile())) {
            reads.forEach(writer::addAlignment);
        }
    }

    static void pathSeqScoreReads(final Path dir) throws Exception {
        new org.broadinstitute.hellbender.tools.spark.pathseq.PathSeqBuildReferenceTaxonomy().instanceMain(new String[] {
                "-R", dir.resolve("pathseq2.fasta").toString(), "--tax-dump", dir.resolve("taxdump.tar.gz").toString(),
                "--genbank-catalog", dir.resolve("genbank.catalog").toString(),
                "--min-non-virus-contig-length", "0", "-O", dir.resolve("pathseq.db").toString()});
        final String virus = "gi|9|ref|NC_BOTH.1|taxid|11234|";
        final SAMFileHeader paired = new SAMFileHeader();
        final SAMReadGroupRecord group = new SAMReadGroupRecord("rg1");
        group.setSample("s");
        paired.addReadGroup(group);
        paired.addSequence(new htsjdk.samtools.SAMSequenceRecord("taxid|562|", 800));
        paired.addSequence(new htsjdk.samtools.SAMSequenceRecord(virus, 700));
        paired.addSequence(new htsjdk.samtools.SAMSequenceRecord("taxid|9606|", 600));
        paired.addSequence(new htsjdk.samtools.SAMSequenceRecord("unknown_contig", 500));
        paired.setSortOrder(SAMFileHeader.SortOrder.queryname);
        final SAMFileHeader lone = new SAMFileHeader();
        lone.addReadGroup(group);
        lone.addSequence(new htsjdk.samtools.SAMSequenceRecord(virus, 700));
        lone.addSequence(new htsjdk.samtools.SAMSequenceRecord("taxid|562|", 800));
        lone.addSequence(new htsjdk.samtools.SAMSequenceRecord("extra_contig", 300));
        lone.setSortOrder(SAMFileHeader.SortOrder.unsorted);
        final String bases = "ACGTTGCAAGGCTTAACCGATCGATGCATCGGATTACGCTAGCTAGGATCCTAGTCCAGTTACGGATCCA";
        final Object[][] pairs = {
                {"p0", "taxid|562|", 0, "taxid|562|", 1, null},
                {"p1", "taxid|562|", 0, virus, 0, null},
                {"p2", virus, 2, null, 0, null},
                {"p3", "taxid|9606|", 0, "taxid|9606|", 3, null},
                {"p4", "unknown_contig", 0, "unknown_contig", 0, null},
                {"p5", "taxid|562|", 0, "taxid|562|", 0, virus + ",+20,70M,3;taxid|9606|,-5,70M,1;"},
        };
        final java.util.function.Function<Object[], SAMRecord> make = row -> {
            final SAMFileHeader header = (SAMFileHeader) row[0];
            final SAMRecord record = new SAMRecord(header);
            record.setReadName((String) row[1]);
            record.setFlags((Integer) row[2] | (row[3] == null ? 0x4 : 0));
            record.setReadString(bases);
            final byte[] qualities = new byte[bases.length()];
            java.util.Arrays.fill(qualities, (byte) 30);
            record.setBaseQualities(qualities);
            record.setAttribute("RG", "rg1");
            if (row[3] != null) {
                record.setReferenceName((String) row[3]);
                record.setAlignmentStart(50);
                record.setMappingQuality(60);
                record.setCigarString("70M");
                record.setAttribute("NM", row[4]);
            }
            return record;
        };
        try (final SAMFileWriter writer = new SAMFileWriterFactory()
                .makeBAMWriter(paired, true, dir.resolve("pathseq_score_paired.bam").toFile())) {
            for (final Object[] pair : pairs) {
                final SAMRecord first = make.apply(new Object[] {paired, pair[0], 0x1 | 0x40 | (pair[3] == null ? 0x8 : 0), pair[1], pair[2]});
                final SAMRecord second = make.apply(new Object[] {paired, pair[0], 0x1 | 0x80, pair[3], pair[4]});
                if (pair[5] != null) {
                    first.setAttribute("XA", pair[5]);
                    second.setAttribute("XA", pair[5]);
                }
                writer.addAlignment(first);
                writer.addAlignment(second);
            }
        }
        try (final SAMFileWriter writer = new SAMFileWriterFactory()
                .makeBAMWriter(lone, true, dir.resolve("pathseq_score_unpaired.bam").toFile())) {
            writer.addAlignment(make.apply(new Object[] {lone, "u0", 0, "taxid|562|", 0}));
            final SAMRecord withSa = make.apply(new Object[] {lone, "u1", 0, virus, 1});
            withSa.setAttribute("SA", "taxid|562|,30,+,70M,60,2;");
            writer.addAlignment(withSa);
            writer.addAlignment(make.apply(new Object[] {lone, "u2", 0, virus, 40}));
            writer.addAlignment(make.apply(new Object[] {lone, "u3", 0, "extra_contig", 0}));
            writer.addAlignment(make.apply(new Object[] {lone, "u4", 0, null, 0}));
        }
    }

    /**
     * What `PathSeqFilterSpark` reads: an unaligned BAM with pairs that survive and a lone read that
     * does, with an adapter, a repeat, a poly-A, a quality tail and a duplicate each changing what is
     * written, and reads taken from `pathseq_kmers.fasta` for the host k-mer sets built from it. A
     * second BAM carries the alignments and NM tags `--is-host-aligned` looks at.
     */
    static void pathSeqFilterReads(final Path dir) throws Exception {
        final java.util.Random random = new java.util.Random(23);
        final java.util.function.IntFunction<String> bases = length -> {
            final StringBuilder text = new StringBuilder();
            for (int i = 0; i < length; i++) {
                text.append("ACGT".charAt(random.nextInt(4)));
            }
            return text.toString();
        };
        final SAMFileHeader header = new SAMFileHeader();
        final SAMReadGroupRecord group = new SAMReadGroupRecord("rg1");
        group.setSample("s");
        header.addReadGroup(group);
        header.setSortOrder(SAMFileHeader.SortOrder.unsorted);
        final java.util.function.BiFunction<String, Integer, java.util.function.Function<String, SAMRecord>> read =
                (name, flags) -> text -> {
                    final SAMRecord record = new SAMRecord(header);
                    record.setReadName(name);
                    record.setFlags(flags);
                    record.setReadString(text);
                    final byte[] qualities = new byte[text.length()];
                    java.util.Arrays.fill(qualities, (byte) 30);
                    record.setBaseQualities(qualities);
                    record.setAttribute("RG", "rg1");
                    return record;
                };
        final String host = htsjdk.samtools.reference.ReferenceSequenceFileFactory
                .getReferenceSequenceFile(dir.resolve("pathseq_kmers.fasta"), false, false)
                .nextSequence().getBaseString();
        final String copied = bases.apply(80);
        final List<SAMRecord> reads = new ArrayList<>();
        for (int i = 0; i < 12; i++) {
            reads.add(read.apply("pair" + i + "/1", 0x1 | 0x4 | 0x8 | 0x40).apply(bases.apply(70 + i)));
            reads.add(read.apply("pair" + i + "/2", 0x1 | 0x4 | 0x8 | 0x80).apply(bases.apply(75)));
            reads.add(read.apply("lone" + i, 0x4).apply(bases.apply(80)));
        }
        reads.add(read.apply("adapter", 0x4).apply(bases.apply(50) + "AGATCGGAAGAGCTCGTATGCCGTCTTCTGCTTG"));
        reads.add(read.apply("repeat", 0x4).apply("AT".repeat(30) + bases.apply(30)));
        reads.add(read.apply("polya", 0x4).apply("A".repeat(90)));
        reads.add(read.apply("dust", 0x4).apply(bases.apply(30) + "CAG".repeat(12) + bases.apply(30)));
        reads.add(read.apply("ambiguous", 0x4).apply(bases.apply(30) + "NNN" + bases.apply(40)));
        reads.add(read.apply("host", 0x4).apply(host.substring(100, 180)));
        reads.add(read.apply("host-pair/1", 0x1 | 0x4 | 0x8 | 0x40).apply(host.substring(300, 380)));
        reads.add(read.apply("host-pair/2", 0x1 | 0x4 | 0x8 | 0x80).apply(bases.apply(75)));
        reads.add(read.apply("dup-a", 0x4).apply(copied));
        reads.add(read.apply("dup-b", 0x4 | 0x10).apply(htsjdk.samtools.util.SequenceUtil.reverseComplement(copied)));
        final SAMRecord tails = read.apply("tails", 0x4).apply(bases.apply(80));
        final byte[] qualities = tails.getBaseQualities();
        java.util.Arrays.fill(qualities, 0, 6, (byte) 3);
        java.util.Arrays.fill(qualities, 72, 80, (byte) 2);
        tails.setBaseQualities(qualities);
        reads.add(tails);
        reads.add(read.apply("second", 0x4 | 0x100).apply(bases.apply(80)));
        try (final SAMFileWriter writer = new SAMFileWriterFactory()
                .makeBAMWriter(header, true, dir.resolve("pathseq_filter.bam").toFile())) {
            reads.forEach(writer::addAlignment);
        }
        final SAMFileHeader aligned = header.clone();
        aligned.addSequence(new htsjdk.samtools.SAMSequenceRecord("chr1", 100000));
        try (final SAMFileWriter writer = new SAMFileWriterFactory()
                .makeBAMWriter(aligned, true, dir.resolve("pathseq_filter_aligned.bam").toFile())) {
            int at = 100;
            for (final int nm : new int[] {5, 20, 40, -1}) {
                for (final int flags : new int[] {0, 0x10}) {
                    final SAMRecord record = read.apply("mapped" + nm + "." + flags, flags).apply(bases.apply(80));
                    record.setHeader(aligned);
                    record.setReferenceName("chr1");
                    record.setAlignmentStart(at += 100);
                    record.setMappingQuality(60);
                    record.setCigarString("80M");
                    if (nm >= 0) {
                        record.setAttribute("NM", nm);
                    }
                    writer.addAlignment(record);
                }
            }
        }
        for (final String[] set : new String[][] {{"pathseq_filter.hss", "0"}, {"pathseq_filter.bfi", "0.001"}}) {
            new org.broadinstitute.hellbender.tools.spark.pathseq.PathSeqBuildKmers().instanceMain(new String[] {
                    "-R", dir.resolve("pathseq_kmers.fasta").toString(), "--kmer-size", "31",
                    "--bloom-false-positive-probability", set[1], "-O", dir.resolve(set[0]).toString()});
        }
    }

    /**
     * A reference whose bases are not periodic, which `PathSeqBuildKmers` needs.
     *
     * The corpus's other references repeat `ACGT`, and a periodic sequence has four distinct
     * 31-mers whatever its length: every row of that tool's array wrote a set of two entries and
     * forty-two bytes, which compares a serializer rather than a k-mer set. These bases come from
     * a fixed linear congruential sequence, so they are varied and still the same on every run.
     * One contig also carries a run of `N` and a lower-case stretch: a bad base costs a whole
     * window, and a lower-case one is not upper-cased before it is read.
     */
    static void pathSeqKmerReference(final Path fasta) throws Exception {
        final StringBuilder first = new StringBuilder();
        long state = 12345L;
        for (int i = 0; i < 2000; i++) {
            state = state * 6364136223846793005L + 1442695040888963407L;
            first.append("ACGT".charAt((int) ((state >>> 33) & 3)));
        }
        final StringBuilder second = new StringBuilder();
        for (int i = 0; i < 400; i++) {
            state = state * 6364136223846793005L + 1442695040888963407L;
            second.append("ACGT".charAt((int) ((state >>> 33) & 3)));
        }
        second.append("NNNNNNNNNN");
        for (int i = 0; i < 200; i++) {
            state = state * 6364136223846793005L + 1442695040888963407L;
            second.append("acgt".charAt((int) ((state >>> 33) & 3)));
        }
        try (final htsjdk.samtools.reference.FastaReferenceWriter writer =
                     new htsjdk.samtools.reference.FastaReferenceWriterBuilder()
                             .setFastaFile(fasta)
                             .setMakeFaiOutput(true)
                             .setMakeDictOutput(true)
                             .build()) {
            writer.startSequence("host_1").appendBases(first.toString());
            writer.startSequence("host_2").appendBases(second.toString());
        }
    }

    static void pathSeqReference(final Path fasta, final String[][] contigs) throws Exception {
        try (final htsjdk.samtools.reference.FastaReferenceWriter writer =
                     new htsjdk.samtools.reference.FastaReferenceWriterBuilder()
                             .setFastaFile(fasta)
                             .setMakeFaiOutput(true)
                             .setMakeDictOutput(true)
                             .build()) {
            for (final String[] contig : contigs) {
                final StringBuilder bases = new StringBuilder();
                for (int i = 0; i < Integer.parseInt(contig[1]); i++) {
                    bases.append("ACGT".charAt(i % 4));
                }
                writer.startSequence(contig[0]).appendBases(bases.toString());
            }
        }
    }

    static void taxdump(final Path path, final String names, final String nodes) throws Exception {
        try (final org.apache.commons.compress.archivers.tar.TarArchiveOutputStream tar =
                     new org.apache.commons.compress.archivers.tar.TarArchiveOutputStream(
                             new java.util.zip.GZIPOutputStream(Files.newOutputStream(path)))) {
            for (final String[] entry : new String[][] {{"names.dmp", names}, {"nodes.dmp", nodes}}) {
                final byte[] bytes = entry[1].getBytes(StandardCharsets.UTF_8);
                final org.apache.commons.compress.archivers.tar.TarArchiveEntry header =
                        new org.apache.commons.compress.archivers.tar.TarArchiveEntry(entry[0]);
                header.setSize(bytes.length);
                // A fixed time, so the tarball is the same bytes on every run.
                header.setModTime(0L);
                tar.putArchiveEntry(header);
                tar.write(bytes);
                tar.closeArchiveEntry();
            }
        }
    }

    /**
     * ModelSegments' corpus, under ms/: two case samples and a matched normal over one sequence
     * dictionary, all written by the reference's own copy-number writers.
     *
     * The copy ratios step where the allele fractions do not, so the kernel segmenter has
     * something to find in each signal and the joint segmentation differs from either alone. The
     * first chromosome carries 240 bins, more than the default kernel-approximation dimension of
     * 100, so the subsample is drawn. The sites are one per bin,
     * some of them homozygous in every sample and some below the normal's default total-count
     * floor, so the genotyping filters each remove something. The second sample shares the
     * intervals and the sites, which multi-sample segmentation requires, and differs in its
     * values. The segments list is what --segments reads in place of the kernel segmentation.
     */
    /**
     * Two one-sample gVCFs for GenomicsDBImport, indexed: blocks and sites on two contigs, with the
     * allele-specific annotations and the spanning deletion its loader treats specially.
     */
    static void genomicsDbInputs(final Path dir) throws Exception {
        final String header = "##fileformat=VCFv4.2\n"
                + "##ALT=<ID=NON_REF,Description=\"Represents any possible alternative allele\">\n"
                + "##FILTER=<ID=PASS,Description=\"All filters passed\">\n"
                + "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"ad\">\n"
                + "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"dp\">\n"
                + "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"gq\">\n"
                + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"gt\">\n"
                + "##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description=\"min dp\">\n"
                + "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"pl\">\n"
                + "##INFO=<ID=AS_RAW_MQ,Number=1,Type=String,Description=\"x\">\n"
                + "##INFO=<ID=AS_SB_TABLE,Number=1,Type=String,Description=\"x\">\n"
                + "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"x\">\n"
                + "##INFO=<ID=END,Number=1,Type=Integer,Description=\"x\">\n"
                + "##contig=<ID=chr1,length=2000000>\n"
                + "##contig=<ID=chr2,length=1500000>\n";
        final String columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
        final String block = "\tGT:DP:GQ:MIN_DP:PL\t0/0:10:30:9:0,30,450\n";
        final Path a = dir.resolve("gdb_a.g.vcf");
        final Path b = dir.resolve("gdb_b.g.vcf");
        Files.writeString(a, header + columns + "A\n"
                + "chr1\t1\t.\tA\t<NON_REF>\t.\t.\tEND=99" + block
                + "chr1\t100\trs1\tC\tT,<NON_REF>\t50.64\t.\tAS_RAW_MQ=100.00|200.00|0.00;AS_SB_TABLE=1,2|3,4|0,0;DP=12"
                + "\tGT:AD:DP:GQ:PL\t0/1:5,7,0:12:50:50,0,70,65,91,156\n"
                + "chr1\t201\t.\tATT\tA,<NON_REF>\t99.9\t.\tDP=9\tGT:AD:DP\t0/1:1,8,0:9\n"
                + "chr1\t202\t.\tT\t*,<NON_REF>\t.\t.\tDP=4\tGT:AD\t1/1:0,4,0\n"
                + "chr2\t1\t.\tA\t<NON_REF>\t.\t.\tEND=500" + block, StandardCharsets.UTF_8);
        Files.writeString(b, header + columns + "B\n"
                + "chr1\t1\t.\tA\t<NON_REF>\t.\t.\tEND=149" + block
                + "chr1\t150\t.\tA\t<NON_REF>\t.\t.\tEND=1000" + block
                + "chr2\t400\t.\tA\t<NON_REF>\t.\t.\tEND=700" + block, StandardCharsets.UTF_8);
        for (final Path path : new Path[] {a, b}) {
            htsjdk.tribble.index.IndexFactory.createDynamicIndex(
                            path, new htsjdk.variant.vcf.VCFCodec(),
                            htsjdk.tribble.index.IndexFactory.IndexBalanceApproach.FOR_SEEK_TIME)
                    .write(Paths.get(path + ".idx"));
        }
    }

    /**
     * The tools that stop at an interpreter, under it/: the tables the plots read, in two contigs a
     * dictionary keeps and one it can drop, two scorers' prefixes a walker only asks can be read,
     * and an annotations file the reference writes for the trainer.
     */
    static void interpreterTools(final Path root) throws Exception {
        final Path dir = root.resolve("it");
        Files.createDirectories(dir);
        final String sequences = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:2000000\n@SQ\tSN:chr2\tLN:1500000\n";
        final String header = sequences + "@RG\tID:GATKCopyNumber\tSM:sampleA\n";
        final String ratios = header + "CONTIG\tSTART\tEND\tLOG2_COPY_RATIO\n"
                + "chr1\t1000\t1999\t0.5\nchr1\t2000\t2999\t-0.25\nchr2\t500\t999\t1.0\n";
        final String columns = "CONTIG\tSTART\tEND\tNUM_POINTS_COPY_RATIO\tNUM_POINTS_ALLELE_FRACTION\t"
                + "LOG2_COPY_RATIO_POSTERIOR_10\tLOG2_COPY_RATIO_POSTERIOR_50\tLOG2_COPY_RATIO_POSTERIOR_90\t"
                + "MINOR_ALLELE_FRACTION_POSTERIOR_10\tMINOR_ALLELE_FRACTION_POSTERIOR_50\tMINOR_ALLELE_FRACTION_POSTERIOR_90\n";
        final String posteriors = "\t0.1\t0.2\t0.3\t0.4\t0.45\t0.5\n";
        Files.writeString(dir.resolve("ref.dict"), sequences, StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("chr1.dict"), "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:2000000\n", StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("standardized.tsv"), ratios, StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("denoised.tsv"), ratios.replace("0.5", "0.75"), StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("denoised-other.tsv"), ratios.replace("chr2\t500", "chr2\t600"), StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("allelic.tsv"), header + "CONTIG\tPOSITION\tREF_COUNT\tALT_COUNT\tREF_NUCLEOTIDE\tALT_NUCLEOTIDE\n"
                + "chr1\t1500\t10\t12\tA\tC\nchr1\t2500\t8\t9\tG\tT\nchr2\t700\t4\t3\tT\tN\n", StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("segments.seg"), header + columns
                + "chr1\t1000\t2999\t2\t2" + posteriors + "chr2\t500\t999\t1\t1" + posteriors, StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("segments-wrong.seg"), header + columns
                + "chr1\t1000\t2999\t3\t3" + posteriors + "chr2\t500\t999\t1\t1" + posteriors, StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("hyperparameters.json"), "{}\n", StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("hyperparameters2.json"), "{\"n_estimators\": 10}\n", StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("score.py"), "# A --python-script backend: training pickles each annotation's mean, and scoring writes minus the\n"
                + "# sum of each site's absolute annotations, NaN taken as nought.\n"
                + "import argparse\n"
                + "import pickle\n"
                + "import h5py\n"
                + "import numpy as np\n"
                + "parser = argparse.ArgumentParser()\n"
                + "for name in ('annotations_file', 'hyperparameters_json_file', 'output_prefix',\n"
                + "             'unlabeled_annotations_file', 'scorer_pkl_file', 'output_scores_file'):\n"
                + "    parser.add_argument('--' + name)\n"
                + "args = parser.parse_args()\n"
                + "with h5py.File(args.annotations_file, 'r') as f:\n"
                + "    x = np.vstack([f[f'/annotations/chunk_{i}'][()] for i in range(int(f['/annotations/num_chunks'][()]))])\n"
                + "if args.output_prefix is not None:\n"
                + "    with open(args.output_prefix + '.scorer.pkl', 'wb') as f:\n"
                + "        pickle.dump(np.nanmean(x, axis=0).tolist(), f, protocol=4)\n"
                + "else:\n"
                + "    open(args.scorer_pkl_file, 'rb').close()\n"
                + "    with h5py.File(args.output_scores_file, 'w') as f:\n"
                + "        f.create_dataset('data/scores', data=-np.nansum(np.abs(x), axis=1))\n", StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("score2.py"), "# nor this one\n", StandardCharsets.UTF_8);
        for (final String scorer : List.of("both.snp", "both.indel", "snp.snp")) {
            Files.writeString(dir.resolve(scorer + ".scorer.pkl"), "no pickle\n", StandardCharsets.UTF_8);
        }
        final Path shard = dir.resolve("shard");
        Files.createDirectories(shard);
        Files.writeString(shard.resolve("interval_list.tsv"), sequences
                + "CONTIG\tSTART\tEND\nchr1\t1000\t1999\nchr1\t2000\t2999\n", StandardCharsets.UTF_8);
        new org.broadinstitute.hellbender.tools.walkers.vqsr.scalable.ExtractVariantAnnotations().instanceMain(new String[] {
                "-V", root.resolve("vr_calls.vcf").toString(),
                "--resource:train,training=true,calibration=true", root.resolve("vr_train.vcf").toString(),
                "-A", "QD", "-A", "MQ",
                "-O", dir.resolve("extract").toString(),
                "--maximum-number-of-unlabeled-variants", "100",
                "--add-output-vcf-command-line", "false",
                "--do-not-gzip-vcf-output", "--create-output-variant-index", "false"});
    }

    static void modelSegments(final Path root) throws Exception {
        final Path dir = root.resolve("ms");
        Files.createDirectories(dir);
        final SAMSequenceDictionary dictionary = new SAMSequenceDictionary(List.of(
                new SAMSequenceRecord("chr1", 300000), new SAMSequenceRecord("chr2", 100000)));
        final String[] contigs = {"chr1", "chr2"};
        final int[] bins = {240, 80};
        // Per contig, the copy-ratio level changes at these bin indices, and so does the minor
        // allele fraction, at other indices.
        final double[][] tumorLevels = {{0.0, 0.5, -0.4}, {0.0, 0.3}};
        final int[][] tumorLevelSteps = {{80, 160}, {40}};
        final double[][] tumorFractions = {{0.5, 0.3, 0.5}, {0.5, 0.35}};
        final int[][] tumorFractionSteps = {{60, 180}, {40}};
        final double[][] secondLevels = {{0.1, -0.3, 0.2}, {0.0, -0.2}};
        final int[][] secondLevelSteps = {{100, 200}, {20}};
        final double[][] secondFractions = {{0.4, 0.5, 0.25}, {0.45, 0.5}};
        final int[][] secondFractionSteps = {{30, 120}, {60}};
        writeModelSegmentsSample(dir, dictionary, contigs, bins, "tumor", 11L,
                tumorLevels, tumorLevelSteps, tumorFractions, tumorFractionSteps, 20, 60);
        writeModelSegmentsSample(dir, dictionary, contigs, bins, "tumorB", 23L,
                secondLevels, secondLevelSteps, secondFractions, secondFractionSteps, 25, 55);
        writeModelSegmentsSample(dir, dictionary, contigs, bins, "normal", 37L,
                new double[][] {{0.0}, {0.0}}, new int[][] {{}, {}},
                new double[][] {{0.5}, {0.5}}, new int[][] {{}, {}}, 15, 50);
        final htsjdk.samtools.util.IntervalList segments = new htsjdk.samtools.util.IntervalList(dictionary);
        // One segment spans the whole first chromosome, so it holds all 240 copy-ratio points and
        // the copy-ratio sampler draws them in more than one minibatch.
        segments.add(new htsjdk.samtools.util.Interval("chr1", 1, 240000));
        segments.add(new htsjdk.samtools.util.Interval("chr2", 1, 40000));
        segments.add(new htsjdk.samtools.util.Interval("chr2", 40001, 80000));
        segments.write(dir.resolve("segments.interval_list").toFile());
    }

    static int modelSegmentsStepIndex(final int[] steps, final int bin) {
        int index = 0;
        for (final int step : steps) {
            if (bin >= step) {
                index++;
            }
        }
        return index;
    }

    static void writeModelSegmentsSample(final Path dir, final SAMSequenceDictionary dictionary,
                                         final String[] contigs, final int[] bins, final String sample,
                                         final long seed, final double[][] levels, final int[][] levelSteps,
                                         final double[][] fractions, final int[][] fractionSteps,
                                         final int minimumDepth, final int depthSpan) {
        final java.util.Random random = new java.util.Random(seed);
        final org.broadinstitute.hellbender.tools.copynumber.formats.metadata.SimpleSampleLocatableMetadata metadata =
                new org.broadinstitute.hellbender.tools.copynumber.formats.metadata.SimpleSampleLocatableMetadata(sample, dictionary);
        final List<org.broadinstitute.hellbender.tools.copynumber.formats.records.CopyRatio> ratios = new ArrayList<>();
        final List<org.broadinstitute.hellbender.tools.copynumber.formats.records.AllelicCount> counts = new ArrayList<>();
        for (int c = 0; c < contigs.length; c++) {
            for (int bin = 0; bin < bins[c]; bin++) {
                final int start = bin * 1000 + 1;
                final double level = levels[c][modelSegmentsStepIndex(levelSteps[c], bin)];
                ratios.add(new org.broadinstitute.hellbender.tools.copynumber.formats.records.CopyRatio(
                        new org.broadinstitute.hellbender.utils.SimpleInterval(contigs[c], start, start + 999),
                        level + 0.15 * random.nextGaussian()));
                // Every eighth site is homozygous in every sample, and the depth varies so that
                // some sites fall under a total-count floor.
                final int depth = minimumDepth + random.nextInt(depthSpan);
                final double minor = fractions[c][modelSegmentsStepIndex(fractionSteps[c], bin)];
                final double alternateFraction = bin % 8 == 3 ? 0.002 : (random.nextBoolean() ? minor : 1. - minor);
                int alternate = 0;
                for (int read = 0; read < depth; read++) {
                    if (random.nextDouble() < alternateFraction) {
                        alternate++;
                    }
                }
                counts.add(new org.broadinstitute.hellbender.tools.copynumber.formats.records.AllelicCount(
                        new org.broadinstitute.hellbender.utils.SimpleInterval(contigs[c], start + 500, start + 500),
                        depth - alternate, alternate,
                        org.broadinstitute.hellbender.utils.Nucleotide.A,
                        org.broadinstitute.hellbender.utils.Nucleotide.G));
            }
        }
        if (!sample.equals("normal")) {
            new org.broadinstitute.hellbender.tools.copynumber.formats.collections.CopyRatioCollection(metadata, ratios)
                    .write(dir.resolve(sample + ".cr.tsv").toFile());
        }
        new org.broadinstitute.hellbender.tools.copynumber.formats.collections.AllelicCountCollection(metadata, counts)
                .write(dir.resolve(sample + ".ac.tsv").toFile());
    }

    /**
     * A previous `FuncotatorDataSourceDownloader` download and its checksum, which the array names
     * as `--output`: the copier refuses an existing destination before it opens the source, and the
     * source is always in the gs:// bucket, which the oracle cannot reach. A folder packed with a
     * directory entry and two files, and an upper-case sum with the name after two spaces.
     */
    static void funcotatorDownloaderFixtures(final Path dir) throws Exception {
        final byte[] ds = tarGz(new String[][] {
                {"funco_ds/", null},
                {"funco_ds/MANIFEST.txt", "Version: 1.7.hg38.20220101\nSource: test\n"},
                {"funco_ds/README.txt", "A data source folder, packed.\n"}});
        Files.write(dir.resolve("funco_ds.tar.gz"), ds);
        Files.writeString(dir.resolve("funco_ds.sha256"),
                sha256Hex(ds).toUpperCase() + "  funco_ds.tar.gz\n", StandardCharsets.UTF_8);
    }

    /** A tar.gz of the given entries, a null content being a directory, stamped at time zero. */
    static byte[] tarGz(final String[][] entries) throws Exception {
        final java.io.ByteArrayOutputStream bytes = new java.io.ByteArrayOutputStream();
        try (final org.apache.commons.compress.archivers.tar.TarArchiveOutputStream tar =
                     new org.apache.commons.compress.archivers.tar.TarArchiveOutputStream(
                             new java.util.zip.GZIPOutputStream(bytes))) {
            for (final String[] entry : entries) {
                final org.apache.commons.compress.archivers.tar.TarArchiveEntry header =
                        new org.apache.commons.compress.archivers.tar.TarArchiveEntry(entry[0]);
                header.setModTime(0L);
                final byte[] content = entry[1] == null ? new byte[0]
                        : entry[1].getBytes(StandardCharsets.UTF_8);
                if (entry[1] != null) {
                    header.setSize(content.length);
                }
                tar.putArchiveEntry(header);
                tar.write(content);
                tar.closeArchiveEntry();
            }
        }
        return bytes.toByteArray();
    }

    static String sha256Hex(final byte[] bytes) throws Exception {
        final StringBuilder hex = new StringBuilder();
        for (final byte b : java.security.MessageDigest.getInstance("SHA-256").digest(bytes)) {
            hex.append(String.format("%02x", b));
        }
        return hex.toString();
    }

    /** Length of chr1 in the Funcotator corpus. */
    static final int FUNCO_LENGTH = 6000;

    /**
     * What `Funcotator` and `FuncotateSegments` annotate from: a 6 kb chr1 of seeded bases, two
     * genes on opposite strands, and folders of data sources over them.
     *
     * ALPHA (+, 1000-1600) has a coding transcript of two exons, a 5' UTR, a start codon at
     * 1050, the CDS split by an intron and a stop codon at 1499 with a 3' UTR after it, and a
     * one-exon lncRNA transcript over 1000-1300. BETA (-, 3000-3600) is the mirror image, with
     * its start codon at 3550 and its stop codon at 3099, and a second transcript that is tagged
     * MANE_Select without being basic. The bases are drawn, then the codons are fixed so each CDS
     * starts with ATG, ends with a stop, and holds no other stop in frame.
     *
     * `funco_ds` holds GENCODE named `Gencode` at version 28 (both the SEG and the MAF renderers
     * alias it) under hg38 and hg19, behind an old-style manifest line the reader does not parse;
     * `funco_ds43` the same annotation at version 43 (the MAF renderer aliases it, the SEG renderer
     * does not) under hg38 alone, behind a new-style line; and `funco_ds27` version 27 with no
     * manifest at all.
     */
    static void funcotatorFixtures(final Path dir) throws Exception {
        final java.util.Random random = new java.util.Random(20260930L);
        final char[] bases = new char[FUNCO_LENGTH + 1];
        for (int i = 1; i <= FUNCO_LENGTH; i++) {
            bases[i] = "ACGT".charAt(random.nextInt(4));
        }
        // ALPHA's CDS, on the forward strand: 1050-1200 and 1401-1498, stop at 1499-1501.
        fixCodingSequence(bases, random, new int[][] {{1050, 1200}, {1401, 1498}}, false);
        setBases(bases, 1499, "TAA");
        // BETA's CDS, on the reverse strand: 3550-3401 and 3200-3102, stop at 3101-3099.
        fixCodingSequence(bases, random, new int[][] {{3401, 3550}, {3102, 3200}}, true);
        setBases(bases, 3099, reverseComplement("TAG"));

        final StringBuilder fasta = new StringBuilder(">chr1\n");
        for (int i = 1; i <= FUNCO_LENGTH; i++) {
            fasta.append(bases[i]);
            if (i % 60 == 0 || i == FUNCO_LENGTH) {
                fasta.append('\n');
            }
        }
        final Path reference = dir.resolve("funco_ref.fasta");
        Files.writeString(reference, fasta.toString(), StandardCharsets.UTF_8);
        htsjdk.samtools.reference.FastaSequenceIndexCreator.create(reference, true);
        writeDictionary(dir.resolve("funco_ref.dict"), List.of(new SAMSequenceRecord("chr1", FUNCO_LENGTH)));

        // An old-style version line, which the reader does not parse and so never checks: the folder
        // is accepted without the date check that throws for every new-style line.
        writeFuncotatorDataSources(dir.resolve("funco_ds"), "1.7.20220101", "28", bases, true);
        writeFuncotatorDataSources(dir.resolve("funco_ds43"), "1.8.hg38.20230908", "43", bases, false);
        // No manifest at all, which is read without any version check.
        writeFuncotatorDataSources(dir.resolve("funco_ds27"), null, "27", bases, true);

        // The variants: every region the two genes have, and the flanks and gaps around them.
        final int[] positions = {500, 950, 1020, 1051, 1100, 1199, 1203, 1300, 1450, 1500, 1550,
                1650, 2500, 3150, 3450, 3549, 3580, 5000};
        final StringBuilder records = new StringBuilder();
        for (final int position : positions) {
            final char ref = bases[position];
            final String alt;
            if (position == 1100) {
                alt = otherBase(ref, 1) + "," + otherBase(ref, 2);
            } else {
                alt = String.valueOf(otherBase(ref, 1));
            }
            final String filter = position == 1450 ? "LOW" : "PASS";
            final String info = position == 1100 ? "DP=12" : ".";
            records.append("chr1\t").append(position).append("\t.\t").append(ref).append('\t')
                    .append(alt).append("\t50\t").append(filter).append('\t').append(info)
                    .append("\tGT\t0/1\n");
        }
        final String header = "##fileformat=VCFv4.2\n"
                + "##FILTER=<ID=LOW,Description=\"Low quality\">\n"
                + "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n"
                + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                + "##contig=<ID=chr1,length=" + FUNCO_LENGTH + ">\n";
        final String columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n";
        Files.writeString(dir.resolve("funco_variants.vcf"), header + columns + records,
                StandardCharsets.UTF_8);
        new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                .instanceMain(new String[] {"-I", dir.resolve("funco_variants.vcf").toString()});
        // The same records under a header that says Funcotator has been here already.
        Files.writeString(dir.resolve("funco_annotated.vcf"),
                header + "##Funcotator Version=4.6.2.0 | Gencode 28 CANONICAL\n" + columns + records,
                StandardCharsets.UTF_8);
        new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                .instanceMain(new String[] {"-I", dir.resolve("funco_annotated.vcf").toString()});

        // The segments: one from ALPHA's flank into its intron, one from ALPHA's first exon into
        // BETA's first exon, and one over neither gene.
        Files.writeString(dir.resolve("funco_segments.seg"),
                "CONTIG\tSTART\tEND\tNUM_POINTS_COPY_RATIO\tMEAN_LOG2_COPY_RATIO\tCALL\n"
                        + "chr1\t900\t1250\t10\t0.5\t+\n"
                        + "chr1\t1150\t3450\t20\t-0.3\t-\n"
                        + "chr1\t4000\t5500\t5\t0.01\t0\n",
                StandardCharsets.UTF_8);
        // The same regions under other column names, a sample column and a call the converter
        // does not know, so the aliases and the unspecified allele are both reached.
        Files.writeString(dir.resolve("funco_segments_alt.seg"),
                "chr\tstart\tend\tsample\tSegment_Call\n"
                        + "chr1\t1010\t1700\tS1\t0\n"
                        + "chr1\t3100\t3580\tS1\tNA\n",
                StandardCharsets.UTF_8);
        // A segment of 101 bases, under the minimum a segment has to exceed.
        Files.writeString(dir.resolve("funco_segments_short.seg"),
                "CONTIG\tSTART\tEND\tCALL\n" + "chr1\t1200\t1300\t+\n", StandardCharsets.UTF_8);

        // A transcript list naming BETA's MANE transcript and ALPHA's lncRNA, without versions.
        Files.writeString(dir.resolve("funco_transcripts.list"),
                "ENST00000000002\nENST00000000004\n", StandardCharsets.UTF_8);
        // Severities that put an intron ahead of everything coding.
        Files.writeString(dir.resolve("funco_severity.tsv"),
                "INTRON\t0\nRNA\t0\nMISSENSE\t30\n", StandardCharsets.UTF_8);
    }

    static char otherBase(final char base, final int step) {
        final String acgt = "ACGT";
        return acgt.charAt((acgt.indexOf(base) + step) % 4);
    }

    static void setBases(final char[] bases, final int start, final String text) {
        for (int i = 0; i < text.length(); i++) {
            bases[start + i] = text.charAt(i);
        }
    }

    /**
     * Makes the coding sequence over the given pieces (in transcription order) start with ATG and
     * hold no stop codon in frame, redrawing any codon that is one.
     */
    static void fixCodingSequence(final char[] bases, final java.util.Random random,
                                  final int[][] pieces, final boolean reverse) {
        final List<Integer> positions = new ArrayList<>();
        for (final int[] piece : pieces) {
            if (reverse) {
                for (int p = piece[1]; p >= piece[0]; p--) {
                    positions.add(p);
                }
            } else {
                for (int p = piece[0]; p <= piece[1]; p++) {
                    positions.add(p);
                }
            }
        }
        for (int codon = 0; codon + 2 < positions.size(); codon += 3) {
            String text;
            if (codon == 0) {
                text = "ATG";
            } else {
                do {
                    text = "" + "ACGT".charAt(random.nextInt(4)) + "ACGT".charAt(random.nextInt(4))
                            + "ACGT".charAt(random.nextInt(4));
                } while (text.equals("TAA") || text.equals("TAG") || text.equals("TGA"));
            }
            for (int i = 0; i < 3; i++) {
                final char base = text.charAt(i);
                bases[positions.get(codon + i)] = reverse ? "TGCA".charAt("ACGT".indexOf(base)) : base;
            }
        }
    }

    static void writeDictionary(final Path path, final List<SAMSequenceRecord> records) throws Exception {
        final SAMFileHeader header = new SAMFileHeader();
        header.setSequenceDictionary(new SAMSequenceDictionary(records));
        try (final java.io.Writer writer = Files.newBufferedWriter(path)) {
            new htsjdk.samtools.SAMTextHeaderCodec().encode(writer, header);
        }
    }

    static String gtfLine(final int start, final int end, final String strand, final String type,
                          final String phase, final String attributes) {
        return "chr1\tHAVANA\t" + type + "\t" + start + "\t" + end + "\t.\t" + strand + "\t" + phase
                + "\t" + attributes;
    }

    /**
     * One folder of data sources: a manifest (or none) and a GENCODE source under hg38, and under
     * hg19 too where asked, with the NCBI build its config names.
     */
    static void writeFuncotatorDataSources(final Path root, final String manifestVersion,
                                           final String gencodeVersion, final char[] bases,
                                           final boolean withHg19) throws Exception {
        Files.createDirectories(root);
        if (manifestVersion != null) {
            Files.writeString(root.resolve("MANIFEST.txt"),
                    "Version: " + manifestVersion + "\nSource: ftp://test\nAlternate Source: gs://test\n",
                    StandardCharsets.UTF_8);
        }
        writeGencodeSource(root.resolve("gencode").resolve("hg38"), gencodeVersion, "hg38", bases);
        if (withHg19) {
            writeGencodeSource(root.resolve("gencode").resolve("hg19"), gencodeVersion, "hg19", bases);
        }
    }

    static void writeGencodeSource(final Path source, final String gencodeVersion,
                                   final String build, final char[] bases) throws Exception {
        Files.createDirectories(source);

        final String alphaGene = "gene_id \"ENSG00000000001.1\"; gene_type \"protein_coding\"; gene_name \"ALPHA\"; level 2;";
        final String alpha1 = "gene_id \"ENSG00000000001.1\"; transcript_id \"ENST00000000001.1\"; gene_type \"protein_coding\"; gene_name \"ALPHA\"; transcript_type \"protein_coding\"; transcript_name \"ALPHA-201\"; level 2; tag \"basic\"; tag \"appris_principal_1\"; tag \"CCDS\";";
        final String alpha2 = "gene_id \"ENSG00000000001.1\"; transcript_id \"ENST00000000002.1\"; gene_type \"protein_coding\"; gene_name \"ALPHA\"; transcript_type \"lncRNA\"; transcript_name \"ALPHA-202\"; level 1; tag \"basic\";";
        final String betaGene = "gene_id \"ENSG00000000002.1\"; gene_type \"protein_coding\"; gene_name \"BETA\"; level 2;";
        final String beta1 = "gene_id \"ENSG00000000002.1\"; transcript_id \"ENST00000000003.1\"; gene_type \"protein_coding\"; gene_name \"BETA\"; transcript_type \"protein_coding\"; transcript_name \"BETA-201\"; level 2; tag \"basic\";";
        final String beta2 = "gene_id \"ENSG00000000002.1\"; transcript_id \"ENST00000000004.1\"; gene_type \"protein_coding\"; gene_name \"BETA\"; transcript_type \"protein_coding\"; transcript_name \"BETA-202\"; level 2; tag \"MANE_Select\";";
        final java.util.function.BiFunction<String, Integer, String> exon =
                (attributes, number) -> attributes + " exon_number " + number + "; exon_id \"ENSE0000000" + number + ".1\";";

        final List<String> gtf = new ArrayList<>();
        gtf.add("##description: evidence-based annotation of the human genome (GRCh38), version 43 (Ensembl 109)");
        gtf.add("##provider: GENCODE");
        gtf.add("##contact: gencode-help@ebi.ac.uk");
        gtf.add("##format: gtf");
        gtf.add("##date: 2022-11-29");
        gtf.add(gtfLine(1000, 1600, "+", "gene", ".", alphaGene));
        gtf.add(gtfLine(1000, 1600, "+", "transcript", ".", alpha1));
        gtf.add(gtfLine(1000, 1200, "+", "exon", ".", exon.apply(alpha1, 1)));
        gtf.add(gtfLine(1050, 1200, "+", "CDS", "0", exon.apply(alpha1, 1)));
        gtf.add(gtfLine(1050, 1052, "+", "start_codon", "0", exon.apply(alpha1, 1)));
        gtf.add(gtfLine(1401, 1600, "+", "exon", ".", exon.apply(alpha1, 2)));
        gtf.add(gtfLine(1401, 1498, "+", "CDS", "2", exon.apply(alpha1, 2)));
        gtf.add(gtfLine(1499, 1501, "+", "stop_codon", "0", exon.apply(alpha1, 2)));
        gtf.add(gtfLine(1000, 1049, "+", "UTR", ".", exon.apply(alpha1, 1)));
        gtf.add(gtfLine(1502, 1600, "+", "UTR", ".", exon.apply(alpha1, 2)));
        gtf.add(gtfLine(1000, 1300, "+", "transcript", ".", alpha2));
        gtf.add(gtfLine(1000, 1300, "+", "exon", ".", exon.apply(alpha2, 1)));
        gtf.add(gtfLine(3000, 3600, "-", "gene", ".", betaGene));
        gtf.add(gtfLine(3000, 3600, "-", "transcript", ".", beta1));
        gtf.add(gtfLine(3401, 3600, "-", "exon", ".", exon.apply(beta1, 1)));
        gtf.add(gtfLine(3401, 3550, "-", "CDS", "0", exon.apply(beta1, 1)));
        gtf.add(gtfLine(3548, 3550, "-", "start_codon", "0", exon.apply(beta1, 1)));
        gtf.add(gtfLine(3000, 3200, "-", "exon", ".", exon.apply(beta1, 2)));
        gtf.add(gtfLine(3102, 3200, "-", "CDS", "0", exon.apply(beta1, 2)));
        gtf.add(gtfLine(3099, 3101, "-", "stop_codon", "0", exon.apply(beta1, 2)));
        gtf.add(gtfLine(3551, 3600, "-", "UTR", ".", exon.apply(beta1, 1)));
        gtf.add(gtfLine(3000, 3098, "-", "UTR", ".", exon.apply(beta1, 2)));
        gtf.add(gtfLine(3050, 3500, "-", "transcript", ".", beta2));
        gtf.add(gtfLine(3050, 3500, "-", "exon", ".", exon.apply(beta2, 1)));
        gtf.add("");
        final Path gtfPath = source.resolve("gencode.gtf");
        Files.writeString(gtfPath, String.join("\n", gtf), StandardCharsets.UTF_8);
        htsjdk.tribble.index.IndexFactory.createLinearIndex(gtfPath.toFile(),
                new org.broadinstitute.hellbender.utils.codecs.gtf.GencodeGtfCodec())
                .writeBasedOnFeatureFile(gtfPath.toFile());

        // The transcripts as GENCODE writes them: every exon joined in transcription order, named
        // by a header whose fields are separated by `|` and give the UTRs and the CDS.
        final String alphaSeq = span(bases, 1000, 1200, false) + span(bases, 1401, 1600, false);
        final String alpha2Seq = span(bases, 1000, 1300, false);
        final String betaSeq = span(bases, 3401, 3600, true) + span(bases, 3000, 3200, true);
        final String beta2Seq = span(bases, 3050, 3500, true);
        final String[][] transcripts = {
                {"ENST00000000001.1|ENSG00000000001.1|-|-|ALPHA-201|ALPHA|" + alphaSeq.length() + "|UTR5:1-50|CDS:51-302|UTR3:303-" + alphaSeq.length() + "|", alphaSeq},
                {"ENST00000000002.1|ENSG00000000001.1|-|-|ALPHA-202|ALPHA|" + alpha2Seq.length() + "|", alpha2Seq},
                {"ENST00000000003.1|ENSG00000000002.1|-|-|BETA-201|BETA|" + betaSeq.length() + "|UTR5:1-50|CDS:51-302|UTR3:303-" + betaSeq.length() + "|", betaSeq},
                {"ENST00000000004.1|ENSG00000000002.1|-|-|BETA-202|BETA|" + beta2Seq.length() + "|", beta2Seq}};
        final StringBuilder transcriptFasta = new StringBuilder();
        final List<SAMSequenceRecord> transcriptRecords = new ArrayList<>();
        for (final String[] transcript : transcripts) {
            transcriptFasta.append('>').append(transcript[0]).append('\n');
            for (int i = 0; i < transcript[1].length(); i += 60) {
                transcriptFasta.append(transcript[1], i, Math.min(i + 60, transcript[1].length())).append('\n');
            }
            transcriptRecords.add(new SAMSequenceRecord(transcript[0], transcript[1].length()));
        }
        final Path transcriptPath = source.resolve("gencode.transcripts.fasta");
        Files.writeString(transcriptPath, transcriptFasta.toString(), StandardCharsets.UTF_8);
        htsjdk.samtools.reference.FastaSequenceIndexCreator.create(transcriptPath, true);
        writeDictionary(source.resolve("gencode.transcripts.dict"), transcriptRecords);

        Files.writeString(source.resolve("gencode.config"), String.join("\n",
                "name = Gencode",
                "version = " + gencodeVersion,
                "src_file = gencode.gtf",
                "origin_location = test",
                "preprocessing_script =",
                "type = gencode",
                "gencode_fasta_path = gencode.transcripts.fasta",
                "ncbi_build_version = " + build,
                ""), StandardCharsets.UTF_8);
    }

    /** The bases over [start, end], reverse-complemented for the reverse strand. */
    static String span(final char[] bases, final int start, final int end, final boolean reverse) {
        final String forward = new String(bases, start, end - start + 1);
        return reverse ? reverseComplement(forward) : forward;
    }

    /**
     * FindBreakpointEvidenceSpark's reference and reads: the generator of
     * `tools/readfilter-conformance/SvEvidenceDump.java`, whose rows and these arrays read one
     * donor genome. `Main` writes the image, whose pointers nothing here prints.
     */
    static final class SvBreakpointFixtures {
        static final int READ_LENGTH = 150;
        static final String[] CONTIGS = {"chr1", "chr2"};
        static final int[] LENGTHS = {16000, 9000};
        static String[] reference;

        /** A piece of the donor: where it is on the reference, and which way round. */
        record Piece(int contig, int start, int length, boolean reverse) {}

        /** Where a stretch of a read lands. */
        record Hit(Piece piece, int readStart, int refStart, int length) {}


        /** The bases of a stretch of the donor, on the reference's forward strand or against it. */
        static byte[] bases(final Piece piece, final int from, final int length) {
            final byte[] copied = new byte[length];
            for (int at = 0; at < length; at++) {
                final int offset = piece.reverse ? piece.start + piece.length - 1 - from - at : piece.start + from + at;
                final char base = reference[piece.contig].charAt(offset);
                copied[at] = (byte) (piece.reverse ? "TGCA".charAt("ACGT".indexOf(base)) : base);
            }
            return copied;
        }

        static byte[] revcomp(final byte[] bases) {
            final byte[] flipped = new byte[bases.length];
            for (int at = 0; at < bases.length; at++) {
                flipped[bases.length - 1 - at] = (byte) "TGCA".charAt("ACGT".indexOf(bases[at]));
            }
            return flipped;
        }

        /** A stretch of the donor, cut at the joins of its pieces. */
        static List<Hit> hits(final List<Piece> donor, final int start, final int length) {
            final List<Hit> found = new ArrayList<>();
            int pieceStart = 0;
            for (final Piece piece : donor) {
                final int from = Math.max(start, pieceStart);
                final int to = Math.min(start + length, pieceStart + piece.length);
                if (from < to) {
                    final int inside = from - pieceStart;
                    final int refStart = piece.reverse ? piece.start + piece.length - inside - (to - from) : piece.start + inside;
                    found.add(new Hit(piece, from - start, refStart, to - from));
                }
                pieceStart += piece.length;
            }
            return found;
        }

        static List<Piece> donor() {
            return List.of(new Piece(0, 0, 6000, false), new Piece(0, 6800, 4200, false),
                    new Piece(1, 3000, 1500, true), new Piece(0, 11000, 5000, false),
                    new Piece(1, 0, 3000, false), new Piece(1, 4500, 4500, false));
        }

        /** One end of a template, as records of its own reading direction. */
        static List<SAMRecord> placed(final SAMFileHeader header, final String name, final int ordinalFlag,
                                      final byte[] read, final byte[] quals, final List<Hit> pieces,
                                      final boolean readAgainstDonor, final String group, final java.util.Random random) {
            // A read kept in the order it was sequenced, whose `Hit`s run along the donor.
            final List<SAMRecord> records = new ArrayList<>();
            Hit primary = pieces.get(0);
            for (final Hit hit : pieces) {
                if (hit.length > primary.length) primary = hit;
            }
            final List<Hit> order = new ArrayList<>();
            order.add(primary);
            for (final Hit hit : pieces) {
                if (hit != primary) order.add(hit);
            }
            final List<String> tags = new ArrayList<>();
            for (final Hit hit : order) {
                final boolean reverse = hit.piece.reverse != readAgainstDonor;
                final int before = hit.readStart;
                final int after = READ_LENGTH - hit.readStart - hit.length;
                // Along the reference, a piece that runs backwards turns the clips round.
                final int first = hit.piece.reverse ? after : before;
                final int last = hit.piece.reverse ? before : after;
                final char clip = hit == primary ? 'S' : 'H';
                tags.add(CONTIGS[hit.piece.contig] + "," + (hit.refStart + 1) + "," + (reverse ? '-' : '+') + ","
                        + cigar(first, hit.length, last, 'S') + ",60,0;");
                final SAMRecord record = new SAMRecord(header);
                record.setReadName(name);
                int flags = 0x1 | ordinalFlag | (reverse ? 0x10 : 0);
                if (hit != primary) flags |= 0x800;
                record.setFlags(flags);
                record.setReferenceName(CONTIGS[hit.piece.contig]);
                record.setAlignmentStart(hit.refStart + 1);
                record.setMappingQuality(60);
                record.setCigarString(cigar(first, hit.length, last, clip));
                final byte[] stored = reverse ? revcomp(read) : read;
                final byte[] storedQuals = quals.clone();
                if (reverse) {
                    for (int at = 0; at < quals.length; at++) storedQuals[at] = quals[quals.length - 1 - at];
                }
                if (hit == primary) {
                    record.setReadBases(stored);
                    record.setBaseQualities(storedQuals);
                } else {
                    record.setReadBases(java.util.Arrays.copyOfRange(stored, first, first + hit.length));
                    record.setBaseQualities(java.util.Arrays.copyOfRange(storedQuals, first, first + hit.length));
                }
                record.setAttribute("RG", group);
                record.setAttribute("NM", 0);
                record.setAttribute("AS", hit.length);
                records.add(record);
            }
            if (records.size() > 1) {
                for (int at = 0; at < records.size(); at++) {
                    final StringBuilder others = new StringBuilder();
                    for (int other = 0; other < tags.size(); other++) {
                        if (other != at) others.append(tags.get(other));
                    }
                    records.get(at).setAttribute("SA", others.toString());
                }
            }
            return records;
        }

        static String cigar(final int first, final int length, final int last, final char clip) {
            return (first > 0 ? first + "" + clip : "") + length + "M" + (last > 0 ? last + "" + clip : "");
        }

        /** Both ends' mate fields, from what each ended up as. */
        static void mates(final List<SAMRecord> ends, final SAMRecord otherPrimary, final int size) {
            for (final SAMRecord record : ends) {
                record.setFlags(record.getFlags() | (otherPrimary.getReadNegativeStrandFlag() ? 0x20 : 0));
                record.setMateReferenceName(otherPrimary.getReferenceName());
                record.setMateAlignmentStart(otherPrimary.getAlignmentStart());
                record.setAttribute("MC", otherPrimary.getCigarString());
                if (record.getReferenceName().equals(otherPrimary.getReferenceName())) {
                    final int span = Math.abs(record.getAlignmentStart() - otherPrimary.getAlignmentStart());
                    record.setInferredInsertSize(record.getAlignmentStart() <= otherPrimary.getAlignmentStart() ? span + READ_LENGTH : -span - READ_LENGTH);
                }
                if (size > 0 && Math.abs(record.getInferredInsertSize()) < 1000
                        && record.getReferenceName().equals(otherPrimary.getReferenceName())
                        && record.getReadNegativeStrandFlag() != otherPrimary.getReadNegativeStrandFlag()) {
                    record.setFlags(record.getFlags() | 0x2);
                }
            }
        }

        static List<SAMRecord> simulate(final SAMFileHeader header, final List<Piece> donor, final double coverage,
                                        final long seed) {
            final int donorLength = donor.stream().mapToInt(Piece::length).sum();
            final java.util.Random random = new java.util.Random(seed);
            final int pairs = (int) (coverage * donorLength / (2 * READ_LENGTH));
            final List<SAMRecord> reads = new ArrayList<>();
            for (int pair = 0; pair < pairs; pair++) {
                final int size = 380 + random.nextInt(41);
                final int start = random.nextInt(donorLength - size);
                final String name = "t" + pair;
                final String group = "rg" + (1 + random.nextInt(2));
                final byte[] forward = new byte[READ_LENGTH];
                final byte[] backward = new byte[READ_LENGTH];
                int filled = 0;
                for (final Hit hit : hits(donor, start, READ_LENGTH)) {
                    System.arraycopy(bases(hit.piece, hit.piece.reverse
                            ? hit.piece.length - (hit.refStart - hit.piece.start) - hit.length : hit.refStart - hit.piece.start,
                            hit.length), 0, forward, filled, hit.length);
                    filled += hit.length;
                }
                filled = 0;
                for (final Hit hit : hits(donor, start + size - READ_LENGTH, READ_LENGTH)) {
                    System.arraycopy(bases(hit.piece, hit.piece.reverse
                            ? hit.piece.length - (hit.refStart - hit.piece.start) - hit.length : hit.refStart - hit.piece.start,
                            hit.length), 0, backward, filled, hit.length);
                    filled += hit.length;
                }
                final byte[] quals1 = qualities(random);
                final byte[] quals2 = qualities(random);
                noise(forward, random);
                noise(backward, random);
                // The second end is read against the donor: its `Hit`s are numbered from the far end.
                final List<Hit> far = new ArrayList<>();
                for (final Hit hit : hits(donor, start + size - READ_LENGTH, READ_LENGTH)) {
                    far.add(new Hit(hit.piece, READ_LENGTH - hit.readStart - hit.length, hit.refStart, hit.length));
                }
                final boolean firstIsFirst = random.nextBoolean();
                final List<SAMRecord> one = placed(header, name, firstIsFirst ? 0x40 : 0x80, forward, quals1,
                        hits(donor, start, READ_LENGTH), false, group, random);
                final List<SAMRecord> two = placed(header, name, firstIsFirst ? 0x80 : 0x40, revcomp(backward), quals2,
                        far, true, group, random);
                mates(one, two.get(0), size);
                mates(two, one.get(0), size);
                reads.addAll(one);
                reads.addAll(two);
            }
            // Some of what a run has to skip or carry: a duplicate, a failed read, unmapped mates.
            final List<SAMRecord> extra = new ArrayList<>();
            for (int at = 0; at < reads.size(); at += 97) {
                final SAMRecord record = reads.get(at);
                if ((record.getFlags() & 0x800) != 0) continue;
                record.setFlags(record.getFlags() | (at % 2 == 0 ? 0x400 : 0x200));
            }
            reads.addAll(extra);
            return reads;
        }

        static byte[] qualities(final java.util.Random random) {
            final byte[] quals = new byte[READ_LENGTH];
            for (int at = 0; at < READ_LENGTH; at++) {
                quals[at] = (byte) (25 + random.nextInt(11));
            }
            return quals;
        }

        static void noise(final byte[] bases, final java.util.Random random) {
            for (int at = 0; at < bases.length; at++) {
                if (random.nextInt(500) == 0) {
                    bases[at] = (byte) "ACGT".charAt(random.nextInt(4));
                }
            }
        }

        static SAMFileHeader header(final SAMFileHeader.SortOrder order) {
            final SAMFileHeader header = new SAMFileHeader();
            for (int contig = 0; contig < CONTIGS.length; contig++) {
                header.addSequence(new SAMSequenceRecord(CONTIGS[contig], LENGTHS[contig]));
            }
            for (final String[] group : new String[][] {{"rg1", "libA"}, {"rg2", "libA"}}) {
                final SAMReadGroupRecord record = new SAMReadGroupRecord(group[0]);
                record.setSample("sampleS");
                record.setLibrary(group[1]);
                record.setPlatform("ILLUMINA");
                header.addReadGroup(record);
            }
            header.setSortOrder(order);
            return header;
        }

        static void write(final Path path, final SAMFileHeader header, final List<SAMRecord> records) {
            final boolean sorted = header.getSortOrder() == SAMFileHeader.SortOrder.coordinate;
            try (SAMFileWriter writer = new SAMFileWriterFactory().setCreateIndex(sorted)
                    .makeBAMWriter(header, false, path)) {
                records.forEach(writer::addAlignment);
            }
        }

        static void fixtures(final Path DIR) throws Exception {
            final java.util.Random random = new java.util.Random(20261102L);
            reference = new String[CONTIGS.length];
            final StringBuilder fasta = new StringBuilder();
            final StringBuilder dict = new StringBuilder("@HD\tVN:1.6\n");
            for (int contig = 0; contig < CONTIGS.length; contig++) {
                final StringBuilder sequence = new StringBuilder(LENGTHS[contig]);
                for (int at = 0; at < LENGTHS[contig]; at++) {
                    sequence.append("ACGT".charAt(random.nextInt(4)));
                }
                reference[contig] = sequence.toString();
                fasta.append('>').append(CONTIGS[contig]).append('\n');
                for (int at = 0; at < LENGTHS[contig]; at += 60) {
                    fasta.append(reference[contig], at, Math.min(at + 60, LENGTHS[contig])).append('\n');
                }
                dict.append("@SQ\tSN:").append(CONTIGS[contig]).append("\tLN:").append(LENGTHS[contig]).append('\n');
            }
            final Path fastaPath = DIR.resolve("svbp_sv.fasta");
            Files.writeString(fastaPath, fasta.toString(), StandardCharsets.UTF_8);
            htsjdk.samtools.reference.FastaSequenceIndexCreator.create(fastaPath, true);
            Files.writeString(DIR.resolve("svbp_sv.dict"), dict.toString(), StandardCharsets.UTF_8);
            new org.broadinstitute.hellbender.Main().instanceMain(new String[] {"BwaMemIndexImageCreator",
                    "-I", fastaPath.toString(), "-O", DIR.resolve("svbp_sv.fasta.img").toString()});

            final SAMFileHeader sorted = header(SAMFileHeader.SortOrder.coordinate);
            write(DIR.resolve("svbp_reads.bam"), sorted, simulate(sorted, donor(), 40, 7L));
            write(DIR.resolve("svbp_shallow.bam"), sorted, simulate(sorted, donor(), 8, 8L));
            // The same genome with no deletion on it, whose evidence is only what chance gives.
            write(DIR.resolve("svbp_other.bam"), sorted, simulate(sorted, List.of(new Piece(0, 0, 16000, false),
                    new Piece(1, 0, 9000, false)), 30, 9L));
            final SAMFileHeader unsorted = header(SAMFileHeader.SortOrder.unsorted);
            write(DIR.resolve("svbp_not-sorted.bam"), unsorted, simulate(unsorted, donor(), 2, 10L));

            final String kmer = reference[0].substring(1000, 1051);
            Files.writeString(DIR.resolve("svbp_kill.txt"), kmer + "\n" + reference[1].substring(7000, 7051) + "\n");
            Files.writeString(DIR.resolve("svbp_kill31.txt"), reference[0].substring(1000, 1031) + "\n");
            Files.writeString(DIR.resolve("svbp_kill32.txt"), reference[0].substring(1000, 1032) + "\n");
            Files.writeString(DIR.resolve("svbp_cnv.vcf"), "##fileformat=VCFv4.2\n"
                    + "##ALT=<ID=DEL,Description=\"Deletion\">\n"
                    + "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n"
                    + "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">\n"
                    + "##INFO=<ID=SVLEN,Number=.,Type=Integer,Description=\"Length\">\n"
                    + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                    + "##FORMAT=<ID=CN,Number=1,Type=Integer,Description=\"Copies\">\n"
                    + "##contig=<ID=chr1,length=16000>\n##contig=<ID=chr2,length=9000>\n"
                    + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsampleS\n"
                    + "chr1\t6001\tcnvDel\t" + reference[0].charAt(6000) + "\t<DEL>\t60\t.\tEND=6800;SVTYPE=DEL;SVLEN=-799\tGT:CN\t0/1:1\n");
            Files.writeString(DIR.resolve("svbp_kill-wrong-length.txt"), kmer + "\nACGT\n");
            Files.writeString(DIR.resolve("svbp_kill-not-bases.txt"), kmer + "\n" + "N".repeat(51) + "\n");
            Files.writeString(DIR.resolve("svbp_external.bed"), "chr1\t2000\t2100\nchr1\t3000\t4000\nchr2\t1000\t1100\n");
            Files.writeString(DIR.resolve("svbp_external-unsorted.bed"), "chr1\t3000\t3100\nchr1\t2000\t2100\n");
            Files.writeString(DIR.resolve("svbp_external-off.bed"), "chrOther\t3000\t3100\n");
            Files.writeString(DIR.resolve("svbp_gaps.txt"), "# a comment\nchr1\t5900\t5950\n");
            Files.writeString(DIR.resolve("svbp_gaps-columns.txt"), "chr1\t5900\n");
            Files.writeString(DIR.resolve("svbp_gaps-contig.txt"), "chrOther\t5900\t5950\n");
            Files.writeString(DIR.resolve("svbp_cross.txt"), "chr2\n");
            Files.writeString(DIR.resolve("svbp_cross-off.txt"), "chrOther\n");
        }


    }

    /**
     * What `JointGermlineCNVSegmentation` reads: gCNV segment VCFs, a pedigree and the model's bins.
     *
     * `jgcs_ref.fasta` names chr1, chrX and chrY at 200 kb, so the allosomal ploidy rules have
     * contigs to act on. `jgcs_male1.vcf` is ONE sample, which is the only input the defragmenter
     * runs on, written the way GermlineCNVCaller writes segments: `<DEL>,<DUP>` on every record and a
     * haploid GT that the tool pads to the sample's ploidy. It carries each of the four entry
     * filters (a hom-ref, a no-call without CN, a null call, a QS below the higher threshold), two
     * pairs of neighbours a hundred bases apart whose own lengths decide whether the padding joins
     * them, two adjacent deletions of different copy number that must not join, a single no-call
     * allele that becomes a full no-call, one genotype that already carries ECN, and a call on each
     * allosome. `jgcs_cohort.vcf` is THREE samples with single-allele records, which skips the
     * defragmenter and is clustered by max clique: two deletions that cluster, a duplication
     * overlapping them, two deletions that overlap without clustering, and the allosomes. Both are
     * indexed, because `-L` queries them. `jgcs.ped` names the three sexes; `jgcs_swapped.ped`
     * moves them round. `jgcs_bins.interval_list` is the model's 500-base bins over all three
     * contigs, which turns the defragmenter into the binned one.
     */
    static void jointGermlineCnvFixtures(final Path dir) throws Exception {
        final int length = 200000;
        try (final htsjdk.samtools.reference.FastaReferenceWriter writer =
                     new htsjdk.samtools.reference.FastaReferenceWriterBuilder()
                             .setFastaFile(dir.resolve("jgcs_ref.fasta"))
                             .setMakeFaiOutput(true)
                             .setMakeDictOutput(true)
                             .build()) {
            final StringBuilder bases = new StringBuilder();
            for (int i = 0; i < length; i++) {
                bases.append("ACGT".charAt(i % 4));
            }
            for (final String contig : new String[] {"chr1", "chrX", "chrY"}) {
                writer.startSequence(contig).appendBases(bases.toString());
            }
        }
        final String header = "##fileformat=VCFv4.2\n"
                + "##ALT=<ID=DEL,Description=\"Deletion\">\n"
                + "##ALT=<ID=DUP,Description=\"Duplication\">\n"
                + "##FORMAT=<ID=CN,Number=1,Type=Integer,Description=\"Copy number\">\n"
                + "##FORMAT=<ID=ECN,Number=1,Type=Integer,Description=\"Expected copy number\">\n"
                + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                + "##FORMAT=<ID=NP,Number=1,Type=Integer,Description=\"Number of points\">\n"
                + "##FORMAT=<ID=QS,Number=1,Type=Integer,Description=\"Quality, some\">\n"
                + "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n"
                + "##contig=<ID=chr1,length=" + length + ">\n"
                + "##contig=<ID=chrX,length=" + length + ">\n"
                + "##contig=<ID=chrY,length=" + length + ">\n";
        final String[][] male = {
            {"chr1", "1000", "2000", "GT:CN:NP:QS", "0:2:5:100"},
            {"chr1", "3000", "4000", "GT:CN:NP:QS", ".:.:5:100"},
            {"chr1", "5000", "6000", "GT:CN:NP:QS", ".:0:5:100"},
            {"chr1", "7000", "8000", "GT:CN:NP:QS", "1:1:5:30"},
            {"chr1", "9000", "10000", "GT:CN:NP:QS", "1:1:5:60"},
            {"chr1", "20000", "20500", "GT:CN:NP:QS", "1:1:5:100"},
            {"chr1", "20600", "21100", "GT:CN:NP:QS", "1:1:5:100"},
            {"chr1", "40000", "60000", "GT:CN:NP:QS", "2:3:40:100"},
            {"chr1", "60100", "80100", "GT:CN:NP:QS", "2:3:40:100"},
            {"chr1", "90000", "91000", "GT:CN:NP:QS", ".:1:2:100"},
            {"chr1", "120000", "130000", "GT:CN:NP:QS", "1:0:20:100"},
            {"chr1", "130200", "140000", "GT:CN:NP:QS", "1:1:20:100"},
            {"chrX", "1000", "2000", "GT:CN:NP:QS", "1:0:2:100"},
            {"chrX", "5000", "6000", "GT:CN:NP:QS:ECN", "1:0:2:100:2"},
            {"chrY", "1000", "2000", "GT:CN:NP:QS", "1:0:2:100"},
        };
        final StringBuilder maleVcf = new StringBuilder(header)
                .append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmale1\n");
        for (final String[] r : male) {
            maleVcf.append(r[0]).append('\t').append(r[1]).append("\tCNV_").append(r[0]).append('_')
                    .append(r[1]).append('_').append(r[2]).append("\tN\t<DEL>,<DUP>\t.\t.\tEND=")
                    .append(r[2]).append('\t').append(r[3]).append('\t').append(r[4]).append('\n');
        }
        Files.writeString(dir.resolve("jgcs_male1.vcf"), maleVcf.toString(), StandardCharsets.UTF_8);
        final String[][] cohort = {
            {"chr1", "20000", "21000", "<DEL>", "1:1:100", "0:2:100", "1:1:80"},
            {"chr1", "20050", "21000", "<DEL>", "0:2:100", "1:1:100", "0:2:100"},
            {"chr1", "20500", "30000", "<DUP>", "0:2:100", "0:2:100", "1:3:100"},
            {"chr1", "50000", "52000", "<DEL>", "1:1:100", "1:0:100", "1:1:100"},
            {"chr1", "50100", "60000", "<DEL>", "1:1:100", "0:2:100", "0:2:100"},
            {"chrX", "1000", "2000", "<DEL>", "1:0:100", "1:1:100", "1:0:100"},
            {"chrY", "1000", "2000", "<DEL>", "1:0:100", ".:0:100", ".:0:100"},
        };
        final StringBuilder cohortVcf = new StringBuilder(header)
                .append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmale1\tfemale1\tunknown1\n");
        for (final String[] r : cohort) {
            cohortVcf.append(r[0]).append('\t').append(r[1]).append("\tjoint_").append(r[0]).append('_')
                    .append(r[1]).append("\tN\t").append(r[3]).append("\t.\t.\tEND=").append(r[2])
                    .append("\tGT:CN:QS\t").append(r[4]).append('\t').append(r[5]).append('\t')
                    .append(r[6]).append('\n');
        }
        Files.writeString(dir.resolve("jgcs_cohort.vcf"), cohortVcf.toString(), StandardCharsets.UTF_8);
        for (final String name : new String[] {"jgcs_male1.vcf", "jgcs_cohort.vcf"}) {
            new org.broadinstitute.hellbender.tools.IndexFeatureFile()
                    .instanceMain(new String[] {"-I", dir.resolve(name).toString()});
        }
        Files.writeString(dir.resolve("jgcs.ped"),
                "fam\tmale1\t0\t0\t1\t0\nfam\tfemale1\t0\t0\t2\t0\nfam\tunknown1\t0\t0\t0\t0\n",
                StandardCharsets.UTF_8);
        Files.writeString(dir.resolve("jgcs_swapped.ped"),
                "fam\tmale1\t0\t0\t0\t0\nfam\tfemale1\t0\t0\t1\t0\nfam\tunknown1\t0\t0\t2\t0\n",
                StandardCharsets.UTF_8);
        final StringBuilder bins = new StringBuilder(
                Files.readString(dir.resolve("jgcs_ref.dict"), StandardCharsets.UTF_8));
        for (final String contig : new String[] {"chr1", "chrX", "chrY"}) {
            for (int start = 1; start <= length; start += 500) {
                bins.append(contig).append('\t').append(start).append('\t').append(start + 499)
                        .append("\t+\t.\n");
            }
        }
        Files.writeString(dir.resolve("jgcs_bins.interval_list"), bins.toString(), StandardCharsets.UTF_8);
    }

    /**
     * The corpus of the Picard tools GATK bundles, from picard-rs's own MakeFixtures, byte for
     * byte: the per-tool fixtures in fixtures.json are picard-rs's, so the files are too. Kept in a
     * class of its own, under `picard/`, because its two-contig reference and its BAMs are not
     * this corpus's `reference.fasta` and `reads.bam`, and some of its names would collide.
     */
    static class Picard {

    static final int CHR1 = 2_000;
    static final int CHR2 = 1_000;
    static final int READS = 400;
    static final int READ_LENGTH = 50;

    static void write(File dir) throws Exception {
        dir.mkdirs();
        String chr1 = reference(CHR1, 20260729L);
        String chr2 = reference(CHR2, 20260730L);

        writeFasta(new File(dir, "ref.fasta"), chr1, chr2);
        writeFai(new File(dir, "ref.fasta.fai"), chr1, chr2);

        SAMFileHeader header = header(SAMFileHeader.SortOrder.coordinate);
        writeBam(new File(dir, "small.bam"), header, reads(header, true), true);
        writeSam(new File(dir, "small.sam"), header, reads(header, true));

        SAMFileHeader queryname = header(SAMFileHeader.SortOrder.queryname);
        writeBam(new File(dir, "queryname.bam"), queryname, reads(queryname, false), false);

        // FilterVcf: a site per filter, so each threshold the array varies moves some line. QD and FS
        // are present, missing and on both sides of each threshold; the hets have balanced and
        // unbalanced AD, two het genotype types at one multi-allelic site, and one without AD; GQ
        // and DP are missing on some genotypes, which the reference reads as -1; one site is all
        // hom-ref, one comes with filters and an FT column already set, and one has no FORMAT
        // fields but GT. filter_no_contigs.vcf is the same records without a dictionary.
        for (String name : new String[] {"filter.vcf", "filter_no_contigs.vcf"}) {
            try (PrintWriter p = new PrintWriter(new File(dir, name), "UTF-8")) {
                p.print("##fileformat=VCFv4.2\n");
                p.print("##FILTER=<ID=q10,Description=\"Quality below 10\">\n");
                p.print("##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allele depths\">\n");
                p.print("##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n");
                p.print("##FORMAT=<ID=FT,Number=.,Type=String,Description=\"Genotype filters\">\n");
                p.print("##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n");
                p.print("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
                p.print("##INFO=<ID=FS,Number=1,Type=Float,Description=\"Fisher strand\">\n");
                p.print("##INFO=<ID=QD,Number=1,Type=Float,Description=\"Quality by depth\">\n");
                if (name.equals("filter.vcf")) {
                    p.print("##contig=<ID=chr1,length=" + chr1.length() + ">\n");
                    p.print("##contig=<ID=chr2,length=" + chr2.length() + ">\n");
                }
                p.print("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\ts3\n");
                p.print("chr1\t100\t.\tA\tC\t50\t.\tQD=1.5;FS=10.0\tGT:AD:DP:GQ\t0/1:9,1:10:40\t0/0:10,0:10:40\t0/1:5,5:10:40\n");
                p.print("chr1\t200\t.\tG\tT\t60\tq10\tQD=8.0;FS=70.0\tGT:AD:DP:GQ\t0/1:4,6:12:20\t1/1:0,12:12:35\t./.:.:.:.\n");
                p.print("chr1\t300\t.\tC\tA,G\t70\tPASS\tQD=3.0\tGT:AD:DP:GQ\t0/1:6,4,0:10:50\t0/2:7,0,3:10:50\t1/2:0,5,5:10:50\n");
                p.print("chr1\t400\t.\tT\tC\t.\t.\t.\tGT:AD:DP:GQ\t0/0:8,0:8:25\t0/0:9,0:9:.\t0/0:7,0:.:30\n");
                p.print("chr1\t500\t.\tA\tG\t40\t.\tQD=0.5;FS=35.5\tGT:DP:GQ\t0/1:5:15\t1/1:6:10\t0/0:30:99\n");
                p.print("chr1\t600\t.\tG\tA\t45\t.\tFS=5.0\tGT:AD:DP:GQ:FT\t0|1:3,7:10:60:PASS\t1|0:8,2:10:60:LowQ\t0/1:5,5:9:29:PASS\n");
                p.print("chr2\t100\t.\tC\tT\t80\t.\tQD=12.0;FS=0.0\tGT:AD:DP:GQ\t0/1:2,8:10:99\t0/1:8,2:10:99\t0/0:10,0:10:99\n");
                p.print("chr2\t200\t.\tAT\tA\t30\t.\tQD=2.5\tGT:AD:DP:GQ\t1:0,4:4:12\t0/1:1,9:10:5\t.:.:.:.\n");
                p.print("chr2\t300\t.\tG\tC\t20\t.\tQD=1.0;FS=61.0\tGT\t0/1\t0/0\t1/1\n");
            }
        }

        // CheckTerminatorBlock's three answers: small.bam ends in the empty terminator block, the
        // same bytes without it end in a healthy data block, and five more bytes off cut that block.
        byte[] whole = java.nio.file.Files.readAllBytes(new File(dir, "small.bam").toPath());
        java.nio.file.Files.write(new File(dir, "no_terminator.bam").toPath(),
                java.util.Arrays.copyOf(whole, whole.length - 28));
        java.nio.file.Files.write(new File(dir, "truncated.bam").toPath(),
                java.util.Arrays.copyOf(whole, whole.length - 33));

        SAMFileHeader oneGroup = header(SAMFileHeader.SortOrder.coordinate);
        oneGroup.setReadGroups(java.util.Collections.singletonList(oneGroup.getReadGroup("rg1")));
        java.util.List<SAMRecord> oneGroupReads = reads(oneGroup, true);
        for (SAMRecord r : oneGroupReads) r.setAttribute("RG", "rg1");
        writeBam(new File(dir, "one_read_group.bam"), oneGroup, oneGroupReads, false);

        // Illumina-style read names, for the tools that read a physical location out of one.
        // `PositionBasedDownsampleSam` keeps reads by where they sit on the flowcell, and the
        // names everywhere else in this corpus (`read0314`) carry no location at all: the parser
        // refuses them, every read lands on the same defaulted tile, and the mask becomes
        // all-or-nothing. These names give it tiles and coordinates to work on, in a file of its
        // own so that no existing fixture's bytes move.
        SAMFileHeader tiled = header(SAMFileHeader.SortOrder.coordinate);
        java.util.List<SAMRecord> tiledReads = reads(tiled, true);
        for (SAMRecord r : tiledReads) {
            // The new name is derived from the old one, so the two ends of a pair still share it:
            // `read0314` gives 314, and both mates carry that number.
            int n = Integer.parseInt(r.getReadName().replaceAll("[^0-9]", ""));
            int tile = 1101 + (n % 4);
            int x = 1000 + ((n * 137) % 20000);
            int y = 1000 + ((n * 251) % 20000);
            r.setReadName(String.format("INST:1:FLOWCELL:1:%d:%d:%d", tile, x, y));
        }
        writeBam(new File(dir, "tiled.bam"), tiled, tiledReads, false);

        // Reads carrying `MC`, for the duplicate markers that read the mate's cigar instead of
        // waiting for the mate. Without the tag `SimpleMarkDuplicatesWithMateCigar` refuses every
        // file outright and `MarkDuplicatesWithMateCigar` skips every pair, so a corpus without it
        // measures the refusal and nothing else. `SamPairUtil.setMateInformation` writes the tag
        // the same way `FixMateInformation --ADD_MATE_CIGAR` does; the file is new, so no existing
        // fixture's bytes move.
        SAMFileHeader mateCigarHeader = header(SAMFileHeader.SortOrder.coordinate);
        java.util.List<SAMRecord> mateCigarReads = reads(mateCigarHeader, true);
        java.util.Map<String, java.util.List<SAMRecord>> byName = new java.util.LinkedHashMap<>();
        for (SAMRecord r : mateCigarReads) {
            byName.computeIfAbsent(r.getReadName(), k -> new java.util.ArrayList<>()).add(r);
        }
        for (java.util.List<SAMRecord> template : byName.values()) {
            if (template.size() == 2) {
                htsjdk.samtools.SamPairUtil.setMateInfo(template.get(0), template.get(1), true);
            }
        }
        writeBam(new File(dir, "mate_cigar.bam"), mateCigarHeader, mateCigarReads, true);

        try (PrintWriter out = new PrintWriter(new File(dir, "filter_variants.js"), "UTF-8")) {
            out.print("variant.isSNP() && variant.getStart() > 1000;\n");
        }
        try (PrintWriter out = new PrintWriter(new File(dir, "filter_broken.js"), "UTF-8")) {
            out.print("record.getReadName( ;\n");
        }

        SAMFileHeader unmappedHeader = header(SAMFileHeader.SortOrder.unsorted);
        writeBam(new File(dir, "unmapped.bam"), unmappedHeader, unmapped(unmappedHeader), false);

        writeVcf(new File(dir, "variants.vcf"), chr1, chr2, true);
        writeVcf(new File(dir, "single_sample.vcf"), chr1, chr2, true, 1);

        writeTrioVcf(new File(dir, "trio.vcf"), chr1);
        writeIntervals(new File(dir, "targets.interval_list"));
        writeDict(new File(dir, "ref.dict"), chr1, chr2);

        // A reference with masked stretches and an N run, so SetNmMdAndUqTags has a second
        // reference whose NM, MD and UQ differ from ref.fasta's.
        StringBuilder maskedChr1 = new StringBuilder(chr1);
        for (int i = 179; i < 230; i++) maskedChr1.setCharAt(i, Character.toLowerCase(chr1.charAt(i)));
        for (int i = 819; i < 860; i++) maskedChr1.setCharAt(i, Character.toLowerCase(chr1.charAt(i)));
        for (int i = 999; i < 1010; i++) maskedChr1.setCharAt(i, 'N');
        StringBuilder maskedChr2 = new StringBuilder(chr2);
        for (int i = 99; i < 140; i++) maskedChr2.setCharAt(i, Character.toLowerCase(chr2.charAt(i)));
        writeFasta(new File(dir, "masked.fasta"), maskedChr1.toString(), maskedChr2.toString());
        writeFai(new File(dir, "masked.fasta.fai"), maskedChr1.toString(), maskedChr2.toString());
        writeDict(new File(dir, "masked.dict"), maskedChr1.toString(), maskedChr2.toString());

        writeVcfUtilityFixtures(dir);
        writeVcfMergeFixtures(dir);
        writeVcfGatherFixtures(dir);
        writeVcfSplitFixture(dir);
        writeVcfConverterFixture(dir);
        writeVcfFixHeaderFixtures(dir);
    }

    /** A reference with a fixed but non-uniform base composition, so GC-dependent tools vary. */
    static String reference(int length, long seed) {
        Random rng = new Random(seed);
        char[] bases = new char[length];
        String alphabet = "ACGT";
        for (int i = 0; i < length; i++) {
            // A GC-rich stretch in the middle, and a run of Ns, so the reference is not featureless.
            if (i > length / 2 && i < length / 2 + 100) bases[i] = (i % 2 == 0) ? 'G' : 'C';
            else if (i > length - 60 && i < length - 40) bases[i] = 'N';
            else bases[i] = alphabet.charAt(rng.nextInt(4));
        }
        return new String(bases);
    }

    static void writeFasta(File f, String chr1, String chr2) throws Exception {
        try (PrintWriter p = new PrintWriter(f)) {
            writeContig(p, "chr1", chr1);
            writeContig(p, "chr2", chr2);
        }
    }

    static void writeContig(PrintWriter p, String name, String bases) {
        p.println(">" + name);
        for (int i = 0; i < bases.length(); i += 60) {
            p.println(bases.substring(i, Math.min(i + 60, bases.length())));
        }
    }

    /**
     * The FASTA index, whose offsets have to be the file's real ones.
     *
     * The byte length of a contig is its bases plus one newline per line, and the last line is
     * short: `ceil(len / 60) * 61` over-counts it by `60 - (len % 60)`. chr1 is 2000 bases, so the
     * old arithmetic put chr2's offset 40 bytes past where chr2 begins.
     *
     * Nothing noticed until a tool took the indexed path. `ReferenceSequenceFileFactory` opens
     * `IndexedFastaSequenceFile` only when the caller asks for names truncated at whitespace
     * ("Using faidx requires truncateNamesAtWhitespace"), so NormalizeFasta read this index only
     * with TRUNCATE_SEQUENCE_NAMES_AT_WHITESPACE=true, and then sliced chr2 from the wrong byte:
     * its output carried the file's own line terminators as if they were bases, one of them
     * producing an empty line. The covering array is what ran that combination.
     */
    static void writeFai(File f, String chr1, String chr2) throws Exception {
        try (PrintWriter p = new PrintWriter(f)) {
            int lineWidth = 60, lineBytes = 61;
            long offset1 = ">chr1\n".length();
            long chr1Bytes = bytesOnDisk(chr1.length(), lineWidth);
            long offset2 = offset1 + chr1Bytes + ">chr2\n".length();
            p.printf("chr1\t%d\t%d\t%d\t%d%n", chr1.length(), offset1, lineWidth, lineBytes);
            p.printf("chr2\t%d\t%d\t%d\t%d%n", chr2.length(), offset2, lineWidth, lineBytes);
        }
    }

    static SAMFileHeader header(SAMFileHeader.SortOrder order) {
        SAMFileHeader h = new SAMFileHeader();
        SAMSequenceDictionary d = new SAMSequenceDictionary();
        d.addSequence(new SAMSequenceRecord("chr1", CHR1));
        d.addSequence(new SAMSequenceRecord("chr2", CHR2));
        h.setSequenceDictionary(d);
        h.setSortOrder(order);
        // Two read groups in two libraries: the multi-level collectors have a LIBRARY and a
        // READ_GROUP accumulation level, and one read group would leave both untested.
        for (String[] rg : new String[][] {{"rg1", "lib1", "sample1"}, {"rg2", "lib2", "sample2"}}) {
            SAMReadGroupRecord r = new SAMReadGroupRecord(rg[0]);
            r.setLibrary(rg[1]);
            r.setSample(rg[2]);
            r.setPlatform("ILLUMINA");
            r.setPlatformUnit("unit-" + rg[0]);
            h.addReadGroup(r);
        }
        return h;
    }

    static java.util.List<SAMRecord> reads(SAMFileHeader header, boolean coordinateSorted) {
        Random rng = new Random(20260729L);
        java.util.List<SAMRecord> out = new java.util.ArrayList<>();
        String alphabet = "ACGT";

        for (int i = 0; i < READS; i += 2) {
            String name = String.format("read%04d", i);
            boolean chr2 = i % 8 == 0;
            int contig = chr2 ? 1 : 0;
            int limit = (chr2 ? CHR2 : CHR1) - READ_LENGTH - 10;
            int start = 1 + rng.nextInt(limit);

            SAMRecord first = new SAMRecord(header);
            SAMRecord second = new SAMRecord(header);
            for (SAMRecord r : new SAMRecord[] {first, second}) {
                byte[] bases = new byte[READ_LENGTH];
                byte[] quals = new byte[READ_LENGTH];
                for (int b = 0; b < READ_LENGTH; b++) {
                    bases[b] = (byte) alphabet.charAt(rng.nextInt(4));
                    // Qualities span the CollectQualityYieldMetrics thresholds (Q20, Q30) rather
                    // than sitting above both, which would make those counters constant.
                    quals[b] = (byte) (2 + rng.nextInt(38));
                }
                // A no-call every so often, so the base-distribution and N-handling paths run.
                if (i % 10 == 0) bases[3] = 'N';
                r.setReadName(name);
                r.setReadBases(bases);
                r.setBaseQualities(quals);
                r.setReferenceIndex(contig);
                r.setMappingQuality(i % 12 == 0 ? 0 : 20 + rng.nextInt(40));
                r.setAttribute("RG", i % 4 == 0 ? "rg2" : "rg1");
            }

            first.setAlignmentStart(start);
            second.setAlignmentStart(start + 100 <= limit ? start + 100 : start);
            first.setCigarString(cigarFor(i));
            second.setCigarString(READ_LENGTH + "M");
            first.setReadPairedFlag(true);
            second.setReadPairedFlag(true);
            first.setFirstOfPairFlag(true);
            second.setSecondOfPairFlag(true);
            first.setReadNegativeStrandFlag(i % 3 == 0);
            second.setReadNegativeStrandFlag(!first.getReadNegativeStrandFlag());
            first.setProperPairFlag(i % 5 != 0);
            second.setProperPairFlag(i % 5 != 0);
            first.setDuplicateReadFlag(i % 14 == 0);
            second.setDuplicateReadFlag(i % 14 == 0);
            // Secondary and supplementary are properties of an *alignment*, so htsjdk's validation
            // rejects them on an unmapped read ("Supplementary alignment flag should not be set for
            // unaligned read"). The first covering-array run hit that: nine of eleven rows failed,
            // and one class of failure was this fixture rather than the argument under test. A
            // corpus that is invalid under STRICT tests the validator, not the tool.
            boolean secondUnmapped = i % 20 == 0;
            if (i % 16 == 0) first.setNotPrimaryAlignmentFlag(true);
            if (i % 18 == 0 && !secondUnmapped) second.setSupplementaryAlignmentFlag(true);

            // One pair in twenty has an unmapped mate: the paired-metrics and mate-info paths
            // behave differently there, and a corpus of clean pairs never reaches them.
            if (secondUnmapped) {
                second.setReadUnmappedFlag(true);
                second.setAlignmentStart(first.getAlignmentStart());
                second.setCigarString("*");
                second.setMappingQuality(0);
                first.setMateUnmappedFlag(true);
            }
            SamPairUtil.setMateInfo(first, second, false);
            out.add(first);
            out.add(second);
        }

        if (coordinateSorted) {
            out.sort(new SAMRecordCoordinateComparator());
        } else {
            out.sort(new SAMRecordQueryNameComparator());
        }
        return out;
    }

    /** Soft clips, an insertion and a deletion, so cigar-walking tools take more than one branch. */
    static String cigarFor(int i) {
        switch (i % 6) {
            case 0: return READ_LENGTH + "M";
            case 1: return "5S" + (READ_LENGTH - 5) + "M";
            case 2: return (READ_LENGTH - 8) + "M8S";
            case 3: return "20M2I" + (READ_LENGTH - 22) + "M";
            case 4: return "20M3D" + (READ_LENGTH - 20) + "M";
            default: return "10M5N" + (READ_LENGTH - 10) + "M";
        }
    }

    static java.util.List<SAMRecord> unmapped(SAMFileHeader header) {
        java.util.List<SAMRecord> out = new java.util.ArrayList<>();
        Random rng = new Random(20260731L);
        for (int i = 0; i < 40; i += 2) {
            SAMRecord first = new SAMRecord(header);
            SAMRecord second = new SAMRecord(header);
            for (SAMRecord r : new SAMRecord[] {first, second}) {
                byte[] bases = new byte[READ_LENGTH];
                byte[] quals = new byte[READ_LENGTH];
                for (int b = 0; b < READ_LENGTH; b++) {
                    bases[b] = (byte) "ACGT".charAt(rng.nextInt(4));
                    quals[b] = (byte) (2 + rng.nextInt(38));
                }
                r.setReadName(String.format("unmapped%04d", i));
                r.setReadBases(bases);
                r.setBaseQualities(quals);
                r.setReadUnmappedFlag(true);
                r.setReferenceIndex(SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX);
                r.setAlignmentStart(SAMRecord.NO_ALIGNMENT_START);
                r.setMappingQuality(0);
                r.setAttribute("RG", "rg1");
                r.setReadPairedFlag(true);
                r.setMateUnmappedFlag(true);
            }
            first.setFirstOfPairFlag(true);
            second.setSecondOfPairFlag(true);
            out.add(first);
            out.add(second);
        }
        return out;
    }

    /**
     * The caller passes -Dsamjdk.try_use_intel_deflater=false: the fixture must be
     * byte-reproducible, and the GKL deflater emits different bytes than zlib for the same input.
     * The oracle contract pins the JDK deflater for the same reason.
     *
     * Only the coordinate-sorted BAM is indexed; indexing a queryname-sorted or unsorted file is
     * an error, not an option.
     */
    static void writeBam(File f, SAMFileHeader header, java.util.List<SAMRecord> records,
                         boolean index) {
        SAMFileWriterFactory factory = new SAMFileWriterFactory().setUseAsyncIo(false);
        factory.setCreateIndex(index);
        try (SAMFileWriter w = factory.makeBAMWriter(header, true, f)) {
            for (SAMRecord r : records) w.addAlignment(r);
        }
    }

    static void writeSam(File f, SAMFileHeader header, java.util.List<SAMRecord> records) {
        try (SAMFileWriter w = new SAMFileWriterFactory().makeSAMWriter(header, true, f)) {
            for (SAMRecord r : records) w.addAlignment(r);
        }
    }

    static void writeIntervals(File f) throws Exception {
        try (PrintWriter p = new PrintWriter(f)) {
            p.println("@HD\tVN:1.6");
            p.printf("@SQ\tSN:chr1\tLN:%d%n", CHR1);
            p.printf("@SQ\tSN:chr2\tLN:%d%n", CHR2);
            p.println("chr1\t100\t400\t+\ttarget1");
            p.println("chr1\t900\t1200\t+\ttarget2");
            p.println("chr2\t50\t200\t-\ttarget3");
        }
    }

    static void writeTrioVcf(File f, String chr1) throws Exception {
        htsjdk.samtools.SAMSequenceDictionary dict = new htsjdk.samtools.SAMSequenceDictionary();
        dict.addSequence(new SAMSequenceRecord("chr1", chr1.length()));
        dict.addSequence(new SAMSequenceRecord("chr2", CHR2));

        java.util.Set<htsjdk.variant.vcf.VCFHeaderLine> lines = new java.util.LinkedHashSet<>();
        lines.add(new htsjdk.variant.vcf.VCFFormatHeaderLine(
                "GT", 1, htsjdk.variant.vcf.VCFHeaderLineType.String, "Genotype"));
        lines.add(new htsjdk.variant.vcf.VCFFormatHeaderLine(
                "GQ", 1, htsjdk.variant.vcf.VCFHeaderLineType.Integer, "Genotype quality"));
        lines.add(new htsjdk.variant.vcf.VCFFormatHeaderLine(
                "DP", 1, htsjdk.variant.vcf.VCFHeaderLineType.Integer, "Depth"));
        lines.add(new htsjdk.variant.vcf.VCFFormatHeaderLine(
                "AD", htsjdk.variant.vcf.VCFHeaderLineCount.R,
                htsjdk.variant.vcf.VCFHeaderLineType.Integer, "Allele depths"));
        lines.add(new htsjdk.variant.vcf.VCFFormatHeaderLine(
                "PL", htsjdk.variant.vcf.VCFHeaderLineCount.G,
                htsjdk.variant.vcf.VCFHeaderLineType.Integer, "Phred-scaled likelihoods"));

        htsjdk.variant.vcf.VCFHeader header = new htsjdk.variant.vcf.VCFHeader(
                lines, java.util.Arrays.asList("father", "mother", "child"));
        header.setSequenceDictionary(dict);

        // position, father, mother, child, child's allele depths, genotype quality
        int[][] rows = {
                //   pos  fa fa  mo mo  ch ch   AD0 AD1  GQ
                {  100,  0, 0,   0, 0,   0, 1,   6,  6,  40 },  // de novo het
                {  200,  1, 1,   1, 1,   0, 1,   6,  6,  40 },  // het from two hom-var parents
                {  300,  0, 0,   1, 1,   0, 0,   9,  0,  40 },  // hom from ref x hom-var
                {  400,  0, 0,   0, 1,   1, 1,   0,  9,  40 },  // hom-var from ref x het
                {  500,  0, 1,   0, 1,   0, 1,   6,  6,  40 },  // inherited, no violation
                {  600,  0, 1,   0, 0,   0, 1,   6,  6,  40 },  // inherited, no violation
                {  700,  0, 0,   0, 0,   0, 1,   6,  6,  20 },  // de novo, under the default MIN_GQ
                {  800,  0, 0,   0, 0,   0, 1,  10,  1,  40 },  // de novo, too lopsided to judge
                {  900,  1, 1,   0, 0,   0, 1,   6,  6,  40 },  // inherited, no violation
                { 1000,  0, 0,   0, 0,   0, 0,   9,  0,  40 },  // not variant at all
        };

        try (htsjdk.variant.variantcontext.writer.VariantContextWriter writer =
                     new htsjdk.variant.variantcontext.writer.VariantContextWriterBuilder()
                             .setOutputFile(f)
                             .setReferenceDictionary(dict)
                             .setOptions(java.util.EnumSet.of(
                                     htsjdk.variant.variantcontext.writer.Options.INDEX_ON_THE_FLY))
                             .build()) {
            writer.writeHeader(header);
            for (int[] row : rows) {
                int pos = row[0];
                htsjdk.variant.variantcontext.Allele ref =
                        htsjdk.variant.variantcontext.Allele.create(
                                chr1.substring(pos - 1, pos), true);
                String altBase = chr1.charAt(pos - 1) == 'A' ? "C" : "A";
                htsjdk.variant.variantcontext.Allele alt =
                        htsjdk.variant.variantcontext.Allele.create(altBase, false);
                java.util.List<htsjdk.variant.variantcontext.Allele> alleles =
                        java.util.Arrays.asList(ref, alt);

                java.util.List<htsjdk.variant.variantcontext.Genotype> genotypes =
                        new java.util.ArrayList<>();
                String[] names = {"father", "mother", "child"};
                for (int sample = 0; sample < 3; sample++) {
                    int first = row[1 + sample * 2];
                    int second = row[2 + sample * 2];
                    htsjdk.variant.variantcontext.GenotypeBuilder gb =
                            new htsjdk.variant.variantcontext.GenotypeBuilder(names[sample],
                                    java.util.Arrays.asList(
                                            first == 0 ? ref : alt, second == 0 ? ref : alt));
                    gb.GQ(sample == 2 ? row[9] : 40);
                    // Two sites are shallower than the others, so MIN_DP decides something short
                    // of deciding everything: at ten they drop out and the rest stay.
                    gb.DP(sample == 2 && (pos == 500 || pos == 900) ? 8 : 12);
                    gb.AD(sample == 2 ? new int[] {row[7], row[8]} : new int[] {6, 6});
                    // `MendelianViolationDetector.accumulate` reads PL without checking for it,
                    // so a genotype without one is a NullPointerException rather than a call the
                    // tool skips: every genotype here carries the three likelihoods of a diploid
                    // biallelic site, zero for the call that was made.
                    // The likelihoods carry the same contrast as the declared quality, because
                    // the detector reads the quality out of them: a PL that disagreed with GQ
                    // would make MIN_GQ decide nothing at all.
                    int called = first + second;
                    int contrast = sample == 2 ? row[9] : 40;
                    int[] pl = {called == 0 ? 0 : contrast,
                                called == 1 ? 0 : contrast,
                                called == 2 ? 0 : contrast};
                    gb.PL(pl);
                    genotypes.add(gb.make());
                }
                writer.add(new htsjdk.variant.variantcontext.VariantContextBuilder(
                        "fixture", "chr1", pos, pos, alleles).genotypes(genotypes).make());
            }
        }
    }

    static void writeVcf(File f, String chr1, String chr2, boolean withGenotypes) throws Exception {
        writeVcf(f, chr1, chr2, withGenotypes, 2);
    }

    static void writeVcf(File f, String chr1, String chr2, boolean withGenotypes, int sampleCount)
            throws Exception {
        writeVcf(f, chr1, chr2, withGenotypes, sampleCount, new int[] {0, 1, 2, 3, 4, 5});
    }

    /**
     * The same writer over a chosen list of SITES, by index into the positions below. Indices 0 to
     * 5 are the six sites every variant fixture shares; 6 and 7 exist only for a file that has to
     * hold a site the others do not.
     */
    static void writeVcf(File f, String chr1, String chr2, boolean withGenotypes, int sampleCount,
            int[] sites) throws Exception {
        htsjdk.samtools.SAMSequenceDictionary dict = new htsjdk.samtools.SAMSequenceDictionary();
        dict.addSequence(new SAMSequenceRecord("chr1", chr1.length()));
        dict.addSequence(new SAMSequenceRecord("chr2", chr2.length()));

        java.util.Set<htsjdk.variant.vcf.VCFHeaderLine> lines = new java.util.LinkedHashSet<>();
        lines.add(new htsjdk.variant.vcf.VCFFormatHeaderLine(
                "GT", 1, htsjdk.variant.vcf.VCFHeaderLineType.String, "Genotype"));
        lines.add(new htsjdk.variant.vcf.VCFFormatHeaderLine(
                "GQ", 1, htsjdk.variant.vcf.VCFHeaderLineType.Integer, "Genotype quality"));
        lines.add(new htsjdk.variant.vcf.VCFFormatHeaderLine(
                "DP", 1, htsjdk.variant.vcf.VCFHeaderLineType.Integer, "Depth"));
        lines.add(new htsjdk.variant.vcf.VCFInfoHeaderLine(
                "AC", 1, htsjdk.variant.vcf.VCFHeaderLineType.Integer, "Allele count"));
        lines.add(new htsjdk.variant.vcf.VCFFilterHeaderLine("LowQual", "Low quality"));

        java.util.List<String> samples = new java.util.ArrayList<>();
        if (withGenotypes) {
            for (int i = 1; i <= sampleCount; i++) samples.add("sample" + i);
        }
        htsjdk.variant.vcf.VCFHeader header = new htsjdk.variant.vcf.VCFHeader(lines, samples);
        header.setSequenceDictionary(dict);

        try (htsjdk.variant.variantcontext.writer.VariantContextWriter writer =
                     new htsjdk.variant.variantcontext.writer.VariantContextWriterBuilder()
                             .setOutputFile(f)
                             .setReferenceDictionary(dict)
                             .setOption(htsjdk.variant.variantcontext.writer.Options.INDEX_ON_THE_FLY)
                             .build()) {
            writer.writeHeader(header);
            // The first four are on chr1 (2,000 bases), the next two on chr2 (1,000), and the two
            // extra sites one on each.
            int[] positions = {100, 300, 500, 700, 200, 600, 900, 800};
            boolean[] onChr1 = {true, true, true, true, false, false, true, false};
            for (int i : sites) {
                // The sites-only file keeps every other variant, so half of the full file is known.
                if (!withGenotypes && i % 2 == 1) continue;
                String contig = onChr1[i] ? "chr1" : "chr2";
                int position = positions[i];
                String reference = String.valueOf((onChr1[i] ? chr1 : chr2).charAt(position - 1));
                boolean indel = i == 3;
                htsjdk.variant.variantcontext.Allele ref = htsjdk.variant.variantcontext.Allele
                        .create(indel ? reference + "AT" : reference, true);
                htsjdk.variant.variantcontext.Allele alt = htsjdk.variant.variantcontext.Allele
                        .create(indel ? reference : (reference.equals("A") ? "G" : "A"), false);
                htsjdk.variant.variantcontext.VariantContextBuilder builder =
                        new htsjdk.variant.variantcontext.VariantContextBuilder()
                                .chr(contig)
                                .start(position)
                                .stop(position + ref.length() - 1)
                                .alleles(java.util.Arrays.asList(ref, alt))
                                .attribute("AC", 1 + (i % 2));
                if (i == 5) builder.filter("LowQual");
                if (withGenotypes) {
                    java.util.List<htsjdk.variant.variantcontext.Genotype> genotypes =
                            new java.util.ArrayList<>();
                    for (int g = 0; g < samples.size(); g++) {
                        java.util.List<htsjdk.variant.variantcontext.Allele> called = (i + g) % 3 == 0
                                ? java.util.Arrays.asList(ref, ref)
                                : ((i + g) % 3 == 1
                                        ? java.util.Arrays.asList(ref, alt)
                                        : java.util.Arrays.asList(alt, alt));
                        genotypes.add(new htsjdk.variant.variantcontext.GenotypeBuilder(
                                samples.get(g), called)
                                .GQ(20 + 7 * ((i + g) % 5))
                                .DP(10 + ((i + g) % 4))
                                .make());
                    }
                    builder.genotypes(genotypes);
                }
                writer.add(builder.make());
            }
        }
    }

    /**
     * The corpus of the picard.vcf manipulation tools.
     *
     * `vcf_sorted_samples.vcf` and `vcf_unsorted_samples.vcf` are the same nine records under the
     * two sample orders. The records are out of coordinate order and on both contigs, so SortVcf
     * has work to do; two of them are filtered, so VcfToIntervalList's INCLUDE_FILTERED decides
     * something; they overlap and abut, so its merge does; some have IDs (one of them two) and
     * some do not, so VARIANT_ID_METHOD does; and one is a symbolic deletion whose END is the
     * interval's end. `vcf_no_contigs.vcf` is the first file without its contig lines, which is
     * what the tools that need a sequence dictionary refuse. `vcf_one_sample.vcf` is the one
     * sample RenameSampleInVcf accepts and `vcf_sites_only.vcf` the none it also accepts.
     * The two `##source` lines are two lines to every tool but SortVcf, whose header goes
     * through `VCFUtils.smartMergeHeaders`: that keys an unstructured line by its key alone and
     * keeps the first in sorted order, so one of them is dropped.
     * `other.dict` disagrees with the corpus on chr2's length and adds a contig, and carries an
     * assembly, so a header rebuilt from it is visibly a different header.
     */
    static void writeVcfUtilityFixtures(File dir) throws Exception {
        String meta = String.join("\n",
                "##fileformat=VCFv4.2",
                "##FILTER=<ID=LowQual,Description=\"Low quality\">",
                "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
                "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">",
                "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">",
                "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count\">",
                "##INFO=<ID=DB,Number=0,Type=Flag,Description=\"dbSNP membership\">",
                "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">",
                "##ALT=<ID=DEL,Description=\"Deletion\">",
                "##source=handwritten",
                "##source=a second source line") + "\n";
        String contigs = "##contig=<ID=chr1,length=" + CHR1 + ">\n"
                + "##contig=<ID=chr2,length=" + CHR2 + ",assembly=test>\n";
        String[] records = {
            "chr2\t300\trs5\tG\tT\t12.5\tPASS\tAC=1\tGT:GQ:DP\t0/1:30:8\t0/0:.:.",
            "chr1\t700\t.\tC\tT\t.\tLowQual\tAC=2\tGT:GQ:DP\t1/1:12:3\t./.:.:.",
            "chr1\t100\trs1\tA\tG\t50\tPASS\tAC=1;DB\tGT:GQ:DP\t0/1:30:8\t0/0:.:.",
            "chr1\t101\t.\tT\tC\t40\t.\tAC=1\tGT:GQ:DP\t0/1:25:9\t0|1:20:7",
            "chr1\t200\trs2;rs3\tACGT\tA\t30\tPASS\tAC=1\tGT:GQ:DP\t0/1:.:4\t1/1:9:.",
            "chr1\t202\t.\tG\tA,C\t.\tPASS\tAC=1,1\tGT:GQ:DP\t1/2:5:5\t0/0:5:5",
            "chr1\t500\t.\tN\t<DEL>\t.\t.\tEND=560;AC=1\tGT\t0/1\t0/0",
            "chr1\t550\trs4\tA\tT\t.\t.\tAC=0\tGT:GQ:DP\t0/0:50:20\t0/0:40:20",
            "chr2\t100\t.\tA\tG\t.\tLowQual\tAC=1\tGT:GQ:DP\t0/1:30:8\t./.:.:.",
        };
        String columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
        writeVcfText(new File(dir, "vcf_sorted_samples.vcf"), meta + contigs,
                columns + "\tFORMAT\tsampleA\tsampleB", records, 11);
        writeVcfText(new File(dir, "vcf_unsorted_samples.vcf"), meta + contigs,
                columns + "\tFORMAT\tsampleB\tsampleA", records, 11);
        writeVcfText(new File(dir, "vcf_no_contigs.vcf"), meta,
                columns + "\tFORMAT\tsampleA\tsampleB", records, 11);
        writeVcfText(new File(dir, "vcf_one_sample.vcf"), meta + contigs,
                columns + "\tFORMAT\tsampleA", records, 10);
        writeVcfText(new File(dir, "vcf_sites_only.vcf"), meta + contigs, columns, records, 8);

        try (PrintWriter p = new PrintWriter(new File(dir, "other.dict"), "UTF-8")) {
            p.print("@HD\tVN:1.6\n");
            p.print("@SQ\tSN:chr1\tLN:" + CHR1 + "\tAS:other\tM5:0123456789abcdef0123456789abcdef\n");
            p.print("@SQ\tSN:chr2\tLN:" + (CHR2 + 500) + "\n");
            p.print("@SQ\tSN:chr3\tLN:300\tSP:test\n");
        }
    }

    /**
     * The corpus of MergeVcfs: two files whose records are each in coordinate order and meet at
     * three positions (chr1:100, chr1:550, chr2:100), which is where the PriorityQueue inside
     * htsjdk's MergingIterator decides the order and the input order does not.
     *
     * `merge_a.vcf` has its samples in sorted order, so its genotype blocks are copied; `merge_b.vcf`
     * has them reversed, so its are decoded and re-encoded in the sorted order. The two disagree on
     * XC's Number, which smartMergeHeaders promotes to `.` (AC would not do: it is a standard line,
     * which the reader repairs to Number=A before the merge sees it), and b adds an INFO line.
     * `merge_b_no_contigs.vcf` is b without contig lines, which needs SEQUENCE_DICTIONARY, and
     * `merge_swapped_contigs.vcf` declares the same contigs in the other order, which the
     * comparator refuses as incompatible.
     */
    static void writeVcfMergeFixtures(File dir) throws Exception {
        String common = String.join("\n",
                "##fileformat=VCFv4.2",
                "##FILTER=<ID=LowQual,Description=\"Low quality\">",
                "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
                "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">",
                "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">",
                "##INFO=<ID=DB,Number=0,Type=Flag,Description=\"dbSNP membership\">") + "\n";
        String metaA = common
                + "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count\">\n"
                + "##INFO=<ID=XC,Number=2,Type=Integer,Description=\"Two counts\">\n"
                + "##source=merge_a\n";
        String metaB = common
                + "##INFO=<ID=AC,Number=1,Type=Integer,Description=\"Allele count in b\">\n"
                + "##INFO=<ID=XB,Number=1,Type=Float,Description=\"Only in b\">\n"
                + "##INFO=<ID=XC,Number=3,Type=Integer,Description=\"Three counts\">\n"
                + "##source=merge_b\n";
        String contigs = "##contig=<ID=chr1,length=" + CHR1 + ">\n"
                + "##contig=<ID=chr2,length=" + CHR2 + ",assembly=test>\n";
        String swapped = "##contig=<ID=chr2,length=" + CHR2 + ",assembly=test>\n"
                + "##contig=<ID=chr1,length=" + CHR1 + ">\n";
        String columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
        String[] recordsA = {
            "chr1\t100\trs1\tA\tG\t50\tPASS\tAC=1;DB\tGT:GQ:DP\t0/1:30:8\t0/0:.:.",
            "chr1\t200\t.\tACGT\tA\t30\tPASS\tAC=1\tGT:GQ:DP\t0/1:.:4\t1/1:9:.",
            "chr1\t550\trs4\tA\tT\t.\t.\tAC=0\tGT:GQ:DP\t0/0:50:20\t0/0:40:20",
            "chr2\t100\t.\tA\tG\t.\tLowQual\tAC=1\tGT:GQ:DP\t0/1:30:8\t./.:.:.",
        };
        // Columns in b's own order, sampleB first.
        String[] recordsB = {
            "chr1\t100\t.\tA\tC\t20\tPASS\tAC=1;XB=0.5\tGT:DP:GQ\t0/0:.:.\t0/1:7:22",
            "chr1\t150\trs9\tC\tCT\t.\tPASS\tAC=2\tGT:GQ\t1/1:15\t0/1:.",
            "chr1\t550\t.\tA\tC\t15\tLowQual\tXB=2\tGT:GQ:DP\t0/1:5:.\t0/0:.:3",
            "chr1\t700\t.\tC\tT\t.\t.\tAC=1\tGT:GQ:DP\t./.:.:.\t0/1:12:3",
            "chr2\t50\t.\tT\tA\t8\tPASS\t.\tGT\t0|1\t1|0",
            "chr2\t100\trs7\tA\tT\t.\tPASS\tAC=1\tGT:GQ:DP\t0/1:10:10\t0/0:10:10",
        };
        writeVcfText(new File(dir, "merge_a.vcf"), metaA + contigs,
                columns + "\tsampleA\tsampleB", recordsA, 11);
        writeVcfText(new File(dir, "merge_b.vcf"), metaB + contigs,
                columns + "\tsampleB\tsampleA", recordsB, 11);
        writeVcfText(new File(dir, "merge_b_no_contigs.vcf"), metaB,
                columns + "\tsampleB\tsampleA", recordsB, 11);
        writeVcfText(new File(dir, "merge_swapped_contigs.vcf"), metaB + swapped,
                columns + "\tsampleB\tsampleA", recordsB, 11);
    }

    /**
     * The corpus of GatherVcfs: `gather_1.vcf` and `gather_2.vcf` are two consecutive stretches of
     * one call set, `gather_empty.vcf` has the header and no records, `gather_overlap.vcf` starts
     * after gather_1 starts but before it ends (the first-record check passes and the gather's own
     * check does not), and `gather_2_swapped.vcf` is gather_2 with its sample columns in the
     * other order, which GatherVcfs compares as a list and refuses beside the others. Alone it is
     * accepted, and its output keeps its own column order with every genotype re-encoded, where
     * the other files' sorted columns are copied.
     */
    static void writeVcfGatherFixtures(File dir) throws Exception {
        String meta = String.join("\n",
                "##fileformat=VCFv4.2",
                "##FILTER=<ID=LowQual,Description=\"Low quality\">",
                "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
                "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">",
                "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">",
                "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count\">",
                "##source=gather",
                "##source=a second source line",
                "##contig=<ID=chr1,length=" + CHR1 + ">",
                "##contig=<ID=chr2,length=" + CHR2 + ",assembly=test>") + "\n";
        String columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
        String sorted = columns + "\tsampleA\tsampleB";
        String unsorted = columns + "\tsampleB\tsampleA";
        String[] first = {
            "chr1\t100\trs1\tA\tG\t50\tPASS\tAC=1\tGT:GQ:DP\t0/1:30:8\t0/0:.:.",
            "chr1\t200\t.\tACGT\tA\t30\tPASS\tAC=1\tGT:GQ:DP\t0/1:.:4\t1/1:9:.",
            "chr1\t550\trs4\tA\tT\t.\t.\tAC=0\tGT:DP:GQ\t0/0:20:50\t0/0:20:.",
        };
        String[] second = {
            "chr1\t700\t.\tC\tT\t.\tLowQual\tAC=1\tGT:GQ:DP\t./.:.:.\t0/1:12:3",
            "chr2\t50\t.\tT\tA\t8\tPASS\t.\tGT\t0|1\t1|0",
            "chr2\t100\trs7\tA\tT\t.\tPASS\tAC=1\tGT:GQ:DP\t0/1:10:10\t0/0:10:.",
        };
        String[] overlap = {
            "chr1\t300\t.\tG\tC\t9\tPASS\tAC=1\tGT:GQ\t0/1:9\t0/0:.",
            "chr1\t800\t.\tT\tG\t9\tPASS\tAC=1\tGT:GQ\t0/1:9\t0/0:.",
        };
        writeVcfText(new File(dir, "gather_1.vcf"), meta, sorted, first, 11);
        writeVcfText(new File(dir, "gather_2.vcf"), meta, sorted, second, 11);
        writeVcfText(new File(dir, "gather_empty.vcf"), meta, sorted, new String[0], 11);
        writeVcfText(new File(dir, "gather_overlap.vcf"), meta, sorted, overlap, 11);
        writeVcfText(new File(dir, "gather_2_swapped.vcf"), meta, unsorted, second, 11);
    }

    /**
     * The corpus of SplitVcfs beside vcf_sorted_samples.vcf (whose one odd record is SYMBOLIC):
     * every VariantContext type in one file, in coordinate order. The first record that is
     * neither a SNP nor an indel is a MIXED site, which is the type STRICT names; the multiallelic
     * SNP, the MNP, the site with no ALT (NO_VARIATION) and the insertion come after it.
     */
    static void writeVcfSplitFixture(File dir) throws Exception {
        String meta = String.join("\n",
                "##fileformat=VCFv4.2",
                "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
                "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">",
                "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total depth\">",
                "##contig=<ID=chr1,length=" + CHR1 + ">",
                "##contig=<ID=chr2,length=" + CHR2 + ">") + "\n";
        String[] records = {
            "chr1\t10\t.\tA\tG\t.\t.\tDP=5\tGT:DP\t0/1:5",
            "chr1\t20\t.\tAC\tA\t.\t.\t.\tGT:DP\t1/1:.",
            "chr1\t30\t.\tA\tG,AT\t.\t.\t.\tGT\t1/2",
            "chr1\t40\t.\tC\tA,T\t9\tPASS\tDP=3\tGT:DP\t1/2:3",
            "chr1\t50\t.\tAC\tGT\t.\t.\t.\tGT\t0/1",
            "chr1\t60\t.\tT\t.\t.\t.\t.\tGT\t0/0",
            "chr2\t5\trs5\tG\tGTT\t.\tPASS\t.\tGT:DP\t0|1:7",
            "chr2\t9\t.\tC\tT\t.\t.\t.\tGT:DP\t./.:.",
        };
        writeVcfText(new File(dir, "split_types.vcf"), meta,
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsampleA", records, 10);
    }

    /**
     * The corpus of VcfFormatConverter beside variants.vcf (which has its .idx): gather_1.vcf as
     * a block-compressed file with its tabix index, written by htsjdk's own writer, so the one
     * compressed input the tool reads with REQUIRE_INDEX has the index it looks for (and
     * gather_2.vcf the same, so GatherVcfs has two compressed inputs to copy blocks from); and
     * `unsorted_indexed.vcf`, the out-of-order records beside a borrowed `.idx`.
     */
    static void writeVcfConverterFixture(File dir) throws Exception {
        // The unsorted records under an index the reader only needs to find and load, so
        // REQUIRE_INDEX lets them through to a compressed output, whose tabix index refuses them.
        java.nio.file.Files.copy(new File(dir, "vcf_unsorted_samples.vcf").toPath(),
                new File(dir, "unsorted_indexed.vcf").toPath(),
                java.nio.file.StandardCopyOption.REPLACE_EXISTING);
        java.nio.file.Files.copy(new File(dir, "variants.vcf.idx").toPath(),
                new File(dir, "unsorted_indexed.vcf.idx").toPath(),
                java.nio.file.StandardCopyOption.REPLACE_EXISTING);
        // gather_2.vcf.gz is GatherVcfs's: with every input compressed and a .vcf.gz output the
        // gather copies blocks instead of records, which only this pair reaches.
        for (String name : new String[] {"gather_1", "gather_2"}) {
            try (htsjdk.variant.vcf.VCFFileReader in =
                         new htsjdk.variant.vcf.VCFFileReader(new File(dir, name + ".vcf"), false);
                 htsjdk.variant.variantcontext.writer.VariantContextWriter out =
                         new htsjdk.variant.variantcontext.writer.VariantContextWriterBuilder()
                                 .setOutputFile(new File(dir, name + ".vcf.gz"))
                                 .setReferenceDictionary(in.getFileHeader().getSequenceDictionary())
                                 .setOption(htsjdk.variant.variantcontext.writer.Options.INDEX_ON_THE_FLY)
                                 .build()) {
                out.writeHeader(in.getFileHeader());
                for (htsjdk.variant.variantcontext.VariantContext vc : in) {
                    out.add(vc);
                }
            }
        }
    }

    /**
     * The corpus of FixVcfHeader. `fix_missing.vcf` uses a FILTER, three INFO keys (one a flag)
     * and three FORMAT keys (one of them GQ, a standard key) that its header does not define, at
     * most one undefined INFO key per record, so which one the writer names first never depends on
     * a HashMap's order. `fix_missing_unsorted.vcf` is the same under the other column order, so
     * its genotypes are decoded and their FORMAT keys checked. `fix_header.vcf` is a header
     * defining all of them, with no records, for HEADER, and `fix_header_swapped.vcf` the same
     * with its sample columns in the other order, which ENFORCE_SAME_SAMPLES lets through.
     */
    static void writeVcfFixHeaderFixtures(File dir) throws Exception {
        String contigs = "##contig=<ID=chr1,length=" + CHR1 + ">\n"
                + "##contig=<ID=chr2,length=" + CHR2 + ">\n";
        String meta = String.join("\n",
                "##fileformat=VCFv4.2",
                "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
                "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">",
                "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total depth\">",
                "##source=fix") + "\n" + contigs;
        String full = String.join("\n",
                "##fileformat=VCFv4.2",
                "##FILTER=<ID=q10,Description=\"Quality below 10\">",
                "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
                "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">",
                "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">",
                "##FORMAT=<ID=XF,Number=1,Type=String,Description=\"A string\">",
                "##FORMAT=<ID=XG,Number=1,Type=Integer,Description=\"An integer\">",
                "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total depth\">",
                "##INFO=<ID=XA,Number=1,Type=Integer,Description=\"One\">",
                "##INFO=<ID=XB,Number=2,Type=Integer,Description=\"Two\">",
                "##INFO=<ID=FLAGX,Number=0,Type=Flag,Description=\"A flag\">",
                "##source=the replacement header") + "\n" + contigs;
        String columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
        String[] records = {
            "chr1\t100\t.\tA\tG\t50\tPASS\tDP=10;XA=1\tGT:GQ:XF\t0/1:30:a\t0/0:.:.",
            "chr1\t200\t.\tC\tT\t.\tq10\tDP=5;FLAGX\tGT:DP\t1/1:3\t0/1:2",
            "chr2\t50\t.\tG\tA\t.\tPASS\tXB=2,3\tGT:XG\t0|1:7\t1|1:8",
        };
        // The same records with their two sample columns swapped, for the other column order.
        String[] swapped = new String[records.length];
        for (int i = 0; i < records.length; i++) {
            String[] f = records[i].split("\t");
            String t = f[9];
            f[9] = f[10];
            f[10] = t;
            swapped[i] = String.join("\t", f);
        }
        writeVcfText(new File(dir, "fix_missing.vcf"), meta,
                columns + "\tsampleA\tsampleB", records, 11);
        writeVcfText(new File(dir, "fix_missing_unsorted.vcf"), meta,
                columns + "\tsampleB\tsampleA", swapped, 11);
        writeVcfText(new File(dir, "fix_header.vcf"), full,
                columns + "\tsampleA\tsampleB", new String[0], 11);
        writeVcfText(new File(dir, "fix_header_swapped.vcf"), full,
                columns + "\tsampleB\tsampleA", new String[0], 11);
    }

    /** A VCF as text: the meta lines, the column line, and each record cut to its first columns. */
    static void writeVcfText(File f, String meta, String columns, String[] records, int keep)
            throws Exception {
        try (PrintWriter p = new PrintWriter(f, "UTF-8")) {
            p.print(meta);
            p.print(columns + "\n");
            for (String record : records) {
                String[] fields = record.split("\t");
                p.print(String.join("\t", java.util.Arrays.copyOf(fields, keep)) + "\n");
            }
        }
    }

    static void writeDict(File f, String chr1, String chr2) throws Exception {
        try (PrintWriter p = new PrintWriter(f)) {
            p.println("@HD\tVN:1.6\tSO:unsorted");
            p.printf("@SQ\tSN:chr1\tLN:%d%n", chr1.length());
            p.printf("@SQ\tSN:chr2\tLN:%d%n", chr2.length());
        }
    }

    /** A contig's bytes in the file: its bases, plus the newline that ends each line. */
    static long bytesOnDisk(int bases, int lineWidth) {
        long lines = (bases + lineWidth - 1) / lineWidth;
        return bases + lines;
    }

    }

}
