//! `BaseRecalibrator --known-sites sites.vcf.gz`, end to end (#1453).
//!
//! Every best-practices BQSR command line hands the tool its known sites bgzipped (dbSNP, Mills),
//! and the port read each file as UTF-8 text, refusing a `.vcf.gz` as `Cannot read non-existent
//! file`. This suite writes one small run's inputs, bgzips the known sites into several BGZF
//! blocks and indexes them, and checks that:
//!
//!  * **the bgzipped file gives the table the plain one gives**, which is the table the oracle
//!    corpus checks for the plain VCF;
//!  * **the sites are actually read**: no sites at all gives another table;
//!  * **and a bgzipped file with no `.tbi` is refused in GATK's words**, as GATK refuses it.

use gatk_tools::main_entry::{self, Failure};

const LENGTH: usize = 3000;

fn scratch() -> std::path::PathBuf {
    let dir = std::env::temp_dir().join("gatk-cli-base-recalibrator-known-sites-gz");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    dir
}

/// A fixed pseudo-random reference of one contig, with its index and dictionary.
fn bases() -> Vec<u8> {
    let mut state: u32 = 12345;
    (0..LENGTH)
        .map(|_| {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12345);
            b"ACGT"[(state >> 16) as usize % 4]
        })
        .collect()
}

fn write_reference(dir: &std::path::Path, bases: &[u8]) -> String {
    let mut fasta = String::from(">chr1\n");
    let offset = fasta.len();
    for line in bases.chunks(60) {
        fasta.push_str(std::str::from_utf8(line).expect("ASCII"));
        fasta.push('\n');
    }
    std::fs::write(dir.join("reference.fasta"), fasta).expect("the reference");
    std::fs::write(
        dir.join("reference.fasta.fai"),
        format!("chr1\t{LENGTH}\t{offset}\t60\t61\n"),
    )
    .expect("the index");
    std::fs::write(
        dir.join("reference.dict"),
        format!("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:{LENGTH}\n"),
    )
    .expect("the dictionary");
    dir.join("reference.fasta").to_string_lossy().to_string()
}

/// Reads of fifty bases every forty, each with a mismatch at every twentieth reference position
/// it covers, so that the known sites at some of those positions change the table.
fn write_bam(dir: &std::path::Path, bases: &[u8]) -> String {
    use htsjdk_bam::cigar::{Cigar, CigarElement, Op};
    use htsjdk_bam::header::{ReadGroup, SamHeader, SequenceRecord};
    use htsjdk_bam::record::BamRecord;
    use htsjdk_bam::tag::{Tag, TagValue, Tags};
    use htsjdk_bam::writer::BamWriter;

    let mut header = SamHeader::default();
    header
        .sequences
        .push(SequenceRecord::new("chr1", LENGTH as i32));
    let mut group = ReadGroup::new("rg1");
    for (key, value) in [("SM", "sample1"), ("LB", "lib1"), ("PL", "ILLUMINA")] {
        group.attributes.set(key, value);
    }
    header.read_groups.push(group);

    let mut writer = BamWriter::new(Vec::new(), &header)
        .expect("the header")
        .with_index();
    for (index, start) in (0..LENGTH - 60).step_by(40).enumerate() {
        let mut read_bases = bases[start..start + 50].to_vec();
        for (offset, base) in read_bases.iter_mut().enumerate() {
            if (start + offset) % 20 == 0 {
                *base = if *base == b'A' { b'C' } else { b'A' };
            }
        }
        let mut tags = Tags::new();
        tags.insert(Tag::new(b"RG"), TagValue::Str("rg1".to_string()));
        let record = BamRecord {
            tags,
            read_name: format!("read{index}"),
            flags: if index % 2 == 0 { 0 } else { 0x10 },
            reference_index: 0,
            alignment_start: start as i32,
            mapping_quality: 60,
            cigar: Cigar::new(vec![CigarElement {
                op: Op::M,
                length: 50,
            }]),
            read_bases,
            base_qualities: (0..50).map(|offset| 20 + (offset % 15) as u8).collect(),
            ..BamRecord::default()
        };
        writer.write(&record).expect("the record");
    }
    let (bam, bai) = writer.finish_with_index().expect("the BAM");
    std::fs::write(dir.join("reads.bam"), bam).expect("the BAM");
    std::fs::write(dir.join("reads.bam.bai"), bai).expect("the index");
    dir.join("reads.bam").to_string_lossy().to_string()
}

/// A sites-only VCF: every other mismatch position on chr1, then enough sites on a contig no read
/// is on that the bgzipped file spans several BGZF blocks.
fn sites_vcf(with_sites: bool) -> String {
    let mut text = String::from(
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=3000>\n\
         ##contig=<ID=chrZ,length=100000000>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    );
    if with_sites {
        let bases = bases();
        for position in (40..LENGTH - 60).step_by(40) {
            let base = bases[position] as char;
            let alt = if base == 'G' { 'T' } else { 'G' };
            text.push_str(&format!(
                "chr1\t{}\t.\t{base}\t{alt}\t.\t.\t.\n",
                position + 1
            ));
        }
        for position in 0..8000 {
            text.push_str(&format!(
                "chrZ\t{}\trs{position}\tA\tG\t.\tPASS\t.\n",
                position * 7 + 1
            ));
        }
    }
    text
}

fn bgzip(text: &str) -> Vec<u8> {
    use std::io::Write;
    let mut writer = htsjdk_bgzf::BgzfWriter::new(Vec::new());
    writer.write_all(text.as_bytes()).expect("the text");
    writer.into_inner().expect("the BGZF stream")
}

/// The run's exit status, and its table, or what it printed when it failed.
fn recalibrate(dir: &std::path::Path, name: &str, sites: &str) -> (i32, String) {
    let output = dir.join(format!("{name}.table"));
    let argv: Vec<String> = [
        "BaseRecalibrator",
        "-R",
        &dir.join("reference.fasta").to_string_lossy(),
        "-I",
        &dir.join("reads.bam").to_string_lossy(),
        "--known-sites",
        sites,
        "-O",
        &output.to_string_lossy(),
    ]
    .iter()
    .map(|argument| argument.to_string())
    .collect();
    let run = gatk_cli::run(&argv);
    let table = std::fs::read_to_string(&output).unwrap_or_default();
    (run.status, if run.status == 0 { table } else { run.stderr })
}

#[test]
fn a_bgzipped_known_sites_file_gives_the_plain_files_table() {
    let dir = scratch();
    let bases = bases();
    write_reference(&dir, &bases);
    write_bam(&dir, &bases);

    let plain = dir.join("sites.vcf");
    std::fs::write(&plain, sites_vcf(true)).expect("the sites");
    let gz = dir.join("sites.vcf.gz");
    let compressed = bgzip(&sites_vcf(true));
    std::fs::write(&gz, &compressed).expect("the bgzipped sites");
    let index = gatk_cli::run(&[
        "IndexFeatureFile".to_string(),
        "-I".to_string(),
        gz.to_string_lossy().to_string(),
    ]);
    assert_eq!(index.status, 0, "{}", index.stderr);
    assert!(dir.join("sites.vcf.gz.tbi").exists());
    let empty = dir.join("none.vcf");
    std::fs::write(&empty, sites_vcf(false)).expect("no sites");

    let (status, from_plain) = recalibrate(&dir, "plain", &plain.to_string_lossy());
    assert_eq!(status, 0, "{from_plain}");
    let (status, from_gz) = recalibrate(&dir, "gz", &gz.to_string_lossy());
    assert_eq!(status, 0, "{from_gz}");
    assert!(from_plain.starts_with("#:GATKReport"), "{from_plain}");
    assert_eq!(from_gz, from_plain);

    // The sites are read, not merely accepted: with none the same reads count other errors.
    let (status, from_none) = recalibrate(&dir, "none", &empty.to_string_lossy());
    assert_eq!(status, 0, "{from_none}");
    assert_ne!(from_none, from_plain);

    // A bgzipped file with no index is GATK's refusal, a user error.
    let unindexed = dir.join("unindexed.vcf.gz");
    std::fs::write(&unindexed, &compressed).expect("the unindexed sites");
    let (status, message) = recalibrate(&dir, "unindexed", &unindexed.to_string_lossy());
    assert_eq!(status, main_entry::exit_status(Failure::User));
    assert!(
        message.contains("An index is required but was not found for file"),
        "{message}"
    );
}
