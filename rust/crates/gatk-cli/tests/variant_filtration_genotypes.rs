//! `VariantFiltration`'s genotype expressions, measured against GATK 4.7.0.0.
//!
//! `setFilteredGenotypeToNocall` asks the expressions of a CALLED genotype only, through a
//! `GenotypeJEXLContext` whose `GQ`, `DP`, `isHet` and the rest are the genotype's own; a filtered
//! genotype becomes as many no-calls as it had alleles, and the record's `AC`, `AF` and `AN` are
//! then recounted. Every expected line below is what GATK 4.7.0.0 wrote for the same input.

const INPUT: &str = "##fileformat=VCFv4.2
##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes, for each ALT allele, in the same order as listed\">
##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele Frequency, for each ALT allele, in the same order as listed\">
##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes\">
##INFO=<ID=ExcessHet,Number=1,Type=Float,Description=\"x\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"x\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"x\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"x\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"x\">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"x\">
##FORMAT=<ID=FT,Number=1,Type=String,Description=\"x\">
##FORMAT=<ID=XX,Number=1,Type=Integer,Description=\"x\">
##contig=<ID=chr1,length=1000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC
chr1\t10\t.\tA\tC\t50\t.\tExcessHet=60.0\tGT:GQ:DP:AD:PL:XX\t0/1:05:3:1,2:10,0,20:4\t./.:.:.:.:.:.\t1/1:99:30:0,30:900,90,0:20
chr1\t20\t.\tA\tC\t50\t.\tExcessHet=1.0\tGT:GQ:DP\t0/1:99:3\t0|1\t0/0:8:12
chr1\t30\t.\tA\tC\t50\t.\tExcessHet=1.0\tGT:GQ:FT\t0/1:07:LowGQ\t0/1:99:.\t0/0:20:z;b
chr1\t40\t.\tA\tC\t50\t.\tExcessHet=1.0\tGT:GQ:FT\t1:3:lowgq\t0|1:5:.\t0/.:2:.
chr1\t50\t.\tA\tC,G\t50\t.\tAC=3,1;AF=0.5,0.1;AN=6;ExcessHet=1.0\tGT:GQ\t0/1:1\t1/2:2\t1/1:3
chr1\t60\t.\tA\tC\t50\t.\tAC=1;AF=0.5;AN=2;ExcessHet=1.0\tGT:GQ\t0/1:1\t./.:.\t0/0:30
";

/// A file whose FT is not in its header: the encoder refuses the first record that needs it.
const NO_FT_LINE: &str = "##fileformat=VCFv4.2
##INFO=<ID=ExcessHet,Number=1,Type=Float,Description=\"x\">
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"x\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"x\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"x\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"x\">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"x\">
##contig=<ID=chr1,length=1000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB
chr1\t10\t.\tA\tC\t50\t.\tExcessHet=60.0;DP=5\tGT:GQ:DP:PL\t0/1:05:3:10,0,20\t./.:.:.:.
chr1\t20\t.\tA\tC\t50\t.\tExcessHet=1.0\tGT:GQ:DP\t0/1:99:3\t0|1
chr1\t30\t.\tA\tC\t50\t.\tExcessHet=1.0\tGT:GQ:FT\t0/1:07:LowGQ\t0/1:99:.
";

struct Run {
    status: i32,
    stderr: String,
    records: Vec<String>,
    header: Vec<String>,
}

fn filtered(case: &str, input: &str, extra: &[&str]) -> Run {
    let dir = std::env::temp_dir().join(format!("gatk-cli-variant-filtration-genotypes-{case}"));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a scratch directory");
    let path = dir.join("in.vcf").to_string_lossy().to_string();
    std::fs::write(&path, input).expect("the input");
    let output = dir.join("out.vcf").to_string_lossy().to_string();
    let mut args: Vec<String> = ["VariantFiltration", "-V", &path, "-O", &output]
        .iter()
        .map(|arg| arg.to_string())
        .collect();
    args.extend(extra.iter().map(|arg| arg.to_string()));
    let outcome = gatk_cli::run(&args);
    let text = std::fs::read_to_string(&output).unwrap_or_default();
    Run {
        status: outcome.status,
        stderr: outcome.stderr,
        records: text
            .lines()
            .filter(|line| !line.starts_with('#'))
            .map(str::to_string)
            .collect(),
        header: text
            .lines()
            .filter(|line| line.starts_with("##"))
            .map(str::to_string)
            .collect(),
    }
}

const LOW_GQ: [&str; 4] = [
    "--genotype-filter-expression",
    "GQ < 10",
    "--genotype-filter-name",
    "lowgq",
];

/// GQ is the genotype's own: 99 passes and 5 does not; a no-call is not asked; an FT the sample
/// already had is kept, and kept twice when the expression's name is the same.
#[test]
fn genotype_expressions_read_the_genotype() {
    let run = filtered("gq", INPUT, &LOW_GQ);
    assert_eq!(run.status, 0, "{}", run.stderr);
    assert_eq!(
        run.records,
        [
        "chr1\t10\t.\tA\tC\t50\tPASS\tExcessHet=60.0\tGT:AD:DP:FT:GQ:PL:XX\t0/1:1,2:3:lowgq:5:10,0,20:4\t./.:.:.:PASS\t1/1:0,30:30:PASS:99:900,90,0:20",
        "chr1\t20\t.\tA\tC\t50\tPASS\tExcessHet=1.0\tGT:DP:FT:GQ\t0/1:3:PASS:99\t0|1:.:lowgq\t0/0:12:lowgq:8",
        "chr1\t30\t.\tA\tC\t50\tPASS\tExcessHet=1.0\tGT:FT:GQ\t0/1:LowGQ;lowgq:7\t0/1:PASS:99\t0/0:b;z:20",
        "chr1\t40\t.\tA\tC\t50\tPASS\tExcessHet=1.0\tGT:FT:GQ\t1:lowgq;lowgq:3\t0|1:lowgq:5\t0/.:lowgq:2",
        "chr1\t50\t.\tA\tC,G\t50\tPASS\tAC=3,1;AF=0.5,0.1;AN=6;ExcessHet=1.0\tGT:FT:GQ\t0/1:lowgq:1\t1/2:lowgq:2\t1/1:lowgq:3",
        "chr1\t60\t.\tA\tC\t50\tPASS\tAC=1;AF=0.5;AN=2;ExcessHet=1.0\tGT:FT:GQ\t0/1:lowgq:1\t./.:PASS\t0/0:PASS:30",
        ]
    );
}

/// `initializeMatchExps` keys the expressions by name: the last `lowgq` is the one applied.
#[test]
fn a_repeated_name_keeps_its_last_expression() {
    let mut extra = LOW_GQ.to_vec();
    extra.extend([
        "--genotype-filter-expression",
        "GQ < 4",
        "--genotype-filter-name",
        "lowgq",
    ]);
    let run = filtered("two", INPUT, &extra);
    assert_eq!(run.status, 0, "{}", run.stderr);
    assert!(run
        .header
        .contains(&"##FILTER=<ID=lowgq,Description=\"GQ < 4\">".to_string()));
    assert!(!run.header.iter().any(|line| line.contains("GQ < 10")));
    assert_eq!(
        run.records,
        [
        "chr1\t10\t.\tA\tC\t50\tPASS\tExcessHet=60.0\tGT:AD:DP:GQ:PL:XX\t0/1:1,2:3:5:10,0,20:4\t./.\t1/1:0,30:30:99:900,90,0:20",
        "chr1\t20\t.\tA\tC\t50\tPASS\tExcessHet=1.0\tGT:DP:FT:GQ\t0/1:3:PASS:99\t0|1:.:lowgq\t0/0:12:PASS:8",
        "chr1\t30\t.\tA\tC\t50\tPASS\tExcessHet=1.0\tGT:FT:GQ\t0/1:LowGQ:7\t0/1:PASS:99\t0/0:b;z:20",
        "chr1\t40\t.\tA\tC\t50\tPASS\tExcessHet=1.0\tGT:FT:GQ\t1:lowgq;lowgq:3\t0|1:PASS:5\t0/.:lowgq:2",
        "chr1\t50\t.\tA\tC,G\t50\tPASS\tAC=3,1;AF=0.5,0.1;AN=6;ExcessHet=1.0\tGT:FT:GQ\t0/1:lowgq:1\t1/2:lowgq:2\t1/1:lowgq:3",
        "chr1\t60\t.\tA\tC\t50\tPASS\tAC=1;AF=0.5;AN=2;ExcessHet=1.0\tGT:FT:GQ\t0/1:lowgq:1\t./.:PASS\t0/0:PASS:30",
        ]
    );
}

/// A filtered genotype becomes no-calls of its own ploidy and phasing, and the record is recounted;
/// a record left with nobody called loses all three counts.
#[test]
fn filtered_genotypes_become_no_calls_and_are_recounted() {
    let mut extra = LOW_GQ.to_vec();
    extra.push("--set-filtered-genotype-to-no-call");
    let run = filtered("nocall", INPUT, &extra);
    assert_eq!(run.status, 0, "{}", run.stderr);
    assert_eq!(
        run.records,
        [
        "chr1\t10\t.\tA\tC\t50\tPASS\tAC=2;AF=1.00;AN=2;ExcessHet=60.0\tGT:AD:DP:FT:GQ:PL:XX\t./.:1,2:3:lowgq:5:10,0,20:4\t./.:.:.:PASS\t1/1:0,30:30:PASS:99:900,90,0:20",
        "chr1\t20\t.\tA\tC\t50\tPASS\tAC=1;AF=0.500;AN=2;ExcessHet=1.0\tGT:DP:FT:GQ\t0/1:3:PASS:99\t.|.:.:lowgq\t./.:12:lowgq:8",
        "chr1\t30\t.\tA\tC\t50\tPASS\tAC=1;AF=0.500;AN=2;ExcessHet=1.0\tGT:FT:GQ\t./.:LowGQ;lowgq:7\t0/1:PASS:99\t./.:b;z:20",
        "chr1\t40\t.\tA\tC\t50\tPASS\tExcessHet=1.0\tGT:FT:GQ\t.:lowgq;lowgq:3\t.|.:lowgq:5\t./.:lowgq:2",
        "chr1\t50\t.\tA\tC,G\t50\tPASS\tExcessHet=1.0\tGT:FT:GQ\t./.:lowgq:1\t./.:lowgq:2\t./.:lowgq:3",
        "chr1\t60\t.\tA\tC\t50\tPASS\tAC=0;AF=0.00;AN=2;ExcessHet=1.0\tGT:FT:GQ\t./.:lowgq:1\t./.:PASS\t0/0:PASS:30",
        ]
    );
}

/// With no genotype expression, the FT a sample already carries is what makes it a no-call.
#[test]
fn an_existing_genotype_filter_is_enough_for_a_no_call() {
    let run = filtered(
        "nocallonly",
        INPUT,
        &[
            "--filter-expression",
            "ExcessHet > 54.69",
            "--filter-name",
            "ExcessHet",
            "--set-filtered-genotype-to-no-call",
        ],
    );
    assert_eq!(run.status, 0, "{}", run.stderr);
    assert_eq!(
        run.records,
        [
        "chr1\t10\t.\tA\tC\t50\tExcessHet\tExcessHet=60.0\tGT:AD:DP:GQ:PL:XX\t0/1:1,2:3:5:10,0,20:4\t./.\t1/1:0,30:30:99:900,90,0:20",
        "chr1\t20\t.\tA\tC\t50\tPASS\tExcessHet=1.0\tGT:DP:GQ\t0/1:3:99\t0|1\t0/0:12:8",
        "chr1\t30\t.\tA\tC\t50\tPASS\tAC=1;AF=0.500;AN=2;ExcessHet=1.0\tGT:FT:GQ\t./.:LowGQ:7\t0/1:PASS:99\t./.:b;z:20",
        "chr1\t40\t.\tA\tC\t50\tPASS\tAC=1;AF=0.333;AN=3;ExcessHet=1.0\tGT:FT:GQ\t.:lowgq:3\t0|1:PASS:5\t0/.:PASS:2",
        "chr1\t50\t.\tA\tC,G\t50\tPASS\tAC=3,1;AF=0.5,0.1;AN=6;ExcessHet=1.0\tGT:GQ\t0/1:1\t1/2:2\t1/1:3",
        "chr1\t60\t.\tA\tC\t50\tPASS\tAC=1;AF=0.5;AN=2;ExcessHet=1.0\tGT:GQ\t0/1:1\t./.\t0/0:30",
        ]
    );
}

/// GATK writes the records before the one its encoder refuses, then exits 3 on that refusal.
#[test]
fn an_ft_missing_from_the_header_is_refused_after_the_records_before_it() {
    let run = filtered(
        "noft",
        NO_FT_LINE,
        &[
            "--filter-expression",
            "ExcessHet > 54.69",
            "--filter-name",
            "ExcessHet",
            "--set-filtered-genotype-to-no-call",
        ],
    );
    assert_eq!(run.status, 3, "{}", run.stderr);
    assert!(
        run.stderr.contains(
            "java.lang.IllegalStateException: Key FT found in VariantContext field FORMAT at \
             chr1:30 but this key isn't defined in the VCFHeader.  We require all VCFs to have \
             complete VCF headers by default."
        ),
        "{}",
        run.stderr
    );
    assert_eq!(
        run.records,
        [
        "chr1\t10\t.\tA\tC\t50\tExcessHet\tDP=5;ExcessHet=60.0\tGT:DP:GQ:PL\t0/1:3:5:10,0,20\t./.",
        "chr1\t20\t.\tA\tC\t50\tPASS\tExcessHet=1.0\tGT:DP:GQ\t0/1:3:99\t0|1",
        ]
    );
}
