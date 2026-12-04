//! `GenotypingEngine.recordDeletions` in GVCF mode, as GATK 4.7.0.0 writes it.
//!
//! `deletionSize = vc.getReference().length() - allele.length()` and htsjdk's `length()` is 0 for
//! a symbolic allele, so every emitted `<NON_REF>` records a "deletion" over the whole reference
//! and one base past it. A spanning deletion at the next base is then not spurious, and
//! HaplotypeCaller keeps it with an MLE count of 0 (NA12878 30x chr20:593123, `T *,A,TA,<NON_REF>`).
//! Counting `<NON_REF>` as nine bases dropped the `*` there.

use gatk_engine::allele_frequency_calculator::{AlleleFrequencyCalculator, Priors};
use gatk_tools::genotyping_engine::{Configuration, GenotypingEngine, SubsetMethod};
use htsjdk_vcf::allele::Allele;
use htsjdk_vcf::variant::{Genotype, VariantContext};

fn allele(bases: &str, reference: bool) -> Allele {
    Allele::create(bases.as_bytes(), reference).expect("an allele")
}

fn site(start: i64, alleles: Vec<Allele>, pls: &[i32]) -> VariantContext {
    let mut vc = VariantContext::new("chr20", start, alleles.clone());
    let mut genotype = Genotype::new("s", vec![alleles[0].clone(), alleles[0].clone()]);
    genotype.pl = Some(pls.to_vec());
    vc.genotypes = vec![genotype].into();
    vc
}

#[test]
fn non_ref_covers_the_next_base_so_its_spanning_deletion_is_kept() {
    // `HaplotypeCallerGenotypingEngine` in GVCF mode: calling at -0.0 and every allele kept.
    let mut engine = GenotypingEngine::new(
        Configuration {
            standard_confidence_for_calling: -0.0,
            max_alternate_alleles: 6,
            sample_ploidy: 2,
            annotate_number_of_alleles_discovered: false,
            emit_all_active_sites: false,
            allele_specific: false,
            emit_all_confident_sites: false,
            annotate_all_sites_with_pls: false,
            force_keep_all_alleles: true,
            force_keep_non_ref: true,
            assignment_method: SubsetMethod::UsePlsToAssign,
        },
        AlleleFrequencyCalculator::make_calculator(&Priors::default()),
    );
    let non_ref = || allele("<NON_REF>", false);
    // A one-base reference: only `<NON_REF>`'s length of 0 makes this record a deletion.
    let het = site(
        100,
        vec![allele("G", true), allele("A", false), non_ref()],
        &[300, 0, 400, 400, 500, 900],
    );
    engine
        .calculate_genotypes(&het)
        .expect("a call")
        .expect("a het is emitted");
    let next = site(
        101,
        vec![
            allele("T", true),
            allele("*", false),
            allele("A", false),
            non_ref(),
        ],
        &[300, 330, 900, 0, 500, 400, 400, 900, 500, 900],
    );
    let call = engine
        .calculate_genotypes(&next)
        .expect("a call")
        .expect("a het is emitted");
    let alts: Vec<String> = call.alleles[1..]
        .iter()
        .map(Allele::display_string)
        .collect();
    assert_eq!(alts, ["*", "A", "<NON_REF>"]);
}
