//! Tautomer normalisation through the public interface: SMILES in, counts out.

mod lotus_groups;

use biosynfoni_rs::{
    Molecule, OverlapAllowance, SubstructureSet, TautomerNormalisation, fingerprint,
};
use lotus_groups::{GROUPS, Member};

const ON: TautomerNormalisation = TautomerNormalisation::Canonical;
const OFF: TautomerNormalisation = TautomerNormalisation::Off;

fn default_set() -> &'static SubstructureSet {
    SubstructureSet::default_version()
}

fn fp(smiles: &str, normalisation: TautomerNormalisation) -> Vec<usize> {
    let molecule =
        Molecule::parse(smiles, normalisation).unwrap_or_else(|e| panic!("{smiles}: {e}"));
    default_set().fingerprint(&molecule)
}

fn key_count(smiles: &str, normalisation: TautomerNormalisation, key: &str) -> usize {
    let position = default_set()
        .keys()
        .iter()
        .position(|k| k.id() == key)
        .unwrap_or_else(|| panic!("no key {key}"));
    fp(smiles, normalisation)[position]
}

/// Counts as sparse `(position, count)` pairs.
type Counts = &'static [(usize, usize)];

/// The Fingerprint of `sparse` counts; every other position is 0.
fn dense(sparse: &[(usize, usize)]) -> Vec<usize> {
    let mut counts = vec![0; 39];
    for &(position, count) in sparse {
        counts[position] = count;
    }
    counts
}

/// Number of matches of one SMARTS in the prepared molecule.
fn matches(smiles: &str, normalisation: TautomerNormalisation, smarts: &str) -> usize {
    let set = SubstructureSet::from_keys([("probe", smarts)]).unwrap();
    let molecule = Molecule::parse(smiles, normalisation).unwrap();
    set.fingerprint(&molecule)[0]
}

/// (amide form, imidic acid form, Fingerprint of the amide as sparse counts) written
/// differently, from the issue's textbook pairs. The counts are those of the reference
/// implementation, which reads the amide as written.
const AMIDE_IMIDIC_PAIRS: &[(&str, &str, Counts)] = &[
    ("CC(N)=O", "CC(=N)O", &[(17, 1), (19, 1), (20, 1), (27, 1)]),
    ("CC(=O)NC", "CC(O)=NC", &[(17, 1), (19, 1), (20, 2)]),
    (
        "NCC(=O)NCC(=O)O",
        "NCC(O)=NCC(=O)O",
        &[(3, 2), (17, 3), (19, 2), (27, 1)],
    ),
    (
        "CC(N)C(=O)NC(C)C(=O)O",
        "CC(N)C(O)=NC(C)C(=O)O",
        &[(3, 2), (17, 3), (18, 2), (19, 4), (20, 2), (27, 1)],
    ),
    (
        "NC(Cc1ccccc1)C(=O)NCC(=O)O",
        "NC(Cc1ccccc1)C(O)=NCC(=O)O",
        &[
            (3, 2),
            (10, 1),
            (13, 1),
            (14, 1),
            (15, 1),
            (16, 3),
            (17, 3),
            (19, 10),
            (27, 1),
            (34, 1),
        ],
    ),
    ("O=C1CCCN1", "OC1=NCCC1", &[(12, 1), (17, 1), (19, 3)]),
    (
        "CC(=O)NCCc1ccccc1",
        "CC(O)=NCCc1ccccc1",
        &[
            (10, 1),
            (14, 1),
            (15, 1),
            (16, 3),
            (17, 1),
            (19, 9),
            (20, 1),
            (34, 1),
        ],
    ),
    ("COC(N)=O", "COC(=N)O", &[(20, 1), (27, 1)]),
    ("COC(=O)NC", "COC(O)=NC", &[(20, 2)]),
    (
        "CC(NC=O)C(=O)O",
        "CC(N=CO)C(=O)O",
        &[(3, 1), (17, 2), (18, 1), (19, 2), (20, 1)],
    ),
    ("O=CNCC(=O)O", "OC=NCC(=O)O", &[(3, 1), (17, 2), (19, 1)]),
    (
        "CC(C)(C)C(N)C(=O)NC",
        "CC(C)(C)C(N)C(O)=NC",
        &[(16, 3), (17, 1), (18, 6), (19, 5), (20, 4), (27, 1)],
    ),
    // The imidic acid's nitrogen becomes a donor once it takes the hydrogen: the
    // region grows to the second carbonyl.
    (
        "CC(=O)NC(C)=O",
        "CC(O)=NC(C)=O",
        &[(17, 2), (19, 2), (20, 2)],
    ),
    ("NC(=O)NC", "N=C(O)NC", &[(20, 1), (27, 1)]),
    ("NC(=O)NC", "NC(O)=NC", &[(20, 1), (27, 1)]),
    // Explicit hydrogens are folded before normalisation.
    (
        "[H]N([H])C(C)=O",
        "[H]OC(C)=N[H]",
        &[(17, 1), (19, 1), (20, 1), (27, 1)],
    ),
];

#[test]
fn amide_and_imidic_acid_forms_share_one_fingerprint_without_any_option() {
    for &(amide, imidic, counts) in AMIDE_IMIDIC_PAIRS {
        let want = dense(counts);
        assert_eq!(fingerprint(imidic).unwrap(), want, "{imidic}");
        // The amide is the canonical tautomer, so it is unchanged by normalisation.
        assert_eq!(fingerprint(amide).unwrap(), want, "{amide}");
        assert_eq!(fp(amide, OFF), want, "{amide} off");
    }
}

/// (canonical form, other tautomer) for the 1,3 shifts of #22; RDKit's canonical tautomer of both is
/// the first form.
const KETO_ENOL_PAIRS: &[(&str, &str)] = &[
    ("CC(C)=O", "CC(O)=C"),
    ("O=C1CCCCC1", "OC1=CCCCC1"),
    ("CC(=O)CC(C)=O", "CC(O)=CC(C)=O"),
    ("CC(=O)CC(C)=O", "CC(=O)C=C(C)O"),
    ("CC(=O)C", "C=C(C)O"),
    ("CC(=O)OC", "C=C(O)OC"),
    ("CC(=O)N(C)C", "C=C(O)N(C)C"),
    ("CC(=O)NC", "C=C(O)NC"),
    ("CC(=O)Cc1ccccc1", "CC(O)=Cc1ccccc1"),
];

const IMINE_ENAMINE_PAIRS: &[(&str, &str)] = &[
    ("CC=NC", "C=CNC"),
    ("CC(C)=NC", "CC(=C)NC"),
    ("CC=N", "C=CN"),
];

/// Cyclic enamines stay (RDKit's `special imine f` needs an acyclic C=C).
const ENAMINE_STAYS: &[&str] = &["C1CCC(NC)=CC1"];

const THIOAMIDE_PAIRS: &[(&str, &str)] = &[
    ("CC(N)=S", "CC(=N)S"),
    ("CC(=S)NC", "CC(S)=NC"),
    ("CC(C)=S", "CC(S)=C"),
    ("S=C1CCCN1", "SC1=NCCC1"),
];

/// Aromatic lactam / lactim pairs (RDKit rows 9, 10, covered by the Kekulé form of row 11), with
/// the canonical lactam first.
const LACTAM_LACTIM_PAIRS: &[(&str, &str)] = &[
    ("O=c1cccc[nH]1", "Oc1ccccn1"),
    ("O=c1cc[nH]c(=O)[nH]1", "Oc1ccnc(O)n1"),
    ("O=c1cc[nH]c(=O)[nH]1", "O=c1cc[nH]c(O)n1"),
    ("Nc1nc(=O)c2[nH]cnc2[nH]1", "Nc1nc2[nH]cnc2c(=O)[nH]1"),
    ("Nc1nc(=O)c2[nH]cnc2[nH]1", "Nc1nc2[nH]cnc2c(O)n1"),
    ("Cc1ccccn1", "C=C1C=CC=CN1"),
    ("CN1C=CC(=O)C=C1", "CN1C=CC(=O)C=C1"),
];

#[test]
fn aromatic_lactam_and_lactim_forms_share_one_fingerprint() {
    for &(canonical, other) in LACTAM_LACTIM_PAIRS {
        let want = fp(canonical, OFF);
        assert_eq!(fp(canonical, ON), want, "{canonical}");
        assert_eq!(fp(other, ON), want, "{other}");
    }
    assert_eq!(key_count("Oc1ccccn1", OFF, "o_hydroxyl_1"), 1);
    assert_eq!(key_count("Oc1ccnc(O)n1", ON, "o_hydroxyl_1"), 0);
}

#[test]
fn keto_enol_imine_enamine_and_thioamide_forms_share_one_fingerprint() {
    for &(canonical, other) in KETO_ENOL_PAIRS
        .iter()
        .chain(IMINE_ENAMINE_PAIRS)
        .chain(THIOAMIDE_PAIRS)
    {
        let want = fp(canonical, OFF);
        assert_eq!(fp(canonical, ON), want, "{canonical} is already canonical");
        assert_eq!(fp(other, ON), want, "{other}");
    }
}

#[test]
fn rdkit_keeps_enamines_the_table_does_not_move() {
    for smiles in ENAMINE_STAYS {
        assert_eq!(fp(smiles, ON), fp(smiles, OFF), "{smiles}");
    }
    // Dehydroamino acids become N-acylimines, as in RDKit.
    assert_eq!(
        fp("CC(=O)NC(=CC)C(=O)OC", ON),
        fp("CCC(=NC(C)=O)C(=O)OC", OFF)
    );
}

#[test]
fn the_canonical_form_of_a_1_3_shift_is_observable_through_custom_keys() {
    // Ketone beats enol, imine beats enamine, thioamide beats imidothioic acid.
    assert_eq!(matches("CC(O)=C", ON, "[CX3](=O)[CH3]"), 2);
    assert_eq!(matches("CC(O)=C", OFF, "[CX3](=O)[CH3]"), 0);
    assert_eq!(matches("C=CNC", ON, "[CX3H1](=[NX2]C)[CH3]"), 1);
    assert_eq!(matches("CC(=N)S", ON, "[CX3](=S)[NX3H2]"), 1);
    // Both enol OHs of a diketone go back to carbonyls.
    assert_eq!(key_count("OC(C)=CC(O)=C", ON, "o_hydroxyl_1"), 0);
    assert_eq!(key_count("OC(C)=CC(O)=C", OFF, "o_hydroxyl_1"), 2);
}

#[test]
fn molecules_without_a_1_3_site_are_untouched() {
    for smiles in [
        "CC(C)(C)C(=O)C(C)(C)C",
        "C=CC=C",
        "CN(C)C=O",
        "CC(C)=C(C)C",
        "CN(C)C=C",
        "CCOCC",
    ] {
        assert_eq!(fp(smiles, ON), fp(smiles, OFF), "{smiles}");
    }
}

#[test]
fn a_long_polyketide_and_poly_enol_stay_bounded_and_resolve_to_the_ketone() {
    // 24 beta-diketone units: one connected region with far more than 1,000 tautomers.
    let keto = format!("C{}", "C(=O)C".repeat(24));
    let enol = format!("C{}", "C(O)=C".repeat(24));
    let ketone = dense(&[(17, 48), (18, 2), (19, 48), (20, 2)]);
    assert_eq!(fp(&keto, OFF), ketone);
    assert_eq!(fp(&keto, ON), ketone);
    assert_eq!(fp(&enol, ON), ketone);
    // Independent isolated ketones (one region each) all resolve to the ketone.
    let separate = (0..40).map(|_| "CC(=O)C").collect::<Vec<_>>().join("OCC");
    let enols = (0..40).map(|_| "CC(O)=C").collect::<Vec<_>>().join("OCC");
    assert_eq!(fp(&enols, ON), fp(&separate, OFF));
    // A mixed poly-amide / poly-enol peptide-like chain.
    let mixed = format!("N{}CC(=O)O", "CC(=O)NCC(O)=C".repeat(10));
    let reference = format!("N{}CC(=O)O", "CC(=O)NCC(=O)C".repeat(10));
    assert_eq!(fp(&mixed, ON), fp(&reference, OFF));
}

#[test]
fn normalisation_is_the_default_for_every_constructor() {
    let imidic = "CC(=N)O";
    let amide = fp("CC(N)=O", OFF);
    assert_eq!(fingerprint(imidic).unwrap(), amide);
    assert_eq!(
        imidic
            .parse::<Molecule>()
            .map(|m| default_set().fingerprint(&m))
            .unwrap(),
        amide
    );
    let parsed: biosynfoni_rs::Smiles = imidic.parse().unwrap();
    assert_eq!(
        default_set().fingerprint(&Molecule::new(parsed.clone())),
        amide
    );
    assert_eq!(
        default_set().fingerprint(&Molecule::from(parsed.clone())),
        amide
    );
    assert_eq!(
        default_set().fingerprint(&Molecule::with_normalisation(parsed, ON)),
        amide
    );
}

#[test]
fn opting_out_reproduces_the_reference_counts_of_the_written_tautomer() {
    // (SMILES, key, reference count with normalisation off)
    let cases = [
        ("CC(=N)O", "o_hydroxyl_1", 1),
        ("CC(N)=O", "o_hydroxyl_1", 0),
        ("NCC(O)=NCC(=O)O", "o_hydroxyl_1", 1),
        ("NCC(O)=NCC(=O)O", "allstnd_aminos", 0),
        ("NCC(=O)NCC(=O)O", "allstnd_aminos", 2),
        ("OC1=NCCC1", "o_hydroxyl_1", 1),
        ("COC(=N)O", "o_ether_1", 1),
        ("COC(N)=O", "o_ether_1", 0),
    ];
    for (smiles, key, want) in cases {
        assert_eq!(key_count(smiles, OFF, key), want, "{smiles} {key}");
    }
    // The same inputs normalise to the amide counts.
    assert_eq!(key_count("CC(=N)O", ON, "o_hydroxyl_1"), 0);
    assert_eq!(key_count("NCC(O)=NCC(=O)O", ON, "allstnd_aminos"), 2);
    assert_eq!(key_count("COC(=N)O", ON, "o_ether_1"), 0);
}

#[test]
fn already_canonical_molecules_fingerprint_identically_in_both_modes() {
    // RDKit's canonical tautomer of each is the molecule itself; some have mobile
    // hydrogens (the enol of a ketone, the imidic acid of an amide) that score lower.
    let molecules = [
        "c1ccccc1",
        "CC(=O)CC=O",
        "C1CCCCC1",
        "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
        "CC(=O)N(C)C",
        "COC(=O)C",
        "OCC1OC(O)C(O)C(O)C1O",
        "CC(C)=CCC/C(C)=C/CO",
        "[NH3+]CC(=O)[O-]",
        "CC(=O)O",
        "[Na+].[Cl-]",
        "c1ccc2[nH]ccc2c1",
        "Oc1ccccc1",
    ];
    for smiles in molecules {
        assert_eq!(fp(smiles, ON), fp(smiles, OFF), "{smiles}");
    }
}

#[test]
fn the_canonical_tautomer_is_observable_through_custom_keys() {
    // Thioamide beats imidothioic acid; carbamate beats imidocarbonate.
    for smiles in ["CC(N)=S", "CC(=N)S"] {
        assert_eq!(matches(smiles, ON, "[CX3](=S)[NX3H2]"), 1, "{smiles}");
    }
    for smiles in ["CC(=O)NC", "CC(O)=NC"] {
        assert_eq!(matches(smiles, ON, "[CX3](=O)[NX3H1]C"), 1, "{smiles}");
    }
    assert_eq!(matches("CC(O)=NC", OFF, "[CX3](=O)[NX3H1]C"), 0);
}

#[test]
fn tied_tautomers_resolve_to_the_same_form_whatever_the_input() {
    // N-methylacetamidine: the two forms score equally; the tie-break is by canonical SMILES.
    // Both resolve to RDKit's form, `CN=C(C)N`, whose nitrogens have no `=NH`.
    assert_eq!(matches("CC(=N)NC", ON, "[NX2H1]"), 0);
    assert_eq!(matches("CC(N)=NC", ON, "[NX2H1]"), 0);
    assert_eq!(matches("CC(=N)NC", ON, "[NX3H2]"), 1);
    assert_eq!(matches("CC(N)=NC", ON, "[NX3H2]"), 1);
    assert_eq!(fp("CC(=N)NC", ON), fp("CC(N)=NC", ON));
    // A symmetric acid keeps its input hydrogen placement.
    assert_eq!(fp("CC(=O)O", ON), fp("CC(O)=O", OFF));
}

#[test]
fn atom_ids_and_coverage_refer_to_the_prepared_molecule() {
    let set = SubstructureSet::from_keys([("amide", "[NX3H2][CX3](=O)")]).unwrap();
    for (smiles, normalisation, matched) in [
        ("N=C(O)C", ON, true),
        ("NC(=O)C", ON, true),
        ("N=C(O)C", OFF, false),
    ] {
        let molecule = Molecule::parse(smiles, normalisation).unwrap();
        assert_eq!(molecule.atom_count(), 4);
        assert_eq!(molecule.smiles().nodes().len(), 4);
        let result = set.biosynfoni(&molecule, OverlapAllowance::ALL);
        let found = result.matches_for("amide").unwrap();
        if matched {
            // Heavy atoms keep their input positions: N = 0, C = 1, O = 2.
            assert_eq!(found.get(0), Some(&[0, 1, 2][..]), "{smiles}");
            assert_eq!(result.coverage(), 0.75, "{smiles}");
            let mapping = result.highlight_mapping();
            assert_eq!(mapping.atoms.keys().copied().collect::<Vec<_>>(), [0, 1, 2]);
            assert_eq!(
                mapping.bonds.keys().copied().collect::<Vec<_>>(),
                [(0, 1), (1, 2)]
            );
        } else {
            assert_eq!(found.len(), 0, "{smiles}");
            assert_eq!(result.coverage(), 0.0, "{smiles}");
        }
    }
    // Atom order of an imidic acid written with the heteroatoms first survives normalisation.
    let molecule = Molecule::parse("OC(C)=N", ON).unwrap();
    let result = set.biosynfoni(&molecule, OverlapAllowance::ALL);
    assert_eq!(
        result.matches_for("amide").unwrap().get(0),
        Some(&[3, 1, 0][..])
    );
}

#[test]
fn a_long_imidic_acid_peptide_converges_whatever_its_form() {
    // 30 amide sites: 2^30 tautomers globally, but each site is its own region.
    let amide = format!("N{}CC(=O)O", "CC(=O)N".repeat(29));
    let imidic = format!("N{}CC(=O)O", "CC(O)=N".repeat(29));
    let mixed = format!(
        "N{}CC(=O)O",
        (0..29)
            .map(|i| if i % 3 == 0 { "CC(O)=N" } else { "CC(=O)N" })
            .collect::<String>()
    );
    let want = fp(&amide, OFF);
    assert_eq!(fp(&imidic, ON), want);
    assert_eq!(fp(&mixed, ON), want);
    assert_eq!(
        fp(&imidic, OFF)[30],
        29,
        "o_hydroxyl_1 counts every imidic OH off"
    );
}

#[test]
fn enumeration_caps_return_a_deterministic_best_tautomer() {
    // A chain of 16 acylureas is one connected region with far more than 1,000 tautomers.
    let chain = format!("N{}", "C(=O)N".repeat(16));
    let first = fp(&chain, ON);
    assert_eq!(fp(&chain, ON), first);
    let batch = vec![chain.clone(); 8];
    let one_thread = rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build()
        .unwrap();
    let many_threads = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .unwrap();
    for pool in [&one_thread, &many_threads] {
        let results =
            pool.install(|| default_set().fingerprints(&batch, OverlapAllowance::ALL, ON));
        for result in results {
            assert_eq!(result.unwrap(), first);
        }
    }
}

#[test]
fn batch_functions_take_the_normalisation_option() {
    let smiles = ["CC(=N)O", "not a smiles", "CC(N)=O"];
    let on = default_set().fingerprints(&smiles, OverlapAllowance::ALL, ON);
    let off = default_set().fingerprints(&smiles, OverlapAllowance::ALL, OFF);
    let hydroxyls = default_set()
        .keys()
        .iter()
        .position(|k| k.id() == "o_hydroxyl_1")
        .unwrap();
    let amide = dense(&[(17, 1), (19, 1), (20, 1), (27, 1)]);
    assert_eq!(on[0].as_ref().unwrap(), &amide);
    assert_eq!(on[2].as_ref().unwrap(), &amide);
    assert_eq!(off[0].as_ref().unwrap()[hydroxyls], 1);
    assert_eq!(off[2].as_ref().unwrap(), &amide);
    assert!(on[1].is_err() && off[1].is_err());

    let on = default_set().fingerprints_with_coverage(&smiles, OverlapAllowance::ALL, ON);
    let off = default_set().fingerprints_with_coverage(&smiles, OverlapAllowance::ALL, OFF);
    let (amide_counts, amide_coverage) = off[2].as_ref().unwrap();
    assert_eq!(amide_counts, &amide);
    assert_eq!(on[0].as_ref().unwrap(), &(amide.clone(), *amide_coverage));
    assert_eq!(on[2].as_ref().unwrap(), &(amide, *amide_coverage));
    assert_ne!(off[0].as_ref().unwrap(), off[2].as_ref().unwrap());
}

#[test]
fn named_lotus_groups_give_the_reference_fingerprints_off_and_one_fingerprint_on() {
    for group in GROUPS {
        let reference: Vec<_> = group.members.iter().map(|m| dense(m.reference)).collect();
        for (member, want) in group.members.iter().zip(&reference) {
            assert_eq!(&fp(member.smiles, OFF), want, "{} off", member.inchikey);
        }
        // The members really differ without normalisation ...
        assert!(reference.windows(2).any(|w| w[0] != w[1]), "{}", group.name);
        // ... and agree with it, on the amide-form Fingerprint.
        let amide_form = dense(lotus_groups::normalised(group.name));
        for member in group.members {
            assert_eq!(fp(member.smiles, ON), amide_form, "{} on", member.inchikey);
        }
    }
}

// ---- Ticket #23: 1,5 and longer shifts, heteroaromatic NH migration ----------

/// (form A, form B, RDKit's canonical tautomer of both): shifts through aromatic ring
/// systems and over five atoms and more, with RDKit 2026.09.3 `Canonicalize` as reference.
const AROMATIC_PAIRS: &[(&str, &str, &str)] = &[
    // 4-pyridone / 4-hydroxypyridine, in plain and Kekulé form
    ("O=c1cc[nH]cc1", "Oc1ccncc1", "O=c1cc[nH]cc1"),
    ("O=C1C=CNC=C1", "OC1=CC=NC=C1", "O=c1cc[nH]cc1"),
    (
        "CC1=CC(=O)C=C(C)N1",
        "Cc1cc(O)cc(C)n1",
        "Cc1cc(=O)cc(C)[nH]1",
    ),
    // 4-quinolone / 4-hydroxyquinoline
    (
        "Cc1cc(O)c2c(n1)cccc2",
        "Cc1cc(=O)c2ccccc2[nH]1",
        "Cc1cc(=O)c2ccccc2[nH]1",
    ),
    // a hydroxypyridone: the 2-pyridone lactam wins over both hydroxypyridines
    ("O=C1C=C(O)C=CN1", "Oc1ccnc(O)c1", "O=c1cc(O)cc[nH]1"),
    // enol-imine / keto-enamine, a 1,5 shift through a benzene ring
    ("Oc1ccccc1C=NC", "O=C1C=CC=CC1=CNC", "CN=Cc1ccccc1O"),
    (
        "Oc1ccc2ccccc2c1C=NC",
        "O=C1C=Cc2ccccc2C1=CNC",
        "CN=Cc1c(O)ccc2ccccc12",
    ),
    // phenol / cyclohexadienone, a 1,5 keto/enol shift
    ("Oc1ccccc1", "O=C1C=CCC=C1", "Oc1ccccc1"),
    // 1,7 and 1,9 shifts through a conjugated chain
    (
        "Oc1ccc(C=CC=O)cc1",
        "O=C1C=CC(=CC=CO)C=C1",
        "O=CC=Cc1ccc(O)cc1",
    ),
    // a benzophenone: the ortho hydroxyl stays, the quinoid enol does not
    (
        "Nc1ccc(cc1)C(=O)c1ccccc1O",
        "OC1=CC=CC=C1C(=O)C2=CC=C(N)C=C2",
        "Nc1ccc(C(=O)c2ccccc2O)cc1",
    ),
    // coumarin
    (
        "Oc1ccc2c(c1)oc(=O)cc2",
        "O=C1C=Cc2ccc(O)cc2O1",
        "O=c1ccc2ccc(O)cc2o1",
    ),
    // hypoxanthine and its lactim, 7H and 9H purines, benzimidazole NH
    (
        "O=c1[nH]cnc2[nH]cnc12",
        "Oc1ncnc2[nH]cnc12",
        "O=c1[nH]cnc2[nH]cnc12",
    ),
    ("c1ncc2[nH]cnc2n1", "c1ncc2nc[nH]c2n1", "c1ncc2[nH]cnc2n1"),
    (
        "Cn1cnc2[nH]cnc2c1=O",
        "Cn1cnc2nc[nH]c2c1=O",
        "Cn1cnc2[nH]cnc2c1=O",
    ),
    (
        "Cc1nc2ccccc2[nH]1",
        "Cc1[nH]c2ccccc2n1",
        "Cc1nc2ccccc2[nH]1",
    ),
    ("c1ccc2[nH]cnc2c1", "c1ccc2nc[nH]c2c1", "c1ccc2[nH]cnc2c1"),
    ("c1c[nH]nc1", "c1cn[nH]c1", "c1cn[nH]c1"),
    // furanone: RDKit rows 19 and 20
    (
        "CC1(C)OC(=O)CC1=O",
        "CC1(C)OC(O)=CC1=O",
        "CC1(C)OC(=O)CC1=O",
    ),
    // a naphthotriol and its quinone-enol
    (
        "Oc1c(C)c(O)c2ccccc2c1O",
        "Cc1c(O)c(O)c2ccccc2c1O",
        "Cc1c(O)c(O)c2ccccc2c1O",
    ),
];

#[test]
fn aromatic_and_longer_shift_forms_share_the_fingerprint_of_rdkits_canonical_tautomer() {
    for &(a, b, canonical) in AROMATIC_PAIRS {
        let want = fp(canonical, OFF);
        assert_eq!(fp(a, ON), want, "{a}");
        assert_eq!(fp(b, ON), want, "{b}");
    }
}

#[test]
fn a_shift_changes_the_keys_that_read_the_tautomer() {
    // 4-pyridone is the canonical tautomer: the hydroxypyridine loses its hydroxyl.
    assert_eq!(key_count("Oc1ccncc1", OFF, "o_hydroxyl_1"), 1);
    assert_eq!(key_count("Oc1ccncc1", ON, "o_hydroxyl_1"), 0);
    // The keto-enamine of a Schiff base is a phenol-imine: its carbonyl turns into the hydroxyl.
    assert_eq!(key_count("O=C1C=CC=CC1=CNC", OFF, "o_hydroxyl_1"), 0);
    assert_eq!(key_count("O=C1C=CC=CC1=CNC", ON, "o_hydroxyl_1"), 1);
    // A phenol is aromatic after the shift: aromatic SMARTS see it.
    assert_eq!(matches("O=C1C=CCC=C1", OFF, "c1ccccc1"), 0);
    assert_eq!(matches("O=C1C=CCC=C1", ON, "c1ccccc1"), 1);
    assert_eq!(matches("O=C1C=CCC=C1", ON, "[OX2H]c"), 1);
    // The ring of the 4-pyridone is perceived aromatic, with its NH.
    assert_eq!(matches("Oc1ccncc1", ON, "[nH]1cc[c;$(c=O)]cc1"), 1);
}

#[test]
fn the_kekule_structure_of_the_input_does_not_change_the_result() {
    // One molecule, written with different atom orders and Kekulé structures.
    let forms = [
        "Oc1ccccc1C=NC",
        "CN=Cc1ccccc1O",
        "c1ccc(O)c(C=NC)c1",
        "C1=CC=C(O)C(C=NC)=C1",
        "C1=CC(=CNC)C(=O)C=C1",
        "N(C)=Cc1ccccc1O",
        "O=C1C=CC=CC1=CNC",
        "CNC=C1C(=O)C=CC=C1",
    ];
    let want = fp("CN=Cc1ccccc1O", OFF);
    for form in forms {
        assert_eq!(fp(form, ON), want, "{form}");
    }
    // The same for a fused ring system, which has several Kekulé structures.
    let forms = [
        "Cc1cc(O)c2ccccc2n1",
        "Cc1nc2ccccc2c(O)c1",
        "CC1=NC2=CC=CC=C2C(O)=C1",
        "CC1=CC(=O)C2=CC=CC=C2N1",
        "O=c1cc(C)[nH]c2ccccc12",
    ];
    let want = fp("Cc1cc(=O)c2ccccc2[nH]1", OFF);
    for form in forms {
        assert_eq!(fp(form, ON), want, "{form}");
    }
}

#[test]
fn tied_azole_nh_tautomers_resolve_to_one_form_whatever_the_input() {
    // The NH of an azole can sit on either nitrogen at equal score; RDKit breaks the tie by its
    // own canonical SMILES, which is not reproduced: it keeps the NH away from the substituted
    // carbon (probe count 0), the tie-break here puts it next to it (probe count 1). Pinned is
    // that both inputs resolve to this crate's form.
    let pairs = [
        ("Cc1c[nH]cn1", "Cc1cnc[nH]1", "[nH]c[CH3]"),
        ("Cc1cc[nH]n1", "Cc1ccn[nH]1", "[nH]c[CH3]"),
        ("Nc1ccnc(O)n1", "Nc1cc[nH]c(=O)n1", "[nH]c[NH2]"),
    ];
    for (a, b, probe) in pairs {
        assert_eq!(matches(a, ON, probe), 1, "{a}");
        assert_eq!(matches(b, ON, probe), 1, "{b}");
        assert_eq!(fp(a, ON), fp(b, ON), "{a} {b}");
    }
}

#[test]
fn already_canonical_molecules_with_aromatic_systems_are_unchanged() {
    // RDKit's canonical tautomer of each is the molecule itself; the phenol, the enone and the
    // aldehyde have mobile hydrogens that score lower.
    let molecules = [
        "O=C1C=CC(=O)C=C1",
        "c1ccc2ncccc2c1",
        "Cn1c(=O)c2c(ncn2C)n(C)c1=O",
        "COc1ccccc1C=NC",
        "COC(=O)C=CC(C)=O",
        "Cc1ccc(O)cc1",
        "c1ccc2c(c1)[nH]c1ccccc12",
        "CC(C)=CCOc1cc(C)ccc1C=O",
    ];
    for smiles in molecules {
        assert_eq!(fp(smiles, ON), fp(smiles, OFF), "{smiles}");
    }
}

/// LOTUS 2D-connectivity groups (260413 frozen metadata) whose members differ only in a
/// tautomer shift through an aromatic ring or over more than three atoms. `reference` is the
/// Fingerprint of biosynfoni-rs 0.3.1 (normalisation off); `canonical` is the Fingerprint of
/// RDKit's canonical tautomer of every member, which coincide.
struct AromaticGroup {
    name: &'static str,
    key: &'static str,
    members: &'static [Member],
    canonical: &'static [(usize, usize)],
}
const AROMATIC_GROUPS: &[AromaticGroup] = &[
    AromaticGroup {
        name: "HAYMZCLIRZJDNO",
        key: "o_hydroxyl_1",
        members: &[
            Member {
                inchikey: "HAYMZCLIRZJDNO-RMKNXTFCSA-N",
                smiles: r#"C/N=c1/ncn(C)c2c1nc(O)n2C"#,
                reference: &[(19, 2), (20, 3), (30, 1)],
            },
            Member {
                inchikey: "HAYMZCLIRZJDNO-UHFFFAOYSA-N",
                smiles: r#"CN=C1C2=C(N(C=N1)C)N(C(=O)N2)C"#,
                reference: &[(19, 2), (20, 3)],
            },
        ],
        canonical: &[(19, 2), (20, 3)],
    },
    AromaticGroup {
        name: "YHIPILPTUVMWQT",
        key: "o_hydroxyl_1",
        members: &[
            Member {
                inchikey: "YHIPILPTUVMWQT-UHFFFAOYSA-N",
                smiles: r#"C1=CC=C(C=C1)CC2=C3N=C(C(=O)N3C=C(N2)C4=CC=C(C=C4)O)CC5=CC=C(C=C5)O"#,
                reference: &[
                    (10, 3),
                    (13, 1),
                    (14, 1),
                    (15, 3),
                    (16, 9),
                    (17, 5),
                    (19, 26),
                    (30, 2),
                    (34, 3),
                ],
            },
            Member {
                inchikey: "YHIPILPTUVMWQT-UHFFFAOYSA-N",
                smiles: r#"OC=1C=CC(=CC1)C=2N=C(C3=NC(=C(O)N3C2)CC4=CC=C(O)C=C4)CC=5C=CC=CC5"#,
                reference: &[
                    (10, 3),
                    (13, 1),
                    (14, 1),
                    (15, 3),
                    (16, 9),
                    (17, 5),
                    (19, 26),
                    (30, 3),
                    (34, 3),
                ],
            },
        ],
        canonical: &[
            (10, 3),
            (13, 1),
            (14, 1),
            (15, 3),
            (16, 9),
            (17, 5),
            (19, 26),
            (30, 3),
            (34, 3),
        ],
    },
    AromaticGroup {
        name: "CFXXFGCOVLKQAW",
        key: "o_hydroxyl_1",
        members: &[
            Member {
                inchikey: "CFXXFGCOVLKQAW-FOBKFMRFSA-N",
                smiles: r#"CC[C@@H](C)C[C@@H](C)/C=C(C)/C=C/C=C/C(=O)c1c(O)ncc([C@]2(O)CC[C@@H](O)CC2)c1O"#,
                reference: &[
                    (11, 1),
                    (15, 1),
                    (16, 15),
                    (17, 10),
                    (18, 7),
                    (19, 26),
                    (20, 4),
                    (30, 4),
                    (34, 1),
                ],
            },
            Member {
                inchikey: "CFXXFGCOVLKQAW-YLTONLMQSA-N",
                smiles: r#"CC[C@@H](C)C[C@@H](C)/C=C(C)/C=C/C=C/C(=O)c1c(O)ncc([C@]2(O)CC[C@H](O)CC2)c1O"#,
                reference: &[
                    (11, 1),
                    (15, 1),
                    (16, 15),
                    (17, 10),
                    (18, 7),
                    (19, 26),
                    (20, 4),
                    (30, 4),
                    (34, 1),
                ],
            },
            Member {
                inchikey: "CFXXFGCOVLKQAW-ZUOACUPQSA-N",
                smiles: r#"CC[C@@H](C)C[C@@H](C)/C=C(\C)/C=C/C=C/C(=O)C1=C(C(=CNC1=O)C2(CCC(CC2)O)O)O"#,
                reference: &[
                    (11, 1),
                    (15, 1),
                    (16, 15),
                    (17, 10),
                    (18, 7),
                    (19, 26),
                    (20, 4),
                    (30, 3),
                    (34, 1),
                ],
            },
        ],
        canonical: &[
            (11, 1),
            (15, 1),
            (16, 15),
            (17, 10),
            (18, 7),
            (19, 26),
            (20, 4),
            (30, 3),
            (34, 1),
        ],
    },
    AromaticGroup {
        name: "BZONSJUONOFNNP",
        key: "o_hydroxyl_1",
        members: &[
            Member {
                inchikey: "BZONSJUONOFNNP-MHSJTTIKSA-N",
                smiles: r#"C/C=C/C=C/C1=CC2=CC3=C(C(=C2C(=O)N1)O)[C@@]4(CC3)C(=O)C5=C(C6=C(C(=C5C4=O)O)C(=O)C(=CC6=O)OC)O"#,
                reference: &[
                    (10, 1),
                    (11, 1),
                    (16, 48),
                    (17, 17),
                    (18, 1),
                    (19, 33),
                    (20, 2),
                    (29, 1),
                    (30, 3),
                    (33, 2),
                    (34, 3),
                    (37, 2),
                    (38, 1),
                ],
            },
            Member {
                inchikey: "BZONSJUONOFNNP-VNKDHWASSA-N",
                smiles: r#"C/C=C/C=C/c1cc2cc3c(c(O)c2c(O)n1)C1(CC3)C(=O)c2c(O)c3c(c(O)c2C1=O)C(=O)C(OC)=CC3=O"#,
                reference: &[
                    (10, 1),
                    (11, 1),
                    (16, 48),
                    (17, 17),
                    (18, 1),
                    (19, 33),
                    (20, 2),
                    (29, 1),
                    (30, 4),
                    (33, 2),
                    (34, 3),
                    (37, 2),
                    (38, 1),
                ],
            },
        ],
        canonical: &[
            (10, 1),
            (11, 1),
            (16, 48),
            (17, 17),
            (18, 1),
            (19, 33),
            (20, 2),
            (29, 1),
            (30, 3),
            (33, 2),
            (34, 3),
            (37, 2),
            (38, 1),
        ],
    },
    AromaticGroup {
        name: "BFIFMYVVBKSDFE",
        key: "o_ether_1",
        members: &[
            Member {
                inchikey: "BFIFMYVVBKSDFE-KNMPCJSWSA-N",
                smiles: r#"C[C@H]1C[C@@H]([C@@H]([C@@H]2[C@@H]1[C@]3([C@@H](C=C2)/C(=C\C[C@@H](/C(=C\[C@@H]4C=C([C@@H](C[C@@]45C(=O)C(=C3O)C(=O)O5)C)CO)/C)O[C@H]6C[C@]([C@H]([C@H](O6)C)NC(=O)OC)(C)N)/C)C)O[C@H]7C[C@H]([C@H]([C@@H](O7)C)O)O[C@H]8C[C@H]([C@H]([C@@H](O8)C)O[C@@H]9C[C@H]([C@H]([C@@H](O9)C)OC)O)O)C"#,
                reference: &[
                    (16, 60),
                    (17, 42),
                    (18, 19),
                    (19, 57),
                    (20, 13),
                    (27, 1),
                    (29, 5),
                    (30, 5),
                    (34, 3),
                    (38, 1),
                ],
            },
            Member {
                inchikey: "BFIFMYVVBKSDFE-SDIMVUDMSA-N",
                smiles: r#"COC(O)=N[C@@H]1[C@H](C)O[C@@H](OC2C/C=C(/C)[C@H]3C=C[C@@H]4[C@H]([C@H](C)C[C@@H](C)[C@H]4O[C@@H]4C[C@@H](O[C@@H]5C[C@@H](O)[C@@H](O[C@@H]6C[C@@H](O)[C@@H](OC)[C@H](C)O6)[C@H](C)O5)[C@@H](O)[C@H](C)O4)[C@@]3(C)/C(O)=C3/C(=O)OC4(C[C@H](C)C(CO)=C[C@H]4/C=C/2C)C3=O)C[C@@]1(C)N"#,
                reference: &[
                    (16, 60),
                    (17, 42),
                    (18, 19),
                    (19, 57),
                    (20, 13),
                    (27, 1),
                    (29, 6),
                    (30, 5),
                    (34, 3),
                    (38, 1),
                ],
            },
        ],
        canonical: &[
            (16, 60),
            (17, 42),
            (18, 19),
            (19, 57),
            (20, 13),
            (27, 1),
            (29, 5),
            (30, 4),
            (34, 3),
            (38, 1),
        ],
    },
];

#[test]
fn lotus_groups_with_aromatic_shifts_give_one_fingerprint_on_and_rdkits_canonical_counts() {
    for group in AROMATIC_GROUPS {
        let reference: Vec<_> = group.members.iter().map(|m| dense(m.reference)).collect();
        for (member, want) in group.members.iter().zip(&reference) {
            assert_eq!(&fp(member.smiles, OFF), want, "{} off", member.inchikey);
        }
        assert!(reference.windows(2).any(|w| w[0] != w[1]), "{}", group.name);
        let want = dense(group.canonical);
        for member in group.members {
            assert_eq!(fp(member.smiles, ON), want, "{} on", member.inchikey);
        }
        // The key the group is listed under is the one that differed.
        let position = default_set()
            .keys()
            .iter()
            .position(|k| k.id() == group.key)
            .unwrap();
        assert!(
            reference
                .windows(2)
                .any(|w| w[0][position] != w[1][position]),
            "{}",
            group.name
        );
    }
}

// ---- Ticket #24: forms that regions and caps must not tell apart -------------

/// Forms of one LOTUS molecule (same InChIKey first block) that a search over regions and caps
/// handles differently once it starts from different forms: porphyrin and chlorin macrocycles
/// whose enumeration hits the caps, and macrocyclic peptides written as amides or imidic acids.
/// The counts are the Fingerprint of the one canonical form, pinned from this crate's output
/// because RDKit reaches its own caps on these molecules.
const FORMS: &[(&str, Counts, &[&str])] = &[
    (
        "KSFOVUSSGSKXFI",
        &[(12, 4), (16, 28), (17, 4), (18, 9), (19, 34), (20, 5)],
        &[
            r#"CC1=C(C2=CC3=NC(=CC4=C(C(=C(N4)C=C5C(=C(C(=N5)C=C1N2)C=C)C)C=C)C)C(=C3CCC(=O)O)C)CCC(=O)O"#,
            r#"CC1=C(C2=CC3=C(C(=C(N3)C=C4C(=C(C(=N4)C=C5C(=C(C(=N5)C=C1N2)C)CCC(=O)O)CCC(=O)O)C)C=C)C)C=C"#,
        ],
    ),
    (
        "NSFSLUUZQIAOOX",
        &[
            (12, 4),
            (16, 35),
            (17, 6),
            (18, 10),
            (19, 35),
            (20, 7),
            (33, 1),
        ],
        &[
            r#"C=Cc1c(C)c2cc3nc(c4c5[nH]c(cc6nc(cc1[nH]2)C(C)=C6CC)c(C)c5C(=O)[C@@H]4C(=O)OC)[C@@H](CCC(=O)O)[C@@H]3C"#,
            r#"CCC1=C2C=C3C(=C4C(=O)[C@@H](C(=C5[C@H]([C@@H](C(=N5)C=C6C(=C(C(=CC(=C1C)N2)N6)C=C)C)C)CCC(=O)O)C4=N3)C(=O)OC)C"#,
        ],
    ),
    (
        "DEEOVDONDDERBX",
        &[
            (3, 12),
            (9, 1),
            (10, 2),
            (12, 2),
            (13, 1),
            (14, 1),
            (15, 1),
            (16, 12),
            (17, 25),
            (18, 9),
            (19, 68),
            (20, 7),
            (27, 4),
            (30, 1),
            (34, 2),
        ],
        &[
            r#"C[C@H]1[C@@H]2C(=O)N[C@H](C(=O)N[C@H](C(=O)N[C@H]3CSC[C@H](C(=O)N[C@@H](CS1)C(=O)NC(=C)C(=O)N[C@H](C(=O)NCC(=O)N4CCC[C@H]4C(=O)N[C@H](C(=O)N2)CC(C)C)CC5=CC=CC=C5)NC(=O)[C@@H](NC(=O)[C@@H](NC(=O)[C@H](CS[C@H]([C@@H](NC(=O)[C@@H](NC(=O)CNC(=O)[C@@H](NC3=O)CC(=O)O)CC(=O)N)C(=O)N[C@@H](CCCCN)C(=O)O)C)N)C(C)C)CCC(=O)N)CO)CC6=CNC7=CC=CC=C76"#,
            r#"C[C@H]1[C@H]2C(=N[C@H](C(=N[C@@H](C(=N[C@@H]3CSC[C@H](C(=N[C@@H](CS1)C(=NC(=C)C(=N[C@@H](C(=NCC(=O)N4CCC[C@H]4C(=N[C@@H](C(=N2)O)CC(C)C)O)O)CC5=CC=CC=C5)O)O)O)N=C([C@@H](N=C([C@@H](N=C([C@@H](CS[C@H]([C@H](N=C([C@H](N=C(CN=C([C@@H](N=C3O)CC(=O)O)O)O)CC(=N)O)O)C(=N[C@H](CCCCN)C(=O)O)O)C)N)O)C(C)C)O)CCC(=N)O)O)O)CO)O)CC6=CNC7=CC=CC=C76)O"#,
        ],
    ),
    (
        "IPZGNBNNEDCXBK",
        &[
            (3, 6),
            (10, 5),
            (14, 6),
            (15, 6),
            (16, 19),
            (17, 40),
            (18, 7),
            (19, 92),
            (20, 6),
            (24, 2),
            (27, 4),
            (30, 9),
            (34, 6),
        ],
        &[
            r#"C[C@@H]1[C@@H](C(=N[C@@H](C(=N[C@@H](C(=N[C@@H](C(=N[C@H](C(=N[C@@H](C(=N[C@H](C(=N[C@H](C(=N[C@@H](C(=N[C@H](C(=N[C@@H](C(=N[C@H](C(=NCC(=N[C@H](C(=N[C@@H](C(=N[C@H](C(=O)O1)C2=CC=C(C=C2)O)O)C)O)CC3CNC(=N)N3)O)O)C4=CC(=C(C(=C4)Cl)O)Cl)O)CO)O)C5=CC=C(C=C5)O)O)CC6CNC(=N)N6)O)CCCNC(=N)O)O)[C@H](C)O)O)C7=CC=C(C=C7)O)O)C8=CC=C(C=C8)O)O)[C@@H](C)O)O)CCCN)O)C9=CC=C(C=C9)O)O)N=C([C@H](CC(=O)O)N=C(/C=C\C=C\CCCCC(C)C)O)O"#,
            r#"CC1C(C(=O)NC(C(=O)NC(C(=O)NC(C(=O)NC(C(=O)NC(C(=O)NC(C(=O)NC(C(=O)NC(C(=O)NC(C(=O)NC(C(=O)NC(C(=O)NCC(=O)NC(C(=O)NC(C(=O)NC(C(=O)O1)C2=CC=C(C=C2)O)C)CC3CNC(=N3)N)C4=CC(=C(C(=C4)Cl)O)Cl)CO)C5=CC=C(C=C5)O)CC6CNC(=N6)N)CCCNC(=O)N)C(C)O)C7=CC=C(C=C7)O)C8=CC=C(C=C8)O)C(C)O)CCCN)C9=CC=C(C=C9)O)NC(=O)C(CC(=O)O)NC(=O)/C=C/C=C/CCCCC(C)C"#,
        ],
    ),
];

#[test]
fn forms_of_one_molecule_share_one_fingerprint_where_the_search_has_caps_or_regions() {
    for (name, counts, forms) in FORMS {
        let want = dense(counts);
        for form in *forms {
            assert_eq!(fp(form, ON), want, "{name}");
        }
    }
}

#[test]
fn an_imidic_acid_and_its_amide_normalise_to_one_molecule_next_to_a_conjugated_chain() {
    // The Asp amide can only give up its alpha hydrogen to the dienoyl chain once the
    // dienoyl amide is an imidic acid: a search that starts from each form sees different regions.
    let amide = "CC(C)CCCC=CC=CC(=O)NC(CC(=O)O)C(=O)NC";
    let imidic = "CC(C)CCCC=CC=CC(O)=NC(CC(=O)O)C(O)=NC";
    // The diene and the carbonyl end up apart in the canonical form; RDKit's own canonical
    // tautomer scores one point higher (an N-acylimine at the Asp alpha carbon), so only
    // this crate's form, which both inputs must reach, is pinned.
    let want = "CC(C)CCC=CC=CCC(NC(CC(O)=O)C(NC)=O)=O";
    for smiles in [amide, imidic] {
        let molecule = Molecule::parse(smiles, ON).unwrap();
        assert_eq!(molecule.smiles().canonicalize().render(), want, "{smiles}");
    }
}
