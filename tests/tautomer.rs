//! Tautomer normalisation through the public interface: SMILES in, counts out.

mod lotus_groups;

use biosynfoni_rs::{
    Molecule, OverlapAllowance, SubstructureSet, TautomerNormalisation, fingerprint,
};
use lotus_groups::GROUPS;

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

/// Counts as sparse `(position, count)` pairs; every other position is 0.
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

/// (amide form, imidic acid form) written differently, from the issue's textbook pairs.
const AMIDE_IMIDIC_PAIRS: &[(&str, &str)] = &[
    ("CC(N)=O", "CC(=N)O"),
    ("CC(=O)NC", "CC(O)=NC"),
    ("NCC(=O)NCC(=O)O", "NCC(O)=NCC(=O)O"),
    ("CC(N)C(=O)NC(C)C(=O)O", "CC(N)C(O)=NC(C)C(=O)O"),
    ("NC(Cc1ccccc1)C(=O)NCC(=O)O", "NC(Cc1ccccc1)C(O)=NCC(=O)O"),
    ("O=C1CCCN1", "OC1=NCCC1"),
    ("CC(=O)NCCc1ccccc1", "CC(O)=NCCc1ccccc1"),
    ("COC(N)=O", "COC(=N)O"),
    ("COC(=O)NC", "COC(O)=NC"),
    ("CC(NC=O)C(=O)O", "CC(N=CO)C(=O)O"),
    ("O=CNCC(=O)O", "OC=NCC(=O)O"),
    ("CC(C)(C)C(N)C(=O)NC", "CC(C)(C)C(N)C(O)=NC"),
    // The imidic acid's nitrogen becomes a donor once it takes the hydrogen: the
    // region grows to the second carbonyl.
    ("CC(=O)NC(C)=O", "CC(O)=NC(C)=O"),
    ("NC(=O)NC", "N=C(O)NC"),
    ("NC(=O)NC", "NC(O)=NC"),
    // Explicit hydrogens are folded before normalisation.
    ("[H]N([H])C(C)=O", "[H]OC(C)=N[H]"),
];

#[test]
fn amide_and_imidic_acid_forms_share_one_fingerprint_without_any_option() {
    for &(amide, imidic) in AMIDE_IMIDIC_PAIRS {
        let want = fingerprint(amide).unwrap();
        assert_eq!(fingerprint(imidic).unwrap(), want, "{imidic}");
        // The amide is the canonical tautomer, so it is unchanged by normalisation.
        assert_eq!(fp(amide, OFF), want, "{amide}");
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
fn a_long_polyketide_and_poly_enol_stay_bounded_and_deterministic() {
    // 24 beta-diketone units: one connected region with far more than 1,000 tautomers.
    let keto = format!("C{}", "C(=O)C".repeat(24));
    let enol = format!("C{}", "C(O)=C".repeat(24));
    let first = fp(&keto, ON);
    assert_eq!(fp(&keto, ON), first);
    assert_eq!(fp(&enol, ON), fp(&enol, ON));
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
fn molecules_without_a_mobile_hydrogen_site_fingerprint_identically_in_both_modes() {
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
    let one = matches("CC(=N)NC", ON, "[NX2H1]");
    let other = matches("CC(N)=NC", ON, "[NX2H1]");
    assert_eq!(one, other);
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
    assert_eq!(on[0].as_ref().unwrap(), on[2].as_ref().unwrap());
    assert_eq!(off[0].as_ref().unwrap()[hydroxyls], 1);
    assert_eq!(off[2].as_ref().unwrap()[hydroxyls], 0);
    assert!(on[1].is_err() && off[1].is_err());

    let on = default_set().fingerprints_with_coverage(&smiles, OverlapAllowance::ALL, ON);
    let off = default_set().fingerprints_with_coverage(&smiles, OverlapAllowance::ALL, OFF);
    assert_eq!(on[0].as_ref().unwrap(), on[2].as_ref().unwrap());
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

/// (form A, form B, RDKit's canonical tautomer of both), through the 1,5 to 1,9
/// heteroatom shifts and aromatic ring systems.
const AROMATIC_PAIRS: &[(&str, &str, &str)] = &[
    // 4-pyridone / 4-hydroxypyridine
    ("O=c1cc[nH]cc1", "Oc1ccncc1", "O=c1cc[nH]cc1"),
    ("O=C1C=CNC=C1", "OC1=CC=NC=C1", "O=c1cc[nH]cc1"),
    // 4-quinolone / 4-hydroxyquinoline
    (
        "Cc1cc(O)c2c(n1)cccc2",
        "Cc1cc(=O)c2ccccc2[nH]1",
        "Cc1cc(=O)c2ccccc2[nH]1",
    ),
    // enol-imine / keto-enamine (1,5 shift through a benzene ring)
    ("Oc1ccccc1C=NC", "O=C1C=CC=CC1=CNC", "CN=Cc1ccccc1O"),
    (
        "Oc1ccc2ccccc2c1C=NC",
        "O=C1C=Cc2ccccc2C1=CNC",
        "CN=Cc1c(O)ccc2ccccc12",
    ),
    // phenol / cyclohexadienone (1,5 keto/enol)
    ("Oc1ccccc1", "O=C1C=CCC=C1", "Oc1ccccc1"),
    // 1,7 and 1,9 shifts through a conjugated chain
    (
        "Oc1ccc(C=CC=O)cc1",
        "O=C1C=CC(=CC=CO)C=C1",
        "O=CC=Cc1ccc(O)cc1",
    ),
    // pyridone next to a hydroxyl
    ("O=C1C=C(O)C=CN1", "Oc1ccnc(O)c1", "O=c1cc(O)cc[nH]1"),
    // hydroxypurine
    (
        "O=c1[nH]cnc2[nH]cnc12",
        "Oc1ncnc2[nH]cnc12",
        "O=c1[nH]cnc2[nH]cnc12",
    ),
    // furanone: tetronic acid and its 2-enol (RDKit rows 19 and 20)
    (
        "CC1(C)OC(=O)CC1=O",
        "CC1(C)OC(O)=CC1=O",
        "CC1(C)OC(=O)CC1=O",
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
