//! The case table: every form of a molecule in `cases.toml` gives the row's canonical tautomer.

use serde::Deserialize;
use smiles_rs::Smiles;
use tautome_rs::HydrogenShifts;

#[derive(Deserialize)]
struct Table {
    case: Vec<Case>,
}

#[derive(Deserialize)]
struct Case {
    rule: String,
    name: Option<String>,
    forms: Vec<String>,
    canonical: String,
    #[serde(default)]
    compare: Compare,
    #[serde(default)]
    shifts: Shifts,
}

#[derive(Deserialize, Default, Clone, Copy)]
#[serde(rename_all = "kebab-case")]
enum Shifts {
    #[default]
    All,
    BetweenHeteroatoms,
}

impl From<Shifts> for HydrogenShifts {
    fn from(shifts: Shifts) -> Self {
        match shifts {
            Shifts::All => Self::All,
            Shifts::BetweenHeteroatoms => Self::BetweenHeteroatoms,
        }
    }
}

#[derive(Deserialize, Default, Clone, Copy, PartialEq, Eq)]
#[serde(rename_all = "lowercase")]
enum Compare {
    /// Atoms, bonds, hydrogens and stereochemistry.
    #[default]
    Exact,
    /// Atoms, bonds and hydrogens.
    Constitution,
}

impl Case {
    fn label(&self) -> &str {
        self.name.as_deref().unwrap_or(&self.rule)
    }
}

fn table() -> Vec<Case> {
    toml::from_str::<Table>(include_str!("cases.toml"))
        .expect("cases.toml parses")
        .case
}

fn parse(smiles: &str) -> Smiles {
    smiles
        .parse()
        .unwrap_or_else(|error| panic!("{smiles}: {error:?}"))
}

/// Canonical text of `smiles`, without stereochemistry for [`Compare::Constitution`].
fn text(smiles: &Smiles, compare: Compare) -> String {
    let text = smiles.canonicalize().render();
    match compare {
        Compare::Exact => text,
        Compare::Constitution => parse(
            &text
                .replace("@TH1", "")
                .replace("@TH2", "")
                .replace(['@', '/', '\\'], ""),
        )
        .canonicalize()
        .render(),
    }
}

/// Each form of each row of `cases` with its canonical tautomer.
fn outputs(cases: &[Case]) -> impl Iterator<Item = (&Case, &str, Smiles)> {
    cases.iter().flat_map(|case| {
        case.forms.iter().map(move |form| {
            (
                case,
                form.as_str(),
                tautome_rs::canonical(parse(form), case.shifts.into()),
            )
        })
    })
}

#[test]
fn every_form_gives_the_canonical_tautomer_of_its_row() {
    let cases = table();
    let mut failures = Vec::new();
    for (case, form, output) in outputs(&cases) {
        let want = text(&parse(&case.canonical), case.compare);
        let got = text(&output, case.compare);
        if got != want {
            failures.push(format!(
                "{}: {form}\n  want {want}\n  got  {got}",
                case.label()
            ));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn canonical_tautomers_are_written_in_their_perceived_aromatic_form() {
    let cases = table();
    for (case, form, output) in outputs(&cases) {
        let perceived = output
            .perceive_aromaticity()
            .unwrap_or_else(|error| panic!("{}: {form}: {error:?}", case.label()));
        assert_eq!(
            perceived.aromaticized().canonicalize().render(),
            output.canonicalize().render(),
            "{}: {form}",
            case.label()
        );
    }
}

#[test]
fn heavy_atoms_keep_their_order() {
    let heavy = |smiles: &Smiles| -> Vec<_> {
        smiles
            .nodes()
            .iter()
            .map(smiles_rs::atom::Atom::element)
            .filter(|element| *element != Some(elements_rs::Element::H))
            .collect()
    };
    let cases = table();
    for (case, form, output) in outputs(&cases) {
        assert_eq!(
            heavy(&output),
            heavy(&parse(form)),
            "{}: {form}",
            case.label()
        );
    }
}

#[test]
fn the_canonical_tautomer_is_its_own_canonical_tautomer() {
    let cases = table();
    let mut failures = Vec::new();
    for (case, form, output) in outputs(&cases) {
        let once = output.canonicalize().render();
        let twice = tautome_rs::canonical(output, case.shifts.into())
            .canonicalize()
            .render();
        if twice != once {
            failures.push(format!(
                "{}: {form}\n  once  {once}\n  twice {twice}",
                case.label()
            ));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
