//! RDKit's tautomer score: rings + substructure terms + hetero hydrogens.
//!
//! Higher is better. Ported from `TautomerScoringFunctions` in RDKit's
//! `Tautomer.cpp`; terms and weights follow its `tautomerScoringSubstructs`.

use elements_rs::Element;

use super::Region;
use super::graph::Graph;
use super::pattern::{BondTest, Pattern, Test};

const C: Test = Test::Element(Element::C);
const N: Test = Test::Element(Element::N);
const O: Test = Test::Element(Element::O);
const NOT_AROMATIC: Test = Test::Not(&Test::Aromatic);
/// `[C]`
const ALIPHATIC_C: Test = Test::And(&[C, NOT_AROMATIC]);
/// `[N]`
const ALIPHATIC_N: Test = Test::And(&[N, NOT_AROMATIC]);
/// `[O]`
const ALIPHATIC_O: Test = Test::And(&[O, NOT_AROMATIC]);
/// `[N,S,O]`
const ALIPHATIC_NSO: Test =
    Test::And(&[Test::Or(&[N, Test::Element(Element::S), O]), NOT_AROMATIC]);
/// `[!#1;!#6]`
const HETERO: Test = Test::And(&[Test::Not(&Test::Element(Element::H)), Test::Not(&C)]);

use BondTest::{Double, DoubleAcyclic, DoubleOrAromatic, SingleOrAromatic};

/// `(pattern, weight)`, RDKit's `tautomerScoringSubstructs` in order.
const SUBSTRUCTURES: &[(Pattern, i32)] = &[
    // benzoquinone `[#6]1([#6]=[#6][#6]([#6]=[#6]1)=,:[N,S,O])=,:[N,S,O]`
    (
        Pattern {
            atoms: &[C, C, C, C, C, C, ALIPHATIC_NSO, ALIPHATIC_NSO],
            bonds: &[
                (0, 1, SingleOrAromatic),
                (1, 2, Double),
                (2, 3, SingleOrAromatic),
                (3, 4, SingleOrAromatic),
                (4, 5, Double),
                (0, 5, SingleOrAromatic),
                (3, 6, DoubleOrAromatic),
                (0, 7, DoubleOrAromatic),
            ],
        },
        25,
    ),
    // oxim `[#6]=[N][OH]`
    (
        Pattern {
            atoms: &[
                C,
                ALIPHATIC_N,
                Test::And(&[ALIPHATIC_O, Test::Hydrogens(1)]),
            ],
            bonds: &[(0, 1, Double), (1, 2, SingleOrAromatic)],
        },
        4,
    ),
    // C=O `[#6]=,:[#8]`
    (
        Pattern {
            atoms: &[C, O],
            bonds: &[(0, 1, DoubleOrAromatic)],
        },
        2,
    ),
    // N=O `[#7]=,:[#8]`
    (
        Pattern {
            atoms: &[N, O],
            bonds: &[(0, 1, DoubleOrAromatic)],
        },
        2,
    ),
    // P=O `[#15]=,:[#8]`
    (
        Pattern {
            atoms: &[Test::Element(Element::P), O],
            bonds: &[(0, 1, DoubleOrAromatic)],
        },
        2,
    ),
    // C=hetero `[C]=[!#1;!#6]`
    (
        Pattern {
            atoms: &[ALIPHATIC_C, HETERO],
            bonds: &[(0, 1, Double)],
        },
        1,
    ),
    // C(=hetero)-hetero `[C](=[!#1;!#6])[!#1;!#6]`
    (
        Pattern {
            atoms: &[ALIPHATIC_C, HETERO, HETERO],
            bonds: &[(0, 1, Double), (0, 2, SingleOrAromatic)],
        },
        2,
    ),
    // aromatic C = exocyclic N `[c]=!@[N]`
    (
        Pattern {
            atoms: &[Test::And(&[C, Test::Aromatic]), ALIPHATIC_N],
            bonds: &[(0, 1, DoubleAcyclic)],
        },
        -1,
    ),
    // methyl `[CX4H3]`
    (
        Pattern {
            atoms: &[Test::And(&[
                ALIPHATIC_C,
                Test::Connections(4),
                Test::Hydrogens(3),
            ])],
            bonds: &[],
        },
        1,
    ),
    // guanidine terminal =N `[#7]C(=[NR0])[#7H0]`
    (
        Pattern {
            atoms: &[
                N,
                ALIPHATIC_C,
                Test::And(&[ALIPHATIC_N, Test::Not(&Test::Ring)]),
                Test::And(&[N, Test::Hydrogens(0)]),
            ],
            bonds: &[
                (0, 1, SingleOrAromatic),
                (1, 2, Double),
                (1, 3, SingleOrAromatic),
            ],
        },
        1,
    ),
    // guanidine endocyclic =N `[#7;R][#6;R]([N])=[#7;R]`
    (
        Pattern {
            atoms: &[
                Test::And(&[N, Test::Ring]),
                Test::And(&[C, Test::Ring]),
                ALIPHATIC_N,
                Test::And(&[N, Test::Ring]),
            ],
            bonds: &[
                (0, 1, SingleOrAromatic),
                (1, 2, SingleOrAromatic),
                (1, 3, Double),
            ],
        },
        2,
    ),
    // aci-nitro `[#6]=[N+]([O-])[OH]`
    (
        Pattern {
            atoms: &[
                C,
                Test::And(&[ALIPHATIC_N, Test::Charge(1)]),
                Test::And(&[ALIPHATIC_O, Test::Charge(-1)]),
                Test::And(&[ALIPHATIC_O, Test::Hydrogens(1)]),
            ],
            bonds: &[
                (0, 1, Double),
                (1, 2, SingleOrAromatic),
                (1, 3, SingleOrAromatic),
            ],
        },
        -4,
    ),
];

/// The score of the tautomer `graph` currently holds, counting only what
/// touches `region`. Tautomers of one region differ only there, so this ranks
/// them as the whole-molecule score does.
pub(super) fn score(graph: &Graph, region: &Region) -> i32 {
    ring_score(graph, region)
        + substructure_score(graph, region)
        + hetero_hydrogen_score(graph, region)
}

/// +100 per aromatic ring, +150 more when all its bonds join carbons.
fn ring_score(graph: &Graph, region: &Region) -> i32 {
    graph
        .rings
        .iter()
        .filter(|ring| ring.atoms.iter().any(|&atom| region.contains(atom)))
        .filter(|ring| ring.bonds.iter().all(|&bond| graph.bonds[bond].aromatic))
        .map(|ring| {
            let all_carbon = ring.bonds.iter().all(|&bond| {
                let (a, b) = graph.ends(bond);
                graph.atoms[a].element == Some(Element::C)
                    && graph.atoms[b].element == Some(Element::C)
            });
            if all_carbon { 250 } else { 100 }
        })
        .sum()
}

fn substructure_score(graph: &Graph, region: &Region) -> i32 {
    SUBSTRUCTURES
        .iter()
        .map(|(pattern, weight)| {
            let seeds = region.reach[pattern.atoms.len() - 1].iter().copied();
            let count = pattern.count_touching(graph, seeds, |atom| region.contains(atom));
            weight * i32::try_from(count).expect("match count fits an i32")
        })
        .sum()
}

/// -1 per hydrogen on P, S, Se or Te.
fn hetero_hydrogen_score(graph: &Graph, region: &Region) -> i32 {
    region
        .atoms
        .iter()
        .map(|&atom| &graph.atoms[atom])
        .filter(|atom| {
            matches!(
                atom.element,
                Some(Element::P | Element::S | Element::Se | Element::Te)
            )
        })
        .map(|atom| -i32::from(atom.hydrogens))
        .sum()
}

#[cfg(test)]
mod tests {
    use smiles_rs::Smiles;

    use super::super::RingSystems;
    use super::*;

    /// Score of the whole molecule: a region of every atom.
    fn scored(smiles: &str) -> i32 {
        let smiles: Smiles = smiles.parse().unwrap();
        let mut graph = Graph::new(&smiles);
        graph.perceive(&smiles).unwrap();
        let systems = RingSystems::new(&graph);
        let region = Region::new(&graph, &systems, (0..graph.atom_count()).collect());
        score(&graph, &region)
    }

    /// RDKit 2026.09.3 `TautomerEnumerator.ScoreTautomer` of the same SMILES.
    #[test]
    fn scores_match_rdkit() {
        let rdkit = [
            ("CC(N)=O", 6),
            ("CC(=N)O", 4),
            ("CC(=O)NC", 7),
            ("CC(O)=NC", 5),
            ("CC(C)=O", 5),
            ("CC(O)=C", 1),
            ("O=C1CCCCC1", 3),
            ("OC1=CCCCC1", 0),
            ("Oc1ccccc1", 250),
            ("O=C1C=CCC=C1", 3),
            ("O=c1cccc[nH]1", 102),
            ("Oc1ccccn1", 100),
            ("O=c1cc[nH]c(=O)[nH]1", 104),
            ("Oc1ccnc(O)n1", 100),
            ("O=c1cc[nH]cc1", 102),
            ("Oc1ccncc1", 100),
            ("CC(N)=S", 4),
            ("CC(=N)S", 3),
            ("CC=NC", 3),
            ("C=CNC", 1),
        ];
        for (smiles, want) in rdkit {
            assert_eq!(scored(smiles), want, "{smiles}");
        }
    }
}
