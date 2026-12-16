//! The tautomer transform table, after RDKit's `tautomerTransforms.in`
//! (derived from Sitzmann et al., doi:10.1007/s10822-010-9346-4).
//!
//! A rule is a [`Pattern`] whose first atom donates a hydrogen to its last
//! atom. Applying a match moves the hydrogen and toggles every bond of the
//! pattern between single and double. Rows are tried in table order. To add a
//! RDKit row, append a [`Rule`] with the row's SMARTS translated into
//! [`Test`]s and [`BondTest`]s; rows that set bond orders or charges instead
//! of toggling need a field on [`Rule`] and a branch in `Search::apply`.

use elements_rs::Element;

use super::pattern::{BondTest, Pattern, Test};

pub(super) struct Rule {
    pub(super) pattern: Pattern,
}

/// `[#7+0,S,O,Se,Te]`: a hydrogen donor or acceptor of the 1,3 shift.
const HETEROATOM: Test = Test::Or(&[
    Test::And(&[Test::Element(Element::N), Test::Charge(0)]),
    Test::Element(Element::S),
    Test::Element(Element::O),
    Test::Element(Element::Se),
    Test::Element(Element::Te),
]);

/// `[#7+0,S,O,Se,Te;!H0]`
const DONOR: Test = Test::And(&[HETEROATOM, Test::Not(&Test::Hydrogens(0))]);

/// `[#7X2,#6,#15X3H0]`
const BRIDGE: Test = Test::Or(&[
    Test::And(&[Test::Element(Element::N), Test::Connections(2)]),
    Test::Element(Element::C),
    Test::And(&[
        Test::Element(Element::P),
        Test::Connections(3),
        Test::Hydrogens(0),
    ]),
]);

const NOT_AROMATIC: Test = Test::Not(&Test::Aromatic);
/// `[C]`
const ALIPHATIC_C: Test = Test::And(&[Test::Element(Element::C), NOT_AROMATIC]);
/// `[O,S,Se,Te]`
const CHALCOGEN: Test = Test::Or(&[
    Test::Element(Element::O),
    Test::Element(Element::S),
    Test::Element(Element::Se),
    Test::Element(Element::Te),
]);
/// `[CX3]`-style carbon with a hydrogen to give: `[CX4!H0R{0-2}]`
const SP3_CH: Test = Test::And(&[
    ALIPHATIC_C,
    Test::Connections(4),
    Test::Not(&Test::Hydrogens(0)),
    Test::RingCount(0, 2),
]);
/// `[C;z{1-2}]`
const CARBONYL_LIKE: Test = Test::And(&[ALIPHATIC_C, Test::HeteroNeighbours(1, 2)]);
/// `[#6;z{1-2}]`
const ANY_CARBONYL_LIKE: Test =
    Test::And(&[Test::Element(Element::C), Test::HeteroNeighbours(1, 2)]);
/// `[C,cz{0-1}R{0-1}]`
const ENOL_END: Test = Test::Or(&[
    ALIPHATIC_C,
    Test::And(&[
        Test::Element(Element::C),
        Test::Aromatic,
        Test::HeteroNeighbours(0, 1),
        Test::RingCount(0, 1),
    ]),
]);
/// `[NX2;N!H0,$(N-a)]`
const IMINE_N: Test = Test::And(&[
    Test::Element(Element::N),
    Test::Connections(2),
    Test::Or(&[
        Test::Not(&Test::Hydrogens(0)),
        Test::AromaticSubstituent,
    ]),
]);
/// `[NX3;NH2,$([NH1]-a)]`
const ENAMINE_N: Test = Test::And(&[
    Test::Element(Element::N),
    Test::Connections(3),
    Test::Or(&[
        Test::Hydrogens(2),
        Test::And(&[Test::Hydrogens(1), Test::AromaticSubstituent]),
    ]),
]);

pub(super) const RULES: &[Rule] = &[
    // --- #22: RDKit rows 0, 1, 4, 5, 6 (non-aromatic 1,3 shifts) ---
    // Row 0, `1,3 (thio)keto/enol f`: `[CX4!H0R{0-2}]-[C;z{1-2}]=[O,S,Se,Te;X1]`.
    Rule {
        pattern: Pattern {
            atoms: &[
                SP3_CH,
                CARBONYL_LIKE,
                Test::And(&[CHALCOGEN, Test::Connections(1)]),
            ],
            bonds: &[(0, 1, BondTest::Single), (1, 2, BondTest::Double)],
        },
    },
    // Row 1, `1,3 (thio)keto/enol r`: `[O,S,Se,Te;X2!H0]-[#6;z{1-2}]=[C,cz{0-1}R{0-1}]`.
    Rule {
        pattern: Pattern {
            atoms: &[
                Test::And(&[
                    CHALCOGEN,
                    Test::Connections(2),
                    Test::Not(&Test::Hydrogens(0)),
                ]),
                ANY_CARBONYL_LIKE,
                ENOL_END,
            ],
            bonds: &[(0, 1, BondTest::Single), (1, 2, BondTest::Double)],
        },
    },
    // Row 4, `aliphatic imine f`: `[CX4R{0-2}!H0]-[Cz1]=[NX2;N!H0,$(N-a)]`.
    Rule {
        pattern: Pattern {
            atoms: &[
                SP3_CH,
                Test::And(&[ALIPHATIC_C, Test::HeteroNeighbours(1, 1)]),
                IMINE_N,
            ],
            bonds: &[(0, 1, BondTest::Single), (1, 2, BondTest::Double)],
        },
    },
    // Row 5, `aliphatic imine r`: `[NX3;NH2,$([NH1]-a)]-[C;z{1-2}]=[CX3]`.
    Rule {
        pattern: Pattern {
            atoms: &[
                ENAMINE_N,
                CARBONYL_LIKE,
                Test::And(&[ALIPHATIC_C, Test::Connections(3)]),
            ],
            bonds: &[(0, 1, BondTest::Single), (1, 2, BondTest::Double)],
        },
    },
    // Row 6, `special imine f`: `[Nz0!H0]-[C]=[Cz0X3R0]`.
    Rule {
        pattern: Pattern {
            atoms: &[
                Test::And(&[
                    Test::Element(Element::N),
                    Test::HeteroNeighbours(0, 0),
                    Test::Not(&Test::Hydrogens(0)),
                ]),
                ALIPHATIC_C,
                Test::And(&[
                    ALIPHATIC_C,
                    Test::HeteroNeighbours(0, 0),
                    Test::Connections(3),
                    Test::Not(&Test::Ring),
                ]),
            ],
            bonds: &[(0, 1, BondTest::Single), (1, 2, BondTest::Double)],
        },
    },
    // --- #21: row 11 ---
    // RDKit row 11, `1,3 heteroatom H shift`: amide <-> imidic acid, thioamide
    // <-> imidothioic acid, lactam <-> lactim and amidine N-C=N shifts.
    // Aromatic atoms are left to the aromatic rows (9, 10), whose bonds the
    // explicit `-` and `=` do not match.
    Rule {
        pattern: Pattern {
            atoms: &[DONOR, BRIDGE, HETEROATOM],
            bonds: &[(0, 1, BondTest::Single), (1, 2, BondTest::Double)],
        },
    },
];

/// Most atoms of any rule's pattern.
pub(super) fn longest_pattern() -> usize {
    RULES
        .iter()
        .map(|rule| rule.pattern.atoms.len())
        .max()
        .unwrap_or(0)
}
