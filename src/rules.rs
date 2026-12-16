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

pub(super) const RULES: &[Rule] = &[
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
