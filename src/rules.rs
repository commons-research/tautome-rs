//! The tautomer transform table, after RDKit's `tautomerTransforms.in`
//! (derived from Sitzmann et al., doi:10.1007/s10822-010-9346-4).
//!
//! A rule is a [`Pattern`] whose first atom donates a hydrogen to its last
//! atom. Applying a match moves the hydrogen and toggles every bond of the
//! pattern between single and double. Rows are tried in table order. To add a
//! RDKit row, append a [`Rule`] with the row's SMARTS translated into
//! [`Test`]s and [`BondTest`]s; rows that set bond orders or charges instead
//! of toggling need a field on [`Rule`] and a branch in `Search::apply`.
//!
//! RDKit matches the rules on a Kekulé structure of the molecule that keeps its
//! aromatic flags, so rules use the `…Kekule…` bond tests: an explicit `-` or
//! `=` reads the order of an aromatic bond too, and a missing bond symbol
//! matches single or aromatic bonds.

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
            bonds: &[
                (0, 1, BondTest::SingleKekule),
                (1, 2, BondTest::DoubleKekule),
            ],
        },
    },
    // RDKit rows 2, 3, 12-20 (ticket #23): 1,5 / 1,7 / 1,9 / 1,11 shifts, in
    // aromatic ring systems too, and the furanone 1,3 shifts.
    Rule {
        pattern: KETO_ENOL_15_FORWARD,
    },
    Rule {
        pattern: KETO_ENOL_15_REVERSE,
    },
    Rule {
        pattern: HETEROATOM_15_A,
    },
    Rule {
        pattern: HETEROATOM_15_B,
    },
    Rule {
        pattern: HETEROATOM_15_C,
    },
    Rule {
        pattern: HETEROATOM_17_FORWARD,
    },
    Rule {
        pattern: HETEROATOM_17_REVERSE,
    },
    Rule {
        pattern: HETEROATOM_19,
    },
    Rule {
        pattern: HETEROATOM_111,
    },
    Rule {
        pattern: FURANONE_FORWARD,
    },
    Rule {
        pattern: FURANONE_REVERSE,
    },
];

// ---- Ticket #23: 1,5 and longer shifts, furanone ----------------------------

use BondTest::{DoubleKekule as D, SingleKekule as S};

const NOT_AROMATIC: Test = Test::Not(&Test::Aromatic);
const NOT_H0: Test = Test::Not(&Test::Hydrogens(0));
/// `#6`, `#7`, `#8`, `#16`
const C_ANY: Test = Test::Element(Element::C);
const N_ANY: Test = Test::Element(Element::N);
const O_ANY: Test = Test::Element(Element::O);
const S_ANY: Test = Test::Element(Element::S);
/// `C`, `N`, `O`, `S`, `Se`, `Te`: aliphatic in SMARTS.
const C_ALI: Test = Test::And(&[C_ANY, NOT_AROMATIC]);
const N_ALI: Test = Test::And(&[N_ANY, NOT_AROMATIC]);
const O_ALI: Test = Test::And(&[O_ANY, NOT_AROMATIC]);
const S_ALI: Test = Test::And(&[S_ANY, NOT_AROMATIC]);
const SE: Test = Test::Element(Element::Se);
const TE: Test = Test::Element(Element::Te);
/// `O,S,Se,Te`
const CHALCOGEN_ALI: Test = Test::Or(&[O_ALI, S_ALI, SE, TE]);
/// `#7+0`
const N_NEUTRAL: Test = Test::And(&[N_ANY, Test::Charge(0)]);
/// `#7X2`
const N_X2: Test = Test::And(&[N_ANY, Test::Connections(2)]);
/// `nX2`
const AROMATIC_N_X2: Test = Test::And(&[N_ANY, Test::Aromatic, Test::Connections(2)]);
/// `#6,#7X2`
const C_OR_N_X2: Test = Test::Or(&[C_ANY, N_X2]);
/// `#6,nX2`
const C_OR_AROMATIC_N_X2: Test = Test::Or(&[C_ANY, AROMATIC_N_X2]);
/// `#7+0,#16,#8`
const N_OR_S_OR_O: Test = Test::Or(&[N_NEUTRAL, S_ANY, O_ANY]);
/// `#7+0,S,O,Se,Te` with aliphatic S and O.
const N_OR_CHALCOGEN: Test = Test::Or(&[N_NEUTRAL, S_ALI, O_ALI, SE, TE]);
/// `#7+0,#16,#8,Se,Te`
const N_OR_ANY_CHALCOGEN: Test = Test::Or(&[N_NEUTRAL, S_ANY, O_ANY, SE, TE]);
const H0: Test = Test::Hydrogens(0);

/// `[CX4z0,NX3;!H0]-[C]=[C][Cz1H0]=[O,S,Se,Te;X1]`: row 2, `1,5 (thio)keto/enol f`.
const KETO_ENOL_15_FORWARD: Pattern = Pattern {
    atoms: &[
        Test::And(&[
            Test::Or(&[
                Test::And(&[C_ALI, Test::Connections(4), Test::Heteroatoms(0, 0)]),
                Test::And(&[N_ALI, Test::Connections(3)]),
            ]),
            NOT_H0,
        ]),
        C_ALI,
        C_ALI,
        Test::And(&[C_ALI, Test::Heteroatoms(1, 1), H0]),
        Test::And(&[CHALCOGEN_ALI, Test::Connections(1)]),
    ],
    bonds: &[(0, 1, S), (1, 2, D), (2, 3, S), (3, 4, D)],
};

/// `[O,S,Se,Te;X2!H0]-[Cz1H0]=[C]-[C]=[Cz0,N]`: row 3, `1,5 (thio)keto/enol r`.
const KETO_ENOL_15_REVERSE: Pattern = Pattern {
    atoms: &[
        Test::And(&[CHALCOGEN_ALI, Test::Connections(2), NOT_H0]),
        Test::And(&[C_ALI, Test::Heteroatoms(1, 1), H0]),
        C_ALI,
        C_ALI,
        Test::Or(&[Test::And(&[C_ALI, Test::Heteroatoms(0, 0)]), N_ALI]),
    ],
    bonds: &[(0, 1, S), (1, 2, D), (2, 3, S), (3, 4, D)],
};

/// `[#7+0,#16,#8;!H0]-[#6,#7]=[#6]-[#6,#7]=[#7+0,#16,#8;H0]`: row 12.
const HETEROATOM_15_A: Pattern = Pattern {
    atoms: &[
        Test::And(&[N_OR_S_OR_O, NOT_H0]),
        Test::Or(&[C_ANY, N_ANY]),
        C_ANY,
        Test::Or(&[C_ANY, N_ANY]),
        Test::And(&[N_OR_S_OR_O, H0]),
    ],
    bonds: &[(0, 1, S), (1, 2, D), (2, 3, S), (3, 4, D)],
};

/// `[#7+0,#16,#8,Se,Te;!H0]-[#6,nX2]=[#6,nX2]-[#6,#7X2]=[#7X2+0,S,O,Se,Te]`: row 13.
const HETEROATOM_15_B: Pattern = Pattern {
    atoms: &[
        Test::And(&[N_OR_ANY_CHALCOGEN, NOT_H0]),
        C_OR_AROMATIC_N_X2,
        C_OR_AROMATIC_N_X2,
        C_OR_N_X2,
        Test::Or(&[Test::And(&[N_X2, Test::Charge(0)]), S_ALI, O_ALI, SE, TE]),
    ],
    bonds: &[(0, 1, S), (1, 2, D), (2, 3, S), (3, 4, D)],
};

/// `[#7+0,S,O,Se,Te;!H0]-[#6,#7X2]=[#6,nX2]-[#6,nX2]=[#7+0,#16,#8,Se,Te]`: row 14.
const HETEROATOM_15_C: Pattern = Pattern {
    atoms: &[
        Test::And(&[N_OR_CHALCOGEN, NOT_H0]),
        C_OR_N_X2,
        C_OR_AROMATIC_N_X2,
        C_OR_AROMATIC_N_X2,
        N_OR_ANY_CHALCOGEN,
    ],
    bonds: &[(0, 1, S), (1, 2, D), (2, 3, S), (3, 4, D)],
};

/// Row 15: `[#7+0,#8,#16,Se,Te;!H0]-[#6,#7X2]=[#6,#7X2]-[#6,#7X2]=[#6]-[#6,#7X2]=[#7X2+0,S,O,Se,Te,Cz0X3]`.
const HETEROATOM_17_FORWARD: Pattern = Pattern {
    atoms: &[
        Test::And(&[N_OR_ANY_CHALCOGEN, NOT_H0]),
        C_OR_N_X2,
        C_OR_N_X2,
        C_OR_N_X2,
        C_ANY,
        C_OR_N_X2,
        Test::Or(&[
            Test::And(&[N_X2, Test::Charge(0)]),
            S_ALI,
            O_ALI,
            SE,
            TE,
            Test::And(&[C_ALI, Test::Heteroatoms(0, 0), Test::Connections(3)]),
        ]),
    ],
    bonds: &[
        (0, 1, S),
        (1, 2, D),
        (2, 3, S),
        (3, 4, D),
        (4, 5, S),
        (5, 6, D),
    ],
};

/// Row 16: `[#7+0,S,O,Se,Te,Cz0X4;!H0]-[#6,#7X2]=[#6]-[#6,#7X2]=[#6,#7X2]-[#6,#7X2]=[NX2,S,O,Se,Te]`.
const HETEROATOM_17_REVERSE: Pattern = Pattern {
    atoms: &[
        Test::And(&[
            Test::Or(&[
                N_NEUTRAL,
                S_ALI,
                O_ALI,
                SE,
                TE,
                Test::And(&[C_ALI, Test::Heteroatoms(0, 0), Test::Connections(4)]),
            ]),
            NOT_H0,
        ]),
        C_OR_N_X2,
        C_ANY,
        C_OR_N_X2,
        C_OR_N_X2,
        C_OR_N_X2,
        Test::Or(&[
            Test::And(&[N_ALI, Test::Connections(2)]),
            S_ALI,
            O_ALI,
            SE,
            TE,
        ]),
    ],
    bonds: &[
        (0, 1, S),
        (1, 2, D),
        (2, 3, S),
        (3, 4, D),
        (4, 5, S),
        (5, 6, D),
    ],
};

/// `[#7+0,O;!H0]` and `[#7+0,O]`: the ends of the 1,9 and 1,11 shifts.
const N_OR_O: Test = Test::Or(&[N_NEUTRAL, O_ALI]);

/// Row 17: `1,9 aromatic heteroatom H shift f`.
const HETEROATOM_19: Pattern = Pattern {
    atoms: &[
        Test::And(&[N_OR_O, NOT_H0]),
        C_OR_N_X2,
        C_OR_N_X2,
        C_OR_N_X2,
        C_OR_N_X2,
        C_OR_N_X2,
        C_OR_N_X2,
        C_OR_N_X2,
        N_OR_O,
    ],
    bonds: &[
        (0, 1, S),
        (1, 2, D),
        (2, 3, S),
        (3, 4, D),
        (4, 5, S),
        (5, 6, D),
        (6, 7, S),
        (7, 8, D),
    ],
};

/// Row 18: `1,11 aromatic heteroatom H shift f`.
const HETEROATOM_111: Pattern = Pattern {
    atoms: &[
        Test::And(&[N_OR_O, NOT_H0]),
        C_OR_AROMATIC_N_X2,
        C_OR_AROMATIC_N_X2,
        C_OR_AROMATIC_N_X2,
        C_OR_AROMATIC_N_X2,
        C_OR_AROMATIC_N_X2,
        C_OR_AROMATIC_N_X2,
        C_OR_AROMATIC_N_X2,
        C_OR_AROMATIC_N_X2,
        C_OR_AROMATIC_N_X2,
        Test::Or(&[Test::And(&[N_X2, Test::Charge(0)]), O_ALI]),
    ],
    bonds: &[
        (0, 1, S),
        (1, 2, D),
        (2, 3, S),
        (3, 4, D),
        (4, 5, S),
        (5, 6, D),
        (6, 7, S),
        (7, 8, D),
        (8, 9, S),
        (9, 10, D),
    ],
};

/// `[#6r5]`
const C_R5: Test = Test::And(&[C_ANY, Test::RingSize(5)]);

/// `[O,S,N;!H0]-[#6z2r5]=,:[#6X3r5;$([#6]([#6;r5])=,:[#6X3r5])]`: row 19, `furanone f`.
const FURANONE_FORWARD: Pattern = Pattern {
    atoms: &[
        Test::And(&[Test::Or(&[O_ALI, S_ALI, N_ALI]), NOT_H0]),
        Test::And(&[C_R5, Test::Heteroatoms(2, 2)]),
        Test::And(&[
            C_R5,
            Test::Connections(3),
            Test::Neighbours(&[
                (BondTest::SingleOrAromatic, &C_R5),
                (
                    BondTest::DoubleOrAromatic,
                    &Test::And(&[C_R5, Test::Connections(3)]),
                ),
            ]),
        ]),
    ],
    bonds: &[(0, 1, S), (1, 2, D)],
};

/// `[#6r5!H0;$([#6]([#6r5])[#6r5])][#6z2r5]=[O,S,N]`: row 20, `furanone r`.
const FURANONE_REVERSE: Pattern = Pattern {
    atoms: &[
        Test::And(&[
            C_R5,
            NOT_H0,
            Test::Neighbours(&[
                (BondTest::SingleOrAromatic, &C_R5),
                (BondTest::SingleOrAromatic, &C_R5),
            ]),
        ]),
        Test::And(&[C_R5, Test::Heteroatoms(2, 2)]),
        Test::Or(&[O_ALI, S_ALI, N_ALI]),
    ],
    bonds: &[(0, 1, S), (1, 2, D)],
};
