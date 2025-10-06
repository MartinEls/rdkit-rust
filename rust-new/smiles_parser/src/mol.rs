
#[derive(Debug, Default)]
pub struct Molecule {
    pub atoms: Vec<Atom>,
    pub bonds: Vec<Bond>,
}

#[derive(Debug, Default)]
pub struct Atom {
    pub atomic_number: u8,
    pub charge: i8,
    pub isotope: u16,
    pub aromatic: bool,
    pub chiral_type: ChiralType,
    pub num_explicit_hs: u8,
}

#[derive(Debug, Default)]
pub struct Bond {
    pub atom1_idx: usize,
    pub atom2_idx: usize,
    pub bond_type: BondType,
    pub direction: BondDirection,
}

#[derive(Debug, PartialEq, Eq, Clone, Copy)]
pub enum BondType {
    Single,
    Double,
    Triple,
    Aromatic,
    Quadruple,
    Dative,
    Unspecified,
}

impl Default for BondType {
    fn default() -> Self {
        BondType::Unspecified
    }
}

#[derive(Debug, PartialEq, Eq, Clone, Copy)]
pub enum BondDirection {
    None,
    Up,
    Down,
}

impl Default for BondDirection {
    fn default() -> Self {
        BondDirection::None
    }
}

#[derive(Debug, PartialEq, Eq, Clone, Copy)]
pub enum ChiralType {
    None,
    TetrahedralCw,
    TetrahedralCcw,
}

impl Default for ChiralType {
    fn default() -> Self {
        ChiralType::None
    }
}
