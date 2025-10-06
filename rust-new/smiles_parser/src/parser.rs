use crate::mol::{    Molecule,    Atom,    Bond,    BondType, ChiralType, BondDirection,};

use std::collections::HashMap;

pub struct Parser<'a> {
    input: &'a [u8],
    pos: usize,
    branch_stack: Vec<usize>,
    ring_closures: HashMap<u8, (usize, BondType)>,
}

impl<'a> Parser<'a> {
    pub fn new(input: &'a str) -> Self {
        Parser {
            input: input.as_bytes(),
            pos: 0,
            branch_stack: Vec::new(),
            ring_closures: HashMap::new(),
        }
    }

    pub fn parse(&mut self) -> Result<Molecule, String> {
        let mut mol = Molecule::default();
        let mut current_atom_idx = 0;

        if self.pos < self.input.len() {
            let atom = self.parse_atom()?;
            mol.atoms.push(atom);
        } else {
            return Ok(mol);
        }

        while self.pos < self.input.len() {
            match self.peek().unwrap() {
                b'(' => {
                    self.pos += 1;
                    self.branch_stack.push(current_atom_idx);
                    continue;
                }
                b')' => {
                    self.pos += 1;
                    current_atom_idx = self.branch_stack.pop().ok_or("Unmatched close parenthesis")?;
                    continue;
                }
                _ => {}
            }

            let (bond_type, bond_direction) = self.parse_bond()?;

            if self.peek().map_or(false, |c| c.is_ascii_digit()) {
                let digit = self.input[self.pos] - b'0';
                self.pos += 1;
                if let Some((atom1_idx, stored_bond_type)) = self.ring_closures.remove(&digit) {
                    mol.bonds.push(Bond {
                        atom1_idx,
                        atom2_idx: current_atom_idx,
                        bond_type: if bond_type == BondType::Single { stored_bond_type } else { bond_type },
                        direction: bond_direction,
                    });
                } else {
                    self.ring_closures.insert(digit, (current_atom_idx, bond_type));
                }
            } else {
                let atom = self.parse_atom()?;
                let atom1_idx = current_atom_idx;
                let atom2_idx = mol.atoms.len();
                mol.atoms.push(atom);
                mol.bonds.push(Bond {
                    atom1_idx,
                    atom2_idx,
                    bond_type,
                    direction: bond_direction,
                });
                current_atom_idx = atom2_idx;
            }
        }

        if !self.ring_closures.is_empty() {
            return Err("Unmatched ring closures".to_string());
        }

        Ok(mol)
    }

    fn peek(&self) -> Option<u8> {
        if self.pos < self.input.len() {
            Some(self.input[self.pos])
        } else {
            None
        }
    }

    fn parse_atom(&mut self) -> Result<Atom, String> {
        if self.peek() == Some(b'[') {
            return self.parse_bracket_atom();
        }

        let mut atom = Atom::default();
        let mut element = String::new();

        if self.pos + 1 < self.input.len() && self.input[self.pos].is_ascii_uppercase() && self.input[self.pos + 1].is_ascii_lowercase() {
            let mut two_letter_element = String::new();
            two_letter_element.push(self.input[self.pos] as char);
            two_letter_element.push(self.input[self.pos + 1] as char);
            if is_valid_element(&two_letter_element) {
                element = two_letter_element;
                self.pos += 2;
            } else {
                element.push(self.input[self.pos] as char);
                self.pos += 1;
            }
        } else {
            element.push(self.input[self.pos] as char);
            self.pos += 1;
        }

        if element.len() == 1 && element.chars().next().unwrap().is_ascii_lowercase() {
            atom.aromatic = true;
        }

        atom.atomic_number = get_atomic_number(&element)?;

        if self.peek() == Some(b'@') {
            self.pos += 1;
            if self.peek() == Some(b'@') {
                self.pos += 1;
                atom.chiral_type = ChiralType::TetrahedralCw;
            } else {
                atom.chiral_type = ChiralType::TetrahedralCcw;
            }
        }

        Ok(atom)
    }

    fn parse_bracket_atom(&mut self) -> Result<Atom, String> {
        self.pos += 1; // consume '['
        let mut atom = Atom::default();

        // Parse isotope
        let mut isotope = 0;
        while self.peek().map_or(false, |c| c.is_ascii_digit()) {
            isotope = isotope * 10 + (self.input[self.pos] - b'0') as u16;
            self.pos += 1;
        }
        if isotope > 0 {
            atom.isotope = isotope;
        }

        // Parse element
        let mut element = String::new();
        if self.peek().map_or(false, |c| c.is_ascii_uppercase()) {
            element.push(self.input[self.pos] as char);
            self.pos += 1;
            if self.peek().map_or(false, |c| c.is_ascii_lowercase()) {
                element.push(self.input[self.pos] as char);
                self.pos += 1;
            }
        } else {
            return Err("Invalid element in bracket".to_string());
        }

        atom.atomic_number = match element.as_str() {
            "H" => 1, "He" => 2, "Li" => 3, "Be" => 4, "B" => 5, "C" => 6, "N" => 7, "O" => 8, "F" => 9, "Ne" => 10,
            "Na" => 11, "Mg" => 12, "Al" => 13, "Si" => 14, "P" => 15, "S" => 16, "Cl" => 17, "Ar" => 18, "K" => 19, "Ca" => 20,
            "Sc" => 21, "Ti" => 22, "V" => 23, "Cr" => 24, "Mn" => 25, "Fe" => 26, "Co" => 27, "Ni" => 28, "Cu" => 29, "Zn" => 30,
            "Ga" => 31, "Ge" => 32, "As" => 33, "Se" => 34, "Br" => 35, "Kr" => 36, "Rb" => 37, "Sr" => 38, "Y" => 39, "Zr" => 40,
            "Nb" => 41, "Mo" => 42, "Tc" => 43, "Ru" => 44, "Rh" => 45, "Pd" => 46, "Ag" => 47, "Cd" => 48, "In" => 49, "Sn" => 50,
            "Sb" => 51, "Te" => 52, "I" => 53, "Xe" => 54, "Cs" => 55, "Ba" => 56, "La" => 57, "Ce" => 58, "Pr" => 59, "Nd" => 60,
            "Pm" => 61, "Sm" => 62, "Eu" => 63, "Gd" => 64, "Tb" => 65, "Dy" => 66, "Ho" => 67, "Er" => 68, "Tm" => 69, "Yb" => 70,
            "Lu" => 71, "Hf" => 72, "Ta" => 73, "W" => 74, "Re" => 75, "Os" => 76, "Ir" => 77, "Pt" => 78, "Au" => 79, "Hg" => 80,
            "Tl" => 81, "Pb" => 82, "Bi" => 83, "Po" => 84, "At" => 85, "Rn" => 86, "Fr" => 87, "Ra" => 88, "Ac" => 89, "Th" => 90,
            "Pa" => 91, "U" => 92, "Np" => 93, "Pu" => 94, "Am" => 95, "Cm" => 96, "Bk" => 97, "Cf" => 98, "Es" => 99, "Fm" => 100,
            "Md" => 101, "No" => 102, "Lr" => 103, "Rf" => 104, "Db" => 105, "Sg" => 106, "Bh" => 107, "Hs" => 108, "Mt" => 109,
            "Ds" => 110, "Rg" => 111, "Cn" => 112, "Nh" => 113, "Fl" => 114, "Mc" => 115, "Lv" => 116, "Ts" => 117, "Og" => 118,
            _ => return Err(format!("Invalid element: {}", element)),
        };

        // Parse chirality
        if self.peek() == Some(b'@') {
            self.pos += 1;
            if self.peek() == Some(b'@') {
                self.pos += 1;
                atom.chiral_type = ChiralType::TetrahedralCw;
            } else {
                atom.chiral_type = ChiralType::TetrahedralCcw;
            }
        }

        // Parse explicit hydrogens
        if self.peek() == Some(b'H') {
            self.pos += 1;
            if self.peek().map_or(false, |c| c.is_ascii_digit()) {
                let mut num_hs = 0;
                while self.peek().map_or(false, |c| c.is_ascii_digit()) {
                    num_hs = num_hs * 10 + (self.input[self.pos] - b'0') as u8;
                    self.pos += 1;
                }
                atom.num_explicit_hs = num_hs;
            } else {
                atom.num_explicit_hs = 1;
            }
        }

        // Parse charge
        if self.peek() == Some(b'+') {
            self.pos += 1;
            if self.peek().map_or(false, |c| c.is_ascii_digit()) {
                let mut charge = 0;
                while self.peek().map_or(false, |c| c.is_ascii_digit()) {
                    charge = charge * 10 + (self.input[self.pos] - b'0') as i8;
                    self.pos += 1;
                }
                atom.charge = charge;
            } else {
                atom.charge = 1;
            }
        } else if self.peek() == Some(b'-') {
            self.pos += 1;
            if self.peek().map_or(false, |c| c.is_ascii_digit()) {
                let mut charge = 0;
                while self.peek().map_or(false, |c| c.is_ascii_digit()) {
                    charge = charge * 10 + (self.input[self.pos] - b'0') as i8;
                    self.pos += 1;
                }
                atom.charge = -charge;
            } else {
                atom.charge = -1;
            }
        }

        if self.peek() != Some(b']') {
            return Err("Unclosed bracket".to_string());
        }
        self.pos += 1; // consume ']'

        Ok(atom)
    }

    fn parse_bond(&mut self) -> Result<(BondType, BondDirection), String> {
        if self.pos >= self.input.len() {
            return Ok((BondType::Single, BondDirection::None));
        }

        let mut direction = BondDirection::None;
        let mut bond_type = BondType::Single;
        let mut bond_char_present = false;

        if self.peek() == Some(b'/') {
            self.pos += 1;
            direction = BondDirection::Up;
        } else if self.peek() == Some(b'\\') {
            self.pos += 1;
            direction = BondDirection::Down;
        }

        if let Some(peek_char) = self.peek() {
            match peek_char {
                b'-' => {
                    bond_type = BondType::Single;
                    self.pos += 1;
                    bond_char_present = true;
                }
                b'=' => {
                    bond_type = BondType::Double;
                    self.pos += 1;
                    bond_char_present = true;
                }
                b'#' => {
                    bond_type = BondType::Triple;
                    self.pos += 1;
                    bond_char_present = true;
                }
                b':' => {
                    bond_type = BondType::Aromatic;
                    self.pos += 1;
                    bond_char_present = true;
                }
                _ => {}
            }
        }

        if !bond_char_present && direction == BondDirection::None {
            // implicit single bond, do not advance position
        }

        Ok((bond_type, direction))
    }
}

fn is_valid_element(element: &str) -> bool {
    matches!(element, "He" | "Li" | "Be" | "Ne" | "Na" | "Mg" | "Al" | "Si" | "Ar" | "Ca" | "Sc" | "Ti" | "Cr" | "Mn" | "Fe" | "Co" | "Ni" | "Cu" | "Zn" | "Ga" | "Ge" | "As" | "Se" | "Br" | "Kr" | "Rb" | "Sr" | "Zr" | "Nb" | "Mo" | "Tc" | "Ru" | "Rh" | "Pd" | "Ag" | "Cd" | "In" | "Sn" | "Sb" | "Te" | "Xe" | "Cs" | "Ba" | "La" | "Ce" | "Pr" | "Nd" | "Pm" | "Sm" | "Eu" | "Gd" | "Tb" | "Dy" | "Ho" | "Er" | "Tm" | "Yb" | "Lu" | "Hf" | "Ta" | "Re" | "Os" | "Ir" | "Pt" | "Au" | "Hg" | "Tl" | "Pb" | "Bi" | "Po" | "At" | "Rn" | "Fr" | "Ra" | "Ac" | "Th" | "Pa" | "Np" | "Pu" | "Am" | "Cm" | "Bk" | "Cf" | "Es" | "Fm" | "Md" | "No" | "Lr" | "Rf" | "Db" | "Sg" | "Bh" | "Hs" | "Mt" | "Ds" | "Rg" | "Cn" | "Nh" | "Fl" | "Mc" | "Lv" | "Ts" | "Og" | "Cl")
}

fn get_atomic_number(element: &str) -> Result<u8, String> {
    Ok(match element {
        "B" => 5, "C" => 6, "N" => 7, "O" => 8, "P" => 15, "S" => 16, "F" => 9, "I" => 53,
        "c" => 6, "n" => 7, "o" => 8, "s" => 16,
        "H" => 1, "He" => 2, "Li" => 3, "Be" => 4, "Ne" => 10,
        "Na" => 11, "Mg" => 12, "Al" => 13, "Si" => 14, "Ar" => 18, "K" => 19, "Ca" => 20,
        "Sc" => 21, "Ti" => 22, "V" => 23, "Cr" => 24, "Mn" => 25, "Fe" => 26, "Co" => 27, "Ni" => 28, "Cu" => 29, "Zn" => 30,
        "Ga" => 31, "Ge" => 32, "As" => 33, "Se" => 34, "Br" => 35, "Kr" => 36, "Rb" => 37, "Sr" => 38, "Y" => 39, "Zr" => 40,
        "Nb" => 41, "Mo" => 42, "Tc" => 43, "Ru" => 44, "Rh" => 45, "Pd" => 46, "Ag" => 47, "Cd" => 48, "In" => 49, "Sn" => 50,
        "Sb" => 51, "Te" => 52, "Xe" => 54, "Cs" => 55, "Ba" => 56, "La" => 57, "Ce" => 58, "Pr" => 59, "Nd" => 60,
        "Pm" => 61, "Sm" => 62, "Eu" => 63, "Gd" => 64, "Tb" => 65, "Dy" => 66, "Ho" => 67, "Er" => 68, "Tm" => 69, "Yb" => 70,
        "Lu" => 71, "Hf" => 72, "Ta" => 73, "W" => 74, "Re" => 75, "Os" => 76, "Ir" => 77, "Pt" => 78, "Au" => 79, "Hg" => 80,
        "Tl" => 81, "Pb" => 82, "Bi" => 83, "Po" => 84, "At" => 85, "Rn" => 86, "Fr" => 87, "Ra" => 88, "Ac" => 89, "Th" => 90,
        "Pa" => 91, "U" => 92, "Np" => 93, "Pu" => 94, "Am" => 95, "Cm" => 96, "Bk" => 97, "Cf" => 98, "Es" => 99, "Fm" => 100,
        "Md" => 101, "No" => 102, "Lr" => 103, "Rf" => 104, "Db" => 105, "Sg" => 106, "Bh" => 107, "Hs" => 108, "Mt" => 109,
        "Ds" => 110, "Rg" => 111, "Cn" => 112, "Nh" => 113, "Fl" => 114, "Mc" => 115, "Lv" => 116, "Ts" => 117, "Og" => 118,
        "Cl" => 17,
        _ => return Err(format!("Invalid element: {}", element)),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_simple_atom() {
        let mut parser = Parser::new("CCO");
        let mol = parser.parse().unwrap();

        assert_eq!(mol.atoms.len(), 3);
        assert_eq!(mol.atoms[0].atomic_number, 6);
        assert_eq!(mol.atoms[1].atomic_number, 6);
        assert_eq!(mol.atoms[2].atomic_number, 8);
    }

    #[test]
    fn test_parse_with_bonds() {
        let mut parser = Parser::new("C=C-C");
        let mol = parser.parse().unwrap();

        assert_eq!(mol.atoms.len(), 3);
        assert_eq!(mol.bonds.len(), 2);
        assert_eq!(mol.bonds[0].bond_type, BondType::Double);
        assert_eq!(mol.bonds[1].bond_type, BondType::Single);
    }

    #[test]
    fn test_parse_with_branch() {
        let mut parser = Parser::new("CC(C)C");
        let mol = parser.parse().unwrap();

        assert_eq!(mol.atoms.len(), 4);
        assert_eq!(mol.bonds.len(), 3);

        assert_eq!(mol.bonds[0].atom1_idx, 0);
        assert_eq!(mol.bonds[0].atom2_idx, 1);

        assert_eq!(mol.bonds[1].atom1_idx, 1);
        assert_eq!(mol.bonds[1].atom2_idx, 2);

        assert_eq!(mol.bonds[2].atom1_idx, 1);
        assert_eq!(mol.bonds[2].atom2_idx, 3);
    }

    #[test]
    fn test_parse_with_ring_closure() {
        let mut parser = Parser::new("C1CCCCC1");
        let mol = parser.parse().unwrap();

        assert_eq!(mol.atoms.len(), 6);
        assert_eq!(mol.bonds.len(), 6);

        assert_eq!(mol.bonds[5].atom1_idx, 0);
        assert_eq!(mol.bonds[5].atom2_idx, 5);
    }

    #[test]
    fn test_parse_bracket_atom() {
        let mut parser = Parser::new("[13C+]");
        let mol = parser.parse().unwrap();

        assert_eq!(mol.atoms.len(), 1);
        assert_eq!(mol.atoms[0].atomic_number, 6);
        assert_eq!(mol.atoms[0].isotope, 13);
        assert_eq!(mol.atoms[0].charge, 1);
    }

    #[test]
    fn test_parse_bracket_atom_with_hydrogens() {
        let mut parser = Parser::new("[CH4]");
        let mol = parser.parse().unwrap();

        assert_eq!(mol.atoms.len(), 1);
        assert_eq!(mol.atoms[0].atomic_number, 6);
        assert_eq!(mol.atoms[0].num_explicit_hs, 4);
    }

    #[test]
    fn test_parse_chirality() {
        let mut parser = Parser::new("F[C@H](Cl)Br");
        let mol = parser.parse().unwrap();

        assert_eq!(mol.atoms.len(), 4);
        assert_eq!(mol.atoms[1].chiral_type, ChiralType::TetrahedralCcw);
    }

    #[test]
    fn test_parse_chirality_in_bracket() {
        let mut parser = Parser::new("[C@H](F)(Cl)Br");
        let mol = parser.parse().unwrap();

        assert_eq!(mol.atoms.len(), 4);
        assert_eq!(mol.atoms[0].chiral_type, ChiralType::TetrahedralCcw);
    }

    #[test]
    fn test_parse_bond_direction() {
        let mut parser = Parser::new("C/C=C/C");
        let mol = parser.parse().unwrap();

        assert_eq!(mol.bonds.len(), 3);
        assert_eq!(mol.bonds[0].direction, BondDirection::Up);
        assert_eq!(mol.bonds[1].bond_type, BondType::Double);
        assert_eq!(mol.bonds[1].direction, BondDirection::None);
        assert_eq!(mol.bonds[2].direction, BondDirection::Up);
    }
}