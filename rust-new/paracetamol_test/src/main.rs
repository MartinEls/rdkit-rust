use smiles_parser::parser::Parser;

fn main() {
    let smiles = "CC(=O)Nc1ccc(O)cc1";
    let mut parser = Parser::new(smiles);
    match parser.parse() {
        Ok(mol) => {
            println!("Successfully parsed paracetamol SMILES!");
            println!("Number of atoms: {}", mol.atoms.len());
            println!("Number of bonds: {}", mol.bonds.len());
        }
        Err(e) => {
            println!("Failed to parse paracetamol SMILES: {}", e);
        }
    }
}