// src/main.rs

// Declare the grobner module
mod grobner;

use grobner::{Polynomial, Term, buchberger_incomplete};

fn print_basis(title: &str, basis: &[Polynomial]) {
    println!("{}", title);
    for (i, p) in basis.iter().enumerate() {
        println!("  f_{}: {}", i + 1, p);
    }
    println!();
}

fn main() {
    // --- Example 1: A simple system in variables x, y ---
    // f1 = x^2 - y
    // f2 = x^3 - z (let's use y for z, so x^3-y)
    // Variables: [x, y]
    println!("--- Example 1: Simple System ---");
    let f1 = Polynomial::new(vec![
        Term::new(1.0, vec![2, 0]), // x^2
        Term::new(-1.0, vec![0, 1]), // -y
    ]);
    let f2 = Polynomial::new(vec![
        Term::new(1.0, vec![3, 0]), // x^3
        Term::new(-1.0, vec![0, 1]), // -y (as z)
    ]);
    let initial_basis1 = vec![f1, f2];
    print_basis("Initial Basis:", &initial_basis1);
    
    // The S-poly is x*f1 - f2 = (x^3 - xy) - (x^3 - y) = -xy + y.
    let grobner_basis1 = buchberger_incomplete(&initial_basis1, 5);
    print_basis("Incomplete Gröbner Basis (after 5 iterations):", &grobner_basis1);

    // --- Example 2: From Cox, Little, O'Shea ---
    // f1 = xy - 1
    // f2 = xz - 1
    // Variables: [x, y, z]
    println!("--- Example 2: Cox, Little, O'Shea ---");
    let f3 = Polynomial::new(vec![
        Term::new(1.0, vec![1, 1, 0]), // xy
        Term::new(-1.0, vec![0, 0, 0]), // -1
    ]);
    let f4 = Polynomial::new(vec![
        Term::new(1.0, vec![1, 0, 1]), // xz
        Term::new(-1.0, vec![0, 0, 0]), // -1
    ]);
    let initial_basis2 = vec![f3, f4];
    print_basis("Initial Basis:", &initial_basis2);

    // The S-poly is z*f1 - y*f2 = z(xy-1) - y(xz-1) = -z + y.
    let grobner_basis2 = buchberger_incomplete(&initial_basis2, 5);
    print_basis("Incomplete Gröbner Basis (after 5 iterations):", &grobner_basis2);

    // --- Example 3: Katsura-3 System ---
    // A more complex, classic benchmark system.
    // u1 = x + 2y + 2z - 1
    // u2 = x^2 + 2y^2 + 2z^2 - x
    // u3 = 2xy + 2yz - y
    // Variables: [x, y, z]
    println!("--- Example 3: Katsura-3 System ---");
    let k1 = Polynomial::new(vec![
        Term::new(1.0, vec![1, 0, 0]),  // x
        Term::new(2.0, vec![0, 1, 0]),  // 2y
        Term::new(2.0, vec![0, 0, 1]),  // 2z
        Term::new(-1.0, vec![0, 0, 0]), // -1
    ]);
    let k2 = Polynomial::new(vec![
        Term::new(1.0, vec![2, 0, 0]),  // x^2
        Term::new(2.0, vec![0, 2, 0]),  // 2y^2
        Term::new(2.0, vec![0, 0, 2]),  // 2z^2
        Term::new(-1.0, vec![1, 0, 0]),  // -x
    ]);
    let k3 = Polynomial::new(vec![
        Term::new(2.0, vec![1, 1, 0]),  // 2xy
        Term::new(2.0, vec![0, 1, 1]),  // 2yz
        Term::new(-1.0, vec![0, 1, 0]),  // -y
    ]);
    let initial_basis3 = vec![k1, k2, k3];
    print_basis("Initial Basis:", &initial_basis3);

    let grobner_basis3 = buchberger_incomplete(&initial_basis3, 10);
    print_basis("Incomplete Gröbner Basis (after 10 iterations):", &grobner_basis3);
}