use std::cmp::Ordering;
use std::fmt;
use std::ops::{Add, Mul, Neg, Sub};

// A small epsilon for float comparisons to handle precision errors.
const EPSILON: f64 = 1e-9;

// Represents a single term in a polynomial, e.g., 3.0 * x^2 * y^1
#[derive(Debug, Clone, PartialEq)]
pub struct Term {
    pub coeff: f64,
    pub exponents: Vec<usize>, // e.g., [2, 1] for x^2*y^1
}

// Graded lexicographic order (grlex).
// 1. Compare by total degree.
// 2. If degrees are equal, use lexicographic order as a tie-breaker.
impl Ord for Term {
    fn cmp(&self, other: &Self) -> Ordering {
        let self_degree: usize = self.exponents.iter().sum();
        let other_degree: usize = other.exponents.iter().sum();

        // Compare total degree first
        match self_degree.cmp(&other_degree) {
            Ordering::Equal => {
                // If degrees are equal, use lexicographic order
                self.exponents.cmp(&other.exponents)
            }
            ord => ord,
        }
    }
}

impl PartialOrd for Term {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Eq for Term {}

impl Term {
    pub fn new(coeff: f64, exponents: Vec<usize>) -> Self {
        Term { coeff, exponents }
    }

    // Checks if the term's coefficient is effectively zero.
    pub fn is_zero(&self) -> bool {
        self.coeff.abs() < EPSILON
    }
    
    // Checks if one term's monomial divides another's.
    fn divides(&self, other: &Term) -> bool {
        self.exponents.iter().zip(&other.exponents).all(|(s, o)| s <= o)
    }
}

// Represents a polynomial as a sorted list of terms.
#[derive(Debug, Clone, PartialEq)]
pub struct Polynomial {
    pub terms: Vec<Term>,
}

// Custom display for pretty-printing polynomials.
impl fmt::Display for Polynomial {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.terms.is_empty() {
            return write!(f, "0");
        }
        let mut parts = Vec::new();
        for (i, term) in self.terms.iter().enumerate() {
            let sign = if term.coeff > 0.0 {
                if i == 0 { "" } else { "+ " }
            } else {
                if i == 0 { "- " } else { "- " }
            };
            let coeff_val = term.coeff.abs();
            let coeff_str = if (coeff_val - 1.0).abs() < EPSILON && !term.exponents.iter().all(|&e| e == 0) {
                 "".to_string()
            } else {
                format!("{:.2} ", coeff_val)
            };

            let vars_str: String = term.exponents
                .iter()
                .enumerate()
                .filter(|&(_, &exp)| exp > 0)
                .map(|(idx, &exp)| {
                    let var = std::char::from_u32('x' as u32 + idx as u32).unwrap_or('?');
                    if exp == 1 { format!("{}", var) } else { format!("{}^{}", var, exp) }
                })
                .collect::<Vec<_>>()
                .join("");

            parts.push(format!("{}{}{}", sign, coeff_str, vars_str));
        }
        write!(f, "{}", parts.join(" "))
    }
}


impl Polynomial {
    // Creates a new polynomial, ensuring terms are sorted and simplified.
    pub fn new(mut terms: Vec<Term>) -> Self {
        terms.retain(|t| !t.is_zero());
        terms.sort_by(|a, b| b.cmp(a)); // Sort in descending order

        if terms.is_empty() {
            return Polynomial { terms: vec![] };
        }
        
        // Combine like terms
        let mut simplified = vec![terms[0].clone()];
        for term in terms.iter().skip(1) {
            let last = simplified.last_mut().unwrap();
            if last.exponents == term.exponents {
                last.coeff += term.coeff;
            } else {
                simplified.push(term.clone());
            }
        }
        
        simplified.retain(|t| !t.is_zero());

        Polynomial { terms: simplified }
    }

    // Gets the leading term (LT) of the polynomial.
    pub fn leading_term(&self) -> Option<Term> {
        self.terms.first().cloned()
    }
    
    // Checks if the polynomial is the zero polynomial.
    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }
}

// --- Polynomial Arithmetic ---

impl Neg for Polynomial {
    type Output = Self;
    fn neg(self) -> Self::Output {
        let negated_terms = self.terms.into_iter().map(|mut t| {
            t.coeff = -t.coeff;
            t
        }).collect();
        Polynomial::new(negated_terms)
    }
}

impl Add for Polynomial {
    type Output = Self;
    fn add(self, rhs: Self) -> Self::Output {
        let mut combined_terms = self.terms;
        combined_terms.extend(rhs.terms);
        Polynomial::new(combined_terms)
    }
}

impl Sub for Polynomial {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self::Output {
        self + (-rhs)
    }
}

impl Mul for Polynomial {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self::Output {
        let mut new_terms = Vec::new();
        for t1 in &self.terms {
            for t2 in &rhs.terms {
                let new_coeff = t1.coeff * t2.coeff;
                let new_exponents = t1.exponents.iter().zip(&t2.exponents)
                                     .map(|(e1, e2)| e1 + e2)
                                     .collect();
                new_terms.push(Term::new(new_coeff, new_exponents));
            }
        }
        Polynomial::new(new_terms)
    }
}


// --- Core Gröbner Basis Logic ---

// Computes the S-polynomial: S(f, g)
pub fn s_polynomial(f: &Polynomial, g: &Polynomial) -> Polynomial {
    let lt_f = f.leading_term().unwrap();
    let lt_g = g.leading_term().unwrap();

    let lcm_exponents: Vec<usize> = lt_f.exponents.iter().zip(&lt_g.exponents)
                                        .map(|(&e1, &e2)| e1.max(e2))
                                        .collect();

    let t_f_exp: Vec<usize> = lcm_exponents.iter().zip(&lt_f.exponents).map(|(l, e)| l - e).collect();
    let t_g_exp: Vec<usize> = lcm_exponents.iter().zip(&lt_g.exponents).map(|(l, e)| l - e).collect();
    
    let poly_f_multiplier = Polynomial::new(vec![Term::new(1.0 / lt_f.coeff, t_f_exp)]);
    let poly_g_multiplier = Polynomial::new(vec![Term::new(1.0 / lt_g.coeff, t_g_exp)]);

    (f.clone() * poly_f_multiplier) - (g.clone() * poly_g_multiplier)
}


// Reduces polynomial p by a set of polynomials F (multivariate division).
pub fn reduce(p: Polynomial, f: &[Polynomial]) -> Polynomial {
    let mut remainder = p.clone();
    let mut changed = true;

    while !remainder.is_zero() && changed {
        changed = false;
        if let Some(lt_r) = remainder.leading_term() {
            for divisor in f {
                if let Some(lt_d) = divisor.leading_term() {
                    // If LT(divisor) divides LT(remainder)
                    if lt_d.divides(&lt_r) {
                        let exp_diff: Vec<usize> = lt_r.exponents.iter().zip(&lt_d.exponents)
                                                       .map(|(r, d)| r - d).collect();
                        let coeff_ratio = lt_r.coeff / lt_d.coeff;
                        
                        let scale_poly = Polynomial::new(vec![Term::new(coeff_ratio, exp_diff)]);
                        
                        remainder = remainder - (divisor.clone() * scale_poly);
                        changed = true;
                        break; // Restart with the new remainder
                    }
                }
            }
        }
    }
    Polynomial::new(remainder.terms) // Final cleanup
}

// Buchberger's algorithm.
pub fn buchberger_incomplete(initial_basis: &[Polynomial], max_iters: usize) -> Vec<Polynomial> {
    let mut g = initial_basis.to_vec();
    let mut pairs: Vec<(usize, usize)> = Vec::new();

    for i in 0..g.len() {
        for j in (i + 1)..g.len() {
            pairs.push((i, j));
        }
    }
    
    let mut iter_count = 0;
    while !pairs.is_empty() && iter_count < max_iters {
        let (i, j) = pairs.remove(0);
        let p1 = &g[i];
        let p2 = &g[j];

        let s_poly = s_polynomial(p1, p2);
        let remainder = reduce(s_poly, &g);

        if !remainder.is_zero() {
            let new_poly_idx = g.len();
            // Add new pairs for the newly added polynomial
            for k in 0..new_poly_idx {
                pairs.push((k, new_poly_idx));
            }
            g.push(remainder);
        }
        iter_count += 1;
    }
    g
}