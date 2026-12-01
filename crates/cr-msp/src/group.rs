//! Material group of a target, the intermediate variable of the paper's
//! decision chain (Section 3.1). The rule takes the "anion part" of the
//! composition, every element outside the inorganic cation list below, and
//! reduces it to an integer formula the way pymatgen's
//! `get_integer_formula_and_factor(max_denominator=10000)` does. The rule
//! itself goes back to ElemwiseRetro (KAIST AMSG); this is an independent
//! implementation of it.
use crate::formula::{atomic_number, py_round, Composition};

pub const GROUPS: [&str; 11] = [
    "oxide", "alloy", "phosphate", "pyrophosphate", "halide", "oxyhalide", "carbide", "nitride", "selenide",
    "sulfide", "other",
];

/// Cation-side elements: alkali, alkaline-earth, transition, lanthanide,
/// actinide, post-transition metals and metalloids. P, S, Se and the
/// non-metals, noble gases and artificial elements are not in it.
pub const INORGANIC: &[&str] = &[
    "Li", "Na", "K", "Rb", "Cs", "Be", "Mg", "Ca", "Sr", "Ba", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni",
    "Cu", "Zn", "Y", "Zr", "Nb", "Mo", "Ru", "Rh", "Pd", "Ag", "Cd", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt",
    "Au", "Hg", "La", "Ce", "Pr", "Nd", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Ac", "Th",
    "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "Al", "Ga", "In", "Sn", "Tl",
    "Pb", "Bi", "B", "Si", "Ge", "As", "Sb", "Te",
];

fn is_inorganic(z: usize) -> bool {
    static TABLE: std::sync::OnceLock<[bool; 119]> = std::sync::OnceLock::new();
    TABLE.get_or_init(|| {
        let mut t = [false; 119];
        for s in INORGANIC {
            t[atomic_number(s).unwrap()] = true;
        }
        t
    })[z]
}

/// pymatgen's `gcd_float(numbers, tol)`.
fn gcd_float(numbers: &[f64], tol: f64) -> f64 {
    let pair = |mut a: f64, mut b: f64| {
        while b > tol {
            let r = a.rem_euclid(b);
            a = b;
            b = r;
        }
        a
    };
    let mut n = numbers[0];
    for &x in numbers {
        n = pair(n, x);
    }
    n
}

/// Anion part as (Z, reduced integer amount), in composition order.
pub fn anion_part(c: &Composition) -> Vec<(usize, i64)> {
    let an: Vec<(usize, f64)> = c.items.iter().copied().filter(|&(z, _)| !is_inorganic(z)).collect();
    if an.is_empty() {
        return Vec::new();
    }
    let vals: Vec<f64> = an.iter().map(|x| x.1).collect();
    let g = gcd_float(&vals, 1e-4);
    let ints: Vec<(usize, i64)> = an.iter().map(|&(z, v)| (z, py_round(v / g) as i64)).collect();
    let d = ints.iter().fold(0i64, |acc, &(_, n)| num_gcd(acc, n.abs())).max(1);
    ints.into_iter().filter(|&(_, n)| n != 0).map(|(z, n)| (z, n / d)).collect()
}

fn num_gcd(a: i64, b: i64) -> i64 { if b == 0 { a } else { num_gcd(b, a % b) } }

pub fn group_of(c: &Composition) -> &'static str {
    let an = anion_part(c);
    let z = |s: &str| atomic_number(s).unwrap();
    match an.as_slice() {
        [] => "alloy",
        [(e, _)] => match crate::formula::symbol(*e) {
            "O" => "oxide",
            "F" | "Cl" | "Br" | "I" => "halide",
            "C" => "carbide",
            "N" => "nitride",
            "H" => "hydride",
            "Se" => "selenide",
            "S" => "sulfide",
            _ => "other",
        },
        [(a, na), (b, nb)] => {
            let (p, o) = (z("P"), z("O"));
            let pair = |x: usize| if *a == x { Some(*na) } else if *b == x { Some(*nb) } else { None };
            if let (Some(np), Some(no)) = (pair(p), pair(o)) {
                if (np, no) == (1, 4) {
                    return "phosphate";
                }
                if (np, no) == (2, 7) {
                    return "pyrophosphate";
                }
            }
            let halo = ["F", "Cl", "Br", "I"].iter().any(|h| pair(z(h)).is_some());
            if halo && pair(o).is_some() { "oxyhalide" } else { "other" }
        }
        _ => "other",
    }
}

/// Group of a formula, or `None` if it does not parse.
pub fn material_group(formula: &str) -> Option<&'static str> {
    Composition::parse(formula).ok().map(|c| group_of(&c))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn groups() {
        assert_eq!(material_group("Sr3Sm(PO4)3"), Some("phosphate"));
        assert_eq!(material_group("La0.7Sr0.3MnO3"), Some("oxide"));
        assert_eq!(material_group("Na2Ti3O7"), Some("oxide"));
        assert_eq!(material_group("Ca2P2O7"), Some("pyrophosphate"));
        assert_eq!(material_group("NiAl"), Some("alloy"));
        assert_eq!(material_group("BiOCl"), Some("oxyhalide"));
        assert_eq!(material_group("Si3N4"), Some("nitride"));
        assert_eq!(material_group("CaCO3"), Some("other"));
        assert_eq!(material_group("Cu2Se"), Some("selenide"));
    }
}
