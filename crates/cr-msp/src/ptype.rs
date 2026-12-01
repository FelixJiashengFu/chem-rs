//! Precursor types (Section 3.3.2): the rule used to build the training
//! data, in its priority order. "Co3O4" is an oxide, not a carbonate.
pub const TYPE_ORDER: [&str; 6] = ["carbonate", "nitrate", "ammonium", "phosphate", "oxide", "other"];

pub fn precursor_type(p: &str) -> &'static str {
    let clean: String = p.chars().filter(|&c| c != ' ').collect();
    let low = clean.to_lowercase();
    if low.contains("no3") {
        return "nitrate";
    }
    if low.contains("nh4") {
        return "ammonium";
    }
    if low.contains("po4") {
        return "phosphate";
    }
    if low.contains("co3") && (clean.contains("CO3") || !clean.contains("Co")) {
        return "carbonate";
    }
    if clean.contains('O') { "oxide" } else { "other" }
}

/// Types present in a precursor set, unique, in [`TYPE_ORDER`].
pub fn types_present<S: AsRef<str>>(precursors: &[S]) -> Vec<&'static str> {
    let seen: Vec<&str> = precursors.iter().map(|p| precursor_type(p.as_ref())).collect();
    TYPE_ORDER.iter().copied().filter(|t| seen.contains(t)).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn types() {
        assert_eq!(types_present(&["(NH4)2HPO4", "Sm2O3", "SrCO3"]), vec!["carbonate", "ammonium", "oxide"]);
        assert_eq!(precursor_type("Co3O4"), "oxide");
        assert_eq!(precursor_type("CoCO3"), "carbonate");
        assert_eq!(precursor_type("NH4NO3"), "nitrate");
        assert_eq!(precursor_type("Ni"), "other");
    }
}
