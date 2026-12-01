//! Prompts for the two adapters, byte-identical to the formats the models
//! were fine-tuned on (paper Tables 21 and 22, and the demo server that
//! accompanies the published adapters). The target is written as a
//! one-element Python list and the precursors as a Python list, both with
//! Python `repr` quoting, because that is what the training data contained.
use crate::ptype::types_present;

pub const SYSTEM_PROMPT: &str = "You are an expert solid-state chemist planning a material synthesis.";

pub const OPERATIONS: [&str; 7] = ["heating", "sintering", "annealing", "mixing", "shaping", "quenching", "drying"];

const GROUP_LIST_PP: &str = "['oxide', 'alloy', 'phosphate', 'pyrophosphate', 'halide', 'oxyhalide', 'carbide', 'nitride', 'selenide', 'sulfide', 'other']";
const GROUP_LIST_SOP: &str = "['oxide', 'alloy', 'phosphate', 'pyrophosphate', 'halide', 'oxyhalide',\n 'carbide', 'nitride', 'selenide', 'sulfide', 'other']";

fn py_non_printable(c: char) -> bool {
    let u = c as u32;
    u < 0x20
        || (0x7f..=0xa0).contains(&u)
        || u == 0xad
        || (0x2000..=0x200f).contains(&u)
        || (0x2028..=0x202f).contains(&u)
        || (0x205f..=0x206f).contains(&u)
        || u == 0x3000
        || u == 0xfeff
        || (0xd800..=0xdfff).contains(&u)
        || (0xe000..=0xf8ff).contains(&u)
        || (0xfff9..=0xfffb).contains(&u)
}

/// Python's `repr(str)`: single quotes unless the text holds a single quote
/// and no double quote. Non-printable characters use Python's escapes for
/// the common cases (control characters, Unicode spaces and format marks).
pub fn py_repr(s: &str) -> String {
    let q = if s.contains('\'') && !s.contains('"') { '"' } else { '\'' };
    let mut out = String::with_capacity(s.len() + 2);
    out.push(q);
    for c in s.chars() {
        match c {
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if c == q => {
                out.push('\\');
                out.push(c);
            }
            c if py_non_printable(c) => {
                let u = c as u32;
                if u < 0x100 {
                    out.push_str(&format!("\\x{u:02x}"));
                } else {
                    out.push_str(&format!("\\u{u:04x}"));
                }
            }
            c => out.push(c),
        }
    }
    out.push(q);
    out
}

/// Python's `str(list_of_str)`.
pub fn py_list<S: AsRef<str>>(items: &[S]) -> String {
    let parts: Vec<String> = items.iter().map(|s| py_repr(s.as_ref())).collect();
    format!("[{}]", parts.join(", "))
}

/// User message for precursor prediction (PP).
pub fn pp_prompt(formula: &str) -> String {
    format!(
        "Task:\nGiven the target compound {}, first classify its material group and must select the precursor needed to synthesize the target. Typically, two or more precursors are required.\nThe possible material groups are: {GROUP_LIST_PP}.\nOutput format:\n[['material group'], ['precursor1', 'precursor2', ..., 'precursorN']]\nReturn only the Python list of single-quoted strings with no extra text or explanation.",
        py_list(&[formula])
    )
}

/// The `[PRECURSOR_TYPES]` block that opens the SOP prompt.
pub fn precursor_types_block<S: AsRef<str>>(precursors: &[S]) -> String {
    format!("[PRECURSOR_TYPES]\ntypes_present: {}\n[/PRECURSOR_TYPES]\n", types_present(precursors).join(", "))
}

/// User message for synthesis operation prediction (SOP).
///
/// `context = None` is the format of the published `sop/` adapter (trained
/// without synthesis context). `Some(text)` is the training format of the
/// paper's main SOP models, with `text` from [`context_text`].
pub fn sop_prompt<S: AsRef<str>>(formula: &str, precursors: &[S], context: Option<&str>) -> String {
    let head = format!(
        "{}\n\nTask:\nGiven the target compound {}, first classify its material group,\nthen based on the selected precursors {},\npropose one plausible synthesis operation sequence using only the following operations:\n['heating', 'sintering', 'annealing', 'mixing', 'shaping', 'quenching', 'drying'].\n\n",
        precursor_types_block(precursors),
        py_list(&[formula]),
        py_list(precursors)
    );
    let ctx = match context {
        Some(k) => format!("Synthesis context:{k}\n"),
        None => String::new(),
    };
    let tail_end = if context.is_some() { "\n\n" } else { "\n" };
    format!(
        "{head}{ctx}\nTypically, two or more precursors are required.\n\nThe possible material groups are:\n{GROUP_LIST_SOP}.\n\nOutput format:\n[['material group'], ['precursor_type1', 'precursor_type2', ..., 'precursor_typeK'], ['precursor1', 'precursor2', ..., 'precursorN'], ['op1', 'op2', ..., 'opM']]\n\nReturn only the Python list of single-quoted strings with no extra text or explanation.{tail_end}"
    )
}

/// The synthesis-context sentence built from the five title-derived fields
/// (paper Appendix C.1). Missing fields are written as `None`, as in training.
pub fn context_text(host: &str, dopant: &str, material_class: &str, property: &str, composition_control: &str) -> String {
    format!(
        "Host material: {host}. Dopant or substitution: {dopant}. Material class: {material_class}. Functional property: {property}. Composition control: {composition_control}."
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn repr() {
        assert_eq!(py_list(&["Sr3Sm(PO4)3"]), "['Sr3Sm(PO4)3']");
        assert_eq!(py_repr("a'b"), "\"a'b\"");
        assert_eq!(py_repr("a'b\""), "'a\\'b\"'");
    }
}
