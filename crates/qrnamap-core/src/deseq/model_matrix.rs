//! The model matrix of a design formula, as R's `model.matrix` builds it with treatment contrasts, and DESeq2's
//! coefficient names (`renameModelMatrixColumns`, `make.names`).
//!
//! Terms: `a * b` expands to `a + b + a:b` (`:` binds tighter than `*`, which binds tighter than `+`); repeated terms
//! are dropped; terms are ordered by degree, then by first appearance; the variables of an interaction are ordered by
//! their first appearance in the formula, and in its columns the first variable varies fastest. Factor levels are in
//! C-locale (byte) order with the reference level first. Numeric variables enter as they are.
//!
//! Only hierarchical designs are built: every interaction's margins must be terms too (otherwise R switches some factors
//! to full dummy coding, which the port does not do and refuses with a message).

use super::checks::{check_model_matrix, input, DeseqError};
use super::linalg::Mat;
use crate::design::Design;

/// The values of one design variable, one per sample.
#[derive(Debug, Clone, PartialEq)]
pub enum Values {
    Factor(Vec<String>),
    Numeric(Vec<f64>),
}

/// A design variable (a sample-sheet column).
#[derive(Debug, Clone, PartialEq)]
pub struct Variable {
    pub name: String,
    pub values: Values,
}

/// A built model matrix.
#[derive(Debug, Clone, PartialEq)]
pub struct ModelMatrix {
    /// Samples × coefficients.
    pub x: Mat,
    /// R's `model.matrix` column names, e.g. `(Intercept)`, `conditiontreated`, `typesingle:conditiontreated`.
    pub columns: Vec<String>,
    /// DESeq2's coefficient names, e.g. `Intercept`, `condition_treated_vs_untreated`, `typesingle.conditiontreated`.
    pub coefficients: Vec<String>,
    /// The levels of each factor in the design, reference first.
    pub levels: Vec<(String, Vec<String>)>,
    /// The design's variables in order of first appearance.
    pub variables: Vec<String>,
    /// Each factor's value per sample.
    pub factor_values: Vec<(String, Vec<String>)>,
}

impl ModelMatrix {
    /// The levels of factor `name`, reference first.
    pub fn levels_of(&self, name: &str) -> Option<&[String]> {
        self.levels.iter().find(|(n, _)| n == name).map(|(_, l)| l.as_slice())
    }
}

/// Build the model matrix of `design` over `vars` (each with one value per sample). `reference` gives the contrast
/// factor and its reference level, which goes first among its levels; other factors' levels are in byte order.
pub fn model_matrix(design: &Design, vars: &[Variable], reference: Option<(&str, &str)>) -> Result<ModelMatrix, DeseqError> {
    let m = vars.first().map_or(0, |v| match &v.values {
        Values::Factor(f) => f.len(),
        Values::Numeric(x) => x.len(),
    });
    // Variables in order of first appearance.
    let mut order: Vec<&str> = Vec::new();
    for t in design.terms() {
        if !order.contains(&t.as_str()) {
            order.push(t);
        }
    }
    let var = |name: &str| -> Result<&Variable, DeseqError> {
        vars.iter().find(|v| v.name == name).ok_or_else(|| DeseqError::Input(format!("no values for design variable {name}")))
    };

    // Levels and NA checks.
    let mut levels: Vec<(String, Vec<String>)> = Vec::new();
    for &name in &order {
        let v = var(name)?;
        match &v.values {
            Values::Factor(f) => {
                if f.len() != m {
                    return Err(DeseqError::Input(format!("design variable {name} has {} values for {m} samples", f.len())));
                }
                if f.iter().any(|s| s.is_empty() || s == "NA") {
                    return Err(input("variables in the design formula cannot have NA values"));
                }
                let mut l: Vec<String> = f.clone();
                l.sort();
                l.dedup();
                if let Some((rf, rl)) = reference {
                    if rf == name {
                        let pos = l.iter().position(|x| x == rl).ok_or_else(|| {
                            DeseqError::Input(format!("the reference level {rl} is not a level of {name}"))
                        })?;
                        let r = l.remove(pos);
                        l.insert(0, r);
                    }
                }
                if l.len() < 2 {
                    return Err(DeseqError::Input(format!(
                        "contrasts can be applied only to factors with 2 or more levels (design variable {name})"
                    )));
                }
                levels.push((name.to_string(), l));
            }
            Values::Numeric(x) => {
                if x.len() != m {
                    return Err(DeseqError::Input(format!("design variable {name} has {} values for {m} samples", x.len())));
                }
                if x.iter().any(|v| !v.is_finite()) {
                    return Err(input("variables in the design formula cannot have NA values"));
                }
            }
        }
    }
    if let Some((rf, _)) = reference {
        if !levels.iter().any(|(n, _)| n == rf) {
            return Err(DeseqError::Input(format!("the contrast variable {rf} is not a factor in the design")));
        }
    }

    // Terms as sets of variable indices (into `order`), each sorted.
    let terms = expand_terms(design, &order)?;
    for t in &terms {
        if t.len() > 1 {
            for k in 0..t.len() {
                let margin: Vec<usize> = t.iter().enumerate().filter(|&(i, _)| i != k).map(|(_, &v)| v).collect();
                if !terms.contains(&margin) {
                    let name: Vec<&str> = t.iter().map(|&i| order[i]).collect();
                    let margin: Vec<&str> = margin.iter().map(|&i| order[i]).collect();
                    return Err(DeseqError::Unsupported(format!(
                        "the interaction {} without the term {} needs a coding R chooses for non-hierarchical designs",
                        name.join(":"),
                        margin.join(":")
                    )));
                }
            }
        }
    }

    // Columns.
    let mut columns: Vec<String> = vec!["(Intercept)".to_string()];
    let mut cols: Vec<Vec<f64>> = vec![vec![1.0; m]];
    for t in &terms {
        // Start with the empty product, then multiply in each variable; the first variable varies fastest.
        let mut parts: Vec<(String, Vec<f64>)> = vec![(String::new(), vec![1.0; m])];
        for &vi in t {
            let name = order[vi];
            let own: Vec<(String, Vec<f64>)> = match &var(name)?.values {
                Values::Numeric(x) => vec![(name.to_string(), x.clone())],
                Values::Factor(f) => {
                    let l = &levels.iter().find(|(n, _)| n == name).unwrap().1;
                    l[1..]
                        .iter()
                        .map(|lv| (format!("{name}{lv}"), f.iter().map(|s| if s == lv { 1.0 } else { 0.0 }).collect()))
                        .collect()
                }
            };
            let mut next = Vec::new();
            for (on, ov) in &own {
                for (pn, pv) in &parts {
                    let n = if pn.is_empty() { on.clone() } else { format!("{pn}:{on}") };
                    next.push((n, pv.iter().zip(ov).map(|(a, b)| a * b).collect()));
                }
            }
            parts = next;
        }
        for (n, v) in parts {
            if columns.len() >= 1024 {
                return Err(DeseqError::Input(
                    "the design expands to more than 1024 model matrix columns, which is not supported".to_string(),
                ));
            }
            columns.push(n);
            cols.push(v);
        }
    }
    let p = cols.len();
    let mut x = Mat::zeros(m, p);
    for (k, c) in cols.iter().enumerate() {
        for i in 0..m {
            x[(i, k)] = c[i];
        }
    }

    // DESeq2's names: "(Intercept)" -> "Intercept", make.names, then factor main effects as factor_level_vs_ref.
    let mut coefficients: Vec<String> =
        columns.iter().map(|c| make_names(if c == "(Intercept)" { "Intercept" } else { c })).collect();
    for (name, l) in &levels {
        for lv in &l[1..] {
            let from = make_names(&format!("{name}{lv}"));
            let to = make_names(&format!("{name}_{lv}_vs_{}", l[0]));
            if let Some(k) = coefficients.iter().position(|c| *c == from) {
                coefficients[k] = to;
            }
        }
    }
    check_model_matrix(&x, &columns)?;
    let factor_values = levels
        .iter()
        .map(|(name, _)| match &var(name).unwrap().values {
            Values::Factor(f) => (name.clone(), f.clone()),
            Values::Numeric(_) => unreachable!(),
        })
        .collect();
    Ok(ModelMatrix { x, columns, coefficients, levels, variables: order.iter().map(|s| s.to_string()).collect(), factor_values })
}

/// Expand the formula into terms (sets of indices into `order`), dropping repeats, ordered by degree then appearance.
fn expand_terms(design: &Design, order: &[&str]) -> Result<Vec<Vec<usize>>, DeseqError> {
    let idx = |name: &str| order.iter().position(|o| *o == name).unwrap();
    let names = design.terms();
    let ops = design.ops();
    // Split into `+` groups; in each, `*`-separated chunks of `:`-joined variables.
    let mut groups: Vec<Vec<Vec<usize>>> = vec![vec![vec![idx(&names[0])]]];
    for (k, op) in ops.iter().enumerate() {
        let v = idx(&names[k + 1]);
        match op {
            '+' => groups.push(vec![vec![v]]),
            '*' => groups.last_mut().unwrap().push(vec![v]),
            _ => groups.last_mut().unwrap().last_mut().unwrap().push(v),
        }
    }
    let mut terms: Vec<Vec<usize>> = Vec::new();
    for chunks in &groups {
        let k = chunks.len();
        if k >= 32 || (1u64 << k) > 4096 {
            return Err(DeseqError::Input(format!(
                "the design joins {k} factors with '*', which expands to too many model matrix columns; \
                 split the design or use '+' for additive terms"
            )));
        }
        for mask in 1u64..(1u64 << k) {
            let mut t: Vec<usize> = chunks
                .iter()
                .enumerate()
                .filter(|(i, _)| mask & (1u64 << i) != 0)
                .flat_map(|(_, c)| c.iter().copied())
                .collect();
            t.sort_unstable();
            t.dedup();
            if !terms.contains(&t) {
                terms.push(t);
            }
        }
    }
    terms.sort_by_key(|t| t.len()); // stable
    Ok(terms)
}

/// R's `make.names` (without `unique`), for ASCII names: characters other than letters, digits, `.` and `_` become
/// `.`; a name that does not start with a letter, or with `.` not followed by a digit, gets an `X` in front; reserved
/// words get a `.` after.
pub fn make_names(s: &str) -> String {
    let mut out: String = s.chars().map(|c| if c.is_ascii_alphanumeric() || c == '.' || c == '_' { c } else { '.' }).collect();
    let b = out.as_bytes();
    let ok_start = match b.first() {
        Some(c) if c.is_ascii_alphabetic() => true,
        Some(b'.') => !b.get(1).is_some_and(|c| c.is_ascii_digit()),
        _ => false,
    };
    if !ok_start {
        out.insert(0, 'X');
    }
    const RESERVED: [&str; 17] = [
        "if", "else", "repeat", "while", "function", "for", "next", "break", "TRUE", "FALSE", "NULL", "Inf", "NaN", "NA",
        "NA_integer_", "NA_real_", "NA_character_",
    ];
    if RESERVED.contains(&out.as_str()) || out == "in" {
        out.push('.');
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sheet::ColType;

    #[test]
    fn expand_terms_overflow_guard() {
        let vars: Vec<String> = (0..32).map(|i| format!("v{i}")).collect();
        let cols: Vec<(String, ColType)> = vars.iter().map(|v| (v.clone(), ColType::Numeric)).collect();
        let formula = format!("~ {}", vars.join(" * "));
        let design = Design::parse(&formula, &cols).unwrap();
        let order: Vec<&str> = vars.iter().map(|s| s.as_str()).collect();
        let res = expand_terms(&design, &order);
        assert!(res.is_err());
        let err = res.unwrap_err().to_string();
        assert!(err.contains("expands to too many model matrix columns"), "{err}");
    }

    #[test]
    fn expand_terms_normal() {
        let cols = vec![
            ("a".to_string(), ColType::Factor),
            ("b".to_string(), ColType::Factor),
        ];
        let design = Design::parse("~ a * b", &cols).unwrap();
        let order = ["a", "b"];
        let terms = expand_terms(&design, &order).unwrap();
        // a, b, a:b
        assert_eq!(terms.len(), 3);
        assert_eq!(terms[0], vec![0]);
        assert_eq!(terms[1], vec![1]);
        assert_eq!(terms[2], vec![0, 1]);
    }
}
