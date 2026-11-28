//! The DESeq2 port's input checks and model-matrix rules on small hand-made cases: DESeq2's errors for bad counts and
//! designs, R's term expansion and column names, and the refusal of non-hierarchical interactions.

use qrnamap_core::deseq::checks::check_counts;
use qrnamap_core::deseq::linalg::Mat;
use qrnamap_core::deseq::model_matrix::{make_names, model_matrix, ModelMatrix, Values, Variable};
use qrnamap_core::deseq::size_factors::size_factors;
use qrnamap_core::deseq::DeseqError;
use qrnamap_core::design::Design;
use qrnamap_core::sheet::ColType;

fn factor(name: &str, v: &[&str]) -> Variable {
    Variable { name: name.into(), values: Values::Factor(v.iter().map(|s| s.to_string()).collect()) }
}

fn numeric(name: &str, v: &[f64]) -> Variable {
    Variable { name: name.into(), values: Values::Numeric(v.to_vec()) }
}

fn build(formula: &str, vars: &[Variable], reference: Option<(&str, &str)>) -> Result<ModelMatrix, DeseqError> {
    let cols: Vec<(String, ColType)> = vars
        .iter()
        .map(|v| (v.name.clone(), if matches!(v.values, Values::Factor(_)) { ColType::Factor } else { ColType::Numeric }))
        .collect();
    model_matrix(&Design::parse(formula, &cols).unwrap(), vars, reference)
}

fn message(e: DeseqError) -> String {
    e.to_string()
}

#[test]
fn counts_checks_give_deseq2_errors() {
    let ok = Mat::from_rows(&[vec![1.0, 2.0], vec![3.0, 3.0]]);
    assert!(check_counts(&ok).is_ok());
    let e = |rows: &[Vec<f64>]| message(check_counts(&Mat::from_rows(rows)).unwrap_err());
    assert!(e(&[vec![1.0, -1.0]]).contains("negative"));
    assert!(e(&[vec![1.0, 1.5]]).contains("not integers"));
    assert!(e(&[vec![1.0, f64::NAN]]).contains("NA values"));
    assert!(e(&[vec![2.0, 2.0], vec![5.0, 5.0]]).contains("all genes have equal values"));
    assert!(message(size_factors(&Mat::from_rows(&[vec![0.0, 2.0], vec![3.0, 0.0]])).unwrap_err()).contains("every gene contains at least one zero"));
}

#[test]
fn interaction_columns_follow_r() {
    let vars = [
        factor("type", &["single", "paired", "single", "paired", "single", "paired"]),
        factor("condition", &["trt", "trt", "ctl", "ctl", "trt", "ctl"]),
        numeric("score", &[0.5, 1.5, 2.0, -1.0, 3.0, 0.25]),
    ];
    let mm = build("~ type * condition", &vars, Some(("condition", "ctl"))).unwrap();
    assert_eq!(mm.columns, ["(Intercept)", "typesingle", "conditiontrt", "typesingle:conditiontrt"]);
    assert_eq!(mm.coefficients, ["Intercept", "type_single_vs_paired", "condition_trt_vs_ctl", "typesingle.conditiontrt"]);
    // Row 0: single, trt.
    assert_eq!(&mm.x.data[0..4], &[1.0, 1.0, 1.0, 1.0]);
    // Terms ordered by degree; variables of an interaction by first appearance; the first varies fastest.
    let mm = build("~ condition:score + score + condition", &vars, Some(("condition", "ctl"))).unwrap();
    assert_eq!(mm.columns, ["(Intercept)", "score", "conditiontrt", "conditiontrt:score"]);
    assert_eq!(mm.coefficients, ["Intercept", "score", "condition_trt_vs_ctl", "conditiontrt.score"]);
    let three = [
        factor("g", &["a", "b", "c", "a", "b", "c", "a", "b"]),
        factor("h", &["x", "x", "x", "y", "y", "y", "x", "y"]),
    ];
    let mm = build("~ g * h", &three, Some(("g", "a"))).unwrap();
    assert_eq!(mm.columns, ["(Intercept)", "gb", "gc", "hy", "gb:hy", "gc:hy"]);
    // The reference goes first, other levels in byte order (uppercase before lowercase).
    let mm = build("~ f", &[factor("f", &["b", "B", "a", "b"])], Some(("f", "b"))).unwrap();
    assert_eq!(mm.levels_of("f").unwrap(), ["b", "B", "a"]);
}

#[test]
fn design_errors() {
    let cond = factor("condition", &["a", "a", "b", "b"]);
    // Confounded: batch equals condition.
    let e = message(build("~ batch + condition", &[cond.clone(), factor("batch", &["x", "x", "y", "y"])], Some(("condition", "a"))).unwrap_err());
    assert!(e.contains("not full rank") && e.contains("conditionb"), "{e}");
    // A level combination without samples in an interaction gives a zero column.
    let e = message(
        build("~ g * h", &[factor("g", &["a", "a", "b", "b", "a"]), factor("h", &["x", "y", "x", "x", "x"])], Some(("g", "a"))).unwrap_err(),
    );
    assert!(e.contains("column(s) of zeros") && e.contains("gb:hy"), "{e}");
    // No replicates.
    let e = message(build("~ condition", &[factor("condition", &["a", "b"])], Some(("condition", "a"))).unwrap_err());
    assert!(e.contains("no replicates"), "{e}");
    // One level, NA, a reference that is not a level.
    assert!(message(build("~ condition", &[factor("condition", &["a", "a", "a"])], None).unwrap_err()).contains("2 or more levels"));
    assert!(message(build("~ condition", &[factor("condition", &["a", "NA", "b"])], None).unwrap_err()).contains("NA values"));
    assert!(message(build("~ condition", std::slice::from_ref(&cond), Some(("condition", "z"))).unwrap_err()).contains("not a level"));
    // Non-hierarchical interaction: refused, naming the R engine.
    let e = build("~ condition + condition:batch", &[cond, factor("batch", &["x", "y", "x", "y"])], Some(("condition", "a"))).unwrap_err();
    assert!(matches!(e, DeseqError::Unsupported(_)), "{e:?}");
    assert!(message(e).contains("R engine"));
}

#[test]
fn make_names_follows_r() {
    assert_eq!(make_names("conditionAzole-1"), "conditionAzole.1");
    assert_eq!(make_names("1abc"), "X1abc");
    assert_eq!(make_names(".5x"), "X.5x");
    assert_eq!(make_names(".x"), ".x");
    assert_eq!(make_names("a b:c"), "a.b.c");
    assert_eq!(make_names("TRUE"), "TRUE.");
    assert_eq!(make_names("_a"), "X_a");
}
