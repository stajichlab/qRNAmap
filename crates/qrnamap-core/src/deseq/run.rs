//! The Rust port of DESeq2 on a count matrix and a sample sheet, and its output files. Shared by `qrnamap de --engine
//! rust` (qrnamap-cli) and the page's worker (qrnamap-wasm), so both build the same model matrix from the same sheet.

use super::linalg::Mat;
use super::model_matrix::{model_matrix, ModelMatrix, Values, Variable};
use super::pipeline::{deseq, Contrast as DeseqContrast, DeseqResult};
use super::DeseqError;
use crate::design::{Contrast, Design};
use crate::sheet::{ColType, SampleSheet};
use crate::CountMatrix;

/// How results made by the port are labelled (the page, `versions.txt`).
pub const METHOD: &str = "DESeq2 method (Rust port of DESeq2 1.50.2 defaults)";

/// The DESeq2 version whose defaults the port follows.
pub const DESEQ2_VERSION: &str = "1.50.2";

/// A finished run: the results, and the model matrix they were fitted with.
#[derive(Debug, Clone)]
pub struct SheetRun {
    pub result: DeseqResult,
    pub model: ModelMatrix,
}

/// Run the port with `design` and `contrast` over the columns of `sheet`. The matrix columns are matched to the sheet's
/// samples by name (every matrix sample must be in the sheet; sheet samples not in the matrix are ignored). The
/// contrast's reference is the factor's first level, as in the R script that `qrnamap de` writes.
pub fn deseq_on_sheet(
    matrix: &CountMatrix,
    sheet: &SampleSheet,
    design: &Design,
    contrast: &Contrast,
) -> Result<SheetRun, DeseqError> {
    if !design.terms().contains(&contrast.factor) {
        return Err(DeseqError::Input(format!("the contrast factor {} is not in the design", contrast.factor)));
    }
    let mut rows = Vec::with_capacity(matrix.samples.len());
    for name in &matrix.samples {
        match sheet.samples.iter().find(|s| s.name == *name) {
            Some(s) => rows.push(s),
            None => {
                return Err(DeseqError::Input(format!("sample {name} of the count matrix is not in the sample sheet")))
            }
        }
    }
    let vars: Vec<Variable> = sheet
        .columns
        .iter()
        .map(|(name, t)| {
            let raw: Vec<&str> = rows.iter().map(|s| s.covariates.get(name).map(|v| v.trim()).unwrap_or("")).collect();
            let values = match t {
                ColType::Numeric => Values::Numeric(raw.iter().map(|v| v.parse().unwrap_or(f64::NAN)).collect()),
                ColType::Factor => Values::Factor(raw.iter().map(|v| v.to_string()).collect()),
            };
            Variable { name: name.clone(), values }
        })
        .collect();
    let model = model_matrix(design, &vars, Some((&contrast.factor, &contrast.reference)))?;
    let data: Vec<Vec<f64>> = matrix.counts.iter().map(|r| r.iter().map(|&c| c as f64).collect()).collect();
    let counts = Mat::from_rows(&data);
    let c = DeseqContrast {
        factor: contrast.factor.clone(),
        numerator: contrast.level.clone(),
        denominator: contrast.reference.clone(),
    };
    let result = deseq(&counts, &model, &c)?;
    Ok(SheetRun { result, model })
}

/// A number as R's `write.csv` writes it: up to 15 significant digits, `NA` for NA/NaN, `Inf`/`-Inf`, and scientific
/// notation (`1.5e-07`) where R would choose it (fixed notation when it is no wider).
pub fn r_number(v: f64) -> String {
    if v.is_nan() {
        return "NA".into();
    }
    if v.is_infinite() {
        return if v > 0.0 { "Inf".into() } else { "-Inf".into() };
    }
    if v == 0.0 {
        return "0".into();
    }
    // Round to 15 significant digits, then the shortest text for that value.
    let sci = format!("{v:.14e}");
    let rounded: f64 = sci.parse().unwrap_or(v);
    let (mant, exp) = {
        let s = format!("{rounded:e}");
        let (m, e) = s.split_once('e').unwrap_or((&s, "0"));
        (m.to_string(), e.parse::<i32>().unwrap_or(0))
    };
    let digits = mant.trim_start_matches('-').replace('.', "").len() as i32;
    let neg = if rounded < 0.0 { "-" } else { "" };
    // R's choice: fixed unless it is wider than scientific (R's `scipen = 0`).
    let fixed_width = if exp >= 0 { (exp + 1).max(digits) + i32::from(digits > exp + 1) } else { digits - exp + 1 };
    let sci_text = format!("{mant}e{}{:02}", if exp < 0 { "-" } else { "+" }, exp.abs());
    let sci_width = sci_text.trim_start_matches('-').len() as i32;
    if fixed_width <= sci_width {
        let fixed = format!("{}", rounded.abs());
        format!("{neg}{fixed}")
    } else {
        sci_text
    }
}

/// CSV field quoted as R's `write.csv` quotes text (double quotes doubled).
fn quoted(s: &str) -> String {
    format!("\"{}\"", s.replace('"', "\"\""))
}

/// `results.csv` with the columns of the R engine's file (`gene`, then DESeq2's `results()` columns).
pub fn results_csv(genes: &[String], r: &DeseqResult) -> String {
    let mut s = String::from("\"gene\",\"baseMean\",\"log2FoldChange\",\"lfcSE\",\"stat\",\"pvalue\",\"padj\"\n");
    for (i, g) in genes.iter().enumerate() {
        let f = [r.base_mean[i], r.log2_fold_change[i], r.lfc_se[i], r.stat[i], r.pvalue[i], r.padj[i]];
        s.push_str(&quoted(g));
        for v in f {
            s.push(',');
            s.push_str(&r_number(v));
        }
        s.push('\n');
    }
    s
}

/// `normalized.csv`: counts divided by the size factors, as `counts(dds, normalized = TRUE)`.
pub fn normalized_csv(matrix: &CountMatrix, size_factors: &[f64]) -> String {
    let mut s = String::from("\"gene\"");
    for name in &matrix.samples {
        s.push(',');
        s.push_str(&quoted(name));
    }
    s.push('\n');
    for (g, row) in matrix.genes.iter().zip(&matrix.counts) {
        s.push_str(&quoted(g));
        for (c, sf) in row.iter().zip(size_factors) {
            s.push(',');
            s.push_str(&r_number(*c as f64 / sf));
        }
        s.push('\n');
    }
    s
}

#[cfg(test)]
mod tests {
    use super::r_number;

    #[test]
    fn numbers_as_r_writes_them() {
        // Expected values from R's write.csv (the pixi environment's R, 2026-11-28). R differs on integers above 1e15
        // (it prints all 17 digits of the double); DESeq2's values never get there.
        for (v, want) in [
            (0.0, "0"),
            (1.0, "1"),
            (-2.5, "-2.5"),
            (123456.0, "123456"),
            (1e5, "1e+05"),
            (100.0, "100"),
            (0.0001, "1e-04"),
            (0.00015, "0.00015"),
            (1.5e-7, "1.5e-07"),
            (1e-300, "1e-300"),
            (1.0 / 3.0, "0.333333333333333"),
            (2.0 / 3.0 * 1e-10, "6.66666666666667e-11"),
            (f64::NAN, "NA"),
            (f64::INFINITY, "Inf"),
            (-1.5e-7, "-1.5e-07"),
        ] {
            assert_eq!(r_number(v), want, "{v}");
        }
    }
}
