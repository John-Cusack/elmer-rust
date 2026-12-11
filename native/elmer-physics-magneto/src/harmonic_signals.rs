//! `HarmonicSignals.F90`'s `source` (fem/src/modules/HarmonicSignals.F90):
//! the `Real Procedure "HarmonicSignals" "Source"` of a time-dependent
//! keyword, a sum of sines `sum_k A_k sqrt(2) sin(k omega t + phase)`
//! (`SinSum`) read from `Body Force 1` under the namespace of the keyword
//! being evaluated (`ListGetActiveName()//':'`), faded in linearly over
//! the first quarter period unless `Amplitude Fade In = False`.
//!
//! Elmer passes the function no keyword name; it asks the list layer for
//! the active one. The Rust function registry has no such query, so
//! [`Source::new`] binds the function to the one keyword that names it;
//! the caller refuses a model in which several keywords do.

use elmer_core::{ParamMap, Params, Value};

/// `(library, entry)` as a SIF names it.
pub const PROCEDURE: (&str, &str) = ("HarmonicSignals", "Source");

/// The values `source` reads for one keyword.
#[derive(Clone, Debug)]
pub struct Source {
    freq: f64,
    /// `Amplitudes(:, 1:2)`: harmonic number, amplitude.
    amplitudes: Vec<[f64; 2]>,
    phase: f64,
    fade_in: bool,
}

/// `GetConstReal` / `GetLogical` etc. with `ListPushNameSpace(ns)`: the
/// namespaced keyword first, then the plain one.
fn find<'a>(bf: &'a ParamMap, ns: &str, key: &str) -> Option<&'a Value> {
    bf.get(&format!("{ns}{key}")).or_else(|| bf.get(key))
}

impl Source {
    /// The values of `Body Force 1` (`bf`) for the keyword `name`, or the
    /// `Fatal` message of a missing one.
    pub fn new(bf: &ParamMap, name: &str) -> Result<Source, String> {
        let name = elmer_core::normalize_key(name);
        let ns = format!("{name}: ");
        let freq = match find(bf, &ns, "frequency") {
            Some(Value::Real { data, .. }) if !data.is_empty() => data[0],
            _ => return Err(format!("{name}: Frequency not found in Body Force 1 section.")),
        };
        let amplitudes = match find(bf, &ns, "harmonic content") {
            Some(Value::Real { rows, cols, data }) if *cols >= 2 && data.len() >= rows * cols => {
                (0..*rows).map(|i| [data[i * cols], data[i * cols + 1]]).collect()
            }
            _ => return Err(format!("{name}: Harmonic Content not found in Body Force 1 section.")),
        };
        let phase = match find(bf, &ns, "phase") {
            Some(Value::Real { data, .. }) if !data.is_empty() => data[0],
            _ => return Err(format!("{name}: phase not found in Body Force 1 section.")),
        };
        let fade_in = match find(bf, &ns, "amplitude fade in") {
            Some(Value::Logical(b)) => *b,
            _ => true,
        };
        Ok(Source { freq, amplitudes, phase, fade_in })
    }

    /// `source(model, n, time)`.
    pub fn value(&self, time: f64) -> f64 {
        let pi = std::f64::consts::PI;
        // SinSum.
        let mut isum = 0.0;
        let fundamental_omega = 2.0 * pi * self.freq;
        for a in &self.amplitudes {
            isum += a[1] * 2.0f64.sqrt() * (a[0] * fundamental_omega * time + self.phase).sin();
        }
        let mut coeff = 1.0;
        if self.fade_in && 2.0 * pi * self.freq * time <= pi / 2.0 {
            coeff = 4.0 * self.freq * time;
        }
        coeff * isum
    }
}

/// The keywords of `sections` whose value is `Procedure "HarmonicSignals"
/// "Source"`, sorted and without repeats.
pub fn keywords_naming(sections: &[ParamMap]) -> Vec<String> {
    let mut out: Vec<String> = sections
        .iter()
        .flat_map(|p| p.0.iter())
        .filter(|(_, v)| match v {
            Value::Dependent(d) => match &d.kind {
                elmer_core::DependentKind::Procedure { library, entry } => {
                    let lib = library.trim();
                    let lib = lib.strip_suffix(".so").unwrap_or(lib);
                    lib.eq_ignore_ascii_case(PROCEDURE.0) && entry.trim().eq_ignore_ascii_case(PROCEDURE.1)
                }
                _ => false,
            },
            _ => false,
        })
        .map(|(k, _)| k.clone())
        .collect();
    out.sort();
    out.dedup();
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn faded_sine() {
        let mut bf = ParamMap::default();
        bf.insert("S1: Frequency", Value::real(50.0));
        bf.insert("S1: Phase", Value::real(0.0));
        bf.insert("S1: Harmonic Content", Value::Real { rows: 1, cols: 2, data: vec![1.0, 100.0] });
        let s = Source::new(&bf, "S1").unwrap();
        let t = 1.5e-3;
        let full = 100.0 * 2.0f64.sqrt() * (2.0 * std::f64::consts::PI * 50.0 * t).sin();
        assert_eq!(s.value(t), 4.0 * 50.0 * t * full);
        // Past the quarter period there is no fade.
        let t = 6.0e-3;
        assert_eq!(s.value(t), 100.0 * 2.0f64.sqrt() * (2.0 * std::f64::consts::PI * 50.0 * t).sin());
        assert!(Source::new(&ParamMap::default(), "S1").is_err());
    }
}
