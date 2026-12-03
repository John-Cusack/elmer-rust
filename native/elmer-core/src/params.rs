//! Consumer view of a `.sif` section; `elmer-sif` adapts its parsed sections to it.

use std::collections::BTreeMap;

/// A keyword value as Elmer stores it in a value list (Lists.F90).
#[derive(Clone, Debug, PartialEq)]
pub enum Value {
    Logical(bool),
    Integer(Vec<i32>),
    /// Row-major; a scalar is 1x1.
    Real {
        rows: usize,
        cols: usize,
        data: Vec<f64>,
    },
    Str(String),
    File(String),
    Dependent(Dependent),
}

impl Value {
    /// A constant scalar real.
    pub fn real(x: f64) -> Self {
        Value::Real {
            rows: 1,
            cols: 1,
            data: vec![x],
        }
    }
}

/// A value that depends on other variables (`Real Variable Time ...`).
#[derive(Clone, Debug, PartialEq)]
pub struct Dependent {
    pub variables: Vec<String>,
    pub kind: DependentKind,
    pub rows: usize,
    pub cols: usize,
}

#[derive(Clone, Debug, PartialEq)]
pub enum DependentKind {
    Table {
        x: Vec<f64>,
        y: Vec<f64>,
        cubic: bool,
        /// `Real Cubic Monotone`: the spline's slopes are limited so it is
        /// monotone between the points (`CubicSpline(..., Monotone)`).
        monotone: bool,
    },
    Matc(String),
    Procedure {
        library: String,
        entry: String,
    },
    Lua(String),
}

/// Typed lookups over one section. Keys are normalised by [`normalize_key`]
/// before lookup. Like ListGetInteger / ListGetConstReal (Lists.F90:4496), the
/// scalar getters return the first stored entry; a `Dependent` value is not a
/// constant and yields `None` from every typed getter.
pub trait Params {
    fn get(&self, key: &str) -> Option<&Value>;

    fn logical(&self, k: &str) -> Option<bool> {
        match self.get(k)? {
            Value::Logical(b) => Some(*b),
            _ => None,
        }
    }

    fn integer(&self, k: &str) -> Option<i32> {
        match self.get(k)? {
            Value::Integer(v) => v.first().copied(),
            _ => None,
        }
    }

    fn real(&self, k: &str) -> Option<f64> {
        match self.get(k)? {
            Value::Real { data, .. } => data.first().copied(),
            _ => None,
        }
    }

    /// `Str` and `File` values.
    fn string(&self, k: &str) -> Option<&str> {
        match self.get(k)? {
            Value::Str(s) | Value::File(s) => Some(s),
            _ => None,
        }
    }
}

/// An owned section. Keys are stored normalised, so insert through
/// [`ParamMap::insert`] rather than the inner map.
#[derive(Default, Clone, Debug)]
pub struct ParamMap(pub BTreeMap<String, Value>);

impl ParamMap {
    pub fn new() -> Self {
        Self::default()
    }

    /// Inserts under the normalised key, returning any previous value.
    pub fn insert(&mut self, key: &str, value: Value) -> Option<Value> {
        self.0.insert(normalize_key(key), value)
    }
}

impl Params for ParamMap {
    fn get(&self, key: &str) -> Option<&Value> {
        // Solvers look keywords up per element with literal, already
        // normalised names: skip building the normalised copy for those.
        if is_normalized(key) {
            return self.0.get(key);
        }
        // Short ASCII keys normalise into a stack buffer: no allocation.
        let mut buf = [0u8; 64];
        match normalize_ascii_into(key, &mut buf) {
            Some(k) => self.0.get(k),
            None => self.0.get(&normalize_key(key)),
        }
    }
}

/// [`normalize_key`] for an ASCII `k` into `buf`; `None` when `k` is not
/// ASCII (Unicode whitespace splits words there) or the result does not fit.
fn normalize_ascii_into<'b>(k: &str, buf: &'b mut [u8]) -> Option<&'b str> {
    let mut n = 0;
    for word in k
        .as_bytes()
        .split(|c| c.is_ascii_whitespace() || *c == 0x0b)
        .filter(|w| !w.is_empty())
    {
        if n > 0 {
            *buf.get_mut(n)? = b' ';
            n += 1;
        }
        for &c in word {
            if !c.is_ascii() {
                return None;
            }
            *buf.get_mut(n)? = c.to_ascii_lowercase();
            n += 1;
        }
    }
    std::str::from_utf8(&buf[..n]).ok()
}

/// Whether [`normalize_key`] would return `k` unchanged: ASCII without
/// uppercase letters, and no whitespace but single inner spaces.
fn is_normalized(k: &str) -> bool {
    let b = k.as_bytes();
    if b.first() == Some(&b' ') || b.last() == Some(&b' ') {
        return false;
    }
    let mut prev_space = false;
    for &c in b {
        let space = c == b' ';
        if !c.is_ascii()
            || c.is_ascii_uppercase()
            || (c.is_ascii_whitespace() && !space)
            || c == 0x0b
            || (space && prev_space)
        {
            return false;
        }
        prev_space = space;
    }
    true
}

/// Elmer keyword normalisation: ASCII lowercase, leading and trailing
/// whitespace dropped, each inner whitespace run collapsed to one space
/// (as the SIF reader leaves names before ListAdd lowercases them).
pub fn normalize_key(k: &str) -> String {
    let mut out = String::with_capacity(k.len());
    for word in k.split_whitespace() {
        if !out.is_empty() {
            out.push(' ');
        }
        out.extend(word.chars().map(|c| c.to_ascii_lowercase()));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fast_path_agrees_with_normalize_key() {
        let keys = [
            "",
            " ",
            "a",
            "body force",
            "Body Force",
            "body  force",
            " body force",
            "body force ",
            "body\tforce",
            "body\u{0b}force",
            "body\u{a0}force",
            "heat conductivity(2)",
            "x\ny",
            "ä",
            "a b c",
        ];
        for k in keys {
            if is_normalized(k) {
                assert_eq!(normalize_key(k), k, "{k:?}");
            }
            let mut buf = [0u8; 64];
            if let Some(n) = normalize_ascii_into(k, &mut buf) {
                assert_eq!(n, normalize_key(k), "{k:?}");
            }
        }
        let long = "A ".repeat(40);
        assert!(normalize_ascii_into(&long, &mut [0u8; 64]).is_none());
        assert!(normalize_ascii_into("body\u{a0}force", &mut [0u8; 64]).is_none());
        assert!(is_normalized("body force") && is_normalized("target boundaries(2)"));
        assert!(
            !is_normalized("Body Force")
                && !is_normalized("body  force")
                && !is_normalized("body\u{a0}force")
        );
        let mut m = ParamMap::new();
        m.insert("Body Force", Value::Integer(vec![1]));
        let long_key = format!("Body Force{}", " x".repeat(40));
        m.insert(&long_key, Value::Integer(vec![1]));
        for k in [
            "body force",
            "Body Force",
            "  body\tFORCE ",
            &long_key,
            &long_key.to_lowercase(),
        ] {
            assert!(
                matches!(m.get(k), Some(Value::Integer(v)) if v == &[1]),
                "{k:?}"
            );
        }
    }
}
