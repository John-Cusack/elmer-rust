//! `Linear System Residual Output`: the iteration lines IterativeMethods.F90
//! writes to stdout (`WRITE (*, ...)`) every `OutputInterval` iterations and
//! at the end, as HUTI's solvers do (elmer-krylov's `output`, whose Fortran
//! edit descriptors these repeat).

/// Writes one line to stdout, as `WRITE (*, ...)` followed by `FLUSH(6)`.
pub(crate) fn emit(line: &str) {
    use std::io::Write as _;
    let mut out = std::io::stdout().lock();
    let _ = writeln!(out, "{line}");
    let _ = out.flush();
}

/// `OutputInterval` (`HUTI_DBUGLVL`): `Linear System Residual Output`, none
/// (`HUGE`) off rank 0 (IterSolve.F90:928-932 and :1466).
pub(crate) fn interval(every: usize, comm: &dyn elmer_core::Communicator) -> usize {
    if comm.rank() == 0 {
        every
    } else {
        usize::MAX
    }
}

/// `OutputInterval` when due: `MOD(k, OutputInterval) == 0`.
pub(crate) fn due(k: usize, every: usize) -> bool {
    every != usize::MAX && every != 0 && k.is_multiple_of(every)
}

/// Fortran `Iw`: right-justified, all asterisks when it does not fit.
pub(crate) fn format_i(v: usize, w: usize) -> String {
    let s = v.to_string();
    if s.len() > w {
        "*".repeat(w)
    } else {
        format!("{s:>w$}")
    }
}

/// Fortran `Ew.d` as gfortran writes it: `0.ddddE+xx`, a three-digit exponent
/// drops the `E` (`0.dddd+xxx`), NaN and Infinity are right-justified words,
/// and the optional leading zero goes first when the field is too narrow.
pub(crate) fn format_e(x: f64, w: usize, d: usize) -> String {
    let body = if x.is_nan() {
        "NaN".to_string()
    } else if x.is_infinite() {
        let word = if w >= 8 + usize::from(x < 0.0) {
            "Infinity"
        } else {
            "Inf"
        };
        format!("{}{word}", if x < 0.0 { "-" } else { "" })
    } else {
        let (digits, exp) = if x == 0.0 {
            ("0".repeat(d), 0)
        } else {
            // Correctly rounded d significant digits, as gfortran gets them
            // from printf under the default (processor-defined) rounding.
            let s = format!("{:.*e}", d.saturating_sub(1), x.abs());
            let (mant, e) = s.split_once('e').expect("exponent form");
            (
                mant.replace('.', ""),
                e.parse::<i32>().expect("exponent") + 1,
            )
        };
        let sign = if x.is_sign_negative() { "-" } else { "" };
        let e = if exp.abs() <= 99 {
            format!("E{}{:02}", if exp < 0 { '-' } else { '+' }, exp.abs())
        } else {
            format!("{}{:03}", if exp < 0 { '-' } else { '+' }, exp.abs())
        };
        let full = format!("{sign}0.{digits}{e}");
        if full.len() > w {
            format!("{sign}.{digits}{e}")
        } else {
            full
        }
    };
    if body.len() > w {
        "*".repeat(w)
    } else {
        format!("{body:>w$}")
    }
}

/// Fortran `ESw.d` as gfortran writes it: `d.ddddE+xx`, a three-digit
/// exponent dropping the `E`, all asterisks when it does not fit.
pub(crate) fn format_es(x: f64, w: usize, d: usize) -> String {
    if !x.is_finite() {
        return format_e(x, w, d);
    }
    let s = format!("{:.*e}", d, x.abs());
    let (mant, e) = s.split_once('e').expect("exponent form");
    let exp: i32 = e.parse().expect("exponent");
    let e = if exp.abs() <= 99 {
        format!("E{}{:02}", if exp < 0 { '-' } else { '+' }, exp.abs())
    } else {
        format!("{}{:03}", if exp < 0 { '-' } else { '+' }, exp.abs())
    };
    let body = format!("{}{mant}{e}", if x.is_sign_negative() { "-" } else { "" });
    if body.len() > w {
        "*".repeat(w)
    } else {
        format!("{body:>w$}")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn edit_descriptors() {
        assert_eq!(format!("{}{}{}", format_i(10, 8), format_e(2.128e-3, 11, 4), format_e(2.128e-3, 11, 4)), "      10 0.2128E-02 0.2128E-02");
        assert_eq!(format_e(1.0, 12, 4), "  0.1000E+01");
        assert_eq!(format_es(2.128e-3, 12, 4), "  2.1280E-03");
        assert_eq!(format_es(-1.0, 12, 4), " -1.0000E+00");
    }
}
