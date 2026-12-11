// SPDX-License-Identifier: LGPL-2.1-or-later
// Port of glibc's libmvec (sysdeps/x86_64/fpu/multiarch/svml_d_pow2_core_sse4.S,
// svml_d_tanh2_core_sse4.S, svml_d_atan22_core_sse4.S and
// svml_d_log2_core_sse4.S, with their __svml_dpow_data, __svml_dtanh_data,
// __svml_datan2_data and __svml_dlog_data tables, Intel SVML),
// LGPL-2.1-or-later.
//! glibc libmvec's two-lane `pow`, `tanh`, `atan2` and `log`,
//! `_ZGVbN2vv_pow`, `_ZGVbN2v_tanh`, `_ZGVbN2vv_atan2` and `_ZGVbN2v_log`,
//! as their SSE4.1 variants (`svml_d_pow2_core_sse4.S`,
//! `svml_d_tanh2_core_sse4.S`, `svml_d_atan22_core_sse4.S`,
//! `svml_d_log2_core_sse4.S`, Intel SVML) evaluate each lane, with their
//! tables.
//!
//! gfortran reaches them through `math-vector-fortran.h`, which declares
//! `pow` and `tanh` SIMD-able: at `-O3` (the release build) a loop over the
//! integration points such as Spalart-Allmaras.F90's
//! `fwVec(1:ngp) = gVec(1:ngp) * (...)**(1._dp/6._dp)` or SSTKomega.F90's
//! `F1Vec(1:ngp) = TANH( F1Vec(1:ngp)**4 )` is vectorized two points at a
//! time, each pair through the vector routine, and an odd last point
//! through the scalar one (the epilogue). The SVML result is not the
//! scalar one: in a sample of arguments, one result in five differs by an
//! ulp.
//!
//! The lanes are independent, so [`svml_pow`] and [`svml_tanh`] are one
//! lane each.
//!
//! `pow`: its log2 is a
//! table step on the leading 11 mantissa bits (`LOG_RCP`, `LOG_TAB`) and a
//! degree-6 polynomial, carried as a two-part sum; `y*log2(x)` is split
//! into a multiple of 1/128 and a remainder; the power is `2^n` times a
//! 128-entry table (`EXP_TAB`) times a degree-4 polynomial. The SSE4.1
//! code has no FMA, so each operation rounds as written here. A lane with
//! `x` not a positive normal number, `|y|` of 2^1017 or more, or
//! `|y*log2(x)|` of about 1000 or more takes the scalar `pow`, as the
//! routine's fallback (`call *pow@GOT`) does.
//!
//! `tanh`: `|x|` picks one of 60 intervals by its exponent and leading
//! mantissa bits, and the result is a degree-10 polynomial in `|x|`
//! shifted by the interval's centre (`TANH_TAB`), the sign put back; no
//! FMA either. A lane whose `|x|` is 2^1023 or more, infinite or NaN takes
//! the scalar `tanh`.
//!
//! `atan2(y, x)`: the quotient of the smaller of `|x|`, `|y|` by the larger
//! (negated, with pi/2 added afterwards, when `|y|` is the larger), its
//! arctangent as `s + s*t*P(t)`, `t = s*s`, `P` of degree 18, then the
//! signs and pi put back by bit operations and one addition; no reciprocal
//! estimate, no FMA. A lane with either part's magnitude below 2^-1020 or
//! of 2^993 or more (zero, subnormal, huge, infinite or NaN) is special:
//! with a zero part and neither part NaN the routine builds the result
//! from the quadrant, otherwise it takes the scalar `atan2`.

/// `pow` over the points of a vectorized loop: `x[t]**y[t]` for each pair
/// of points through [`svml_pow`], a last odd point through scalar `pow`.
pub fn pow_vec_loop(x: &[f64], y: &[f64]) -> Vec<f64> {
    let n = x.len();
    (0..n)
        .map(|t| {
            if t + 1 == n && n % 2 == 1 {
                x[t].powf(y[t])
            } else {
                svml_pow(x[t], y[t])
            }
        })
        .collect()
}

fn d(b: u64) -> f64 {
    f64::from_bits(b)
}

/// The high word of `x`, as `pshufd $0xdd` gathers it.
fn hi(x: f64) -> u32 {
    (x.to_bits() >> 32) as u32
}

/// The leading 26 significant bits of `x` (`andps` with
/// `0xfffffffff8000000`): its high part for an exact product.
fn split(x: f64) -> f64 {
    d(x.to_bits() & 0xffff_ffff_f800_0000)
}

/// One lane of `_ZGVbN2vv_pow`: `x**y`.
pub fn svml_pow(x: f64, y: f64) -> f64 {
    let hx = hi(x);
    // Table index: the top 10 mantissa bits, rounded; k: the exponent,
    // one more when the mantissa is past ~1.5 (LOG_TAB takes one off).
    let j = (((hx & 0x000f_fe00) + 0x200) >> 10) as usize;
    let k = (hx.wrapping_sub(0x3fe7_fe00) as i32) >> 20;
    let m = d((x.to_bits() & 0x000f_ffff_ffff_ffff) | 0x3ff0_0000_0000_0000);
    let rcp = d(LOG_RCP[j]);
    let m_hi = split(m);
    let m_lo = m - m_hi;
    let mr = m * rcp;
    // The rounding error of m*rcp.
    let e = (m_hi * rcp - mr) + rcp * m_lo;
    let (a, b) = (d(LOG_TAB[2 * j]), d(LOG_TAB[2 * j + 1]));
    // c = m*rcp - log2(e) (its high part), small.
    let c = d(0xbff7_1547_4000_0000) + mr;
    let ak = a + k as f64;
    let s = c + ak;
    let h = e + s;
    let tail = ((ak - s) + c) + ((s - h) + e);
    let z = c + e;
    let mut p = d(0xbf9b_4ea0_e941_9f52) * z + d(0x3fa7_a334_ddfc_9f86);
    p = p * z + d(0xbfb5_5047_2a8b_b463);
    p = p * z + d(0x3fc4_7fd4_62b3_b816);
    p = p * z + d(0xbfd6_2e43_4669_4107);
    p = p * z + d(0x3e79_c3a6_9664_57ee);
    // log2(x) = h + lo.
    let lo = (b + tail) + z * p;
    let l = h + lo;
    // y*log2(x): the high product exactly, the rest summed.
    let y_hi = split(y);
    let y_lo = y - y_hi;
    let l_hi = split(l);
    let l_lo = l - l_hi;
    let yl_hi = y_hi * l_hi;
    let yl_lo = ((y_lo * l_lo + y_hi * l_lo) + l_hi * y_lo) + (lo - (l - h)) * y;
    // n: yl_hi rounded to a multiple of 1/128 (1.5*2^45 shifter).
    let shifter = d(0x42c8_0000_0000_0000);
    let sn = shifter + yl_hi;
    let n = sn - shifter;
    let r = (yl_hi - n) + yl_lo;
    let special_x = (hx.wrapping_add(0x0010_0000) as i32) < 0x0020_0000;
    let special_y = hi(y) & 0x7fff_ffff >= 0x7f80_0000;
    let special_r = hi(yl_hi) & 0x7fff_ffff >= 0x408f_3fff;
    if special_x || special_y || special_r {
        return x.powf(y);
    }
    // 128*n as an integer, in the shifted sum's low word: the low 7 bits
    // index EXP_TAB, the rest is the power of two.
    let n128 = sn.to_bits() as u32;
    let i = (n128 & 0x7f) as usize;
    let w = (n128 << 13).wrapping_add(0x3ff0_0000);
    let scale = d((u64::from(w) << 32) & 0xfff0_0000_0000_0000);
    let mut q = d(0x3f55_d87f_e78a_6731) * r + d(0x3f83_b2ab_6fba_4e77);
    q = q * r + d(0x3fac_6b08_d704_a0bf);
    q = q * r + d(0x3fce_bfbd_ff82_c58e);
    let sc = scale * d(EXP_TAB[i]);
    let rs = r * sc;
    // 2^r ~ 1 + r*(ln2 + r*q).
    sc + (r * q + d(0x3fe6_2e42_fefa_39ef)) * rs
}

/// `tanh` over the points of a vectorized loop: each pair of points
/// through [`svml_tanh`], a last odd point through scalar `tanh`.
pub fn tanh_vec_loop(x: &[f64]) -> Vec<f64> {
    let n = x.len();
    (0..n)
        .map(|t| if t + 1 == n && n % 2 == 1 { x[t].tanh() } else { svml_tanh(x[t]) })
        .collect()
}

/// One lane of `_ZGVbN2v_tanh`: `tanh(x)`.
pub fn svml_tanh(x: f64) -> f64 {
    let bits = x.to_bits();
    // The high word of |x| without its low 17 bits.
    let hx = (hi(x) & 0x7ffe_0000) as i32;
    if hx > 0x7fe0_0000 {
        return x.tanh();
    }
    // The interval: 0 below 2^-4, then 16 per binade (the leading 4
    // mantissa bits), the last (59) from 2^4.6 on, where tanh rounds to 1.
    let t = hx.wrapping_sub(0x3fbe_0000);
    let t = if t > 0x0076_0000 {
        0x0076_0000
    } else if t > 0 {
        t
    } else {
        0
    };
    let c = &TANH_TAB[(t as u32 >> 17) as usize];
    let r = d(bits & 0x7fff_ffff_ffff_ffff) + d(c[11]);
    let mut p = d(c[10]);
    for k in (1..10).rev() {
        p = p * r + d(c[k]);
    }
    let y = r * p + d(c[0]);
    d(y.to_bits() | (bits & 0x8000_0000_0000_0000))
}

/// `atan2` over the points of a loop vectorized `width` points at a time
/// (2, or 4 when the loop also stores 4-byte integers): `atan2(y[t], x[t])`
/// through [`svml_atan2`] for the first `n - n % width` points, the rest
/// (the scalar epilogue) through scalar `atan2`.
pub fn atan2_vec_loop(y: &[f64], x: &[f64], width: usize) -> Vec<f64> {
    let v = y.len() - y.len() % width;
    (0..y.len()).map(|t| if t < v { svml_atan2(y[t], x[t]) } else { y[t].atan2(x[t]) }).collect()
}

/// One lane of `_ZGVbN2vv_atan2`: `atan2(y, x)`.
pub fn svml_atan2(y: f64, x: f64) -> f64 {
    const SIGN: u64 = 0x8000_0000_0000_0000;
    const PI: u64 = 0x4009_21fb_5444_2d18;
    const PIO2: u64 = 0x3ff9_21fb_5444_2d18;
    let (ax, ay) = (x.abs(), y.abs());
    // cmpnltpd: |y| not below |x| (or unordered) takes a = -|x|, b = |y|
    // and pi/2; otherwise a = |y|, b = |x| and +0.
    let m = ay.partial_cmp(&ax) != Some(std::cmp::Ordering::Less);
    let (a, b, pio2) = if m { (-ax, ay, d(PIO2)) } else { (ay, ax, 0.0) };
    let s = a / b;
    let t = s * s;
    let mut p = d(ATAN2_POLY[0]);
    for &c in &ATAN2_POLY[1..] {
        p = p * t + d(c);
    }
    let r = s + t * p * s;
    let r = d((r + pio2).to_bits() | (x.to_bits() & SIGN));
    // cmplepd: + pi when x <= 0.
    let pi_x = if x <= 0.0 { d(PI) } else { 0.0 };
    let r = d((r + pi_x).to_bits() | (y.to_bits() & SIGN));
    // The high words less 0x80300000, not above -0x2300000 (as int32): both
    // parts' magnitudes in [2^-1020, 2^993).
    let special = |v: f64| hi(v).wrapping_sub(0x8030_0000) as i32 >= 0xfdd0_0000u32 as i32;
    if !special(ax) && !special(ay) {
        return r;
    }
    if (ax == 0.0 || ay == 0.0) && !x.is_nan() && !y.is_nan() {
        // A zero part: the quadrant's angle, +pi when x has its sign bit
        // set and is not above zero.
        let q = if b == 0.0 { 0.0 } else { pio2 };
        let q = d(q.to_bits() | (x.to_bits() & SIGN));
        let pi_neg = if x.is_sign_negative() { pi_x } else { 0.0 };
        return d((q + pi_neg).to_bits() | (y.to_bits() & SIGN));
    }
    y.atan2(x)
}

/// `P` of [`svml_atan2`], highest degree first (`__svml_datan2_data`).
static ATAN2_POLY: [u64; 19] = [
    0xbef4_fdb5_37ab_c7a3,
    0x3f2c_ed0a_3666_5209,
    0xbf52_e67c_9395_4c23,
    0x3f6f_5a1d_ae82_afb3,
    0xbf82_b2ec_618e_4bad,
    0x3f91_4f4c_6611_16a5,
    0xbf9a_5e83_b081_f69c,
    0x3fa1_6998_0cb6_ad4f,
    0xbfa4_efa2_e563_c1bc,
    0x3fa7_ec0f_bc50_683b,
    0xbfaa_d261_eaa0_9954,
    0x3fae_1749_bd61_2dcf,
    0xbfb1_1084_0094_35e0,
    0x3fb3_b12a_4929_5651,
    0xbfb7_45d0_09ba_da94,
    0x3fbc_71c7_07f7_d5b5,
    0xbfc2_4924_91ee_55c7,
    0x3fc9_9999_9997_ee34,
    0xbfd5_5555_5555_53c5,
];

/// `log` over the points of a vectorized loop: each pair of points
/// through [`svml_log`], a last odd point through scalar `log`.
pub fn log_vec_loop(x: &[f64]) -> Vec<f64> {
    let n = x.len();
    (0..n)
        .map(|t| if t + 1 == n && n % 2 == 1 { x[t].ln() } else { svml_log(x[t]) })
        .collect()
}

/// `rcpps(m)` rounded to the nearest integer (`roundpd $0`) for a single
/// `m` in `[2^-10, 2^-9]`, from [`RCP_STEPS`].
fn rcp_rounded(m: f32) -> f64 {
    let b = m.to_bits();
    // 2^-9 itself (a mantissa rounded up into the next binade) is past the
    // last step.
    let mant = if b >= 0x3b00_0000 { 0x0080_0000 } else { b & 0x007f_ffff };
    f64::from(1024 - RCP_STEPS.partition_point(|&s| s <= mant) as u32)
}

/// One lane of `_ZGVbN2v_log` (`svml_d_log2_core_sse4.S`): `log(x)`. The
/// mantissa `m` is put in `[2^-10, 2^-9)`, its single-precision `rcpps`
/// rounded to an integer `R` (512 to 1024, the table step), `r = m*R - 1`
/// (with `m` split for an exact product), and `log(x) = k*ln2 +
/// (LOG_R_TAB[R] + (r + r^2*p(r)))` with `k` the exponent less 1022, or
/// 1023 when `R > 724`; no FMA. A lane with `x` below the least normal
/// number (zero and negative included), infinite or NaN takes the scalar
/// `log`, as the routine's fallback does.
pub fn svml_log(x: f64) -> f64 {
    if !(f64::MIN_POSITIVE..=f64::MAX).contains(&x) {
        return x.ln();
    }
    let bits = x.to_bits();
    let m = d((bits & 0x000f_ffff_ffff_ffff) | 0x3f50_0000_0000_0000);
    let rr = rcp_rounded(m as f32);
    let m_hi = d(m.to_bits() & 0xffff_ffff_fc00_0000);
    let m_lo = m - m_hi;
    let r = (m_hi * rr - 1.0) + m_lo * rr;
    let bias = if rr > 724.0 { 1023.0 } else { 1022.0 };
    let k = (f64::from((bits >> 52) as i32) - bias) * d(0x3fe6_2e42_fefa_39ef);
    let r2 = r * r;
    let p = (d(0x3fd5_5555_5555_43c5) * r + d(0xbfdf_ffff_ffff_f81f)) + (d(0x3fc9_999c_acdb_4d0a) * r + d(0xbfd0_0001_4805_8ee1)) * r2;
    let s = r + r2 * p;
    k + (d(LOG_R_TAB[rr as usize - 512]) + s)
}

/// `log2(e) / (1 + j/1024)` to a short mantissa, for the mantissa's table
/// point `j` (`__svml_dpow_data` + 0x2dc0).
#[rustfmt::skip]
static LOG_RCP: [u64; 1025] = [
    0x3ff7154740000000, 0x3ff70f8340000000, 0x3ff709c240000000, 0x3ff7040440000000,
    0x3ff6fe4900000000, 0x3ff6f89080000000, 0x3ff6f2db00000000, 0x3ff6ed2840000000,
    0x3ff6e77840000000, 0x3ff6e1cb40000000, 0x3ff6dc2100000000, 0x3ff6d67980000000,
    0x3ff6d0d4c0000000, 0x3ff6cb32c0000000, 0x3ff6c593c0000000, 0x3ff6bff780000000,
    0x3ff6ba5dc0000000, 0x3ff6b4c700000000, 0x3ff6af32c0000000, 0x3ff6a9a180000000,
    0x3ff6a41300000000, 0x3ff69e8700000000, 0x3ff698fdc0000000, 0x3ff6937740000000,
    0x3ff68df380000000, 0x3ff6887280000000, 0x3ff682f400000000, 0x3ff67d7840000000,
    0x3ff677ff40000000, 0x3ff67288c0000000, 0x3ff66d1540000000, 0x3ff667a400000000,
    0x3ff6623580000000, 0x3ff65cc9c0000000, 0x3ff6576080000000, 0x3ff651fa00000000,
    0x3ff64c9600000000, 0x3ff6473480000000, 0x3ff641d5c0000000, 0x3ff63c7980000000,
    0x3ff6372000000000, 0x3ff631c900000000, 0x3ff62c7480000000, 0x3ff6272280000000,
    0x3ff621d340000000, 0x3ff61c8640000000, 0x3ff6173c00000000, 0x3ff611f440000000,
    0x3ff60caf00000000, 0x3ff6076c40000000, 0x3ff6022c00000000, 0x3ff5fcee80000000,
    0x3ff5f7b340000000, 0x3ff5f27a80000000, 0x3ff5ed4440000000, 0x3ff5e81040000000,
    0x3ff5e2df00000000, 0x3ff5ddb040000000, 0x3ff5d883c0000000, 0x3ff5d359c0000000,
    0x3ff5ce3240000000, 0x3ff5c90d40000000, 0x3ff5c3ea80000000, 0x3ff5beca40000000,
    0x3ff5b9ac80000000, 0x3ff5b49100000000, 0x3ff5af7800000000, 0x3ff5aa6180000000,
    0x3ff5a54d40000000, 0x3ff5a03b40000000, 0x3ff59b2bc0000000, 0x3ff5961ec0000000,
    0x3ff59113c0000000, 0x3ff58c0b80000000, 0x3ff5870540000000, 0x3ff58201c0000000,
    0x3ff57d0040000000, 0x3ff5780140000000, 0x3ff5730480000000, 0x3ff56e0a00000000,
    0x3ff56911c0000000, 0x3ff5641c00000000, 0x3ff55f2880000000, 0x3ff55a3740000000,
    0x3ff5554840000000, 0x3ff5505bc0000000, 0x3ff54b7140000000, 0x3ff5468900000000,
    0x3ff541a340000000, 0x3ff53cbf80000000, 0x3ff537de40000000, 0x3ff532ff00000000,
    0x3ff52e2240000000, 0x3ff5294780000000, 0x3ff5246f00000000, 0x3ff51f98c0000000,
    0x3ff51ac4c0000000, 0x3ff515f300000000, 0x3ff5112340000000, 0x3ff50c5600000000,
    0x3ff5078ac0000000, 0x3ff502c1c0000000, 0x3ff4fdfac0000000, 0x3ff4f93600000000,
    0x3ff4f47380000000, 0x3ff4efb340000000, 0x3ff4eaf500000000, 0x3ff4e638c0000000,
    0x3ff4e17ec0000000, 0x3ff4dcc700000000, 0x3ff4d81180000000, 0x3ff4d35dc0000000,
    0x3ff4ceac80000000, 0x3ff4c9fd00000000, 0x3ff4c54fc0000000, 0x3ff4c0a4c0000000,
    0x3ff4bbfbc0000000, 0x3ff4b754c0000000, 0x3ff4b2b000000000, 0x3ff4ae0d40000000,
    0x3ff4a96c80000000, 0x3ff4a4ce00000000, 0x3ff4a03140000000, 0x3ff49b9700000000,
    0x3ff496fe80000000, 0x3ff4926800000000, 0x3ff48dd3c0000000, 0x3ff4894180000000,
    0x3ff484b100000000, 0x3ff48022c0000000, 0x3ff47b96c0000000, 0x3ff4770c80000000,
    0x3ff4728440000000, 0x3ff46dfe00000000, 0x3ff46979c0000000, 0x3ff464f780000000,
    0x3ff4607780000000, 0x3ff45bf940000000, 0x3ff4577d00000000, 0x3ff45302c0000000,
    0x3ff44e8a40000000, 0x3ff44a1400000000, 0x3ff4459f80000000, 0x3ff4412d40000000,
    0x3ff43cbcc0000000, 0x3ff4384e40000000, 0x3ff433e180000000, 0x3ff42f7700000000,
    0x3ff42b0e40000000, 0x3ff426a780000000, 0x3ff4224280000000, 0x3ff41ddf80000000,
    0x3ff4197e80000000, 0x3ff4151f40000000, 0x3ff410c200000000, 0x3ff40c66c0000000,
    0x3ff4080d40000000, 0x3ff403b5c0000000, 0x3ff3ff6000000000, 0x3ff3fb0c00000000,
    0x3ff3f6ba40000000, 0x3ff3f26a00000000, 0x3ff3ee1bc0000000, 0x3ff3e9cf80000000,
    0x3ff3e58500000000, 0x3ff3e13c40000000, 0x3ff3dcf580000000, 0x3ff3d8b080000000,
    0x3ff3d46d40000000, 0x3ff3d02c00000000, 0x3ff3cbec80000000, 0x3ff3c7aec0000000,
    0x3ff3c37300000000, 0x3ff3bf3900000000, 0x3ff3bb00c0000000, 0x3ff3b6ca40000000,
    0x3ff3b29580000000, 0x3ff3ae62c0000000, 0x3ff3aa3180000000, 0x3ff3a60240000000,
    0x3ff3a1d4c0000000, 0x3ff39da900000000, 0x3ff3997f40000000, 0x3ff3955700000000,
    0x3ff3913080000000, 0x3ff38d0bc0000000, 0x3ff388e900000000, 0x3ff384c7c0000000,
    0x3ff380a840000000, 0x3ff37c8ac0000000, 0x3ff3786ec0000000, 0x3ff3745480000000,
    0x3ff3703c00000000, 0x3ff36c2540000000, 0x3ff3681040000000, 0x3ff363fcc0000000,
    0x3ff35feb40000000, 0x3ff35bdb40000000, 0x3ff357cd00000000, 0x3ff353c080000000,
    0x3ff34fb5c0000000, 0x3ff34bac80000000, 0x3ff347a540000000, 0x3ff3439f80000000,
    0x3ff33f9b40000000, 0x3ff33b9900000000, 0x3ff3379840000000, 0x3ff3339900000000,
    0x3ff32f9bc0000000, 0x3ff32b9fc0000000, 0x3ff327a5c0000000, 0x3ff323ad40000000,
    0x3ff31fb680000000, 0x3ff31bc140000000, 0x3ff317cdc0000000, 0x3ff313dbc0000000,
    0x3ff30feb80000000, 0x3ff30bfd00000000, 0x3ff3080fc0000000, 0x3ff3042480000000,
    0x3ff3003ac0000000, 0x3ff2fc5280000000, 0x3ff2f86bc0000000, 0x3ff2f48700000000,
    0x3ff2f0a380000000, 0x3ff2ecc1c0000000, 0x3ff2e8e180000000, 0x3ff2e502c0000000,
    0x3ff2e125c0000000, 0x3ff2dd4a40000000, 0x3ff2d97080000000, 0x3ff2d59840000000,
    0x3ff2d1c180000000, 0x3ff2cdec40000000, 0x3ff2ca1880000000, 0x3ff2c64680000000,
    0x3ff2c27600000000, 0x3ff2bea700000000, 0x3ff2bad9c0000000, 0x3ff2b70dc0000000,
    0x3ff2b34380000000, 0x3ff2af7ac0000000, 0x3ff2abb340000000, 0x3ff2a7ed80000000,
    0x3ff2a42980000000, 0x3ff2a066c0000000, 0x3ff29ca580000000, 0x3ff298e5c0000000,
    0x3ff29527c0000000, 0x3ff2916b00000000, 0x3ff28dafc0000000, 0x3ff289f640000000,
    0x3ff2863e00000000, 0x3ff2828740000000, 0x3ff27ed240000000, 0x3ff27b1e80000000,
    0x3ff2776c40000000, 0x3ff273bb80000000, 0x3ff2700c40000000, 0x3ff26c5e80000000,
    0x3ff268b200000000, 0x3ff2650740000000, 0x3ff2615dc0000000, 0x3ff25db5c0000000,
    0x3ff25a0f40000000, 0x3ff2566a40000000, 0x3ff252c6c0000000, 0x3ff24f2480000000,
    0x3ff24b83c0000000, 0x3ff247e480000000, 0x3ff24446c0000000, 0x3ff240aa40000000,
    0x3ff23d0f40000000, 0x3ff23975c0000000, 0x3ff235dd80000000, 0x3ff23246c0000000,
    0x3ff22eb180000000, 0x3ff22b1d80000000, 0x3ff2278b00000000, 0x3ff223fa00000000,
    0x3ff2206a40000000, 0x3ff21cdc00000000, 0x3ff2194f00000000, 0x3ff215c380000000,
    0x3ff2123940000000, 0x3ff20eb080000000, 0x3ff20b2940000000, 0x3ff207a340000000,
    0x3ff2041ec0000000, 0x3ff2009b80000000, 0x3ff1fd1980000000, 0x3ff1f99900000000,
    0x3ff1f619c0000000, 0x3ff1f29c00000000, 0x3ff1ef1fc0000000, 0x3ff1eba480000000,
    0x3ff1e82ac0000000, 0x3ff1e4b280000000, 0x3ff1e13b80000000, 0x3ff1ddc5c0000000,
    0x3ff1da5180000000, 0x3ff1d6de80000000, 0x3ff1d36cc0000000, 0x3ff1cffc40000000,
    0x3ff1cc8d40000000, 0x3ff1c91f80000000, 0x3ff1c5b340000000, 0x3ff1c24840000000,
    0x3ff1bede40000000, 0x3ff1bb7600000000, 0x3ff1b80ec0000000, 0x3ff1b4a900000000,
    0x3ff1b14480000000, 0x3ff1ade140000000, 0x3ff1aa7f40000000, 0x3ff1a71e80000000,
    0x3ff1a3bf40000000, 0x3ff1a06140000000, 0x3ff19d0480000000, 0x3ff199a900000000,
    0x3ff1964ec0000000, 0x3ff192f5c0000000, 0x3ff18f9e00000000, 0x3ff18c47c0000000,
    0x3ff188f280000000, 0x3ff1859ec0000000, 0x3ff1824c00000000, 0x3ff17efac0000000,
    0x3ff17baa80000000, 0x3ff1785bc0000000, 0x3ff1750e40000000, 0x3ff171c1c0000000,
    0x3ff16e76c0000000, 0x3ff16b2d00000000, 0x3ff167e440000000, 0x3ff1649d00000000,
    0x3ff16156c0000000, 0x3ff15e11c0000000, 0x3ff15ace40000000, 0x3ff1578bc0000000,
    0x3ff1544a80000000, 0x3ff1510a80000000, 0x3ff14dcbc0000000, 0x3ff14a8e40000000,
    0x3ff14751c0000000, 0x3ff14416c0000000, 0x3ff140dcc0000000, 0x3ff13da400000000,
    0x3ff13a6c80000000, 0x3ff1373600000000, 0x3ff1340100000000, 0x3ff130cd00000000,
    0x3ff12d9a40000000, 0x3ff12a68c0000000, 0x3ff1273840000000, 0x3ff1240900000000,
    0x3ff120db00000000, 0x3ff11dae40000000, 0x3ff11a8280000000, 0x3ff1175800000000,
    0x3ff1142ec0000000, 0x3ff11106c0000000, 0x3ff10ddfc0000000, 0x3ff10ab9c0000000,
    0x3ff1079540000000, 0x3ff10471c0000000, 0x3ff1014f80000000, 0x3ff0fe2e40000000,
    0x3ff0fb0e40000000, 0x3ff0f7ef40000000, 0x3ff0f4d180000000, 0x3ff0f1b500000000,
    0x3ff0ee9980000000, 0x3ff0eb7f40000000, 0x3ff0e86600000000, 0x3ff0e54e00000000,
    0x3ff0e23700000000, 0x3ff0df2140000000, 0x3ff0dc0c80000000, 0x3ff0d8f900000000,
    0x3ff0d5e6c0000000, 0x3ff0d2d540000000, 0x3ff0cfc540000000, 0x3ff0ccb640000000,
    0x3ff0c9a840000000, 0x3ff0c69b40000000, 0x3ff0c38f80000000, 0x3ff0c08500000000,
    0x3ff0bd7b80000000, 0x3ff0ba7300000000, 0x3ff0b76bc0000000, 0x3ff0b46580000000,
    0x3ff0b16040000000, 0x3ff0ae5c40000000, 0x3ff0ab5940000000, 0x3ff0a85780000000,
    0x3ff0a556c0000000, 0x3ff0a25700000000, 0x3ff09f5880000000, 0x3ff09c5ac0000000,
    0x3ff0995e80000000, 0x3ff0966300000000, 0x3ff09368c0000000, 0x3ff0906f80000000,
    0x3ff08d7740000000, 0x3ff08a8000000000, 0x3ff0878a00000000, 0x3ff0849500000000,
    0x3ff081a100000000, 0x3ff07eae40000000, 0x3ff07bbc40000000, 0x3ff078cb80000000,
    0x3ff075dbc0000000, 0x3ff072ed00000000, 0x3ff06fff80000000, 0x3ff06d12c0000000,
    0x3ff06a2740000000, 0x3ff0673cc0000000, 0x3ff0645340000000, 0x3ff0616ac0000000,
    0x3ff05e8340000000, 0x3ff05b9d00000000, 0x3ff058b780000000, 0x3ff055d340000000,
    0x3ff052f000000000, 0x3ff0500d80000000, 0x3ff04d2c40000000, 0x3ff04a4c00000000,
    0x3ff0476cc0000000, 0x3ff0448e80000000, 0x3ff041b140000000, 0x3ff03ed500000000,
    0x3ff03bf9c0000000, 0x3ff0391fc0000000, 0x3ff0364680000000, 0x3ff0336e40000000,
    0x3ff0309700000000, 0x3ff02dc0c0000000, 0x3ff02aeb80000000, 0x3ff0281740000000,
    0x3ff0254400000000, 0x3ff02271c0000000, 0x3ff01fa080000000, 0x3ff01cd040000000,
    0x3ff01a00c0000000, 0x3ff0173280000000, 0x3ff0146540000000, 0x3ff01198c0000000,
    0x3ff00ecd80000000, 0x3ff00c0300000000, 0x3ff0093980000000, 0x3ff0067100000000,
    0x3ff003a980000000, 0x3ff000e300000000, 0x3feffc3a80000000, 0x3feff6b140000000,
    0x3feff129c0000000, 0x3fefeba480000000, 0x3fefe620c0000000, 0x3fefe09f40000000,
    0x3fefdb1f80000000, 0x3fefd5a180000000, 0x3fefd02580000000, 0x3fefcaab80000000,
    0x3fefc53340000000, 0x3fefbfbd00000000, 0x3fefba4880000000, 0x3fefb4d600000000,
    0x3fefaf6540000000, 0x3fefa9f680000000, 0x3fefa48980000000, 0x3fef9f1e40000000,
    0x3fef99b500000000, 0x3fef944dc0000000, 0x3fef8ee800000000, 0x3fef898440000000,
    0x3fef842280000000, 0x3fef7ec280000000, 0x3fef796440000000, 0x3fef7407c0000000,
    0x3fef6ead40000000, 0x3fef695480000000, 0x3fef63fd80000000, 0x3fef5ea880000000,
    0x3fef595540000000, 0x3fef5403c0000000, 0x3fef4eb400000000, 0x3fef496640000000,
    0x3fef441a00000000, 0x3fef3ecfc0000000, 0x3fef398740000000, 0x3fef344080000000,
    0x3fef2efb80000000, 0x3fef29b880000000, 0x3fef247700000000, 0x3fef1f3780000000,
    0x3fef19f980000000, 0x3fef14bd80000000, 0x3fef0f8340000000, 0x3fef0a4ac0000000,
    0x3fef0513c0000000, 0x3feeffdec0000000, 0x3feefaab80000000, 0x3feef57a00000000,
    0x3feef04a00000000, 0x3feeeb1c00000000, 0x3feee5ef80000000, 0x3feee0c500000000,
    0x3feedb9c00000000, 0x3feed67500000000, 0x3feed14f80000000, 0x3feecc2bc0000000,
    0x3feec709c0000000, 0x3feec1e940000000, 0x3feebccac0000000, 0x3feeb7adc0000000,
    0x3feeb29280000000, 0x3feead7900000000, 0x3feea86140000000, 0x3feea34b40000000,
    0x3fee9e36c0000000, 0x3fee992400000000, 0x3fee941300000000, 0x3fee8f0380000000,
    0x3fee89f5c0000000, 0x3fee84e9c0000000, 0x3fee7fdf40000000, 0x3fee7ad680000000,
    0x3fee75cf80000000, 0x3fee70ca00000000, 0x3fee6bc640000000, 0x3fee66c440000000,
    0x3fee61c3c0000000, 0x3fee5cc500000000, 0x3fee57c7c0000000, 0x3fee52cc40000000,
    0x3fee4dd280000000, 0x3fee48da00000000, 0x3fee43e380000000, 0x3fee3eee80000000,
    0x3fee39fb00000000, 0x3fee350940000000, 0x3fee301940000000, 0x3fee2b2ac0000000,
    0x3fee263dc0000000, 0x3fee215280000000, 0x3fee1c68c0000000, 0x3fee178080000000,
    0x3fee129a00000000, 0x3fee0db540000000, 0x3fee08d1c0000000, 0x3fee03f000000000,
    0x3fedff1000000000, 0x3fedfa3140000000, 0x3fedf55440000000, 0x3fedf07900000000,
    0x3fedeb9f00000000, 0x3fede6c6c0000000, 0x3fede1f040000000, 0x3feddd1b00000000,
    0x3fedd84780000000, 0x3fedd37580000000, 0x3fedcea500000000, 0x3fedc9d600000000,
    0x3fedc508c0000000, 0x3fedc03d00000000, 0x3fedbb72c0000000, 0x3fedb6aa00000000,
    0x3fedb1e2c0000000, 0x3fedad1d00000000, 0x3feda85900000000, 0x3feda39680000000,
    0x3fed9ed540000000, 0x3fed9a15c0000000, 0x3fed9557c0000000, 0x3fed909b40000000,
    0x3fed8be040000000, 0x3fed8726c0000000, 0x3fed826f00000000, 0x3fed7db880000000,
    0x3fed790380000000, 0x3fed745000000000, 0x3fed6f9e40000000, 0x3fed6aedc0000000,
    0x3fed663ec0000000, 0x3fed619140000000, 0x3fed5ce540000000, 0x3fed583ac0000000,
    0x3fed5391c0000000, 0x3fed4eea40000000, 0x3fed4a4440000000, 0x3fed459f80000000,
    0x3fed40fc80000000, 0x3fed3c5ac0000000, 0x3fed37bac0000000, 0x3fed331c00000000,
    0x3fed2e7ec0000000, 0x3fed29e300000000, 0x3fed254880000000, 0x3fed20afc0000000,
    0x3fed1c1840000000, 0x3fed178240000000, 0x3fed12edc0000000, 0x3fed0e5ac0000000,
    0x3fed09c900000000, 0x3fed0538c0000000, 0x3fed00aa00000000, 0x3fecfc1c80000000,
    0x3fecf790c0000000, 0x3fecf30600000000, 0x3fecee7d00000000, 0x3fece9f540000000,
    0x3fece56f00000000, 0x3fece0ea40000000, 0x3fecdc66c0000000, 0x3fecd7e4c0000000,
    0x3fecd36440000000, 0x3feccee500000000, 0x3fecca6740000000, 0x3fecc5eac0000000,
    0x3fecc16fc0000000, 0x3fecbcf640000000, 0x3fecb87e00000000, 0x3fecb40740000000,
    0x3fecaf91c0000000, 0x3fecab1dc0000000, 0x3feca6ab00000000, 0x3feca239c0000000,
    0x3fec9dc9c0000000, 0x3fec995b40000000, 0x3fec94ee00000000, 0x3fec908240000000,
    0x3fec8c17c0000000, 0x3fec87aec0000000, 0x3fec834700000000, 0x3fec7ee0c0000000,
    0x3fec7a7bc0000000, 0x3fec761800000000, 0x3fec71b5c0000000, 0x3fec6d54c0000000,
    0x3fec68f540000000, 0x3fec649700000000, 0x3fec603a00000000, 0x3fec5bde80000000,
    0x3fec578440000000, 0x3fec532b80000000, 0x3fec4ed3c0000000, 0x3fec4a7dc0000000,
    0x3fec4628c0000000, 0x3fec41d540000000, 0x3fec3d8300000000, 0x3fec393200000000,
    0x3fec34e240000000, 0x3fec309400000000, 0x3fec2c4700000000, 0x3fec27fb80000000,
    0x3fec23b100000000, 0x3fec1f6800000000, 0x3fec1b2040000000, 0x3fec16d9c0000000,
    0x3fec1294c0000000, 0x3fec0e50c0000000, 0x3fec0a0e40000000, 0x3fec05cd00000000,
    0x3fec018d00000000, 0x3febfd4e40000000, 0x3febf91100000000, 0x3febf4d4c0000000,
    0x3febf09a00000000, 0x3febec6080000000, 0x3febe82840000000, 0x3febe3f140000000,
    0x3febdfbb80000000, 0x3febdb8700000000, 0x3febd753c0000000, 0x3febd32200000000,
    0x3febcef140000000, 0x3febcac1c0000000, 0x3febc693c0000000, 0x3febc266c0000000,
    0x3febbe3b40000000, 0x3febba10c0000000, 0x3febb5e7c0000000, 0x3febb1bfc0000000,
    0x3febad9940000000, 0x3feba973c0000000, 0x3feba54fc0000000, 0x3feba12cc0000000,
    0x3feb9d0b00000000, 0x3feb98eac0000000, 0x3feb94cb80000000, 0x3feb90ad80000000,
    0x3feb8c90c0000000, 0x3feb887540000000, 0x3feb845b00000000, 0x3feb8041c0000000,
    0x3feb7c2a00000000, 0x3feb781340000000, 0x3feb73fe00000000, 0x3feb6fe9c0000000,
    0x3feb6bd6c0000000, 0x3feb67c500000000, 0x3feb63b440000000, 0x3feb5fa500000000,
    0x3feb5b96c0000000, 0x3feb5789c0000000, 0x3feb537e00000000, 0x3feb4f7380000000,
    0x3feb4b6a00000000, 0x3feb476200000000, 0x3feb435b00000000, 0x3feb3f5540000000,
    0x3feb3b5080000000, 0x3feb374d00000000, 0x3feb334ac0000000, 0x3feb2f49c0000000,
    0x3feb2b49c0000000, 0x3feb274b40000000, 0x3feb234d80000000, 0x3feb1f5140000000,
    0x3feb1b5600000000, 0x3feb175c00000000, 0x3feb136300000000, 0x3feb0f6b80000000,
    0x3feb0b74c0000000, 0x3feb077f80000000, 0x3feb038b40000000, 0x3feaff9840000000,
    0x3feafba640000000, 0x3feaf7b580000000, 0x3feaf3c600000000, 0x3feaefd780000000,
    0x3feaebea40000000, 0x3feae7fe00000000, 0x3feae41300000000, 0x3feae02900000000,
    0x3feadc4040000000, 0x3fead858c0000000, 0x3fead47240000000, 0x3fead08cc0000000,
    0x3feacca8c0000000, 0x3feac8c580000000, 0x3feac4e380000000, 0x3feac102c0000000,
    0x3feabd2300000000, 0x3feab94480000000, 0x3feab56700000000, 0x3feab18a80000000,
    0x3feaadaf80000000, 0x3feaa9d540000000, 0x3feaa5fc40000000, 0x3feaa22440000000,
    0x3fea9e4d80000000, 0x3fea9a77c0000000, 0x3fea96a340000000, 0x3fea92cfc0000000,
    0x3fea8efd80000000, 0x3fea8b2c40000000, 0x3fea875c00000000, 0x3fea838cc0000000,
    0x3fea7fbec0000000, 0x3fea7bf200000000, 0x3fea782640000000, 0x3fea745b80000000,
    0x3fea7091c0000000, 0x3fea6cc940000000, 0x3fea6901c0000000, 0x3fea653b40000000,
    0x3fea617600000000, 0x3fea5db1c0000000, 0x3fea59ee80000000, 0x3fea562c80000000,
    0x3fea526b80000000, 0x3fea4eab80000000, 0x3fea4aecc0000000, 0x3fea472ec0000000,
    0x3fea437200000000, 0x3fea3fb640000000, 0x3fea3bfbc0000000, 0x3fea384240000000,
    0x3fea3489c0000000, 0x3fea30d240000000, 0x3fea2d1bc0000000, 0x3fea296680000000,
    0x3fea25b200000000, 0x3fea21fec0000000, 0x3fea1e4cc0000000, 0x3fea1a9b80000000,
    0x3fea16eb40000000, 0x3fea133c40000000, 0x3fea0f8e40000000, 0x3fea0be140000000,
    0x3fea083540000000, 0x3fea048a40000000, 0x3fea00e080000000, 0x3fe9fd3780000000,
    0x3fe9f98fc0000000, 0x3fe9f5e900000000, 0x3fe9f24340000000, 0x3fe9ee9e80000000,
    0x3fe9eafac0000000, 0x3fe9e75800000000, 0x3fe9e3b640000000, 0x3fe9e01580000000,
    0x3fe9dc7600000000, 0x3fe9d8d740000000, 0x3fe9d539c0000000, 0x3fe9d19d00000000,
    0x3fe9ce0180000000, 0x3fe9ca66c0000000, 0x3fe9c6cd40000000, 0x3fe9c33480000000,
    0x3fe9bf9d00000000, 0x3fe9bc0680000000, 0x3fe9b870c0000000, 0x3fe9b4dc40000000,
    0x3fe9b148c0000000, 0x3fe9adb600000000, 0x3fe9aa2480000000, 0x3fe9a693c0000000,
    0x3fe9a30440000000, 0x3fe99f7580000000, 0x3fe99be7c0000000, 0x3fe9985b40000000,
    0x3fe994cf80000000, 0x3fe99144c0000000, 0x3fe98dbb00000000, 0x3fe98a3240000000,
    0x3fe986aa80000000, 0x3fe98323c0000000, 0x3fe97f9e00000000, 0x3fe97c1900000000,
    0x3fe9789540000000, 0x3fe9751240000000, 0x3fe9719080000000, 0x3fe96e0f80000000,
    0x3fe96a8f80000000, 0x3fe9671040000000, 0x3fe9639240000000, 0x3fe9601540000000,
    0x3fe95c9900000000, 0x3fe9591dc0000000, 0x3fe955a380000000, 0x3fe9522a40000000,
    0x3fe94eb200000000, 0x3fe94b3a80000000, 0x3fe947c400000000, 0x3fe9444e80000000,
    0x3fe940da00000000, 0x3fe93d6640000000, 0x3fe939f3c0000000, 0x3fe9368200000000,
    0x3fe9331140000000, 0x3fe92fa140000000, 0x3fe92c3280000000, 0x3fe928c480000000,
    0x3fe9255780000000, 0x3fe921eb40000000, 0x3fe91e8040000000, 0x3fe91b1600000000,
    0x3fe917ac80000000, 0x3fe9144440000000, 0x3fe910dcc0000000, 0x3fe90d7640000000,
    0x3fe90a1080000000, 0x3fe906abc0000000, 0x3fe9034800000000, 0x3fe8ffe540000000,
    0x3fe8fc8340000000, 0x3fe8f92240000000, 0x3fe8f5c200000000, 0x3fe8f26300000000,
    0x3fe8ef0480000000, 0x3fe8eba740000000, 0x3fe8e84ac0000000, 0x3fe8e4ef40000000,
    0x3fe8e19480000000, 0x3fe8de3ac0000000, 0x3fe8dae1c0000000, 0x3fe8d78a00000000,
    0x3fe8d432c0000000, 0x3fe8d0dcc0000000, 0x3fe8cd8780000000, 0x3fe8ca3300000000,
    0x3fe8c6df80000000, 0x3fe8c38d00000000, 0x3fe8c03b40000000, 0x3fe8bcea80000000,
    0x3fe8b99a80000000, 0x3fe8b64b80000000, 0x3fe8b2fd40000000, 0x3fe8afb000000000,
    0x3fe8ac63c0000000, 0x3fe8a91840000000, 0x3fe8a5cd80000000, 0x3fe8a283c0000000,
    0x3fe89f3b00000000, 0x3fe89bf300000000, 0x3fe898abc0000000, 0x3fe8956580000000,
    0x3fe8922040000000, 0x3fe88edbc0000000, 0x3fe88b9800000000, 0x3fe8885540000000,
    0x3fe8851380000000, 0x3fe881d240000000, 0x3fe87e9240000000, 0x3fe87b52c0000000,
    0x3fe8781480000000, 0x3fe874d6c0000000, 0x3fe8719a00000000, 0x3fe86e5e40000000,
    0x3fe86b2340000000, 0x3fe867e900000000, 0x3fe864afc0000000, 0x3fe8617740000000,
    0x3fe85e3f80000000, 0x3fe85b08c0000000, 0x3fe857d300000000, 0x3fe8549dc0000000,
    0x3fe8516980000000, 0x3fe84e3640000000, 0x3fe84b03c0000000, 0x3fe847d200000000,
    0x3fe844a100000000, 0x3fe8417100000000, 0x3fe83e4200000000, 0x3fe83b1380000000,
    0x3fe837e600000000, 0x3fe834b940000000, 0x3fe8318d80000000, 0x3fe82e6280000000,
    0x3fe82b3840000000, 0x3fe8280f00000000, 0x3fe824e640000000, 0x3fe821bec0000000,
    0x3fe81e97c0000000, 0x3fe81b71c0000000, 0x3fe8184c80000000, 0x3fe8152800000000,
    0x3fe8120480000000, 0x3fe80ee1c0000000, 0x3fe80bbfc0000000, 0x3fe8089e80000000,
    0x3fe8057e40000000, 0x3fe8025ec0000000, 0x3fe7ff4000000000, 0x3fe7fc2200000000,
    0x3fe7f90500000000, 0x3fe7f5e8c0000000, 0x3fe7f2cd40000000, 0x3fe7efb280000000,
    0x3fe7ec9880000000, 0x3fe7e97f80000000, 0x3fe7e66740000000, 0x3fe7e34fc0000000,
    0x3fe7e03940000000, 0x3fe7dd2340000000, 0x3fe7da0e40000000, 0x3fe7d6fa00000000,
    0x3fe7d3e680000000, 0x3fe7d0d3c0000000, 0x3fe7cdc1c0000000, 0x3fe7cab0c0000000,
    0x3fe7c7a080000000, 0x3fe7c49100000000, 0x3fe7c18240000000, 0x3fe7be7440000000,
    0x3fe7bb6700000000, 0x3fe7b85ac0000000, 0x3fe7b54f00000000, 0x3fe7b24440000000,
    0x3fe7af3a40000000, 0x3fe7ac3100000000, 0x3fe7a92880000000, 0x3fe7a620c0000000,
    0x3fe7a319c0000000, 0x3fe7a013c0000000, 0x3fe79d0e40000000, 0x3fe79a09c0000000,
    0x3fe7970600000000, 0x3fe79402c0000000, 0x3fe7910080000000, 0x3fe78dff00000000,
    0x3fe78afe40000000, 0x3fe787fe40000000, 0x3fe784ff00000000, 0x3fe7820080000000,
    0x3fe77f02c0000000, 0x3fe77c05c0000000, 0x3fe77909c0000000, 0x3fe7760e40000000,
    0x3fe7731380000000, 0x3fe77019c0000000, 0x3fe76d2080000000, 0x3fe76a2800000000,
    0x3fe7673080000000, 0x3fe7643980000000, 0x3fe7614340000000, 0x3fe75e4e00000000,
    0x3fe75b5940000000, 0x3fe7586580000000, 0x3fe7557240000000, 0x3fe7527fc0000000,
    0x3fe74f8e40000000, 0x3fe74c9d40000000, 0x3fe749ad00000000, 0x3fe746bd80000000,
    0x3fe743cec0000000, 0x3fe740e100000000, 0x3fe73df3c0000000, 0x3fe73b0740000000,
    0x3fe7381b80000000, 0x3fe7353080000000, 0x3fe7324600000000, 0x3fe72f5c80000000,
    0x3fe72c73c0000000, 0x3fe7298b80000000, 0x3fe726a440000000, 0x3fe723bd80000000,
    0x3fe720d7c0000000, 0x3fe71df280000000, 0x3fe71b0e00000000, 0x3fe7182a40000000,
    0x3fe7154740000000,
];

/// `-log2(LOG_RCP[j] / log2(e))`, less one from `j = 512` on (where `k`
/// counts one more), as high and low parts (`__svml_dpow_data` + 0x4e00).
#[rustfmt::skip]
static LOG_TAB: [u64; 2050] = [
    0x0000000000000000, 0x0000000000000000, 0x3f5712e100000000, 0x3e0ee8a22f7c5987,
    0x3f670fc100000000, 0x3e17e16043fd7529, 0x3f71497700000000, 0x3e239efb866b119c,
    0x3f7709bb00000000, 0x3e1b5ea7ee997dc0, 0x3f7cc8aa00000000, 0x3e2efad156451e8d,
    0x3f81430200000000, 0x3e204975bf955ee8, 0x3f84210300000000, 0x3e2e526353333f9a,
    0x3f86fe5800000000, 0x3e2dbbc5d9986525, 0x3f89dae000000000, 0x3e211ae127d370f8,
    0x3f8cb6ba00000000, 0x3e2af44e8a20fe77, 0x3f8f91e600000000, 0x3e1f77bd1cd9fbc7,
    0x3f91363100000000, 0x3e40f52f789c83a3, 0x3f92a31800000000, 0x3e172308c2064b24,
    0x3f940f9600000000, 0x3e2f342d9eb8aeed, 0x3f957bbb00000000, 0x3e4abb9a144866b7,
    0x3f96e79800000000, 0x3e48b85ac72b0200, 0x3f98530c00000000, 0x3e2d1e01fbc85d86,
    0x3f99be3600000000, 0x3e37d26f00cda0dd, 0x3f9b28f600000000, 0x3e3433218e840f16,
    0x3f9c935b00000000, 0x3e4f50a107fb8c37, 0x3f9dfd7700000000, 0x3e3604e609a9e948,
    0x3f9f673700000000, 0x3e489f0de52d1118, 0x3fa0684e00000000, 0x3e4d127bd17abd42,
    0x3fa11cd300000000, 0x3e3a899b4ece6057, 0x3fa1d12900000000, 0x3e5f0d0f99858cfa,
    0x3fa2855a00000000, 0x3e58b94e89d977a4, 0x3fa3395d00000000, 0x3e402a7f6bf76796,
    0x3fa3ed3100000000, 0x3e3e342da3e0aab6, 0x3fa4a0de00000000, 0x3e58cae94cd5496b,
    0x3fa5545500000000, 0x3e3fdc64d89d4032, 0x3fa607ad00000000, 0x3e37dfd30f154124,
    0x3fa6bad500000000, 0x3e5eb1e05460b0e3, 0x3fa76dcf00000000, 0x3e490ead14c7109d,
    0x3fa820a100000000, 0x3e5258eaf10715e3, 0x3fa8d34400000000, 0x3e242a28e25fb4d0,
    0x3fa985bf00000000, 0x3dfa4a83c146ec0f, 0x3faa381200000000, 0x3e3c7de45fe856f6,
    0x3faaea3500000000, 0x3e408258f0914a28, 0x3fab9c3000000000, 0x3e3f9589c628dfe0,
    0x3fac4dfa00000000, 0x3e5721556bde9f1f, 0x3facff9c00000000, 0x3e5a8867f80f2a46,
    0x3fadb11600000000, 0x3e4a583c979a598e, 0x3fae626700000000, 0x3e443847800c1405,
    0x3faf138700000000, 0x3e1664a168a10688, 0x3fafc48600000000, 0x3e2eb49173242e2e,
    0x3fb03aa900000000, 0x3e6b1b90df1d2899, 0x3fb092fb00000000, 0x3e6f4828dce8ef96,
    0x3fb0eb3900000000, 0x3e57e8a84071ed7c, 0x3fb1436100000000, 0x3e6ea26e46fc50e3,
    0x3fb19b7500000000, 0x3e64d3ec52377554, 0x3fb1f37000000000, 0x3e46a5728109990d,
    0x3fb24b5900000000, 0x3e6b426b10e12ca0, 0x3fb2a32e00000000, 0x3e59bbba7c1b46c7,
    0x3fb2faed00000000, 0x3e67f99638784faf, 0x3fb3529c00000000, 0x3e1e52f196858161,
    0x3fb3aa3000000000, 0x3e67a4fe6def19e6, 0x3fb401b000000000, 0x3e0302a326e6a3dc,
    0x3fb4591d00000000, 0x3e6fa21b2e435f49, 0x3fb4b07600000000, 0x3e58415e51626967,
    0x3fb507b900000000, 0x3e3a033d6c5941c4, 0x3fb55ee600000000, 0x3e33c8467c54296b,
    0x3fb5b60100000000, 0x3e5e02f5a12fe65d, 0x3fb60d0600000000, 0x3e6ecfc86d9ed70d,
    0x3fb663f600000000, 0x3e5eb24497a376b8, 0x3fb6bad400000000, 0x3e48c77f72e2b40f,
    0x3fb7119b00000000, 0x3e68ed7d5e52d89e, 0x3fb7684d00000000, 0x3e43fa7ea9d3799b,
    0x3fb7beec00000000, 0x3e60571414f770db, 0x3fb8157900000000, 0x3e68c7d07f316ee3,
    0x3fb86bf000000000, 0x3e6360f420c77bec, 0x3fb8c25000000000, 0x3e6d91c947d50fa1,
    0x3fb918a300000000, 0x3e4b231ba93bd154, 0x3fb96eda00000000, 0x3e61d38c8099fddd,
    0x3fb9c50300000000, 0x3e677eeb9b0174ac, 0x3fba1b1100000000, 0x3e69d6ddd016014c,
    0x3fba711100000000, 0x3e626690842b7789, 0x3fbac6fa00000000, 0x3e5830b93095c531,
    0x3fbb1cd000000000, 0x3e5c2b99518e0d2c, 0x3fbb729300000000, 0x3e66279b91823620,
    0x3fbbc84400000000, 0x3e30adafc9057ecc, 0x3fbc1ddd00000000, 0x3e461ce45269682a,
    0x3fbc736300000000, 0x3e5044ef5f2fe276, 0x3fbcc8d600000000, 0x3e4eb3dbd5234ce7,
    0x3fbd1e3600000000, 0x3e2eb70a6e724019, 0x3fbd737e00000000, 0x3e5403a5977b9a51,
    0x3fbdc8b700000000, 0x3e62d343b2886c33, 0x3fbe1ddd00000000, 0x3e5f443cfbd572a9,
    0x3fbe72eb00000000, 0x3e632ff4a08c00ad, 0x3fbec7ea00000000, 0x3e611d934f5c870b,
    0x3fbf1cd100000000, 0x3e610afc18ecc7fd, 0x3fbf71a900000000, 0x3e4c5db9d4383f15,
    0x3fbfc66800000000, 0x3e6a615fe5dcf50a, 0x3fc00d8c00000000, 0x3e6f8684b8524b4d,
    0x3fc037da00000000, 0x3e7471e52c396096, 0x3fc0621e00000000, 0x3e7a1aad94d3758a,
    0x3fc08c5800000000, 0x3e7f9b4f573cd19d, 0x3fc0b68900000000, 0x3e4e88e925a98afd,
    0x3fc0e0b100000000, 0x3e677212d0eeb433, 0x3fc10acd00000000, 0x3e63ff48e459228f,
    0x3fc134e100000000, 0x3e63a241697adc33, 0x3fc15eeb00000000, 0x3e4f4a7ae82699a0,
    0x3fc188ec00000000, 0x3e7d83a2e1fe8196, 0x3fc1b2e400000000, 0x3e6e765c52c5b577,
    0x3fc1dcd100000000, 0x3e77eaa5780399be, 0x3fc206b400000000, 0x3e766c5ef95ab1fc,
    0x3fc2308f00000000, 0x3e703a52d5db6084, 0x3fc25a6200000000, 0x3e51786d7d82f6f1,
    0x3fc2842a00000000, 0x3e6641ea2ded60b8, 0x3fc2ade800000000, 0x3e4addfbeaa772f7,
    0x3fc2d79b00000000, 0x3e67cdfbbc061e04, 0x3fc3014800000000, 0x3e717ad775a7481b,
    0x3fc32ae800000000, 0x3e7e4f15a673baf4, 0x3fc3548300000000, 0x3e58eca1813fa934,
    0x3fc37e1200000000, 0x3e7a3622382e96fb, 0x3fc3a79700000000, 0x3e7916bb2a2cea0a,
    0x3fc3d11400000000, 0x3e61e6a28aaa11cb, 0x3fc3fa8800000000, 0x3e61a3ceca68f920,
    0x3fc423f100000000, 0x3e705825c8caf8ed, 0x3fc44d5200000000, 0x3e572d6f71f4b037,
    0x3fc476aa00000000, 0x3e6060fdf3cabb49, 0x3fc49ff700000000, 0x3e6df855c48e67aa,
    0x3fc4c93e00000000, 0x3e60854767c83d89, 0x3fc4f27700000000, 0x3e7c27d2adfa3cf1,
    0x3fc51bab00000000, 0x3e21e96f77a9b8ff, 0x3fc544d500000000, 0x3e69b89066da0127,
    0x3fc56df400000000, 0x3e7831ab063f0639, 0x3fc5970b00000000, 0x3e62a3ff97f4402e,
    0x3fc5c01b00000000, 0x3e5cfdec6aa61224, 0x3fc5e92000000000, 0x3e30bf99a341739b,
    0x3fc6121900000000, 0x3e7589025c069af7, 0x3fc63b0c00000000, 0x3e73e7c70dc28176,
    0x3fc663f600000000, 0x3e7319225255ed92, 0x3fc68cd700000000, 0x3e721d999e92e626,
    0x3fc6b5af00000000, 0x3e6feaba3c111c8a, 0x3fc6de7e00000000, 0x3e67408ffba276e0,
    0x3fc7074100000000, 0x3e7b9de032cb0fd0, 0x3fc72ffe00000000, 0x3e6fbab18df0f78e,
    0x3fc758b100000000, 0x3e7eed8f544cc58a, 0x3fc7815c00000000, 0x3e5f34382f992a55,
    0x3fc7a9ff00000000, 0x3e723a0bf2565894, 0x3fc7d29700000000, 0x3e6784d72660bf64,
    0x3fc7fb2800000000, 0x3e53cef9f2a00fda, 0x3fc823ad00000000, 0x3e6636827e73660e,
    0x3fc84c2b00000000, 0x3e6e0bc0ce905e5f, 0x3fc874a000000000, 0x3e5b40d32ca21b4f,
    0x3fc89d0d00000000, 0x3e7a968650124684, 0x3fc8c56f00000000, 0x3e7724c9f4c54dc2,
    0x3fc8edca00000000, 0x3e6b8d4ab3e3b13c, 0x3fc9161b00000000, 0x3e74576bcfdafe5e,
    0x3fc93e6500000000, 0x3e7332208c376c3f, 0x3fc966a600000000, 0x3df175e083c82deb,
    0x3fc98edc00000000, 0x3e79efce11aa7d30, 0x3fc9b70c00000000, 0x3e62ae7840b35985,
    0x3fc9df3200000000, 0x3e4e8c13081d57dc, 0x3fca074e00000000, 0x3e60b028bf61097b,
    0x3fca2f6200000000, 0x3e7fa41706304e8f, 0x3fca576d00000000, 0x3e7f0e5f94377493,
    0x3fca7f7100000000, 0x3e6edeeabeeeab1a, 0x3fcaa76d00000000, 0x3e6fdf22f0ca6c0d,
    0x3fcacf5d00000000, 0x3e676d3aee892f9c, 0x3fcaf74700000000, 0x3e7fbc37f3121ab7,
    0x3fcb1f2800000000, 0x3e7717af8e5dd5b2, 0x3fcb46ff00000000, 0x3e70c006784d6d72,
    0x3fcb6ece00000000, 0x3e75ebf2abe7a8f0, 0x3fcb969600000000, 0x3e570772e1aa6f94,
    0x3fcbbe5300000000, 0x3e7507e05d60e5c4, 0x3fcbe60900000000, 0x3e6a479c1c7622d5,
    0x3fcc0db700000000, 0x3e6a7653cad63a6a, 0x3fcc355b00000000, 0x3e63c6576ac08e77,
    0x3fcc5cf700000000, 0x3e696181ff9674a7, 0x3fcc848b00000000, 0x3e74c88b88cb08d4,
    0x3fccac1500000000, 0x3e768ee1a3f58613, 0x3fccd39700000000, 0x3e7bc7d00e53901c,
    0x3fccfb1200000000, 0x3e4cb8c314503175, 0x3fcd228400000000, 0x3e6a40646984129b,
    0x3fcd49ee00000000, 0x3e77864b48c32b3c, 0x3fcd714e00000000, 0x3e76dc470f22f1ee,
    0x3fcd98a900000000, 0x3e153043b87205ac, 0x3fcdbff800000000, 0x3e7ce2096f5baed1,
    0x3fcde74000000000, 0x3e76b6293b0e2ea0, 0x3fce0e8000000000, 0x3e69e5c03298a8d0,
    0x3fce35b500000000, 0x3e7359a4add9086c, 0x3fce5ce400000000, 0x3e7fbba6e4320b0b,
    0x3fce840c00000000, 0x3e57a7356760bf17, 0x3fceab2b00000000, 0x3e5412dd4c71d4aa,
    0x3fced23f00000000, 0x3e708cbbd3de4f64, 0x3fcef94d00000000, 0x3e7ed1ec6fb9ef8f,
    0x3fcf205400000000, 0x3e4b20911d7e37db, 0x3fcf474f00000000, 0x3e7192aee74aaf85,
    0x3fcf6e4500000000, 0x3de9ff7395251cf5, 0x3fcf953200000000, 0x3e418fcf45710fc3,
    0x3fcfbc1600000000, 0x3e77204d0144751b, 0x3fcfe2f200000000, 0x3e7df662b4d59d8e,
    0x3fd004e300000000, 0x3e75d25f17b09d21, 0x3fd0184a00000000, 0x3e64044284485ca5,
    0x3fd02bab00000000, 0x3e80a9a0c732cb2c, 0x3fd03f0900000000, 0x3e89a98ad1490635,
    0x3fd0526300000000, 0x3e897756562a827f, 0x3fd065b900000000, 0x3e7f42d1cecd3768,
    0x3fd0790a00000000, 0x3e8bb6060195a070, 0x3fd08c5900000000, 0x3e5c5a7b3a2bd335,
    0x3fd09fa100000000, 0x3e8a2743f6a4cd20, 0x3fd0b2e700000000, 0x3e775f83f99025b0,
    0x3fd0c62900000000, 0x3e87ca856421a674, 0x3fd0d96600000000, 0x3e814d2830ef12fd,
    0x3fd0eca000000000, 0x3e62348eca90f220, 0x3fd0ffd600000000, 0x3e812fcf75d18b23,
    0x3fd1130700000000, 0x3e73b4c2bf9f9dd3, 0x3fd1263600000000, 0x3e499ef30070a508,
    0x3fd1395f00000000, 0x3e61edb0d9e8da9b, 0x3fd14c8400000000, 0x3e8f23ac3152c264,
    0x3fd15fa600000000, 0x3e752ec233b712ad, 0x3fd172c400000000, 0x3e7a163986a7b84c,
    0x3fd185dd00000000, 0x3e8f734fda450672, 0x3fd198f400000000, 0x3e7028962c15f52b,
    0x3fd1ac0500000000, 0x3e8fd23e213f6416, 0x3fd1bf1300000000, 0x3e68e4e3166c3339,
    0x3fd1d21e00000000, 0x3e70ea55e7da3fec, 0x3fd1e52300000000, 0x3e81b9e3403df05d,
    0x3fd1f82500000000, 0x3e7e762367a00f4a, 0x3fd20b2400000000, 0x3e3388b4dd9d8704,
    0x3fd21e1f00000000, 0x3e6603bbc7b763e4, 0x3fd2311400000000, 0x3e7f38b9f767e1c9,
    0x3fd2440700000000, 0x3e8361c0e424306b, 0x3fd256f600000000, 0x3e53e15a0763e5f5,
    0x3fd269e100000000, 0x3e5c346e0f5542ab, 0x3fd27cc800000000, 0x3e8623bac0f6e8e5,
    0x3fd28fab00000000, 0x3e82d664ea511964, 0x3fd2a28b00000000, 0x3e244827751649e1,
    0x3fd2b56500000000, 0x3e870662732a8325, 0x3fd2c83c00000000, 0x3e8db880f0396c05,
    0x3fd2db1000000000, 0x3e8409b34923f5d0, 0x3fd2ede000000000, 0x3e899c121e8496e6,
    0x3fd300ad00000000, 0x3e7c232f22d20f20, 0x3fd3137500000000, 0x3e73683d6c58ca0d,
    0x3fd3263900000000, 0x3e836d65141862cf, 0x3fd338fa00000000, 0x3e75be12efc2f601,
    0x3fd34bb600000000, 0x3e70751869f3b7a6, 0x3fd35e6f00000000, 0x3e89f95043bbfc91,
    0x3fd3712400000000, 0x3e80d499b29f7615, 0x3fd383d500000000, 0x3e83dd8f4de52902,
    0x3fd3968400000000, 0x3e748a73fa7e46e2, 0x3fd3a92e00000000, 0x3e6252112c0e2155,
    0x3fd3bbd300000000, 0x3e52a1dc831e5ad7, 0x3fd3ce7500000000, 0x3e825d1013e78284,
    0x3fd3e11400000000, 0x3e796f27f8ed6ab1, 0x3fd3f3af00000000, 0x3e81043c4e106f6a,
    0x3fd4064500000000, 0x3e8723607a748d45, 0x3fd418d900000000, 0x3e7c5a76f3c6b991,
    0x3fd42b6900000000, 0x3e7c13d54b6ede12, 0x3fd43df400000000, 0x3e7d02dc433313ae,
    0x3fd4507c00000000, 0x3e8edba9f6e1776c, 0x3fd4630100000000, 0x3e86e864bf1d1aaa,
    0x3fd4758100000000, 0x3e7cae90765abc31, 0x3fd487fe00000000, 0x3e849fe23646e5a5,
    0x3fd49a7800000000, 0x3e479a36743be41d, 0x3fd4aced00000000, 0x3e8483e03299b840,
    0x3fd4bf5f00000000, 0x3e7abba144c6b22b, 0x3fd4d1cd00000000, 0x3e774d20fdd9f23b,
    0x3fd4e43800000000, 0x3e871d1f7aa47e01, 0x3fd4f69e00000000, 0x3e8f2860ba3b3db5,
    0x3fd5090200000000, 0x3e83af1c17099bfe, 0x3fd51b6200000000, 0x3e785ff9de74a1b4,
    0x3fd52dbe00000000, 0x3e709325cfafa80f, 0x3fd5401600000000, 0x3e6e6947ccf73d7a,
    0x3fd5526a00000000, 0x3e738124d5db9ad7, 0x3fd564bb00000000, 0x3e86b2911c62b3a2,
    0x3fd5770900000000, 0x3e6719bc759ee891, 0x3fd5895200000000, 0x3e869a322d9370bc,
    0x3fd59b9800000000, 0x3e719789a94340e2, 0x3fd5addb00000000, 0x3e61c3d9786a1c1a,
    0x3fd5c01a00000000, 0x3e37ef590a213419, 0x3fd5d25400000000, 0x3e8d54eb1103130f,
    0x3fd5e48d00000000, 0x3e52f62a9cc12fd0, 0x3fd5f6c100000000, 0x3e6be9b244784641,
    0x3fd608f100000000, 0x3e758a521184b277, 0x3fd61b1e00000000, 0x3e86042873323471,
    0x3fd62d4700000000, 0x3e8fbc7d80b47bcf, 0x3fd63f6d00000000, 0x3e6e2c82077ea756,
    0x3fd6518f00000000, 0x3e85ccef6bf767f4, 0x3fd663ae00000000, 0x3e46ead81df81e8f,
    0x3fd675c900000000, 0x3e82dd03f10cd685, 0x3fd687e100000000, 0x3e3e902c6dbc1f0c,
    0x3fd699f500000000, 0x3e84319abac9c4b2, 0x3fd6ac0600000000, 0x3e5b055166c24b15,
    0x3fd6be1200000000, 0x3e7c3be07b4f7882, 0x3fd6d01b00000000, 0x3e8cfd93dd847e5d,
    0x3fd6e22100000000, 0x3e6ace863358e8d7, 0x3fd6f42300000000, 0x3e83e40c6242bfe9,
    0x3fd7062300000000, 0x3e610ab6a8479b5d, 0x3fd7181e00000000, 0x3e7cd689bcfd9cf6,
    0x3fd72a1600000000, 0x3e8b1978624662cc, 0x3fd73c0b00000000, 0x3e3b1a8d9a80c213,
    0x3fd74dfa00000000, 0x3e8f44cc629fadc5, 0x3fd75fe900000000, 0x3e70d17562376005,
    0x3fd771d300000000, 0x3e731fbf269b0088, 0x3fd783b900000000, 0x3e52ab13f0273736,
    0x3fd7959b00000000, 0x3e8ba45253b127d6, 0x3fd7a77b00000000, 0x3e852fa4783a4dfd,
    0x3fd7b95700000000, 0x3e6528d527430d54, 0x3fd7cb2f00000000, 0x3e84f6c8a8c54418,
    0x3fd7dd0500000000, 0x3e5f404ba538c133, 0x3fd7eed700000000, 0x3e81d08a084632f9,
    0x3fd800a500000000, 0x3e84e2c39b578d96, 0x3fd8127000000000, 0x3e8641178f2c2b02,
    0x3fd8243700000000, 0x3e781b9c28ee919e, 0x3fd835fa00000000, 0x3e8f7b17b6d5775c,
    0x3fd847bc00000000, 0x3e89db0c612f1b2e, 0x3fd8597800000000, 0x3e8dffaae2cbad0f,
    0x3fd86b3300000000, 0x3e70f5b6d0513247, 0x3fd87ce900000000, 0x3e6699b2d0c42cca,
    0x3fd88e9b00000000, 0x3e8edc16362782b3, 0x3fd8a04b00000000, 0x3e83cd771d49fb4b,
    0x3fd8b1f800000000, 0x3e60b05b11747e4c, 0x3fd8c3a100000000, 0x3e7f52c9816db2c1,
    0x3fd8d54600000000, 0x3e782d70d541d6c1, 0x3fd8e6e800000000, 0x3e57aa91cc153dde,
    0x3fd8f88600000000, 0x3e83f65a8e01affc, 0x3fd90a2100000000, 0x3e8ecae2475966df,
    0x3fd91bba00000000, 0x3e591f169848d269, 0x3fd92d4f00000000, 0x3e3647c7943a8d23,
    0x3fd93ee000000000, 0x3e8726bf3db3e718, 0x3fd9506d00000000, 0x3e8c1a18fafa10d5,
    0x3fd961f900000000, 0x3e5b2740c198f220, 0x3fd9737f00000000, 0x3e887fb1536242b8,
    0x3fd9850400000000, 0x3e7ec5c619b71f3e, 0x3fd9968400000000, 0x3e8366d3eb0e5d24,
    0x3fd9a80200000000, 0x3e88a3c48f5901ad, 0x3fd9b97c00000000, 0x3e74a3bb2d70054b,
    0x3fd9caf200000000, 0x3e825931e77b3ed9, 0x3fd9dc6600000000, 0x3e8ac1bd72bb6920,
    0x3fd9edd600000000, 0x3e7d26c9777b80e6, 0x3fd9ff4200000000, 0x3e87cdf6b003fe44,
    0x3fda10ad00000000, 0x3e32256c5f5257da, 0x3fda221200000000, 0x3e83b4a3ff1466d0,
    0x3fda337600000000, 0x3e673fb048cd2b2f, 0x3fda44d600000000, 0x3e7844f0a7da3c13,
    0x3fda563100000000, 0x3e8bcba6da5b37e1, 0x3fda678b00000000, 0x3e7325816e447b2d,
    0x3fda78e100000000, 0x3e753defc2fb5aa0, 0x3fda8a3300000000, 0x3e8e9f688620242e,
    0x3fda9b8300000000, 0x3e650c63633bbec2, 0x3fdaacce00000000, 0x3e8e38f926facedd,
    0x3fdabe1800000000, 0x3e83efe3f1bc83ea, 0x3fdacf5d00000000, 0x3e809e9d83cd28e8,
    0x3fdae0a000000000, 0x3e72f7a9feea5b2a, 0x3fdaf1df00000000, 0x3e83762377a3c900,
    0x3fdb031b00000000, 0x3e7c7818efde9c0a, 0x3fdb145500000000, 0x3e618ff8ce39a19e,
    0x3fdb258900000000, 0x3e8fd450b400cdc5, 0x3fdb36bc00000000, 0x3e861347926aa708,
    0x3fdb47eb00000000, 0x3e8be7104fa3a380, 0x3fdb591700000000, 0x3e80fdc35b90ee8d,
    0x3fdb6a4100000000, 0x3e056415269e9adc, 0x3fdb7b6600000000, 0x3e8ddbe05932e271,
    0x3fdb8c8900000000, 0x3e73fe21df4fea38, 0x3fdb9da800000000, 0x3e60b2e6d80d2ce6,
    0x3fdbaec400000000, 0x3e874289e4e1d49c, 0x3fdbbfdd00000000, 0x3e87ce1b050aa700,
    0x3fdbd0f300000000, 0x3e65f3c859448338, 0x3fdbe20400000000, 0x3e8ffc7f79678a39,
    0x3fdbf31400000000, 0x3e824a1ec9be7496, 0x3fdc042100000000, 0x3e8c2b16ec00f182,
    0x3fdc152a00000000, 0x3e6a92654ec891d7, 0x3fdc263000000000, 0x3e7037888b90c7f8,
    0x3fdc373200000000, 0x3e84e5a090419bc8, 0x3fdc483200000000, 0x3e882722e066f64d,
    0x3fdc592f00000000, 0x3e6894ad710aef0c, 0x3fdc6a2900000000, 0x3e74290c06a50919,
    0x3fdc7b1f00000000, 0x3e8829ea41109e48, 0x3fdc8c1200000000, 0x3e8011fb6ad70668,
    0x3fdc9d0200000000, 0x3e8d1948f3cb0098, 0x3fdcadef00000000, 0x3e835c4dc117de0d,
    0x3fdcbed900000000, 0x3e8e37710c7563b4, 0x3fdccfc000000000, 0x3e81b705b8191331,
    0x3fdce0a400000000, 0x3e89474b1cfe31f4, 0x3fdcf18500000000, 0x3e71c8d86ee32d3b,
    0x3fdd026300000000, 0x3e7815019917c831, 0x3fdd133d00000000, 0x3e86a58c1d40a370,
    0x3fdd241400000000, 0x3e70c2fc81bc79c2, 0x3fdd34e900000000, 0x3e88ba3405adb567,
    0x3fdd45ba00000000, 0x3e5ddba9ecf26bb9, 0x3fdd568800000000, 0x3e3d1ef9e850540f,
    0x3fdd675300000000, 0x3e80065d34ca0dce, 0x3fdd781c00000000, 0x3e80d733e02d0dd1,
    0x3fdd88e100000000, 0x3e870ef65b098f9c, 0x3fdd99a300000000, 0x3e52c86102e26030,
    0x3fddaa6100000000, 0x3e8e80c9ef4c81d3, 0x3fddbb1e00000000, 0x3e7692e19cb2b425,
    0x3fddcbd600000000, 0x3e8c462e64521547, 0x3fdddc8c00000000, 0x3e8d5a1dd411035e,
    0x3fdded4000000000, 0x3e7c908df47a8f92, 0x3fddfdf000000000, 0x3e545cf17f40aa9d,
    0x3fde0e9d00000000, 0x3e687c172ac42c55, 0x3fde1f4600000000, 0x3e78da98936314cf,
    0x3fde2fed00000000, 0x3e4812e4ac4e8487, 0x3fde409100000000, 0x3e64755453322906,
    0x3fde513100000000, 0x3e7528ae2e3ef4fa, 0x3fde61d000000000, 0x3e7501716cf4be90,
    0x3fde726900000000, 0x3e8f3cea8b8b9869, 0x3fde830200000000, 0x3e7be69828149b31,
    0x3fde939600000000, 0x3e8d5e2937a72435, 0x3fdea42800000000, 0x3e89bfbbe2698141,
    0x3fdeb4b800000000, 0x3e56d15b8c6d35e8, 0x3fdec54400000000, 0x3e886f8d094b9a13,
    0x3fded5cd00000000, 0x3e7b23c5dca4eff0, 0x3fdee65300000000, 0x3e7d463bf0218027,
    0x3fdef6d600000000, 0x3e8b651c6050e055, 0x3fdf075600000000, 0x3e6b46a793b8e626,
    0x3fdf17d400000000, 0x3e74650236b11f5f, 0x3fdf284e00000000, 0x3e77629298efa0ad,
    0x3fdf38c500000000, 0x3e87d798bebcb6ab, 0x3fdf493a00000000, 0x3e7ccde6d2f4c9f7,
    0x3fdf59ab00000000, 0x3e5186572a5ff9c8, 0x3fdf6a1a00000000, 0x3e799d006591c907,
    0x3fdf7a8500000000, 0x3e841960e73ec979, 0x3fdf8aee00000000, 0x3e630aa8521479fd,
    0x3fdf9b5300000000, 0x3e8e8b869c429d94, 0x3fdfabb700000000, 0x3e4350fc25c8a13b,
    0x3fdfbc1700000000, 0x3e79009a6ef5d48a, 0x3fdfcc7300000000, 0x3e8306349a8abfef,
    0x3fdfdcce00000000, 0x3e7d9f569f06bc1e, 0x3fdfed2500000000, 0x3e65160ec1d12919,
    0x3fdffd7900000000, 0x3e5a83ff2555a494, 0x3fe006e500000000, 0x3e9afca83644de26,
    0x3fe00f0d00000000, 0x3e53c49d9079d468, 0x3fe0173200000000, 0x3e9ae76be763882e,
    0x3fe01f5700000000, 0x3e7f793285e25c81, 0x3fe0277a00000000, 0x3e800243639826ee,
    0x3fe02f9b00000000, 0x3e9b301832f2c8a9, 0x3fe037bc00000000, 0x3e54b54b5457ab7c,
    0x3fe03fda00000000, 0x3e9a32f3449fa7a6, 0x3fe047f700000000, 0x3e8e060e91d41da5,
    0x3fe0501300000000, 0x3e8a3f382aa1e82b, 0x3fe0582d00000000, 0x3e9da8b4318c1dd2,
    0x3fe0604700000000, 0x3e3f9274a07c17a6, 0x3fe0685e00000000, 0x3e95804ec5f0fe6d,
    0x3fe0707400000000, 0x3e9c8eac786d0112, 0x3fe0788900000000, 0x3e958943fb66416b,
    0x3fe0809d00000000, 0x3e33fb82cede51e0, 0x3fe088ae00000000, 0x3e9cc27b15563034,
    0x3fe090bf00000000, 0x3e8581667ca3348d, 0x3fe098ce00000000, 0x3e8454acd057fbfa,
    0x3fe0a0dc00000000, 0x3e91cf1c5c53f37d, 0x3fe0a8e800000000, 0x3e93b2b423f481d0,
    0x3fe0b0f300000000, 0x3e7a8314e3b62474, 0x3fe0b8fd00000000, 0x3e574eeba208d495,
    0x3fe0c10400000000, 0x3e961ac74d5ada6a, 0x3fe0c90b00000000, 0x3e926ddde7aa78b1,
    0x3fe0d11000000000, 0x3e9f51b91d907509, 0x3fe0d91400000000, 0x3e9ca5d77a3bf837,
    0x3fe0e11700000000, 0x3e84935ef97f078e, 0x3fe0e91800000000, 0x3e80395f3d5449d6,
    0x3fe0f11800000000, 0x3e8a2c7cb38d9ed1, 0x3fe0f91600000000, 0x3e9677ba0152cbb4,
    0x3fe1011300000000, 0x3e9b3a7927aec2fd, 0x3fe1090f00000000, 0x3e707f2889e8b7a9,
    0x3fe1110900000000, 0x3e93bcf3ba17fb1f, 0x3fe1190200000000, 0x3e7cecd182c0b1e4,
    0x3fe120f900000000, 0x3e95a3c2fb2785b2, 0x3fe128ef00000000, 0x3e9edbce6a636a11,
    0x3fe130e400000000, 0x3e972c7da9b832d3, 0x3fe138d700000000, 0x3e9e74efeb672a03,
    0x3fe140ca00000000, 0x3e2a1e54f6b89e31, 0x3fe148ba00000000, 0x3e90ad737019fd24,
    0x3fe150a900000000, 0x3e9b639c287d2824, 0x3fe1589700000000, 0x3e9495b6dd3ddabd,
    0x3fe1608400000000, 0x3e7f2aeffe31b5d0, 0x3fe1686f00000000, 0x3e827b385c52cc9f,
    0x3fe1705900000000, 0x3e71e501d3944026, 0x3fe1784100000000, 0x3e99628a2c0e2602,
    0x3fe1802800000000, 0x3e9c2e52f159a4bf, 0x3fe1880e00000000, 0x3e8976d9b0f3dfdd,
    0x3fe18ff300000000, 0x3e628513cd04695c, 0x3fe197d600000000, 0x3e75b2da605bddf8,
    0x3fe19fb700000000, 0x3e95ee648263ee18, 0x3fe1a79700000000, 0x3e9f6e601ac91256,
    0x3fe1af7700000000, 0x3e5d155a178b90cd, 0x3fe1b75400000000, 0x3e9cfbe9de667b41,
    0x3fe1bf3100000000, 0x3e744ae80f899fbd, 0x3fe1c70c00000000, 0x3e76d96ff1c879c9,
    0x3fe1cee500000000, 0x3e9ecb5e2c072eb0, 0x3fe1d6be00000000, 0x3e71c11dbe1db818,
    0x3fe1de9500000000, 0x3e625cbb9559d10f, 0x3fe1e66a00000000, 0x3e9841c66176bdde,
    0x3fe1ee3f00000000, 0x3e78dd143c97c211, 0x3fe1f61200000000, 0x3e309f38f10515b8,
    0x3fe1fde300000000, 0x3e9de1d02b7acb55, 0x3fe205b400000000, 0x3e7d6e666f069f9f,
    0x3fe20d8300000000, 0x3e80c459b58a9a68, 0x3fe2155100000000, 0x3e4b3ac6c4422b43,
    0x3fe21d1d00000000, 0x3e90a6dabdf57c13, 0x3fe224e800000000, 0x3e87a6f05e2e66b4,
    0x3fe22cb200000000, 0x3e83ebcaaaa786ff, 0x3fe2347a00000000, 0x3e933c5177ae38be,
    0x3fe23c4100000000, 0x3e9f44e5029b8b1d, 0x3fe2440700000000, 0x3e9635c0e894df30,
    0x3fe24bcc00000000, 0x3e6e87f9f1f3590c, 0x3fe2538f00000000, 0x3e7feacb86a3b429,
    0x3fe25b5100000000, 0x3e8cfdcf4e10a41a, 0x3fe2631100000000, 0x3e9f73a21fdde641,
    0x3fe26ad100000000, 0x3e7a8b8011d56d3b, 0x3fe2728f00000000, 0x3e6f84bf7d5b34d0,
    0x3fe27a4c00000000, 0x3e6985cc1c8f11b0, 0x3fe2820700000000, 0x3e88d25a6a02c803,
    0x3fe289c100000000, 0x3e975fd4c3433e76, 0x3fe2917a00000000, 0x3e8825154781d2c2,
    0x3fe2993200000000, 0x3e62791595e60d25, 0x3fe2a0e800000000, 0x3e605b4c41d5635b,
    0x3fe2a89d00000000, 0x3e68e92900528496, 0x3fe2b05000000000, 0x3e9970145df6a281,
    0xbfda8ff900000000, 0xbe86302155df0de3, 0xbfda809600000000, 0xbe8d2b316176fad0,
    0xbfda713700000000, 0xbe824db2f6aceb96, 0xbfda61da00000000, 0xbe67117a804da234,
    0xbfda527f00000000, 0xbe7f97f60ff5807b, 0xbfda432700000000, 0xbe809d5c44adaa28,
    0xbfda33d200000000, 0xbe70e2c7de9ac83b, 0xbfda247f00000000, 0xbe8781011952fb40,
    0xbfda152f00000000, 0xbe6794c0edaf9f16, 0xbfda05e100000000, 0xbe77ddf6e9895b08,
    0xbfd9f69600000000, 0xbe73aef455ae3da8, 0xbfd9e74d00000000, 0xbe6eaf442c7ba9be,
    0xbfd9d80600000000, 0xbe8dc93243f14070, 0xbfd9c8c300000000, 0xbe78d1ba7956f02d,
    0xbfd9b98100000000, 0xbe8b8c1e78260310, 0xbfd9aa4300000000, 0xbe5ce27fc9d31391,
    0xbfd99b0700000000, 0xbe634b6355f4087a, 0xbfd98bcd00000000, 0xbe6c94b4572fef43,
    0xbfd97c9600000000, 0xbe5846721de94267, 0xbfd96d6100000000, 0xbe88b74acdde1f6a,
    0xbfd95e2f00000000, 0xbe801a3e03f6b280, 0xbfd94f0000000000, 0xbe4b35095482043f,
    0xbfd93fd200000000, 0xbe856437d9bb4a5c, 0xbfd930a800000000, 0xbe5db5b388b06a65,
    0xbfd9218000000000, 0xbe79c93768c0e5d4, 0xbfd9125a00000000, 0xbe27f0e9d0aaf77a,
    0xbfd9033700000000, 0xbe6e085f7c5942f1, 0xbfd8f41600000000, 0xbe81b98df5f47569,
    0xbfd8e4f700000000, 0xbe8f3428ac4ddeec, 0xbfd8d5dc00000000, 0xbe7127ef6092650e,
    0xbfd8c6c300000000, 0xbe7c262e6c66cdb8, 0xbfd8b7ac00000000, 0xbe876faffff4af15,
    0xbfd8a89800000000, 0xbe635fdead9ef9a2, 0xbfd8998600000000, 0xbe7dfc6109e45ceb,
    0xbfd88a7600000000, 0xbe8d94a9416e4721, 0xbfd87b6900000000, 0xbe80c9bd35322fa9,
    0xbfd86c5f00000000, 0xbe45bd4714c8ffcf, 0xbfd85d5700000000, 0xbe7f0ac6abba5180,
    0xbfd84e5100000000, 0xbe74a1d4fc76c4e2, 0xbfd83f4e00000000, 0xbe58c7bbd43ea059,
    0xbfd8304d00000000, 0xbe8a18240481523a, 0xbfd8214e00000000, 0xbe8e4115e0e87309,
    0xbfd8125300000000, 0xbe4067fcc9c54454, 0xbfd8035a00000000, 0xbe5519044060b3ca,
    0xbfd7f46200000000, 0xbe81f1c2bab3efa5, 0xbfd7e56e00000000, 0xbe2f4f8116a92f1f,
    0xbfd7d67c00000000, 0xbe7d00ebaf755412, 0xbfd7c78c00000000, 0xbe757cb332aa9b04,
    0xbfd7b89f00000000, 0xbe6b67957924a221, 0xbfd7a9b400000000, 0xbe749441f289397f,
    0xbfd79acb00000000, 0xbe853e207739b243, 0xbfd78be500000000, 0xbe6f940fb688810d,
    0xbfd77d0100000000, 0xbe8b3df7ad1f744b, 0xbfd76e2000000000, 0xbe86b033ad082bc9,
    0xbfd75f4100000000, 0xbe8a6afc121884da, 0xbfd7506500000000, 0xbe6a7683b47c1884,
    0xbfd7418a00000000, 0xbe8b777e34575fd6, 0xbfd732b200000000, 0xbe8927fbbcb9ee5d,
    0xbfd723dd00000000, 0xbe88c68d7090566b, 0xbfd7150b00000000, 0xbe4a2b2a2a0eb191,
    0xbfd7063900000000, 0xbe8afbf68de6383b, 0xbfd6f76b00000000, 0xbe86ddf093045ea8,
    0xbfd6e89f00000000, 0xbe8c8c435cc0756e, 0xbfd6d9d600000000, 0xbe786d3ae8f9661f,
    0xbfd6cb0f00000000, 0xbe6832e43f6d9d88, 0xbfd6bc4a00000000, 0xbe747cb81361877f,
    0xbfd6ad8800000000, 0xbe82035808f1c0f3, 0xbfd69ec800000000, 0xbe76ff1399db6922,
    0xbfd6900a00000000, 0xbe7fcdb431863dd3, 0xbfd6814e00000000, 0xbe8f693d13fbb8d9,
    0xbfd6729600000000, 0xbe834eb29036fad3, 0xbfd663df00000000, 0xbe899b456a12ce2e,
    0xbfd6552b00000000, 0xbe772618a503c189, 0xbfd6467900000000, 0xbe72cc529275c5a3,
    0xbfd637c900000000, 0xbe8344c9b19a2513, 0xbfd6291c00000000, 0xbe72be4c963d47b8,
    0xbfd61a7100000000, 0xbe77cb0653b68de6, 0xbfd60bc800000000, 0xbe8b082faedc50d1,
    0xbfd5fd2200000000, 0xbe86f7868080f7bc, 0xbfd5ee7e00000000, 0xbe6a9fb569e79a60,
    0xbfd5dfdc00000000, 0xbe8cbdd5bf453a04, 0xbfd5d13d00000000, 0xbe6bb6ee545183dc,
    0xbfd5c2a000000000, 0xbe87ec26c29aa221, 0xbfd5b40500000000, 0xbe8d5da983e3cbed,
    0xbfd5a56d00000000, 0xbe80b6e1bfe5ec04, 0xbfd596d700000000, 0xbe8228784608b2df,
    0xbfd5884300000000, 0xbe7116419622027e, 0xbfd579b200000000, 0xbe6aee6a38f29592,
    0xbfd56b2200000000, 0xbe8a36af180d0f15, 0xbfd55c9500000000, 0xbe8c853372ca57cc,
    0xbfd54e0b00000000, 0xbe7bb00ee04486c4, 0xbfd53f8300000000, 0xbe7cc02b891628da,
    0xbfd530fd00000000, 0xbe63794fe93c7f63, 0xbfd5227900000000, 0xbe75d7854e0de2c5,
    0xbfd513f800000000, 0xbe372da45519dce0, 0xbfd5057800000000, 0xbe79f8d2da727bf4,
    0xbfd4f6fc00000000, 0xbe56cec60358c3fd, 0xbfd4e88000000000, 0xbe8602e65c350140,
    0xbfd4da0800000000, 0xbe8328c92737a9b0, 0xbfd4cb9200000000, 0xbe6dc3078767b5b5,
    0xbfd4bd1e00000000, 0xbe79203927cd12cc, 0xbfd4aead00000000, 0xbe55c17da1b07b42,
    0xbfd4a03d00000000, 0xbe80825c25cbdda8, 0xbfd491d000000000, 0xbe7f601ba1cb823b,
    0xbfd4836600000000, 0xbe2caebe06773e1b, 0xbfd474fd00000000, 0xbe72afc887224809,
    0xbfd4669700000000, 0xbe60b454dababfee, 0xbfd4583200000000, 0xbe8777e382ef584f,
    0xbfd449d000000000, 0xbe8d0defa65e43f7, 0xbfd43b7100000000, 0xbe8520e465f01125,
    0xbfd42d1400000000, 0xbe68a9db3066f3ad, 0xbfd41eb900000000, 0xbe7418cd285c77e6,
    0xbfd4106000000000, 0xbe6ce1f66985cea7, 0xbfd4020900000000, 0xbe8798904973ef89,
    0xbfd3f3b500000000, 0xbe4967d2ab8251d8, 0xbfd3e56200000000, 0xbe8f242d496e3d08,
    0xbfd3d71200000000, 0xbe86a393bba964c4, 0xbfd3c8c500000000, 0xbe507570cacef7bf,
    0xbfd3ba7900000000, 0xbe6efe0fa4f69a96, 0xbfd3ac3000000000, 0xbe4b827373e0a286,
    0xbfd39de800000000, 0xbe864ab3e2fb43d9, 0xbfd38fa300000000, 0xbe8f81504eb31318,
    0xbfd3816100000000, 0xbe5d3164fb917590, 0xbfd3732000000000, 0xbe8ccb836b329f7f,
    0xbfd364e200000000, 0xbe8133990d5010c8, 0xbfd356a600000000, 0xbe404bc113420455,
    0xbfd3486c00000000, 0xbe697514cf0a57dc, 0xbfd33a3400000000, 0xbe6dce5b769a0eb8,
    0xbfd32bfe00000000, 0xbe8e6e1dd018cc95, 0xbfd31dcb00000000, 0xbe817b505f20e7f3,
    0xbfd30f9a00000000, 0xbe3835df86199ab1, 0xbfd3016b00000000, 0xbe69cf10d769bddb,
    0xbfd2f33e00000000, 0xbe7168482a60bb7c, 0xbfd2e51400000000, 0xbe4bd6cdf5bcf5c4,
    0xbfd2d6ea00000000, 0xbe8d924633fff084, 0xbfd2c8c500000000, 0xbe7542c49a05ee8f,
    0xbfd2baa000000000, 0xbe8ac97c411279db, 0xbfd2ac7f00000000, 0xbe536acce9910bf7,
    0xbfd29e5f00000000, 0xbe6e5f25492f16f4, 0xbfd2904100000000, 0xbe74df4847fe96f4,
    0xbfd2822500000000, 0xbe763798f43090eb, 0xbfd2740c00000000, 0xbe5fb975ad3295a5,
    0xbfd265f400000000, 0xbe8afcc065467993, 0xbfd257e000000000, 0xbe751f024a4452fe,
    0xbfd249cc00000000, 0xbe8e6279a0249a31, 0xbfd23bbc00000000, 0xbe7631798bcda203,
    0xbfd22dad00000000, 0xbe869d668ff512cd, 0xbfd21fa100000000, 0xbe4179cae9beee0d,
    0xbfd2119700000000, 0xbe63fa3a108ec52d, 0xbfd2038e00000000, 0xbe7bbae8d6fb8a1c,
    0xbfd1f58800000000, 0xbe807f90e4c2ec69, 0xbfd1e78400000000, 0xbe82bc2f5babe119,
    0xbfd1d98200000000, 0xbe84baa4d8e71f1c, 0xbfd1cb8200000000, 0xbe86a24fc7020b2b,
    0xbfd1bd8500000000, 0xbe8302982dfe3735, 0xbfd1af8900000000, 0xbe8536eece3209fa,
    0xbfd1a19000000000, 0xbe823ace8fc13621, 0xbfd1939900000000, 0xbe7f9b761181cc82,
    0xbfd185a400000000, 0xbe7c2e82add30fbf, 0xbfd177b100000000, 0xbe7a7defb44845fc,
    0xbfd169c000000000, 0xbe7ad8fc5efe4b5f, 0xbfd15bd100000000, 0xbe7d8efa5836733a,
    0xbfd14de400000000, 0xbe8177a6d8101fb8, 0xbfd13ffa00000000, 0xbe8030b69ab39bd3,
    0xbfd1321100000000, 0xbe86067085d42483, 0xbfd1242a00000000, 0xbe8da8a239a3d693,
    0xbfd1164700000000, 0xbe4d72294066a603, 0xbfd1086400000000, 0xbe7b1ba1dc449b96,
    0xbfd0fa8400000000, 0xbe862896725de3dd, 0xbfd0eca600000000, 0xbe6a4d928a11e457,
    0xbfd0deca00000000, 0xbe843a36b9d55575, 0xbfd0d0f000000000, 0xbe73f2208d19fe75,
    0xbfd0c31800000000, 0xbe8d4bfe81a344c0, 0xbfd0b54200000000, 0xbe88ff16f1f6621d,
    0xbfd0a76f00000000, 0xbe829e78b22b06aa, 0xbfd0999d00000000, 0xbe84e64b365fec9a,
    0xbfd08bcd00000000, 0xbe8ab2bf39987eff, 0xbfd07e0000000000, 0xbe8ef00e6f310240,
    0xbfd0703500000000, 0xbe7884f5dd34e44b, 0xbfd0626b00000000, 0xbe8d92500f14b471,
    0xbfd054a400000000, 0xbe8307e1dd3ad028, 0xbfd046df00000000, 0xbe79971a63342c6a,
    0xbfd0391c00000000, 0xbe760b6f55e8db61, 0xbfd02b5a00000000, 0xbe8302cf89e64237,
    0xbfd01d9b00000000, 0xbe8a9f4c3efc935a, 0xbfd00fde00000000, 0xbe788f5a8dc51cdf,
    0xbfd0022300000000, 0xbe8de87b8de45c1c, 0xbfcfe8d500000000, 0xbe73bc8feab63684,
    0xbfcfcd6700000000, 0xbe766b590d531889, 0xbfcfb1fe00000000, 0xbe50ba5e451bff1a,
    0xbfcf969700000000, 0xbe5d9e85a4fc1ce1, 0xbfcf7b3600000000, 0xbe687fbdab298db0,
    0xbfcf5fd800000000, 0xbe5c831eaf201561, 0xbfcf447e00000000, 0xbe6c97cc28a0c985,
    0xbfcf292900000000, 0xbe4096a784f160c8, 0xbfcf0dd800000000, 0xbe463a00e430058b,
    0xbfcef28900000000, 0xbe7a9ae40adf8036, 0xbfced74100000000, 0xbe76178f7389c2b3,
    0xbfcebbfc00000000, 0xbe628e408a6030db, 0xbfcea0bb00000000, 0xbe65370cfca139e2,
    0xbfce857d00000000, 0xbe509b099c44098a, 0xbfce6a4300000000, 0xbe68d5caf2faef74,
    0xbfce4f0e00000000, 0xbe4dd08f036b132f, 0xbfce33dd00000000, 0xbe64ccf4cb32e460,
    0xbfce18af00000000, 0xbe64c4c42c4e4661, 0xbfcdfd8700000000, 0xbe70b81de05729de,
    0xbfcde26000000000, 0xbe7a821176a0fe0e, 0xbfcdc74000000000, 0xbe669566643c24c3,
    0xbfcdac2200000000, 0xbe767c88339625fc, 0xbfcd910900000000, 0xbe72da2735aa6c86,
    0xbfcd75f300000000, 0xbe644c6d4a5f5ad6, 0xbfcd5ae300000000, 0xbe6396dd21fe2514,
    0xbfcd3fd400000000, 0xbe6ca92ae56a4fcf, 0xbfcd24cb00000000, 0xbe7bdc846e0ed386,
    0xbfcd09c600000000, 0xbe55b88be3ae865a, 0xbfcceec500000000, 0xbe3fc6a072116830,
    0xbfccd3c600000000, 0xbe7b1a6214562c52, 0xbfccb8cd00000000, 0xbe5f2c91c96636d8,
    0xbfcc9dd800000000, 0xbe60c3b48651cf97, 0xbfcc82e600000000, 0xbe5966f235766ddb,
    0xbfcc67f800000000, 0xbe78ce14eae5dca8, 0xbfcc4d0e00000000, 0xbe625479353b5c4a,
    0xbfcc322800000000, 0xbe6d333a7b285ac2, 0xbfcc174500000000, 0xbe7277affe5d329a,
    0xbfcbfc6700000000, 0xbe67fffd12834efc, 0xbfcbe18d00000000, 0xbe7b862223583bcf,
    0xbfcbc6b700000000, 0xbe649b874647b1f2, 0xbfcbabe300000000, 0xbe78929bf1c864a7,
    0xbfcb911600000000, 0xbe74d074968f73d7, 0xbfcb764a00000000, 0xbe79fb251b935310,
    0xbfcb5b8300000000, 0xbe769696568e41b9, 0xbfcb40c100000000, 0xbe65ed80b7eb91e0,
    0xbfcb260200000000, 0xbe07d52c3932a2e4, 0xbfcb0b4700000000, 0xbe6b8ad7d7a99fe6,
    0xbfcaf08f00000000, 0xbe7cbc2b9155b770, 0xbfcad5db00000000, 0xbe6aa03f2514a52b,
    0xbfcabb2d00000000, 0xbe6cfb1d524b6daf, 0xbfcaa08000000000, 0xbe7a78cd1fbb1e99,
    0xbfca85d900000000, 0xbe119017e37d4667, 0xbfca6b3400000000, 0xbe6184b897951f46,
    0xbfca509400000000, 0xbe675349e1651fc0, 0xbfca35f700000000, 0xbe71c8acc30679dd,
    0xbfca1b5f00000000, 0xbe72ec1682bf9837, 0xbfca00ca00000000, 0xbe77d09336233c90,
    0xbfc9e63a00000000, 0xbe7852e40017e39c, 0xbfc9cbad00000000, 0xbe7d1fd8802fb817,
    0xbfc9b12400000000, 0xbe59d13fae79743c, 0xbfc9969d00000000, 0xbe748d385e0277cf,
    0xbfc97c1b00000000, 0xbe7f678fa8388a68, 0xbfc9619f00000000, 0xbe5d6188e89480ec,
    0xbfc9472500000000, 0xbe74e4cb139c1e95, 0xbfc92caf00000000, 0xbe6093e9a4239741,
    0xbfc9123c00000000, 0xbe3c518d850f7ba8, 0xbfc8f7cd00000000, 0xbe797b7fc86f1c0c,
    0xbfc8dd6200000000, 0xbe77d280a0117cfd, 0xbfc8c2fa00000000, 0xbe7d078174c6928f,
    0xbfc8a89800000000, 0xbe357f7a64ccd537, 0xbfc88e3800000000, 0xbe6a22cd1f2e8f29,
    0xbfc873dc00000000, 0xbe1c582d297ff644, 0xbfc8598400000000, 0xbe73cd87ce24f758,
    0xbfc83f3000000000, 0xbe6eb716bac42623, 0xbfc824df00000000, 0xbe73592a0f410400,
    0xbfc80a9300000000, 0xbe78343174876ba5, 0xbfc7f04900000000, 0xbe6ba4f9b930430e,
    0xbfc7d60400000000, 0xbe5367dd3b0b6b0b, 0xbfc7bbc200000000, 0xbe556265a1dc7a8e,
    0xbfc7a18500000000, 0xbe5f71aca38241c4, 0xbfc7874b00000000, 0xbe746381f987646b,
    0xbfc76d1500000000, 0xbe665804bc056069, 0xbfc752e200000000, 0xbe68e83e5955bbc6,
    0xbfc738b200000000, 0xbe787a19887d1e81, 0xbfc71e8800000000, 0xbe5fd1054d6e1895,
    0xbfc7045f00000000, 0xbe6471e7650be845, 0xbfc6ea3b00000000, 0xbe707e9d9296377f,
    0xbfc6d01c00000000, 0xbe7b1bb94e9cc3b2, 0xbfc6b5ff00000000, 0xbe7936ceca9afdc8,
    0xbfc69be600000000, 0xbe4cb3a881abfdf7, 0xbfc681d100000000, 0xbe732151a8286c6f,
    0xbfc667c000000000, 0xbe6efc2e3e9ced23, 0xbfc64db200000000, 0xbe78eb86ac9ef252,
    0xbfc633a800000000, 0xbe6f50df1abe0fc9, 0xbfc619a100000000, 0xbe73f3aefe930c8f,
    0xbfc5ff9f00000000, 0xbe7edc30c01b141d, 0xbfc5e59f00000000, 0xbe7f08ed31fe1628,
    0xbfc5cba500000000, 0xbe5983b170e6c68f, 0xbfc5b1ad00000000, 0xbe7c5342ddbb7371,
    0xbfc597ba00000000, 0xbe31f13b9ecb2da6, 0xbfc57dc900000000, 0xbe75038fc82fbc24,
    0xbfc563dc00000000, 0xbe783ff5ad081783, 0xbfc549f300000000, 0xbe662723a6715875,
    0xbfc5300d00000000, 0xbe6b7b7cc9af768a, 0xbfc5162b00000000, 0xbe1f78d1162b410d,
    0xbfc4fc4d00000000, 0xbe7cb37679326801, 0xbfc4e27200000000, 0xbe7065fa9470590b,
    0xbfc4c89c00000000, 0xbe6c3a0233eda037, 0xbfc4aec800000000, 0xbe4e014055897901,
    0xbfc494f900000000, 0xbe4fb8e003c2f3b1, 0xbfc47b2b00000000, 0xbe7c8996199d6eea,
    0xbfc4616400000000, 0xbe0faf0bc81e4b94, 0xbfc4479d00000000, 0xbe7cc047f1f25c83,
    0xbfc42ddd00000000, 0xbe53d0da516b147f, 0xbfc4141f00000000, 0xbe7fcb190acb1c29,
    0xbfc3fa6400000000, 0xbe7414ec0c60bad1, 0xbfc3e0ae00000000, 0xbe74e9ba984a9a60,
    0xbfc3c6fc00000000, 0xbe624337ccc1362d, 0xbfc3ad4b00000000, 0xbe7774b4cc0ec2a8,
    0xbfc393a000000000, 0xbe732b380b7efc7c, 0xbfc379f700000000, 0xbe62dac931c2e190,
    0xbfc3605300000000, 0xbe6b470fa43dc529, 0xbfc346b100000000, 0xbe69abf6162bfc32,
    0xbfc32d1300000000, 0xbe2ba4b334a02879, 0xbfc3137a00000000, 0xbe4d8be297e30d03,
    0xbfc2f9e300000000, 0xbe415bfda1644c22, 0xbfc2e04f00000000, 0xbe763bbe948b1ac0,
    0xbfc2c6c000000000, 0xbe016a3f42b0e0f2, 0xbfc2ad3400000000, 0xbe00b500d8b4466e,
    0xbfc293ab00000000, 0xbe767834aad3c38f, 0xbfc27a2700000000, 0xbe4b3fb7ded60421,
    0xbfc260a600000000, 0xbe5cc6018f3bcd49, 0xbfc2472700000000, 0xbe603b59bc184860,
    0xbfc22dad00000000, 0xbe7a556695fca0d7, 0xbfc2143600000000, 0xbe64434576d52cb7,
    0xbfc1fac400000000, 0xbe6796ca377ea74e, 0xbfc1e15400000000, 0xbe66f7798c85559d,
    0xbfc1c7e800000000, 0xbe4bde34965f6984, 0xbfc1ae7d00000000, 0xbe79e4ab7003a0e6,
    0xbfc1951900000000, 0xbe49fd11e39abaac, 0xbfc17bb800000000, 0xbe56b7b48b95c15b,
    0xbfc1625900000000, 0xbe5cc36d3e3cca65, 0xbfc148fe00000000, 0xbe41ce485761f69c,
    0xbfc12fa600000000, 0xbe770a1f05316811, 0xbfc1165300000000, 0xbe578d49dc1afe94,
    0xbfc0fd0300000000, 0xbe6e0dca31cd9e54, 0xbfc0e3b500000000, 0xbe784e650e0a2fd5,
    0xbfc0ca6b00000000, 0xbe7c536d57d9dab9, 0xbfc0b12500000000, 0xbe7b57a5578d01fd,
    0xbfc097e300000000, 0xbe759cc0cf3da52a, 0xbfc07ea300000000, 0xbe70dc7f7c36aab7,
    0xbfc0656900000000, 0xbe43057726eea6f9, 0xbfc04c3000000000, 0xbe75532713b0b555,
    0xbfc032fc00000000, 0xbe51f736f8234297, 0xbfc019c900000000, 0xbe757a9427127e28,
    0xbfc0009c00000000, 0xbe7dd37909d634e1, 0xbfbfcee400000000, 0xbe60e50b92227f37,
    0xbfbf9c9700000000, 0xbe10744b2bbd5c34, 0xbfbf6a4d00000000, 0xbe6576fb1ab66ad7,
    0xbfbf380f00000000, 0xbe6b5374d31a91ee, 0xbfbf05d600000000, 0xbe4db610eee1b81b,
    0xbfbed3a000000000, 0xbe6a19b7978e8bb8, 0xbfbea17600000000, 0xbe6f4cb6bf56f18e,
    0xbfbe6f5100000000, 0xbe57f67e0bd3b63f, 0xbfbe3d3300000000, 0xbe666a27d6a83d6c,
    0xbfbe0b1a00000000, 0xbe523cbf0c85fa27, 0xbfbdd90800000000, 0xbe6a7ced811f7da6,
    0xbfbda6ff00000000, 0xbe5615e1bd550182, 0xbfbd74fd00000000, 0xbe6b4da043725d03,
    0xbfbd430000000000, 0xbe658a49aa2dca64, 0xbfbd110b00000000, 0xbe6066543ad84ef1,
    0xbfbcdf1a00000000, 0xbe66073d700e9f19, 0xbfbcad3500000000, 0xbe63a29cd758d759,
    0xbfbc7b5100000000, 0xbe49b8777d6bbc9d, 0xbfbc497800000000, 0xbe623f87f4487fe4,
    0xbfbc17a400000000, 0xbe55196cb4c66620, 0xbfbbe5d800000000, 0xbe496e785a0317a3,
    0xbfbbb41000000000, 0xbe5ee49501957b40, 0xbfbb825000000000, 0xbe6cf6df4849748b,
    0xbfbb509500000000, 0xbe688f964bd70c8f, 0xbfbb1ee600000000, 0xbe6072c317519bb4,
    0xbfbaed3800000000, 0xbe05b3290a662bd0, 0xbfbabb9500000000, 0xbe5b246ad0582c09,
    0xbfba89f700000000, 0xbe55372721811f66, 0xbfba585d00000000, 0xbe67c995fe88bce3,
    0xbfba26cc00000000, 0xbe596605e161e768, 0xbfb9f54300000000, 0xbe53bd6ea8cdcabf,
    0xbfb9c3be00000000, 0xbe6873a6488f239e, 0xbfb9924200000000, 0xbe6038db2539e54e,
    0xbfb960ca00000000, 0xbe6a3576f0eb47ea, 0xbfb92f5b00000000, 0xbe5ca16578e782d8,
    0xbfb8fdf000000000, 0xbe6571dd058c9404, 0xbfb8cc8e00000000, 0xbe4e8172926b3912,
    0xbfb89b3400000000, 0xbe458eb8a49a1ed9, 0xbfb869de00000000, 0xbe67736434037b3e,
    0xbfb8388d00000000, 0xbe6e2728b7069e85, 0xbfb8074500000000, 0xbe61c6bcd5b504de,
    0xbfb7d60500000000, 0xbe62d9f791fd12f7, 0xbfb7a4ca00000000, 0xbe53b18b476f88bf,
    0xbfb7739300000000, 0xbe671b2ad71bba2e, 0xbfb7426500000000, 0xbe6329422bbd68e8,
    0xbfb7113f00000000, 0xbe6e8b3c2fe4ecae, 0xbfb6e01f00000000, 0xbe2795edd5ed58e9,
    0xbfb6af0200000000, 0xbe6c4c07447a13fa, 0xbfb67def00000000, 0xbe4f2ea58340e81e,
    0xbfb64ce400000000, 0xbe4203398a8ffda4, 0xbfb61bda00000000, 0xbe2d4147ad124eaa,
    0xbfb5eadc00000000, 0xbe539c66835b9867, 0xbfb5b9df00000000, 0xbe6317f3d15a9860,
    0xbfb588ef00000000, 0xbe503474104b244e, 0xbfb557ff00000000, 0xbe6f1dfae0bd2e94,
    0xbfb5271900000000, 0xbe541889ef09d7c8, 0xbfb4f63b00000000, 0xbe52dc76d475d4d1,
    0xbfb4c56200000000, 0xbe433458770a1735, 0xbfb4948d00000000, 0xbe6c8223b5c8b49b,
    0xbfb463c200000000, 0xbe540d91e2302042, 0xbfb432fb00000000, 0xbe64b47f064d986f,
    0xbfb4023900000000, 0xbe6ce4d526c81e43, 0xbfb3d18000000000, 0xbe6c41714a091d46,
    0xbfb3a0d000000000, 0xbe63540db8c80703, 0xbfb3702100000000, 0xbe5f8cf1a845a25c,
    0xbfb33f7b00000000, 0xbe430a65c7a2686f, 0xbfb30edd00000000, 0xbe62d26a7215665c,
    0xbfb2de4500000000, 0xbe1bff57e3bab991, 0xbfb2adb100000000, 0xbe5e8adfc156e82d,
    0xbfb27d2200000000, 0xbe6e5d041c5f1a05, 0xbfb24c9d00000000, 0xbe50a21095df344c,
    0xbfb21c2000000000, 0xbe5b57c218054e22, 0xbfb1eba400000000, 0xbe6b1806f4988888,
    0xbfb1bb3200000000, 0xbe430029dc60a716, 0xbfb18ac400000000, 0xbe611e8ed29c4bea,
    0xbfb15a5f00000000, 0xbe6aae4e1e1cd7e9, 0xbfb12a0000000000, 0xbe4f2855166a96d5,
    0xbfb0f9a500000000, 0xbe68ccc743692647, 0xbfb0c95400000000, 0xbe50c2b8ff93eea0,
    0xbfb0990400000000, 0xbe329700306849f4, 0xbfb068c000000000, 0xbe661c7597dfa0cf,
    0xbfb0387e00000000, 0xbe64f950c199fdd6, 0xbfb0084500000000, 0xbe6434bda55a11e5,
    0xbfafb02300000000, 0xbe537435dba745c1, 0xbfaf4fc600000000, 0xbe4793720209c664,
    0xbfaeef7b00000000, 0xbe3e845c9d0173b4, 0xbfae8f3a00000000, 0xbe527188bd53b8bf,
    0xbfae2f0400000000, 0xbe49e4e1f2d00cb9, 0xbfadced800000000, 0xbe57db5b6132809a,
    0xbfad6ebf00000000, 0xbe43c7fbabdf571f, 0xbfad0eb000000000, 0xbe4c086873f1531f,
    0xbfacaeac00000000, 0xbe33d01264312288, 0xbfac4eb200000000, 0xbe4ed73a1b11c287,
    0xbfabeecb00000000, 0xbe328d5761ea48d2, 0xbfab8eee00000000, 0xbe4e2759579ac08a,
    0xbfab2f1c00000000, 0xbe4eea927b8de26e, 0xbfaacf5500000000, 0xbe3a03ec4341a4ac,
    0xbfaa6f9800000000, 0xbe54efb9656181bf, 0xbfaa0fee00000000, 0xbe529aa680456564,
    0xbfa9b04f00000000, 0xbe42b60fbbf05015, 0xbfa950ba00000000, 0xbe59ea4d388956ac,
    0xbfa8f13800000000, 0xbe5c820f8ddadcd6, 0xbfa891ba00000000, 0xbe27e05a334c58f7,
    0xbfa8324d00000000, 0xbe5d3229b2ba0376, 0xbfa7d2ec00000000, 0xbe545e77c08ed94c,
    0xbfa7739600000000, 0xbe427656b6f95551, 0xbfa7144a00000000, 0xbe5c82a193d30405,
    0xbfa6b50a00000000, 0xbe4ddebd1f3c284a, 0xbfa655dc00000000, 0xbe599c108199cfd8,
    0xbfa5f6ba00000000, 0xbe348e1f3828f0d8, 0xbfa597a200000000, 0xbe5240beb8df56ca,
    0xbfa5389600000000, 0xbe1aed65370b9099, 0xbfa4d99400000000, 0xbe5429166d091c5d,
    0xbfa47a9e00000000, 0xbe44d5db06b75692, 0xbfa41bba00000000, 0xbe5e4ff2e670387a,
    0xbfa3bcda00000000, 0xbe5e73df6e675ed2, 0xbfa35e0d00000000, 0xbe5df2994af6bbf0,
    0xbfa2ff4c00000000, 0xbe31a09f65bfdef1, 0xbfa2a09500000000, 0xbe5290bafe6a7061,
    0xbfa241ea00000000, 0xbe425151c43b4181, 0xbfa1e34a00000000, 0xbe41d8dbc0646431,
    0xbfa184b500000000, 0xbe5298ac777c8c9d, 0xbfa1263400000000, 0xbe10a2f9d7e8035a,
    0xbfa0c7b600000000, 0xbe0bbc4c660fd088, 0xbfa0694b00000000, 0xbe3cc374b7950d13,
    0xbfa00aeb00000000, 0xbe5aa058acdc0265, 0xbf9f592000000000, 0xbe149b4d7e5df2c0,
    0xbf9e9c8f00000000, 0xbe10a7a7e78bdba3, 0xbf9de01500000000, 0xbde02a1d978db2f1,
    0xbf9d23b100000000, 0xbe4e9227a287068e, 0xbf9c676500000000, 0xbe4e8561096793f8,
    0xbf9bab3100000000, 0xbe0968e122179f22, 0xbf9aef1300000000, 0xbe328465c0dba24f,
    0xbf9a330c00000000, 0xbe47051e31e0d70b, 0xbf99771d00000000, 0xbe38b8d275ff3a9a,
    0xbf98bb5500000000, 0xbe122bdb89883925, 0xbf97ff9400000000, 0xbe36fbf85d50fecb,
    0xbf9743eb00000000, 0xbdf87cba8eccac44, 0xbf96886800000000, 0xbe4bd57d800c1470,
    0xbf95ccee00000000, 0xbe3be2933856d62e, 0xbf95118b00000000, 0xbe409620e0f1be7b,
    0xbf94564f00000000, 0xbe4e4325cf62b811, 0xbf939b1c00000000, 0xbe2adee9af6a25c0,
    0xbf92e00000000000, 0xbe20ce46d28f63c9, 0xbf92250b00000000, 0xbe41f6aa9fb6fe0b,
    0xbf916a1e00000000, 0xbe4e41409957601b, 0xbf90af5900000000, 0xbe4e53e5a63658ad,
    0xbf8fe93900000000, 0xbe3eded24d629d7d, 0xbf8e73ef00000000, 0xbe3a29d2ea7d362b,
    0xbf8cfef500000000, 0xbe1e2e79fe4aa765, 0xbf8b8a0a00000000, 0xbe3e8785027a216b,
    0xbf8a155000000000, 0xbe37a174d5a8bded, 0xbf88a0c600000000, 0xbe35dde88f39d7ce,
    0xbf872c6c00000000, 0xbe3c41ea3f44a785, 0xbf85b86300000000, 0xbe194c69ffd7f42d,
    0xbf84446a00000000, 0xbe1a5e4e0d24af39, 0xbf82d0a100000000, 0xbe381611eb6c3818,
    0xbf815d0900000000, 0xbe3dd5da9cc5f987, 0xbf7fd34500000000, 0xbe25bd80e0b0590e,
    0xbf7cec9900000000, 0xbe1ce47bb0eea510, 0xbf7a068e00000000, 0xbe26dbe100877575,
    0xbf7720e600000000, 0xbd9aa4f614b9e1ac, 0xbf743b5f00000000, 0xbe271a96b1eb7842,
    0xbf71567b00000000, 0xbe2318f60005710d, 0xbf6ce37400000000, 0xbe0c7a4e122b1762,
    0xbf671b3600000000, 0xbe1c85d1e3d214d1, 0xbf61533f00000000, 0xbe0e793b61aa1f54,
    0xbf57181c00000000, 0xbe01296a4555af78, 0xbf47168e00000000, 0xbdf30d6f34ebfa1c,
    0x0000000000000000, 0x0000000000000000,
];

/// `2^(i/128)`, `i` in 0..128 (`__svml_dpow_data` + 0x8e40, the high
/// parts).
#[rustfmt::skip]
static EXP_TAB: [u64; 128] = [
    0x3ff0000000000000, 0x3ff0163da9fb3335, 0x3ff02c9a3e778061, 0x3ff04315e86e7f85,
    0x3ff059b0d3158574, 0x3ff0706b29ddf6de, 0x3ff0874518759bc8, 0x3ff09e3ecac6f383,
    0x3ff0b5586cf9890f, 0x3ff0cc922b7247f7, 0x3ff0e3ec32d3d1a2, 0x3ff0fb66affed31b,
    0x3ff11301d0125b51, 0x3ff12abdc06c31cc, 0x3ff1429aaea92de0, 0x3ff15a98c8a58e51,
    0x3ff172b83c7d517b, 0x3ff18af9388c8dea, 0x3ff1a35beb6fcb75, 0x3ff1bbe084045cd4,
    0x3ff1d4873168b9aa, 0x3ff1ed5022fcd91d, 0x3ff2063b88628cd6, 0x3ff21f49917ddc96,
    0x3ff2387a6e756238, 0x3ff251ce4fb2a63f, 0x3ff26b4565e27cdd, 0x3ff284dfe1f56381,
    0x3ff29e9df51fdee1, 0x3ff2b87fd0dad990, 0x3ff2d285a6e4030b, 0x3ff2ecafa93e2f56,
    0x3ff306fe0a31b715, 0x3ff32170fc4cd831, 0x3ff33c08b26416ff, 0x3ff356c55f929ff1,
    0x3ff371a7373aa9cb, 0x3ff38cae6d05d866, 0x3ff3a7db34e59ff7, 0x3ff3c32dc313a8e5,
    0x3ff3dea64c123422, 0x3ff3fa4504ac801c, 0x3ff4160a21f72e2a, 0x3ff431f5d950a897,
    0x3ff44e086061892d, 0x3ff46a41ed1d0057, 0x3ff486a2b5c13cd0, 0x3ff4a32af0d7d3de,
    0x3ff4bfdad5362a27, 0x3ff4dcb299fddd0d, 0x3ff4f9b2769d2ca7, 0x3ff516daa2cf6642,
    0x3ff5342b569d4f82, 0x3ff551a4ca5d920f, 0x3ff56f4736b527da, 0x3ff58d12d497c7fd,
    0x3ff5ab07dd485429, 0x3ff5c9268a5946b7, 0x3ff5e76f15ad2148, 0x3ff605e1b976dc09,
    0x3ff6247eb03a5585, 0x3ff6434634ccc320, 0x3ff6623882552225, 0x3ff68155d44ca973,
    0x3ff6a09e667f3bcd, 0x3ff6c012750bdabf, 0x3ff6dfb23c651a2f, 0x3ff6ff7df9519484,
    0x3ff71f75e8ec5f74, 0x3ff73f9a48a58174, 0x3ff75feb564267c9, 0x3ff780694fde5d3f,
    0x3ff7a11473eb0187, 0x3ff7c1ed0130c132, 0x3ff7e2f336cf4e62, 0x3ff80427543e1a12,
    0x3ff82589994cce13, 0x3ff8471a4623c7ad, 0x3ff868d99b4492ed, 0x3ff88ac7d98a6699,
    0x3ff8ace5422aa0db, 0x3ff8cf3216b5448c, 0x3ff8f1ae99157736, 0x3ff9145b0b91ffc6,
    0x3ff93737b0cdc5e5, 0x3ff95a44cbc8520f, 0x3ff97d829fde4e50, 0x3ff9a0f170ca07ba,
    0x3ff9c49182a3f090, 0x3ff9e86319e32323, 0x3ffa0c667b5de565, 0x3ffa309bec4a2d33,
    0x3ffa5503b23e255d, 0x3ffa799e1330b358, 0x3ffa9e6b5579fdbf, 0x3ffac36bbfd3f37a,
    0x3ffae89f995ad3ad, 0x3ffb0e07298db666, 0x3ffb33a2b84f15fb, 0x3ffb59728de5593a,
    0x3ffb7f76f2fb5e47, 0x3ffba5b030a1064a, 0x3ffbcc1e904bc1d2, 0x3ffbf2c25bd71e09,
    0x3ffc199bdd85529c, 0x3ffc40ab5fffd07a, 0x3ffc67f12e57d14b, 0x3ffc8f6d9406e7b5,
    0x3ffcb720dcef9069, 0x3ffcdf0b555dc3fa, 0x3ffd072d4a07897c, 0x3ffd2f87080d89f2,
    0x3ffd5818dcfba487, 0x3ffd80e316c98398, 0x3ffda9e603db3285, 0x3ffdd321f301b460,
    0x3ffdfc97337b9b5f, 0x3ffe264614f5a129, 0x3ffe502ee78b3ff6, 0x3ffe7a51fbc74c83,
    0x3ffea4afa2a490da, 0x3ffecf482d8e67f1, 0x3ffefa1bee615a27, 0x3fff252b376bba97,
    0x3fff50765b6e4540, 0x3fff7bfdad9cbe14, 0x3fffa7c1819e90d8, 0x3fffd3c22b8f71f1,
];

/// The 60 intervals of `tanh`: the constant term, the coefficients of
/// degree 1 to 10 and the shift (minus the interval's centre)
/// (`__svml_dtanh_data`, the words at offsets 8 to 0x60 of each 128-byte
/// entry).
#[rustfmt::skip]
static TANH_TAB: [[u64; 12]; 60] = [
    [
        0x0000_0000_0000_0000, 0x3ff0_0000_0000_0000, 0xbd19_7dea_d796_68d3, 0xbfd5_5555_5553_af3c,
        0xbe05_2f7c_ca13_4846, 0x3fc1_1111_5638_49d6, 0xbeb0_3862_3673_ffb2, 0xbfab_9f68_5e64_022e,
        0xbf2a_54e2_b28f_2207, 0x3f97_cfb9_328a_230e, 0xbf75_ca6d_6172_3e02, 0x0000_0000_0000_0000,
    ],
    [
        0x3fc0_e697_3998_da48, 0x3fef_712e_b25c_0888, 0xbfc0_9b29_6f7c_1ea9, 0xbfd3_dd77_541e_dda7,
        0x3fb5_8ffc_f430_9615, 0x3fbd_3abe_845d_cf49, 0xbfa7_91df_538c_37fa, 0xbfa4_f872_f69c_d6e8,
        0x3f97_72e4_9ef6_412b, 0x3f8c_bc08_0739_3909, 0xbf85_f06a_30f9_3319, 0xbfc1_0000_0000_0000,
    ],
    [
        0x3fc2_dc96_8e6e_0d62, 0x3fef_4e1e_606d_96df, 0xbfc2_73bd_7099_4ab9, 0xbfd3_82b5_4827_0d2c,
        0x3fb7_cd2d_582a_6b29, 0x3fbc_1278_cccb_f0db, 0xbfa9_c7f5_115b_86a1, 0xbfa3_71c2_1baf_618e,
        0x3f99_5894_3f68_417e, 0x3f89_30d5_cffd_4152, 0xbf87_5cf7_add3_1b76, 0xbfc3_0000_0000_0000,
    ],
    [
        0x3fc4_d047_8361_8c71, 0x3fef_2765_af97_a4b3, 0xbfc4_4365_4205_fea5, 0xbfd3_1f2e_208a_5b97,
        0x3fb9_f235_bd33_9878, 0x3fba_d0b0_dfcc_a141, 0xbfab_d1b9_600e_608e, 0xbfa1_cebe_af07_db58,
        0x3f9a_fc9f_b1d8_efd2, 0x3f85_7344_4f1a_b502, 0xbf88_74fb_c8f2_4406, 0xbfc5_0000_0000_0000,
    ],
    [
        0x3fc6_c170_259e_21f7, 0x3fee_fd17_479f_7c65, 0xbfc6_0953_0fe4_df8d, 0xbfd2_b346_5d71_b4de,
        0x3fbb_fd2d_34ac_509b, 0x3fb9_778c_3c16_a0fe, 0xbfad_ac4d_9e63_c665, 0xbfa0_139c_cad0_2d60,
        0x3f9c_5bf4_3ba6_f19d, 0x3f81_90b7_0335_0341, 0xbf89_3660_6782_858a, 0xbfc7_0000_0000_0000,
    ],
    [
        0x3fc8_afd7_b974_fabb, 0x3fee_cf47_624a_5d03, 0xbfc7_c4c2_cb4f_de4d, 0xbfd2_3f69_cb2c_1f9d,
        0x3fbd_ec57_03a0_3814, 0x3fb8_0950_03d0_cf15, 0xbfaf_554b_47b1_0cbb, 0xbf9c_8974_3fe7_bc1b,
        0x3f9d_7472_5b74_6e7c, 0x3f7b_2d8a_fb70_b88c, 0xbf89_a0a2_883e_f6cb, 0xbfc9_0000_0000_0000,
    ],
    [
        0x3fca_9b46_d2dd_c5e3, 0x3fee_9e0b_b72a_01a1, 0xbfc9_74fa_d10c_5330, 0xbfd1_c40a_ccba_4044,
        0x3fbf_be24_e298_7853, 0x3fb6_885b_4345_e47f, 0xbfb0_6563_d567_0584, 0xbf98_cd1d_620d_f6e2,
        0x3f9e_44ef_3e84_4d21, 0x3f73_25fa_0148_caae, 0xbf89_b4c8_556c_2d92, 0xbfcb_0000_0000_0000,
    ],
    [
        0x3fcc_8387_6ca9_8e15, 0x3fee_697b_662d_07cd, 0xbfcb_194c_7ed7_6acf, 0xbfd1_41a1_9e41_9762,
        0x3fc0_b89c_64bc_7b98, 0x3fb4_f721_150b_bfc5, 0xbfb1_05aa_fab8_7898, 0xbf94_fb3b_3124_8c01,
        0x3f9e_cd31_e588_709c, 0x3f66_4a91_a335_c105, 0xbf89_754e_32e1_e26e, 0xbfcd_0000_0000_0000,
    ],
    [
        0x3fce_6864_fe55_a3d0, 0x3fee_31ae_e116_b82b, 0xbfcc_b114_b69e_808b, 0xbfd0_b8ab_913b_a99d,
        0x3fc1_8233_22be_d48a, 0x3fb3_5822_b792_9893, 0xbfb1_8b03_cc78_d2da, 0xbf91_1ccc_3c8d_5e5d,
        0x3f9f_0dec_2d99_b12f, 0x3f4a_2839_8b4e_bd98, 0xbf88_e60c_b2fa_b9a4, 0xbfcf_0000_0000_0000,
    ],
    [
        0x3fd0_9c74_4f53_9be4, 0x3fed_d823_b040_0d42, 0xbfce_fbf7_ff30_5fcc, 0xbfcf_c01d_c4f2_4a41,
        0x3fc2_91a2_c26d_5548, 0x3fb0_d562_e672_d188, 0xbfb2_201e_cc11_9e06, 0xbf86_95d5_0f77_8d31,
        0x3f9e_ec8c_fbc0_31a0, 0xbf60_30f0_a4d3_660a, 0xbf87_8452_88a4_aef5, 0xbfd1_0000_0000_0000,
    ],
    [
        0x3fd2_75f7_e1cf_7f63, 0x3fed_5665_8f74_c9cc, 0xbfd0_ecc0_45eb_d596, 0xbfcd_5a4b_de17_9180,
        0x3fc3_c000_47d3_4767, 0x3faa_c7ce_84fd_609f, 0xbfb2_8894_8d2e_8b43, 0xbf6d_6605_aad5_a1c0,
        0x3f9d_db07_9084_8e97, 0xbf75_fde2_91ba_d5b4, 0xbf84_cea5_c52e_0a78, 0xbfd3_0000_0000_0000,
    ],
    [
        0x3fd4_4706_5003_6407, 0x3fec_c9a6_9dfd_dd48, 0xbfd2_3ded_3a37_a09f, 0xbfca_d302_395d_51c1,
        0x3fc4_a8fe_3f30_9c22, 0x3fa3_d161_188a_a436, 0xbfb2_88cf_e549_4e98, 0x3f6c_7903_eed8_d334,
        0x3f9b_e023_cdfb_02f6, 0xbf80_f829_6f2c_3a95, 0xbf81_52df_4790_049b, 0xbfd5_0000_0000_0000,
    ],
    [
        0x3fd6_0ef7_1205_02a9, 0x3fec_32d9_51e5_6e6f, 0xbfd3_7025_5fc0_04f8, 0xbfc8_32f0_ebc6_bb41,
        0x3fc5_4c99_a0ff_432f, 0x3f99_dac0_cc28_3c18, 0xbfb2_27b3_896a_026d, 0x3f84_6633_64e1_fb19,
        0x3f99_22d7_0de0_7c57, 0xbf85_c4a4_eb6f_86bc, 0xbf7a_ab61_214f_fe17, 0xbfd7_0000_0000_0000,
    ],
    [
        0x3fd7_cd31_15fc_0f16, 0x3feb_92f9_6ccc_2c5b, 0xbfd4_8273_2013_5092, 0xbfc5_82b1_5550_168a,
        0x3fc5_ac3b_9a2e_4c31, 0x3f88_fa59_9fca_dafb, 0xbfb1_6ec8_f5ca_169e, 0x3f90_140e_fc74_8bbe,
        0x3f95_cfc4_9c1a_28dc, 0xbf89_46ed_8b1b_f454, 0xbf72_39e5_5c1d_d50f, 0xbfd9_0000_0000_0000,
    ],
    [
        0x3fd9_812b_3b03_f0a5, 0x3fea_eb08_c3c0_e84d, 0xbfd5_7446_b1bc_46cf, 0xbfc2_ca9a_bc04_44ad,
        0x3fc5_ca95_f946_0d18, 0xbf2c_2daa_35dd_05c3, 0xbfb0_69a5_16ee_b75d, 0x3f95_1271_6416_fdc7,
        0x3f92_1630_cb13_19a3, 0xbf8b_76da_2ec9_9526, 0xbf63_a974_74a1_61e4, 0xbfdb_0000_0000_0000,
    ],
    [
        0x3fdb_2a6c_993b_829d, 0x3fea_3c0c_1fba_328c, 0xbfd6_4572_12f7_8de0, 0xbfc0_129b_da38_0a66,
        0x3fc5_ab77_f388_fbde, 0xbf88_22f3_a6ca_db7c, 0xbfae_4a87_6370_a4bd, 0x3f99_1a89_bc3b_7710,
        0x3f8c_4a43_2820_4d4b, 0xbf8c_5f92_1d01_ec0b, 0xbf3e_e844_c5b7_9fb8, 0xbfdd_0000_0000_0000,
    ],
    [
        0x3fdc_c88c_9902_cf45, 0x3fe9_8708_4516_2d1d, 0xbfd6_f623_58f7_3da8, 0xbfba_c434_5d67_5fe1,
        0x3fc5_539d_a828_7019, 0xbf96_e3e0_dc04_a09f, 0xbfab_5ec7_147c_207d, 0x3f9c_2416_6ffa_7a58,
        0x3f84_51b9_0781_9844, 0xbf8c_1c6d_1919_1fcb, 0x3f54_7372_df72_e35a, 0xbfdf_0000_0000_0000,
    ],
    [
        0x3fdf_2021_1a36_475d, 0x3fe8_6e67_e6b8_0ac2, 0xbfd7_c37c_5547_4d9b, 0xbfb2_ebf1_5f3c_b036,
        0x3fc4_718c_8ef6_e3aa, 0xbfa2_77f8_394e_9b07, 0xbfa6_8031_2ab2_07e3, 0x3f9e_dc9a_8b57_e286,
        0x3f71_b8c5_e648_eaf6, 0xbf89_db21_8356_730c, 0x3f6b_0572_8e6e_bc8e, 0xbfe1_0000_0000_0000,
    ],
    [
        0x3fe1_0af4_7e0b_f610, 0x3fe6_ec58_79f8_7eee, 0xbfd8_6ad0_01bf_e200, 0xbfa2_3904_5b66_1385,
        0x3fc2_b457_2d9c_c147, 0xbfa9_9f4f_0174_0705, 0xbf9f_449c_484f_4879, 0x3f9f_5f42_169d_7dde,
        0xbf61_11b1_ba63_2a97, 0xbf84_725f_be5b_6e61, 0x3f74_38a2_986c_fa9c, 0xbfe3_0000_0000_0000,
    ],
    [
        0x3fe2_6d76_f732_33c7, 0x3fe5_6363_b5b9_3937, 0xbfd8_a224_4b27_297e, 0xbf52_ca2f_101e_ef63,
        0x3fc0_81bc_3422_43ad, 0xbfae_38db_4a93_2344, 0xbf91_f814_d4ae_90c6, 0x3f9d_056a_e193_c4f3,
        0xbf7b_d0b5_02d8_f3a0, 0xbf7b_763f_7bb8_ae2f, 0x3f76_036f_42d9_ab69, 0xbfe5_0000_0000_0000,
    ],
    [
        0x3fe3_b75f_8bcb_742d, 0x3fe3_da23_bc12_369f, 0xbfd8_768f_f4b4_6416, 0x3f9d_67cb_8ad9_cb1a,
        0x3fbc_168c_b782_7df4, 0xbfb0_3a2b_83c9_272e, 0xbf78_9feb_5952_97dc, 0x3f98_bd01_b4c3_35e7,
        0xbf83_badc_303d_6535, 0xbf6c_54e7_a1c1_e3f3, 0x3f74_0839_4b7e_f3e7, 0xbfe7_0000_0000_0000,
    ],
    [
        0x3fe4_e8d8_95b0_10dc, 0x3fe2_5652_faaf_8a73, 0xbfd7_f6c3_a57c_444b, 0x3fab_7866_e3f9_9ebe,
        0x3fb6_fa1d_f47c_cd40, 0xbfb0_5508_d374_1b8e, 0x3f6c_3efd_f7bb_279c, 0x3f93_72ba_dd6d_3e27,
        0xbf86_0fd5_ae65_f3da, 0xbf47_266f_fb07_e628, 0x3f6f_9763_992c_2a05, 0xbfe9_0000_0000_0000,
    ],
    [
        0x3fe6_0260_9aae_7c22, 0x3fe0_dcba_fe19_1c7f, 0xbfd7_3202_8428_a9fb, 0x3fb2_d923_89be_065b,
        0x3fb1_f6a9_c8c4_9993, 0xbfaf_47c0_b50b_56ee, 0x3f85_a8ed_d135_6223, 0x3f8b_e05c_5cd1_b4fa,
        0xbf85_a0ef_e455_2f76, 0x3f55_9f2a_6a35_6194, 0x3f65_76f5_e989_208d, 0xbfeb_0000_0000_0000,
    ],
    [
        0x3fe7_04bb_1b7f_cb81, 0x3fde_e264_aad6_c40c, 0xbfd6_3749_3ce6_59f1, 0x3fb6_be3a_3dee_6f4a,
        0x3faa_85eb_6470_ac0f, 0xbfac_c014_6ea4_858d, 0x3f8f_8fb6_83cd_dac5, 0x3f81_9515_dee2_cb91,
        0xbf83_4e45_e6af_9ea1, 0x3f65_250f_197c_a56d, 0x3f57_a766_026d_036c, 0xbfed_0000_0000_0000,
    ],
    [
        0x3fe7_f0e1_a4cd_846e, 0x3fdc_2d4c_c872_dc09, 0xbfd5_14a9_9f92_ed53, 0x3fb9_846a_6cf2_f337,
        0x3fa2_0896_939a_b161, 0xbfa9_7e80_1f31_ee0d, 0x3f92_a11f_47b8_2085, 0x3f71_7d70_fe28_9c34,
        0xbf7f_dcf1_d3f6_ce2d, 0x3f69_f607_e81a_f6b6, 0x3f3f_925c_80d0_f889, 0xbfef_0000_0000_0000,
    ],
    [
        0x3fe9_2bfb_370d_9b71, 0x3fd8_6616_0e45_4111, 0xbfd3_3149_f380_1dba, 0x3fbb_db6d_4c94_9899,
        0x3f8d_6ab2_a74b_9343, 0xbfa4_04d1_047c_5d72, 0x3f93_c47d_9acc_d919, 0xbf41_b755_642c_ff1b,
        0xbf74_b530_1aa1_e788, 0x3f69_a84c_5b2a_3e68, 0xbf3c_f478_3032_8c11, 0xbff1_0000_0000_0000,
    ],
    [
        0x3fea_8dbc_bc31_897a, 0x3fd3_ee73_0537_c8ea, 0xbfd0_8a05_ad27_ce32, 0x3fbc_5255_406f_84b6,
        0xbf77_2fa2_f633_aa5e, 0xbf99_dd8e_4c47_3fc4, 0x3f91_83c9_35b6_495d, 0xbf70_471a_3a59_1480,
        0xbf60_3ddd_4deb_b9a4, 0x3f62_591e_44d3_c17f, 0xbf4c_195d_3a9b_1ab4, 0xbff3_0000_0000_0000,
    ],
    [
        0x3feb_ad50_a4a6_8bc1, 0x3fd0_1fba_72ce_e1a5, 0xbfcb_e432_f647_c4d6, 0x3fba_bf92_b6e5_ac73,
        0xbf92_2983_aa24_e217, 0xbf8c_7221_4c14_e23a, 0x3f8a_cb4d_1f38_8e8b, 0xbf74_0ef8_b4a2_ee3b,
        0xbf0e_a9f3_0c8d_c900, 0x3f53_cc40_d187_13ae, 0xbf48_48b8_6029_cba1, 0xbff5_0000_0000_0000,
    ],
    [
        0x3fec_950a_3340_c8bf, 0x3fc9_e1df_fd38_5423, 0xbfc7_1e2f_f88e_ba23, 0x3fb8_0aeb_d07a_b5ba,
        0xbf98_404e_27ea_e6ed, 0xbf77_2da5_20b5_006e, 0x3f82_4c92_68af_9423, 0xbf72_2ae7_6d20_6ae3,
        0x3f4b_807f_5629_8d5e, 0x3f3d_7102_7df9_5d2a, 0xbf3e_bd17_6767_55fb, 0xbff7_0000_0000_0000,
    ],
    [
        0x3fed_4e6f_4642_86b0, 0x3fc4_a458_42b7_de1e, 0xbfc2_e788_5afd_d3d0, 0x3fb4_dd6d_d51d_3feb,
        0xbf9a_05d3_adab_489c, 0xbf34_59b6_43b4_995c, 0x3f76_6b30_745f_2e3a, 0xbf6c_2c89_1e55_5bdf,
        0x3f51_94f3_0d6c_576d, 0x3ef4_dbb4_3c31_32a2, 0xbf2e_45eb_ab3c_15a0, 0xbff9_0000_0000_0000,
    ],
    [
        0x3fed_e1eb_5937_518f, 0x3fc0_6129_c7c8_ebb1, 0xbfbe_9763_0410_64e1, 0x3fb1_a5b9_f911_3928,
        0xbf99_2145_039f_9afe, 0x3f66_cb11_6ea4_9c89, 0x3f67_f972_fdf3_0001, 0xbf63_a7b5_975f_02f3,
        0x3f4f_de7b_8777_f4c8, 0xbf25_9188_7662_6ba4, 0xbf14_9512_3c99_1f00, 0xbffb_0000_0000_0000,
    ],
    [
        0x3fee_56b6_f3ef_abfc, 0x3fb9_e3ef_d94b_b9fc, 0xbfb8_8bd9_760f_eca7, 0x3fad_48a0_350b_3acf,
        0xbf96_cc6a_5110_f129, 0x3f71_9346_8717_0384, 0x3f54_07ba_f73b_3df9, 0xbf59_1b62_6c06_46dd,
        0x3f48_b0e1_dd28_3558, 0xbf2b_3222_9284_0d2b, 0xbe99_e406_1120_c741, 0xbffd_0000_0000_0000,
    ],
    [
        0x3fee_b2df_edd5_ec93, 0x3fb4_65a2_05cf_b638, 0xbfb3_914b_f68d_39ff, 0x3fa7_f21a_08c5_c734,
        0xbf93_da95_60ea_9960, 0x3f73_953f_ec62_820e, 0x3f27_49d5_e127_3e3c, 0xbf4d_46b0_b498_ce5a,
        0x3f41_53d6_80e1_f4c4, 0xbf28_4770_14ec_a6a2, 0x3eff_ac54_e07c_eb4b, 0xbfff_0000_0000_0000,
    ],
    [
        0x3fef_1994_df72_4fc8, 0x3fac_65b1_bc0c_9d58, 0xbfab_9937_bda7_47c8, 0x3fa1_5b42_d9ef_931c,
        0xbf8e_acd8_e850_7a3c, 0x3f72_63a1_5721_c682, 0xbf42_a032_acdc_3b32, 0xbf34_31e7_9b5a_d185,
        0x3f31_b516_67c7_df5e, 0xbf1f_8709_5792_50ad, 0x3f01_ed8e_d1bf_9595, 0xc001_0000_0000_0000,
    ],
    [
        0x3fef_7377_6b2a_a2db, 0x3fa1_6a7f_c4d7_b900, 0xbfa1_1e03_803a_d621, 0x3f96_0959_1597_297f,
        0xbf84_7e74_ed9b_bb0c, 0x3f6b_ff77_1725_cd65, 0xbf49_1d1f_f73c_18fa, 0x3ef5_3ee4_67b5_1dc5,
        0x3f16_0135_be0d_94a0, 0xbf0b_32cb_1d27_6a40, 0x3ef4_daf7_0c12_d555, 0xc003_0000_0000_0000,
    ],
    [
        0x3fef_aa79_34b7_5ebd, 0x3f95_4520_0830_a42c, 0xbf95_0c46_d285_f6bc, 0x3f8b_79f5_bfc6_513f,
        0xbf7a_50ad_ad77_7898, 0x3f63_3a19_be82_55e3, 0xbf44_e609_bc25_57b7, 0x3f1a_fcba_d60e_aacd,
        0x3ee8_0476_ac34_a8ef, 0xbef2_78e2_3de4_63e9, 0x3ee2_09fa_f377_264d, 0xc005_0000_0000_0000,
    ],
    [
        0x3fef_cc04_cdbc_dc4b, 0x3f89_e87d_088d_269a, 0xbf89_be67_2101_2b80, 0x3f80_f1c1_3e8d_39d3,
        0xbf70_82db_c960_2757, 0x3f59_0be9_bd4e_0a11, 0xbf3d_cc2b_ef6d_0283, 0x3f1a_0806_5c4a_8e85,
        0xbee5_2811_7d04_10f3, 0xbed0_be73_a44f_f565, 0x3ec9_b0c1_1e34_2e38, 0xc007_0000_0000_0000,
    ],
    [
        0x3fef_e06e_b068_8212, 0x3f7f_81bd_8876_224d, 0xbf7f_62a8_c699_a963, 0x3f74_c31e_2b2a_6a28,
        0xbf64_70d5_37f1_6227, 0x3f4f_aeef_61c8_9673, 0xbf33_c5e8_0b34_9783, 0x3f13_8f3d_3103_7a6b,
        0xbeeb_3c78_0996_ffe3, 0x3e9d_0c75_bc8b_fefc, 0x3eac_3865_2277_64d4, 0xc009_0000_0000_0000,
    ],
    [
        0x3fef_ecd6_b7ea_3128, 0x3f73_238b_7861_37fe, 0xbf73_1815_acea_072e, 0x3f69_56f0_816d_5aee,
        0xbf59_1a16_286c_4885, 0x3f43_b3e3_a00c_6096, 0xbf29_441b_2a56_dec7, 0x3f0a_99c3_a2e8_57b6,
        0xbee6_1cb0_34dd_c151, 0x3eb7_92bb_c76d_6107, 0x3e76_1472_362a_16f0, 0xc00b_0000_0000_0000,
    ],
    [
        0x3fef_f45f_6d36_133a, 0x3f67_3cec_0930_32de, 0xbf67_347a_7cd8_44d5, 0x3f5e_da25_5303_55db,
        0xbf4e_ad3b_babc_1ba9, 0x3f38_42e6_1cd3_5432, 0xbf1f_9ab7_fd1a_3ddd, 0x3f01_36c1_54ea_3ded,
        0xbedf_1280_7f72_1e66, 0x3eb5_b536_87ad_5112, 0xbe80_1e90_fbfe_d147, 0xc00d_0000_0000_0000,
    ],
    [
        0x3fef_f8f2_1cda_aa62, 0x3f5c_3470_6288_13f2, 0xbf5c_2e38_ac6f_f8d2, 0x3f52_c132_3462_6f43,
        0xbf42_b0a4_7df4_7bb4, 0x3f2d_b288_9e32_fbfd, 0xbf13_85fb_d54c_5a55, 0x3ef5_afa8_12c6_984e,
        0xbed4_7097_c188_a03c, 0x3eaf_f2b9_82f7_ee8c, 0xbe82_8ec5_b57d_424d, 0xc00f_0000_0000_0000,
    ],
    [
        0x3fef_fcaa_c3f2_0e65, 0x3f4a_a87c_f664_754c, 0xbf4a_a5b6_2919_e224, 0x3f41_c01b_53b0_b312,
        0xbf31_b8b5_4d09_1751, 0x3f1c_4313_0595_4ecc, 0xbf02_b7de_ad0d_44e6, 0x3ee5_1c6e_ff10_9ea9,
        0xbec4_8cfb_0807_2d17, 0x3ea1_585e_c59c_ae34, 0xbe78_832b_af95_0ba9, 0xc011_0000_0000_0000,
    ],
    [
        0x3fef_fec6_1279_a3a4, 0x3f33_9e78_281a_00ea, 0xbf33_9db7_b072_ad62, 0x3f2a_259e_658e_f4e4,
        0xbf1a_219c_312b_10ba, 0x3f04_e146_b4f5_f4b7, 0xbeeb_c5f1_3708_8210, 0x3ecf_9673_6e30_0b00,
        0xbeaf_4874_840b_91eb, 0x3e8b_6ab2_b5c8_fd3f, 0xbe65_0bcc_e62f_d2b7, 0xc013_0000_0000_0000,
    ],
    [
        0x3fef_ff8c_81c6_dc33, 0x3f1c_df5a_2e4d_7c69, 0xbf1c_def1_f9be_63be, 0x3f13_3ec1_0c83_aaa0,
        0xbf03_3dab_325f_aacb, 0x3eee_c598_fa98_bad8, 0xbed4_7f1a_15ba_368e, 0x3eb7_61fb_e7d2_01c1,
        0xbe97_4cd7_5a43_bf6b, 0x3e74_b029_65bb_f8dc, 0xbe50_4ef4_e389_2a66, 0xc015_0000_0000_0000,
    ],
    [
        0x3fef_ffd5_8301_4825, 0x3f05_3e71_416c_43ca, 0xbf05_3e55_0c7c_8cc9, 0x3efc_52d0_d90d_4843,
        0xbeec_523a_6adb_e142, 0x3ed6_a73e_22d8_44b3, 0xbebe_31d1_0f23_acd0, 0x3ea1_3e14_264d_eab2,
        0xbe81_385a_bb98_edcc, 0x3e5e_b916_4593_e0b6, 0xbe38_7218_cfe7_772e, 0xc017_0000_0000_0000,
    ],
    [
        0x3fef_fff0_5e8d_3191, 0x3eef_42dd_fa52_b575, 0xbeef_42ce_b542_12aa, 0x3ee4_d720_1cbc_b853,
        0xbed4_d6f7_64b6_6c37, 0x3ec0_abb8_06eb_de71, 0xbea6_399c_f854_f876, 0x3e89_64b9_1728_d7c9,
        0xbe69_61a0_5284_44d6, 0x3e46_ae3b_0814_ee00, 0xbe22_1b81_94da_cd16, 0xc019_0000_0000_0000,
    ],
    [
        0x3fef_fffa_3ff2_2708, 0x3ed7_0035_52d5_3503, 0xbed7_0031_30c1_ab92, 0x3ece_aae1_3b69_9c45,
        0xbebe_aacb_305f_3d07, 0x3ea8_887f_5f9c_87ef, 0xbe90_5ad0_8df8_454f, 0x3e72_b068_300b_703f,
        0xbe52_af92_1a71_c058, 0x3e30_b53e_aa35_300d, 0xbe0a_b60c_dad7_e22e, 0xc01b_0000_0000_0000,
    ],
    [
        0x3fef_fffd_e276_0a41, 0x3ec0_ec4f_1ec2_7e55, 0xbec0_ec4e_005e_6eac, 0x3eb6_9065_04bc_4610,
        0xbea6_905f_0d52_c8b5, 0x3e92_0d0f_5cce_152b, 0xbe78_1150_5b10_e753, 0x3e5b_811e_e4f9_b8ee,
        0xbe3b_80ab_c067_e840, 0x3e18_98e3_94e0_9335, 0xbdf3_abb5_ba71_1db7, 0xc01d_0000_0000_0000,
    ],
    [
        0x3fef_ffff_38c7_6668, 0x3ea8_e712_e56e_1188, 0xbea8_e712_4a65_0791, 0x3ea0_9a0b_62d8_ef94,
        0xbe90_9a09_c56c_2107, 0x3e7a_900a_90a5_4a6e, 0xbe61_b555_7bb4_49b6, 0x3e44_3cc7_4732_cdca,
        0xbe24_3ca8_aa8d_6e54, 0x3e02_19c3_41e0_d1b4, 0xbddc_f49a_1095_0f13, 0xc01f_0000_0000_0000,
    ],
    [
        0x3fef_ffff_d38c_39f0, 0x3e86_39e2_f894_93bb, 0xbe86_39e2_d9b2_9562, 0x3e7d_a283_6a1f_706e,
        0xbe6d_a282_c673_3dae, 0x3e57_b53a_2788_51fd, 0xbe3f_9c4a_7253_6e22, 0x3e22_0e81_fbe1_9cdd,
        0xbe02_0e88_75ad_a8d8, 0x3de0_7634_3283_84fc, 0xbdba_5407_8e3c_351f, 0xc021_0000_0000_0000,
    ],
    [
        0x3fef_ffff_f9fb_ea40, 0x3e58_1056_fac2_8c46, 0xbe58_1056_f63a_4351, 0x3e50_0ae4_9533_790a,
        0xbe40_0ae4_89ac_ba90, 0x3e29_ab0d_59a1_967b, 0xbe11_1cb3_2d6e_ef2b, 0x3df3_8cba_df39_6908,
        0xbdd3_8cc7_b92c_ecd3, 0x3db1_d2bb_e270_5032, 0xbd8c_8199_294e_6380, 0xc023_0000_0000_0000,
    ],
    [
        0x3fef_ffff_ff2f_9279, 0x3e2a_0db0_d052_b148, 0xbe2a_0db0_cfa6_ab71, 0x3e21_5e75_d53a_3105,
        0xbe11_5e75_d40a_a47f, 0x3dfb_ca5c_dc12_ed1c, 0xbde2_86e8_5704_fc22, 0x3dc5_2a89_2535_4517,
        0xbda5_2a97_ea3f_5f4a, 0x3d83_4c01_1a2a_c0f7, 0xbd5e_dd05_bdcb_3a62, 0xc025_0000_0000_0000,
    ],
    [
        0x3fef_ffff_ffe3_cad8, 0x3dfc_3527_e43c_565f, 0xbdfc_3527_e420_f415, 0x3df2_ce1a_8d80_6dad,
        0xbde2_ce1a_8ddf_690a, 0x3dce_1698_32d8_bd68, 0xbdb4_0f0f_e853_da5b, 0x3d96_ea8d_930d_31a1,
        0xbd76_ea9d_b0d0_9839, 0x3d54_e474_fd43_03a1, 0xbd30_b526_ca2b_228a, 0xc027_0000_0000_0000,
    ],
    [
        0x3fef_ffff_fffc_2eb9, 0x3dce_8a37_a480_16c2, 0xbdce_8a37_a479_b7d4, 0x3dc4_5c25_0cfa_9c16,
        0xbdb4_5c25_0d9f_8467, 0x3da0_49bb_33cb_d4e9, 0xbd85_b7a4_07c4_22c1, 0x3d68_cf9c_ed2b_3fd5,
        0xbd48_cfae_64c3_52b3, 0x3d26_9eae_0869_0d52, 0xbd02_16cb_eaff_f5aa, 0xc029_0000_0000_0000,
    ],
    [
        0x3fef_ffff_ffff_7bbd, 0x3da0_8852_9889_b316, 0xbda0_8852_9887_f4c4, 0x3d96_0b18_bf1d_f711,
        0xbd86_0b18_bfd9_9a48, 0x3d71_a27e_7ca6_4143, 0xbd57_8353_0ea7_6d91, 0x3d3a_dcc7_5cbd_2a03,
        0xbd1a_dcda_46be_5f17, 0x3cf8_7d77_650b_e5b8, 0xbcd3_95ae_6e74_c6d2, 0xc02b_0000_0000_0000,
    ],
    [
        0x3fef_ffff_ffff_ee19, 0x3d71_e642_bb00_8f95, 0xbd71_e642_bafe_ec54, 0x3d67_ddae_4164_7741,
        0xbd57_ddae_4230_f34b, 0x3d43_17c3_3fae_2536, 0xbd29_7504_0d3e_26b9, 0x3d0d_155d_cd0f_0afb,
        0xbced_1572_4783_2b20, 0x3cca_83d7_0f60_7c28, 0xbca5_3439_52c1_e19e, 0xc02d_0000_0000_0000,
    ],
    [
        0x3fef_ffff_ffff_fd93, 0x3d43_6121_e264_0d76, 0xbd43_6121_e262_50ea, 0x3d39_d6d7_ca25_9186,
        0xbd29_d6d7_cb03_27ce, 0x3d14_abe4_dc31_244a, 0xbcfb_8fdb_82ab_6bb7, 0x3cdf_7cf7_5749_1b60,
        0xbcbf_7d0d_8336_40fb, 0x3c9c_b512_f6bd_c754, 0xbc76_f50a_b1b0_e9ba, 0xc02f_0000_0000_0000,
    ],
    [
        0x3fef_ffff_ffff_ffe1, 0x3cfe_e002_88b9_9c26, 0xbcfe_e002_7d06_0ee2, 0x3cf4_954a_a231_48a2,
        0xbce4_954b_5dad_3010, 0x3cd0_7883_dd87_93bd, 0xbcb5_f5f4_bb87_adcf, 0x3c98_f1a9_0509_7685,
        0xbc78_f2d5_8500_7222, 0x3c58_a37c_c508_2b5f, 0xbc33_ae79_17f9_4d17, 0xc031_0000_0000_0000,
    ],
    [
        0x3fef_ffff_ffff_fffe, 0x3cb7_2071_400e_6275, 0xbcb7_2071_400a_9f37, 0x3cae_d5ec_39a7_7629,
        0xbc9e_d5ec_3b53_0600, 0x3c88_ab2b_fed1_59de, 0xbc70_721d_1220_b3fc, 0x3c52_c960_4972_1fb8,
        0xbc32_c971_2157_35dc, 0x3c11_2ef6_58ab_41a9, 0xbbeb_7b59_8c6a_d3de, 0xc032_87e0_c98f_84e5,
    ],
    [
        0x3ff0_0000_0000_0000, 0x0000_0000_0000_0000, 0x0000_0000_0000_0000, 0x0000_0000_0000_0000,
        0x0000_0000_0000_0000, 0x0000_0000_0000_0000, 0x0000_0000_0000_0000, 0x0000_0000_0000_0000,
        0x0000_0000_0000_0000, 0x0000_0000_0000_0000, 0x0000_0000_0000_0000, 0x0000_0000_0000_0000,
    ],
];

/// `_ZGVbN2v_log`'s table of `-log(R/512)` (`R <= 724`) and `-log(R/1024)`
/// (`R > 724`) for the rounded reciprocals `R = 512..=1024`, from
/// `__svml_dlog_data`.
static LOG_R_TAB: [u64; 513] = [
    0x8000000000000000, 0xbf5ff802a9ab10e6, 0xbf6ff00aa2b10bc0, 0xbf77ee11ebd82e94,
    0xbf7fe02a6b106789, 0xbf83e7295d25a7d9, 0xbf87dc475f810a77, 0xbf8bcf712c74384c,
    0xbf8fc0a8b0fc03e4, 0xbf91d7f7eb9eebe7, 0xbf93cea44346a575, 0xbf95c45a51b8d389,
    0xbf97b91b07d5b11b, 0xbf99ace7551cc514, 0xbf9b9fc027af9198, 0xbf9d91a66c543cc4,
    0xbf9f829b0e783300, 0xbfa0b94f7c196176, 0xbfa1b0d98923d980, 0xbfa2a7ec2214e873,
    0xbfa39e87b9febd60, 0xbfa494acc34d911c, 0xbfa58a5bafc8e4d5, 0xbfa67f94f094bd98,
    0xbfa77458f632dcfc, 0xbfa868a83083f6cf, 0xbfa95c830ec8e3eb, 0xbfaa4fe9ffa3d235,
    0xbfab42dd711971bf, 0xbfac355dd0921f2d, 0xbfad276b8adb0b52, 0xbfae19070c276016,
    0xbfaf0a30c01162a6, 0xbfaffae9119b9303, 0xbfb075983598e471, 0xbfb0ed839b5526fe,
    0xbfb16536eea37ae1, 0xbfb1dcb263db1944, 0xbfb253f62f0a1417, 0xbfb2cb0283f5de1f,
    0xbfb341d7961bd1d1, 0xbfb3b87598b1b6ee, 0xbfb42edcbea646f0, 0xbfb4a50d3aa1b040,
    0xbfb51b073f06183f, 0xbfb590cafdf01c28, 0xbfb60658a93750c4, 0xbfb67bb0726ec0fc,
    0xbfb6f0d28ae56b4c, 0xbfb765bf23a6be13, 0xbfb7da766d7b12cd, 0xbfb84ef898e8282a,
    0xbfb8c345d6319b21, 0xbfb9375e55595ede, 0xbfb9ab42462033ad, 0xbfba1ef1d8061cd4,
    0xbfba926d3a4ad563, 0xbfbb05b49bee43fe, 0xbfbb78c82bb0eda1, 0xbfbbeba818146765,
    0xbfbc5e548f5bc743, 0xbfbcd0cdbf8c13e1, 0xbfbd4313d66cb35d, 0xbfbdb5270187d927,
    0xbfbe27076e2af2e6, 0xbfbe98b549671467, 0xbfbf0a30c01162a6, 0xbfbf7b79fec37ddf,
    0xbfbfec9131dbeabb, 0xbfc02ebb42bf3d4b, 0xbfc0671512ca596e, 0xbfc09f561ee719c3,
    0xbfc0d77e7cd08e59, 0xbfc10f8e422539b1, 0xbfc14785846742ac, 0xbfc17f6458fca611,
    0xbfc1b72ad52f67a0, 0xbfc1eed90e2dc2c3, 0xbfc2266f190a5acb, 0xbfc25ded0abc6ad2,
    0xbfc29552f81ff523, 0xbfc2cca0f5f5f251, 0xbfc303d718e47fd3, 0xbfc33af575770e4f,
    0xbfc371fc201e8f74, 0xbfc3a8eb2d31a376, 0xbfc3dfc2b0ecc62a, 0xbfc41682bf727bc0,
    0xbfc44d2b6ccb7d1e, 0xbfc483bccce6e3dd, 0xbfc4ba36f39a55e5, 0xbfc4f099f4a230b2,
    0xbfc526e5e3a1b438, 0xbfc55d1ad4232d6f, 0xbfc59338d9982086, 0xbfc5c940075972b9,
    0xbfc5ff3070a793d4, 0xbfc6350a28aaa758, 0xbfc66acd4272ad51, 0xbfc6a079d0f7aad2,
    0xbfc6d60fe719d21d, 0xbfc70b8f97a1aa75, 0xbfc740f8f54037a5, 0xbfc7764c128f2127,
    0xbfc7ab890210d909, 0xbfc7e0afd630c274, 0xbfc815c0a14357eb, 0xbfc84abb75865139,
    0xbfc87fa06520c911, 0xbfc8b46f8223625b, 0xbfc8e928de886d41, 0xbfc91dcc8c340bde,
    0xbfc9525a9cf456b4, 0xbfc986d3228180ca, 0xbfc9bb362e7dfb83, 0xbfc9ef83d2769a34,
    0xbfca23bc1fe2b563, 0xbfca57df28244dcd, 0xbfca8becfc882f19, 0xbfcabfe5ae46124c,
    0xbfcaf3c94e80bff3, 0xbfcb2797ee46320c, 0xbfcb5b519e8fb5a4, 0xbfcb8ef670420c3b,
    0xbfcbc286742d8cd6, 0xbfcbf601bb0e44e2, 0xbfcc2968558c18c1, 0xbfcc5cba543ae425,
    0xbfcc8ff7c79a9a22, 0xbfccc320c0176502, 0xbfccf6354e09c5dc, 0xbfcd293581b6b3e7,
    0xbfcd5c216b4fbb91, 0xbfcd8ef91af31d5e, 0xbfcdc1bca0abec7d, 0xbfcdf46c0c722d2f,
    0xbfce27076e2af2e6, 0xbfce598ed5a87e2f, 0xbfce8c0252aa5a60, 0xbfcebe61f4dd7b0b,
    0xbfcef0adcbdc5936, 0xbfcf22e5e72f105d, 0xbfcf550a564b7b37, 0xbfcf871b28955045,
    0xbfcfb9186d5e3e2b, 0xbfcfeb0233e607cc, 0xbfd00e6c45ad501d, 0xbfd0274dc16c232f,
    0xbfd0402594b4d041, 0xbfd058f3c703ebc6, 0xbfd071b85fcd590d, 0xbfd08a73667c57af,
    0xbfd0a324e27390e3, 0xbfd0bbccdb0d24bd, 0xbfd0d46b579ab74b, 0xbfd0ed005f657da4,
    0xbfd1058bf9ae4ad5, 0xbfd11e0e2dad9cb7, 0xbfd136870293a8b0, 0xbfd14ef67f88685a,
    0xbfd1675cababa60e, 0xbfd17fb98e15095d, 0xbfd1980d2dd4236f, 0xbfd1b05791f07b49,
    0xbfd1c898c16999fb, 0xbfd1e0d0c33716be, 0xbfd1f8ff9e48a2f3, 0xbfd211255986160c,
    0xbfd22941fbcf7966, 0xbfd241558bfd1404, 0xbfd2596010df763a, 0xbfd27161913f853d,
    0xbfd2895a13de86a3, 0xbfd2a1499f762bc9, 0xbfd2b9303ab89d25, 0xbfd2d10dec508583,
    0xbfd2e8e2bae11d31, 0xbfd300aead06350c, 0xbfd31871c9544185, 0xbfd3302c16586588,
    0xbfd347dd9a987d55, 0xbfd35f865c93293e, 0xbfd3772662bfd85b, 0xbfd38ebdb38ed321,
    0xbfd3a64c556945ea, 0xbfd3bdd24eb14b6a, 0xbfd3d54fa5c1f710, 0xbfd3ecc460ef5f50,
    0xbfd404308686a7e4, 0xbfd41b941cce0bee, 0xbfd432ef2a04e814, 0xbfd44a41b463c47c,
    0xbfd4618bc21c5ec2, 0xbfd478cd5959b3d9, 0xbfd49006804009d1, 0xbfd4a7373cecf997,
    0xbfd4be5f957778a1, 0xbfd4d57f8fefe27f, 0xbfd4ec973260026a, 0xbfd503a682cb1cb3,
    0xbfd51aad872df82d, 0xbfd531ac457ee77e, 0xbfd548a2c3add263, 0xbfd55f9107a43ee2,
    0xbfd5767717455a6c, 0xbfd58d54f86e02f2, 0xbfd5a42ab0f4cfe2, 0xbfd5baf846aa1b19,
    0xbfd5d1bdbf5809ca, 0xbfd5e87b20c2954a, 0xbfd5ff3070a793d4, 0xbfd615ddb4bec13c,
    0xbfd62c82f2b9c795, 0x3fd61965cdb02c1f, 0x3fd602d08af091ec, 0x3fd5ec433d5c35ae,
    0x3fd5d5bddf595f30, 0x3fd5bf406b543db2, 0x3fd5a8cadbbedfa1, 0x3fd5925d2b112a59,
    0x3fd57bf753c8d1fb, 0x3fd565995069514c, 0x3fd54f431b7be1a9, 0x3fd538f4af8f72fe,
    0x3fd522ae0738a3d8, 0x3fd50c6f1d11b97c, 0x3fd4f637ebba9810, 0x3fd4e0086dd8baca,
    0x3fd4c9e09e172c3c, 0x3fd4b3c077267e9a, 0x3fd49da7f3bcc41f, 0x3fd487970e958770,
    0x3fd4718dc271c41b, 0x3fd45b8c0a17df13, 0x3fd44591e0539f49, 0x3fd42f9f3ff62642,
    0x3fd419b423d5e8c7, 0x3fd403d086cea79c, 0x3fd3edf463c1683e, 0x3fd3d81fb5946dba,
    0x3fd3c25277333184, 0x3fd3ac8ca38e5c5f, 0x3fd396ce359bbf54, 0x3fd3811728564cb2,
    0x3fd36b6776be1117, 0x3fd355bf1bd82c8b, 0x3fd3401e12aecba1, 0x3fd32a84565120a8,
    0x3fd314f1e1d35ce4, 0x3fd2ff66b04ea9d4, 0x3fd2e9e2bce12286, 0x3fd2d46602adccee,
    0x3fd2bef07cdc9354, 0x3fd2a982269a3dbf, 0x3fd2941afb186b7c, 0x3fd27ebaf58d8c9d,
    0x3fd269621134db92, 0x3fd25410494e56c7, 0x3fd23ec5991eba49, 0x3fd22981fbef797b,
    0x3fd214456d0eb8d4, 0x3fd1ff0fe7cf47a7, 0x3fd1e9e1678899f4, 0x3fd1d4b9e796c245,
    0x3fd1bf99635a6b95, 0x3fd1aa7fd638d33f, 0x3fd1956d3b9bc2fa, 0x3fd180618ef18adf,
    0x3fd16b5ccbacfb73, 0x3fd1565eed455fc3, 0x3fd14167ef367783, 0x3fd12c77cd00713b,
    0x3fd1178e8227e47c, 0x3fd102ac0a35cc1c, 0x3fd0edd060b78081, 0x3fd0d8fb813eb1ef,
    0x3fd0c42d676162e3, 0x3fd0af660eb9e279, 0x3fd09aa572e6c6d4, 0x3fd085eb8f8ae797,
    0x3fd07138604d5862, 0x3fd05c8be0d9635a, 0x3fd047e60cde83b8, 0x3fd03346e0106062,
    0x3fd01eae5626c691, 0x3fd00a1c6adda473, 0x3fcfeb2233ea07cd, 0x3fcfc218be620a5e,
    0x3fcf991c6cb3b379, 0x3fcf702d36777df0, 0x3fcf474b134df229, 0x3fcf1e75fadf9bde,
    0x3fcef5ade4dcffe6, 0x3fceccf2c8fe920a, 0x3fcea4449f04aaf5, 0x3fce7ba35eb77e2a,
    0x3fce530effe71012, 0x3fce2a877a6b2c12, 0x3fce020cc6235ab5, 0x3fcdd99edaf6d7e9,
    0x3fcdb13db0d48940, 0x3fcd88e93fb2f450, 0x3fcd60a17f903515, 0x3fcd38666871f465,
    0x3fcd1037f2655e7b, 0x3fcce816157f1988, 0x3fccc000c9db3c52, 0x3fcc97f8079d44ec,
    0x3fcc6ffbc6f00f71, 0x3fcc480c0005ccd1, 0x3fcc2028ab17f9b4, 0x3fcbf851c067555f,
    0x3fcbd087383bd8ad, 0x3fcba8c90ae4ad19, 0x3fcb811730b823d2, 0x3fcb5971a213acdb,
    0x3fcb31d8575bce3d, 0x3fcb0a4b48fc1b46, 0x3fcae2ca6f672bd4, 0x3fcabb55c31693ad,
    0x3fca93ed3c8ad9e3, 0x3fca6c90d44b704e, 0x3fca454082e6ab05, 0x3fca1dfc40f1b7f1,
    0x3fc9f6c407089664, 0x3fc9cf97cdce0ec3, 0x3fc9a8778debaa38, 0x3fc981634011aa75,
    0x3fc95a5adcf7017f, 0x3fc9335e5d594989, 0x3fc90c6db9fcbcd9, 0x3fc8e588ebac2dbf,
    0x3fc8beafeb38fe8c, 0x3fc897e2b17b19a5, 0x3fc871213750e994, 0x3fc84a6b759f512f,
    0x3fc823c16551a3c2, 0x3fc7fd22ff599d4f, 0x3fc7d6903caf5ad0, 0x3fc7b0091651528c,
    0x3fc7898d85444c73, 0x3fc7631d82935a86, 0x3fc73cb9074fd14d, 0x3fc716600c914054,
    0x3fc6f0128b756abc, 0x3fc6c9d07d203fc7, 0x3fc6a399dabbd383, 0x3fc67d6e9d785771,
    0x3fc6574ebe8c133a, 0x3fc6313a37335d76, 0x3fc60b3100b09476, 0x3fc5e533144c1719,
    0x3fc5bf406b543db2, 0x3fc59958ff1d52f1, 0x3fc5737cc9018cdd, 0x3fc54dabc26105d2,
    0x3fc527e5e4a1b58d, 0x3fc5022b292f6a45, 0x3fc4dc7b897bc1c8, 0x3fc4b6d6fefe22a4,
    0x3fc4913d8333b561, 0x3fc46baf0f9f5db7, 0x3fc4462b9dc9b3dc, 0x3fc420b32740fdd4,
    0x3fc3fb45a59928cc, 0x3fc3d5e3126bc27f, 0x3fc3b08b6757f2a9, 0x3fc38b3e9e027479,
    0x3fc365fcb0159016, 0x3fc340c59741142e, 0x3fc31b994d3a4f85, 0x3fc2f677cbbc0a96,
    0x3fc2d1610c86813a, 0x3fc2ac55095f5c59, 0x3fc28753bc11aba5, 0x3fc2625d1e6ddf57,
    0x3fc23d712a49c202, 0x3fc2188fd9807263, 0x3fc1f3b925f25d41, 0x3fc1ceed09853752,
    0x3fc1aa2b7e23f72a, 0x3fc185747dbecf34, 0x3fc160c8024b27b1, 0x3fc13c2605c398c3,
    0x3fc1178e8227e47c, 0x3fc0f301717cf0fb, 0x3fc0ce7ecdccc28d, 0x3fc0aa06912675d5,
    0x3fc08598b59e3a07, 0x3fc06135354d4b18, 0x3fc03cdc0a51ec0d, 0x3fc0188d2ecf6140,
    0x3fbfe89139dbd566, 0x3fbfa01c9db57ce2, 0x3fbf57bc7d9005db, 0x3fbf0f70cdd992e3,
    0x3fbec739830a1120, 0x3fbe7f1691a32d3e, 0x3fbe3707ee30487b, 0x3fbdef0d8d466db9,
    0x3fbda727638446a2, 0x3fbd5f55659210e2, 0x3fbd179788219364, 0x3fbccfedbfee13a8,
    0x3fbc885801bc4b23, 0x3fbc40d6425a5cb1, 0x3fbbf968769fca11, 0x3fbbb20e936d6974,
    0x3fbb6ac88dad5b1c, 0x3fbb23965a52ff00, 0x3fbadc77ee5aea8c, 0x3fba956d3ecade63,
    0x3fba4e7640b1bc38, 0x3fba0792e9277cac, 0x3fb9c0c32d4d2548, 0x3fb97a07024cbe74,
    0x3fb9335e5d594989, 0x3fb8ecc933aeb6e8, 0x3fb8a6477a91dc29, 0x3fb85fd927506a48,
    0x3fb8197e2f40e3f0, 0x3fb7d33687c293c9, 0x3fb78d02263d82d3, 0x3fb746e100226ed9,
    0x3fb700d30aeac0e1, 0x3fb6bad83c1883b6, 0x3fb674f089365a7a, 0x3fb62f1be7d77743,
    0x3fb5e95a4d9791cb, 0x3fb5a3abb01ade25, 0x3fb55e10050e0384, 0x3fb518874226130a,
    0x3fb4d3115d207eac, 0x3fb48dae4bc31018, 0x3fb4485e03dbdfad, 0x3fb403207b414b7f,
    0x3fb3bdf5a7d1ee64, 0x3fb378dd7f749714, 0x3fb333d7f8183f4b, 0x3fb2eee507b40301,
    0x3fb2aa04a44717a5, 0x3fb26536c3d8c369, 0x3fb2207b5c78549e, 0x3fb1dbd2643d190b,
    0x3fb1973bd1465567, 0x3fb152b799bb3cc9, 0x3fb10e45b3cae831, 0x3fb0c9e615ac4e17,
    0x3fb08598b59e3a07, 0x3fb0415d89e74444, 0x3faffa6911ab9301, 0x3faf723b517fc523,
    0x3faeea31c006b87c, 0x3fae624c4a0b5e1b, 0x3fadda8adc67ee4e, 0x3fad52ed6405d86f,
    0x3faccb73cdddb2cc, 0x3fac441e06f72a9e, 0x3fabbcebfc68f420, 0x3fab35dd9b58baad,
    0x3faaaef2d0fb10fc, 0x3faa282b8a936171, 0x3fa9a187b573de7c, 0x3fa91b073efd7314,
    0x3fa894aa149fb343, 0x3fa80e7023d8ccc4, 0x3fa788595a3577ba, 0x3fa70265a550e777,
    0x3fa67c94f2d4bb58, 0x3fa5f6e73078efb8, 0x3fa5715c4c03ceef, 0x3fa4ebf43349e26f,
    0x3fa466aed42de3ea, 0x3fa3e18c1ca0ae92, 0x3fa35c8bfaa1306b, 0x3fa2d7ae5c3c5bae,
    0x3fa252f32f8d183f, 0x3fa1ce5a62bc353a, 0x3fa149e3e4005a8d, 0x3fa0c58fa19dfaaa,
    0x3fa0415d89e74444, 0x3f9f7a9b16782856, 0x3f9e72bf2813ce51, 0x3f9d6b2725979802,
    0x3f9c63d2ec14aaf2, 0x3f9b5cc258b718e6, 0x3f9a55f548c5c43f, 0x3f994f6b99a24475,
    0x3f98492528c8cabf, 0x3f974321d3d006d3, 0x3f963d6178690bd6, 0x3f9537e3f45f3565,
    0x3f9432a925980cc1, 0x3f932db0ea132e22, 0x3f9228fb1fea2e28, 0x3f912487a5507f70,
    0x3f90205658935847, 0x3f8e38ce3033310c, 0x3f8c317384c75f06, 0x3f8a2a9c6c170462,
    0x3f882448a388a2aa, 0x3f861e77e8b53fc6, 0x3f841929f96832f0, 0x3f82145e939ef1e9,
    0x3f8010157588de71, 0x3f7c189cbb0e27fb, 0x3f78121214586b54, 0x3f740c8a747878e2,
    0x3f70080559588b35, 0x3f680904828985c0, 0x3f60040155d5889e, 0x3f50020055655889,
    0x0000000000000000,
];

/// The 23-bit mantissas of a single-precision `m` in `[2^-10, 2^-9)` at
/// which `R`, `rcpps(m)` rounded to an integer, drops by one, from 1024 at
/// the bottom of the binade to 512 at `2^-9`. `rcpps` is the CPU's own
/// approximation, not an IEEE operation, and vendors differ (278 of these
/// 512 steps sit elsewhere on Intel Alder Lake). These are AMD Zen 3's,
/// measured over every such `m` on the oracle host (Ryzen 9 5950X) that
/// produced the golden results: golden's runs through the vectorized `log`
/// (BatteryDischarge's ElectrolytePot) depend on them. Being data, they give
/// the same rounding on any CPU.
static RCP_STEPS: [u32; 512] = [
    4096, 12288, 22528, 28672, 36864, 45056, 55296, 61440,
    71680, 77824, 88064, 96256, 104448, 110592, 120832, 129024,
    139264, 145408, 155648, 163840, 172032, 180224, 190464, 196608,
    206848, 212992, 223232, 231424, 241664, 247808, 258048, 266240,
    276480, 284672, 292864, 301056, 311296, 319488, 327680, 335872,
    346112, 354304, 364544, 372736, 382976, 389120, 401408, 407552,
    417792, 425984, 436224, 444416, 454656, 462848, 473088, 481280,
    489472, 499712, 507904, 516096, 526336, 534528, 546816, 555008,
    563200, 573440, 583680, 589824, 602112, 610304, 620544, 628736,
    641024, 649216, 659456, 667648, 677888, 686080, 698368, 706560,
    716800, 724992, 737280, 745472, 755712, 763904, 776192, 784384,
    794624, 802816, 815104, 823296, 833536, 841728, 854016, 862208,
    874496, 882688, 894976, 903168, 913408, 923648, 933888, 942080,
    954368, 962560, 974848, 983040, 995328, 1003520, 1013760, 1026048,
    1036288, 1044480, 1056768, 1067008, 1079296, 1085440, 1099776, 1107968,
    1118208, 1128448, 1140736, 1148928, 1161216, 1171456, 1183744, 1193984,
    1206272, 1212416, 1226752, 1234944, 1247232, 1257472, 1269760, 1277952,
    1292288, 1300480, 1312768, 1323008, 1335296, 1343488, 1357824, 1366016,
    1380352, 1390592, 1402880, 1411072, 1423360, 1433600, 1445888, 1456128,
    1468416, 1478656, 1492992, 1501184, 1515520, 1525760, 1538048, 1548288,
    1560576, 1570816, 1583104, 1593344, 1605632, 1617920, 1630208, 1638400,
    1652736, 1662976, 1677312, 1687552, 1701888, 1710080, 1724416, 1734656,
    1748992, 1759232, 1771520, 1781760, 1796096, 1806336, 1820672, 1830912,
    1845248, 1855488, 1867776, 1880064, 1892352, 1904640, 1918976, 1929216,
    1943552, 1953792, 1968128, 1978368, 1992704, 2004992, 2017280, 2029568,
    2043904, 2054144, 2070528, 2080768, 2095104, 2105344, 2119680, 2129920,
    2146304, 2158592, 2172928, 2183168, 2197504, 2209792, 2224128, 2236416,
    2250752, 2260992, 2277376, 2289664, 2304000, 2314240, 2330624, 2342912,
    2357248, 2369536, 2383872, 2396160, 2410496, 2422784, 2437120, 2449408,
    2465792, 2476032, 2492416, 2504704, 2519040, 2533376, 2547712, 2560000,
    2574336, 2586624, 2605056, 2617344, 2631680, 2646016, 2660352, 2674688,
    2689024, 2701312, 2717696, 2729984, 2746368, 2758656, 2777088, 2789376,
    2805760, 2818048, 2834432, 2846720, 2863104, 2875392, 2891776, 2906112,
    2922496, 2936832, 2953216, 2965504, 2983936, 2996224, 3012608, 3024896,
    3041280, 3055616, 3072000, 3086336, 3104768, 3119104, 3135488, 3147776,
    3166208, 3178496, 3196928, 3211264, 3229696, 3244032, 3260416, 3274752,
    3291136, 3305472, 3323904, 3338240, 3356672, 3371008, 3387392, 3401728,
    3420160, 3434496, 3452928, 3467264, 3485696, 3500032, 3518464, 3532800,
    3551232, 3565568, 3586048, 3600384, 3618816, 3633152, 3651584, 3665920,
    3686400, 3700736, 3721216, 3735552, 3753984, 3768320, 3788800, 3803136,
    3823616, 3837952, 3858432, 3872768, 3893248, 3907584, 3928064, 3942400,
    3962880, 3979264, 3999744, 4016128, 4034560, 4050944, 4071424, 4087808,
    4106240, 4122624, 4145152, 4159488, 4179968, 4196352, 4218880, 4235264,
    4255744, 4270080, 4290560, 4306944, 4329472, 4347904, 4368384, 4384768,
    4405248, 4421632, 4442112, 4460544, 4483072, 4499456, 4519936, 4536320,
    4558848, 4577280, 4599808, 4616192, 4636672, 4655104, 4677632, 4696064,
    4716544, 4734976, 4757504, 4773888, 4796416, 4814848, 4837376, 4857856,
    4880384, 4898816, 4921344, 4937728, 4960256, 4978688, 5003264, 5021696,
    5044224, 5064704, 5087232, 5105664, 5130240, 5150720, 5173248, 5189632,
    5216256, 5232640, 5259264, 5277696, 5302272, 5322752, 5345280, 5365760,
    5390336, 5408768, 5433344, 5453824, 5480448, 5498880, 5523456, 5541888,
    5568512, 5588992, 5613568, 5634048, 5660672, 5679104, 5705728, 5726208,
    5752832, 5773312, 5799936, 5820416, 5847040, 5867520, 5896192, 5916672,
    5943296, 5963776, 5990400, 6010880, 6037504, 6060032, 6086656, 6107136,
    6135808, 6158336, 6184960, 6207488, 6234112, 6256640, 6283264, 6305792,
    6334464, 6356992, 6387712, 6406144, 6436864, 6459392, 6488064, 6510592,
    6541312, 6559744, 6590464, 6612992, 6641664, 6666240, 6699008, 6721536,
    6750208, 6772736, 6803456, 6825984, 6858752, 6881280, 6912000, 6934528,
    6967296, 6989824, 7022592, 7045120, 7075840, 7102464, 7131136, 7157760,
    7190528, 7215104, 7245824, 7268352, 7301120, 7327744, 7358464, 7385088,
    7417856, 7442432, 7475200, 7501824, 7534592, 7563264, 7596032, 7620608,
    7653376, 7680000, 7716864, 7741440, 7774208, 7802880, 7835648, 7862272,
    7897088, 7923712, 7960576, 7985152, 8022016, 8050688, 8083456, 8112128,
    8148992, 8177664, 8210432, 8239104, 8275968, 8304640, 8341504, 8370176,
];

#[cfg(test)]
mod tests {
    use super::*;

    fn h(b: u64) -> f64 {
        f64::from_bits(b)
    }

    /// Cases where libmvec's `_ZGVbN2vv_pow` (glibc 2.39, SSE4.1) and the
    /// scalar `pow` round apart, the expected bits taken from the former.
    #[test]
    fn rounds_as_libmvec() {
        let cases: [(u64, u64, u64); 8] = [
            (0x1c33cbe74d37e263, 0x3fc5555555555555, 0x39fa50de18f4f79b),
            (0x3fff1bd8f0545996, 0x3fc5555555555555, 0x3ff1e002f4c9df05),
            (0x0bbf15eb94b3bc43, 0x3fc5555555555555, 0x373c5f10709076ba),
            (0x3970950ba5ee2169, 0x3fc5555555555555, 0x3ed98cd7a140d48f),
            (0x3ff0008a2617b639, 0x40738ddf311e3cb0, 0x3ff0ac5a680ed842),
            (0x472fb742146ae7df, 0xbfff821b27ed39d2, 0x31a81876810769e8),
            (0x391a6a74b0cf2f87, 0x3f875f9fc18a3c00, 0x3fdaf633ba3e5cf1),
            (0x5761f054f81cdb55, 0x3fe2a7e506aa95c0, 0x4d9a579e2a67ffd4),
        ];
        for (x, y, want) in cases {
            let got = svml_pow(h(x), h(y));
            assert_eq!(got.to_bits(), want, "{:e}**{:e}", h(x), h(y));
            assert_ne!(h(x).powf(h(y)).to_bits(), want);
        }
    }

    /// Lanes the routine hands to the scalar `pow`.
    #[test]
    fn special_lanes_are_scalar() {
        for (x, y) in [(0.0, 1.0 / 6.0), (-1.0, 0.5), (f64::INFINITY, 2.0), (2.0, 1.0e300), (1.0e300, 4.0), (5.0e-324, 0.5)] {
            let (a, b) = (svml_pow(x, y), x.powf(y));
            assert!(a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan()), "{x:e}**{y:e}");
        }
        assert_eq!(svml_pow(4.0, 0.5), 2.0);
        assert_eq!(svml_pow(1.0, 123.0), 1.0);
    }

    /// Pairs through the vector routine, an odd last point through `pow`.
    #[test]
    fn odd_last_point_is_scalar() {
        let x = [h(0x3fff1bd8f0545996); 3];
        let y = [1.0 / 6.0; 3];
        let v = pow_vec_loop(&x, &y);
        assert_eq!(v[0].to_bits(), 0x3ff1e002f4c9df05);
        assert_eq!(v[1].to_bits(), 0x3ff1e002f4c9df05);
        assert_eq!(v[2].to_bits(), x[2].powf(y[2]).to_bits());
        assert_ne!(v[2].to_bits(), v[0].to_bits());
    }

    /// Cases where libmvec's `_ZGVbN2v_tanh` (glibc 2.39, SSE4.1) and the
    /// scalar `tanh` round apart, the expected bits taken from the former
    /// (which `svml_tanh` matched on 4e6 sampled arguments).
    #[test]
    fn tanh_rounds_as_libmvec() {
        let cases: [(u64, u64); 8] = [
            (0xc02f469d9048a3bd, 0xbfeffffffffffe28),
            (0x3ffd08a20bdb18ef, 0x3fee5875156b7619),
            (0x40029b355eb798f5, 0x3fef651152de8be7),
            (0xc02fdc7be3232b9e, 0xbfeffffffffffef9),
            (0x3ff169d6f02ff0dd, 0x3fe97b0e1acbf98e),
            (0xc01772547a022c8c, 0xbfefffde03c11251),
            (0x3fc509ec0ec27683, 0x3fc4d9f049b75925),
            (0x3ff877abc59aa463, 0x3fed2119648d58bf),
        ];
        for (x, want) in cases {
            assert_eq!(svml_tanh(h(x)).to_bits(), want, "tanh({:e})", h(x));
            assert_ne!(h(x).tanh().to_bits(), want);
        }
        // Signed zero, huge and non-finite lanes.
        assert_eq!(svml_tanh(-0.0).to_bits(), (-0.0f64).to_bits());
        assert_eq!(svml_tanh(0.0).to_bits(), 0);
        assert_eq!(svml_tanh(40.0), 1.0);
        assert_eq!(svml_tanh(f64::NEG_INFINITY), -1.0);
        assert_eq!(svml_tanh(-1.0e308), -1.0);
        assert!(svml_tanh(f64::NAN).is_nan());
        assert_eq!(svml_tanh(5.0e-324), 5.0e-324);
    }

    /// Pairs through the vector routine, an odd last point through `tanh`.
    #[test]
    fn tanh_odd_last_point_is_scalar() {
        let x = [h(0x3ff169d6f02ff0dd); 3];
        let v = tanh_vec_loop(&x);
        assert_eq!(v[0].to_bits(), 0x3fe97b0e1acbf98e);
        assert_eq!(v[1].to_bits(), 0x3fe97b0e1acbf98e);
        assert_eq!(v[2].to_bits(), x[2].tanh().to_bits());
    }

    /// Cases where libmvec's `_ZGVbN2vv_atan2` (glibc 2.39, SSE4.1) and the
    /// scalar `atan2` round apart, one per octant, the expected bits taken
    /// from the former (which `svml_atan2` matched on 15e6 sampled lanes and
    /// every pair of 30 special values).
    #[test]
    fn atan2_rounds_as_libmvec() {
        let cases: [(u64, u64, u64); 8] = [
            (0xbff188ebb8590e00, 0xc0126d30ae98a270, 0xc00743a656589e56),
            (0x3f8c7eb0d7903c00, 0x407d8c5beb559404, 0x3efedbf4d80a9b9a),
            (0xbf39fc72dd13d021, 0x3f1ed0275fede042, 0xbff48592bad84cf3),
            (0xbff0000000000000, 0xbfa45754fd6cc200, 0xbff9c4a01690f264),
            (0x4008000000000000, 0xbf7f3500a91c1ccd, 0x3ff92c62530556c5),
            (0x4042f3cb37de8d44, 0x3f5ad40102b42ccd, 0x3ff921ce080042c9),
            (0xbf1eb8eacc14872b, 0x4047a0b86d42123c, 0xbec4cddecf94ad50),
            (0x3fa3cec29f659c00, 0xbff886a4a489a3e0, 0x4008ee4e15c26504),
        ];
        for (y, x, want) in cases {
            assert_eq!(svml_atan2(h(y), h(x)).to_bits(), want, "atan2({:e}, {:e})", h(y), h(x));
            assert_ne!(h(y).atan2(h(x)).to_bits(), want);
        }
    }

    /// Zero, huge, tiny, infinite and NaN lanes.
    #[test]
    fn atan2_special_lanes() {
        let pi = std::f64::consts::PI;
        assert_eq!(svml_atan2(0.0, 0.0).to_bits(), 0);
        assert_eq!(svml_atan2(-0.0, 0.0).to_bits(), (-0.0f64).to_bits());
        assert_eq!(svml_atan2(0.0, -0.0), pi);
        assert_eq!(svml_atan2(-0.0, -3.0), -pi);
        assert_eq!(svml_atan2(2.0, 0.0), pi / 2.0);
        assert_eq!(svml_atan2(0.0, f64::NEG_INFINITY), pi);
        assert!(svml_atan2(f64::NAN, 1.0).is_nan());
        for (y, x) in [(1.0, f64::INFINITY), (f64::INFINITY, -1.0), (1.0e300, 3.0), (5.0e-324, 1.0), (1.0, 1.0e-310)] {
            assert_eq!(svml_atan2(y, x).to_bits(), y.atan2(x).to_bits(), "atan2({y:e}, {x:e})");
        }
    }

    /// The first `n - n % width` points through the vector routine, the
    /// rest through scalar `atan2`.
    #[test]
    fn atan2_epilogue_is_scalar() {
        let (y, x) = ([h(0x4008000000000000); 7], [h(0xbf7f3500a91c1ccd); 7]);
        let (vector, scalar) = (0x3ff92c62530556c5, y[0].atan2(x[0]).to_bits());
        let bits = |w| atan2_vec_loop(&y, &x, w).iter().map(|v| v.to_bits()).collect::<Vec<_>>();
        assert_eq!(bits(2), [vector, vector, vector, vector, vector, vector, scalar]);
        assert_eq!(bits(4), [vector, vector, vector, vector, scalar, scalar, scalar]);
        // A triangle's three corners never reach the 4-wide vector loop.
        assert!(atan2_vec_loop(&y[..3], &x[..3], 4).iter().all(|v| v.to_bits() == scalar));
    }

    /// Cases where libmvec's `_ZGVbN2v_log` (glibc 2.39, SSE4.1, on an
    /// Intel CPU) and the scalar `log` round apart, the expected bits taken
    /// from the former (which `svml_log` matched on 4e6 sampled arguments
    /// with Intel's steps); these arguments sit where Zen 3's agree.
    #[test]
    fn log_rounds_as_libmvec() {
        let cases: [(u64, u64); 8] = [
            (0x70fe55be95a18d13, 0x408100896c3f8e6c),
            (0x5f09e5c90a990b56, 0x40758f9c82604799),
            (0x3f25f271027abfa8, 0xc02163c5fde7be82),
            (0x40926cce935b91f7, 0x401c4a55d138e72a),
            (0x40920061a3f4666f, 0x401c32858edeb246),
            (0x409375af06705c89, 0x401c82484716f5ee),
            (0x3fef66b049cdc80b, 0xbf935873adca9778),
            (0x3ff0735372eeb4ff, 0x3f9c6edd8f62d0b2),
        ];
        for (x, want) in cases {
            assert_eq!(svml_log(h(x)).to_bits(), want, "log {:e}", h(x));
            assert_ne!(h(x).ln().to_bits(), want);
        }
    }

    /// BatteryDischarge's Ce node 1206.04...: Zen 3's `rcpps` puts `R` at
    /// 870 (Intel Alder Lake's gives 869.25 for `1/869.44`, so 869, and a
    /// result one ulp lower), and golden's Phie source balance needs 870.
    #[test]
    fn log_rcp_step_as_zen3() {
        let x = h(0x4092_d829_8fa8_659c);
        assert_eq!(rcp_rounded(f32::from_bits(0x3a96_c14c)), 870.0);
        assert_eq!(svml_log(x).to_bits(), 0x401c_6161_60d4_6b45);
    }

    /// Lanes the routine hands to the scalar `log`, and the exact points.
    #[test]
    fn log_special_lanes_are_scalar() {
        for x in [0.0, -0.0, -1.0, 5.0e-324, f64::INFINITY, f64::NAN] {
            let (a, b) = (svml_log(x), x.ln());
            assert!(a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan()), "log {x:e}");
        }
        assert_eq!(svml_log(1.0), 0.0);
        // The last odd point of a loop goes through the scalar `log`.
        let x = [h(0x40926cce935b91f7); 3];
        let v = log_vec_loop(&x);
        assert_eq!(v[0].to_bits(), 0x401c4a55d138e72a);
        assert_eq!(v[1].to_bits(), 0x401c4a55d138e72a);
        assert_eq!(v[2].to_bits(), x[2].ln().to_bits());
    }
}
