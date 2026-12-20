//! Runtime-selected SIMD protein and DNA kernels (x86_64 AVX2/FMA and ARM64 NEON)
//! with portable scalar fallbacks. The rest of the binary retains the baseline
//! target, including machines without OS support for YMM state.
use std::sync::OnceLock;

/// Exact power-of-two lazy rescaling constants:
/// keeps every internal node partial max in `[1e-50, 1.0]` so pairwise products stay
/// `>= 1e-100` (208 orders of magnitude above `f64` subnormal underflow) while skipping
/// >99.9% of `ln()` and division operations with zero mantissa rounding error.
pub const SCALE_THRESHOLD: f64 = 1.0e-50;
pub const SCALE_UP: f64 = f64::from_bits((1023_u64 + 170) << 52); // exact 2^170
pub const LOG_SCALE_UP: f64 = 170.0 * std::f64::consts::LN_2;

pub fn enabled() -> bool {
    static USE: OnceLock<bool> = OnceLock::new();
    *USE.get_or_init(|| {
        if !cfg!(feature = "reference") && std::env::var_os("PHYRUST_PORTABLE").is_none() {
            #[cfg(target_arch = "x86_64")]
            {
                return std::is_x86_feature_detected!("avx2")
                    && std::is_x86_feature_detected!("fma");
            }
            #[cfg(target_arch = "aarch64")]
            {
                return std::arch::is_aarch64_feature_detected!("neon");
            }
        }
        false
    })
}

/// Compute `y = a * x` where `a` is 20x20 column-major and `x`, `y` are 20xM column-major.
pub fn mat_mul_20(a: &[f64; 400], x: &[f64], y: &mut [f64]) {
    assert_eq!(x.len(), y.len());
    assert_eq!(x.len() % 20, 0);
    #[cfg(target_arch = "x86_64")]
    if enabled() {
        // SAFETY: feature checks above cover the entire target-feature function.
        unsafe {
            mat_mul_20_avx2(a, x, y);
        }
        return;
    }
    #[cfg(target_arch = "aarch64")]
    if enabled() {
        // SAFETY: NEON feature check above covers the entire target-feature function.
        unsafe {
            mat_mul_20_neon(a, x, y);
        }
        return;
    }
    mat_mul_20_portable(a, x, y);
}

fn mat_mul_20_portable(a: &[f64; 400], x: &[f64], y: &mut [f64]) {
    let a_cols = a.as_chunks::<20>().0;
    for (x_col, y_col) in x
        .as_chunks::<20>()
        .0
        .iter()
        .zip(y.as_chunks_mut::<20>().0.iter_mut())
    {
        let mut acc = [0.0_f64; 20];
        for (k, &xk) in x_col.iter().enumerate() {
            if xk == 0.0 {
                continue;
            }
            let ak = &a_cols[k];
            for i in 0..20 {
                acc[i] += xk * ak[i];
            }
        }
        *y_col = acc;
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
unsafe fn mat_mul_20_avx2(a: &[f64; 400], x: &[f64], y: &mut [f64]) {
    use std::arch::x86_64::*;
    let x_cols = x.as_chunks::<20>().0;
    let y_cols = y.as_chunks_mut::<20>().0;
    let pairs = x_cols.len() / 2;
    let a_ptr = a.as_ptr();

    for p in 0..pairs {
        let j0 = 2 * p;
        let j1 = j0 + 1;
        let x0 = &x_cols[j0];
        let x1 = &x_cols[j1];
        // SAFETY: all loads and stores stay strictly within 20-element columns and 400-element `a`.
        unsafe {
            let mut r0 = _mm256_setzero_pd();
            let mut r1 = _mm256_setzero_pd();
            let mut r2 = _mm256_setzero_pd();
            let mut r3 = _mm256_setzero_pd();
            let mut r4 = _mm256_setzero_pd();
            let mut s0 = _mm256_setzero_pd();
            let mut s1 = _mm256_setzero_pd();
            let mut s2 = _mm256_setzero_pd();
            let mut s3 = _mm256_setzero_pd();
            let mut s4 = _mm256_setzero_pd();
            for (k, &xk) in x0.iter().enumerate() {
                let ak = a_ptr.add(20 * k);
                let vx0 = _mm256_set1_pd(xk);
                let vx1 = _mm256_set1_pd(x1[k]);
                let a0 = _mm256_loadu_pd(ak);
                r0 = _mm256_fmadd_pd(vx0, a0, r0);
                s0 = _mm256_fmadd_pd(vx1, a0, s0);
                let a1 = _mm256_loadu_pd(ak.add(4));
                r1 = _mm256_fmadd_pd(vx0, a1, r1);
                s1 = _mm256_fmadd_pd(vx1, a1, s1);
                let a2 = _mm256_loadu_pd(ak.add(8));
                r2 = _mm256_fmadd_pd(vx0, a2, r2);
                s2 = _mm256_fmadd_pd(vx1, a2, s2);
                let a3 = _mm256_loadu_pd(ak.add(12));
                r3 = _mm256_fmadd_pd(vx0, a3, r3);
                s3 = _mm256_fmadd_pd(vx1, a3, s3);
                let a4 = _mm256_loadu_pd(ak.add(16));
                r4 = _mm256_fmadd_pd(vx0, a4, r4);
                s4 = _mm256_fmadd_pd(vx1, a4, s4);
            }
            let d0 = y_cols[j0].as_mut_ptr();
            _mm256_storeu_pd(d0, r0);
            _mm256_storeu_pd(d0.add(4), r1);
            _mm256_storeu_pd(d0.add(8), r2);
            _mm256_storeu_pd(d0.add(12), r3);
            _mm256_storeu_pd(d0.add(16), r4);
            let d1 = y_cols[j1].as_mut_ptr();
            _mm256_storeu_pd(d1, s0);
            _mm256_storeu_pd(d1.add(4), s1);
            _mm256_storeu_pd(d1.add(8), s2);
            _mm256_storeu_pd(d1.add(12), s3);
            _mm256_storeu_pd(d1.add(16), s4);
        }
    }
    if x_cols.len() % 2 == 1 {
        let j = x_cols.len() - 1;
        let x0 = &x_cols[j];
        // SAFETY: last column has 20 elements and `a` has 400 elements.
        unsafe {
            let mut r0 = _mm256_setzero_pd();
            let mut r1 = _mm256_setzero_pd();
            let mut r2 = _mm256_setzero_pd();
            let mut r3 = _mm256_setzero_pd();
            let mut r4 = _mm256_setzero_pd();
            for (k, &xk) in x0.iter().enumerate() {
                let ak = a_ptr.add(20 * k);
                let vx0 = _mm256_set1_pd(xk);
                r0 = _mm256_fmadd_pd(vx0, _mm256_loadu_pd(ak), r0);
                r1 = _mm256_fmadd_pd(vx0, _mm256_loadu_pd(ak.add(4)), r1);
                r2 = _mm256_fmadd_pd(vx0, _mm256_loadu_pd(ak.add(8)), r2);
                r3 = _mm256_fmadd_pd(vx0, _mm256_loadu_pd(ak.add(12)), r3);
                r4 = _mm256_fmadd_pd(vx0, _mm256_loadu_pd(ak.add(16)), r4);
            }
            let d0 = y_cols[j].as_mut_ptr();
            _mm256_storeu_pd(d0, r0);
            _mm256_storeu_pd(d0.add(4), r1);
            _mm256_storeu_pd(d0.add(8), r2);
            _mm256_storeu_pd(d0.add(12), r3);
            _mm256_storeu_pd(d0.add(16), r4);
        }
    }
}

/// Add `weights[j] * max(0, dot(coeff[:, j], factors))` for packed 4-site protein tiles.
/// Returns the number of sites processed; the caller handles the scalar tail.
pub fn add_class_tiles(coeff: &[f64], factors: &[f64], weights: &[f64], dst: &mut [f64]) -> usize {
    #[cfg(target_arch = "x86_64")]
    if enabled() {
        let tiles = coeff.as_chunks::<80>().0;
        assert!(weights.len() >= 4 * tiles.len() && dst.len() >= 4 * tiles.len());
        let factors: &[f64; 20] = factors.try_into().unwrap();
        // SAFETY: feature checks above cover the entire target-feature function.
        unsafe {
            accumulate_clamped(tiles, factors, weights, dst);
        }
        return tiles.len() * 4;
    }
    #[cfg(target_arch = "aarch64")]
    if enabled() {
        let tiles = coeff.as_chunks::<80>().0;
        assert!(weights.len() >= 4 * tiles.len() && dst.len() >= 4 * tiles.len());
        let factors: &[f64; 20] = factors.try_into().unwrap();
        // SAFETY: NEON feature check above covers the entire target-feature function.
        unsafe {
            accumulate_clamped_neon(tiles, factors, weights, dst);
        }
        return tiles.len() * 4;
    }
    #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
    let _ = (coeff, factors, weights, dst);
    0
}

/// Fused single-pass computation of site probability, 1st derivative, and 2nd derivative
/// for packed 4-site protein tiles. Returns `None` if any tile yields a non-positive or
/// non-finite probability, otherwise `Some(sites_processed)`.
#[allow(clippy::too_many_arguments)]
pub fn derivatives_fused_tiles(
    coeff: &[f64],
    f0: &[f64; 20],
    f1: &[f64; 20],
    f2: &[f64; 20],
    weights: &[f64],
    p_dst: &mut [f64],
    d_dst: &mut [f64],
    h_dst: &mut [f64],
) -> Option<usize> {
    #[cfg(target_arch = "x86_64")]
    if enabled() {
        let tiles = coeff.as_chunks::<80>().0;
        let done = tiles.len() * 4;
        assert!(
            weights.len() >= done
                && p_dst.len() >= done
                && d_dst.len() >= done
                && h_dst.len() >= done
        );
        // SAFETY: feature checks above cover the entire target-feature function.
        let ok = unsafe { accumulate_fused(tiles, f0, f1, f2, weights, p_dst, d_dst, h_dst) };
        return ok.then_some(done);
    }
    #[cfg(target_arch = "aarch64")]
    if enabled() {
        let tiles = coeff.as_chunks::<80>().0;
        let done = tiles.len() * 4;
        assert!(
            weights.len() >= done
                && p_dst.len() >= done
                && d_dst.len() >= done
                && h_dst.len() >= done
        );
        // SAFETY: NEON feature check above covers the entire target-feature function.
        let ok = unsafe { accumulate_fused_neon(tiles, f0, f1, f2, weights, p_dst, d_dst, h_dst) };
        return ok.then_some(done);
    }
    #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
    let _ = (coeff, f0, f1, f2, weights, p_dst, d_dst, h_dst);
    Some(0)
}

#[cfg(test)]
// Only full tiles use the packed layout. The caller handles the tail.
pub fn derivative_tiles(coeff: &[f64], factors: &[f64], weights: &[f64], dst: &mut [f64]) -> usize {
    #[cfg(target_arch = "x86_64")]
    if enabled() {
        let tiles = coeff.as_chunks::<80>().0;
        assert!(weights.len() >= 4 * tiles.len() && dst.len() >= 4 * tiles.len());
        let factors: &[f64; 20] = factors.try_into().unwrap();
        // SAFETY: feature checks above cover the entire target-feature function.
        unsafe {
            accumulate(tiles, factors, weights, dst);
        }
        return tiles.len() * 4;
    }
    #[cfg(target_arch = "aarch64")]
    if enabled() {
        let tiles = coeff.as_chunks::<80>().0;
        assert!(weights.len() >= 4 * tiles.len() && dst.len() >= 4 * tiles.len());
        let factors: &[f64; 20] = factors.try_into().unwrap();
        // SAFETY: NEON feature check above covers the entire target-feature function.
        unsafe {
            accumulate_neon(tiles, factors, weights, dst);
        }
        return tiles.len() * 4;
    }
    #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
    let _ = (coeff, factors, weights, dst);
    0
}

#[cfg(all(test, target_arch = "x86_64"))]
#[target_feature(enable = "avx2,fma")]
unsafe fn accumulate(tiles: &[[f64; 80]], factors: &[f64; 20], weights: &[f64], dst: &mut [f64]) {
    use std::arch::x86_64::*;
    let factors = factors.map(|f| _mm256_set1_pd(f));
    for ((tile, w), d) in tiles
        .iter()
        .zip(weights.as_chunks::<4>().0)
        .zip(dst.as_chunks_mut::<4>().0)
    {
        let columns = tile.as_chunks::<4>().0;
        // SAFETY: each load and store touches exactly one complete four-lane array.
        unsafe {
            let mut s0 = _mm256_setzero_pd();
            let mut s1 = _mm256_setzero_pd();
            for i in 0..10 {
                s0 = _mm256_fmadd_pd(_mm256_loadu_pd(columns[2 * i].as_ptr()), factors[2 * i], s0);
                s1 = _mm256_fmadd_pd(
                    _mm256_loadu_pd(columns[2 * i + 1].as_ptr()),
                    factors[2 * i + 1],
                    s1,
                );
            }
            let sum = _mm256_add_pd(s0, s1);
            let value = _mm256_fmadd_pd(
                sum,
                _mm256_loadu_pd(w.as_ptr()),
                _mm256_loadu_pd(d.as_ptr()),
            );
            _mm256_storeu_pd(d.as_mut_ptr(), value);
        }
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
unsafe fn accumulate_clamped(
    tiles: &[[f64; 80]],
    factors: &[f64; 20],
    weights: &[f64],
    dst: &mut [f64],
) {
    use std::arch::x86_64::*;
    let zero = _mm256_setzero_pd();
    let factors = factors.map(|f| _mm256_set1_pd(f));
    for ((tile, w), d) in tiles
        .iter()
        .zip(weights.as_chunks::<4>().0)
        .zip(dst.as_chunks_mut::<4>().0)
    {
        let columns = tile.as_chunks::<4>().0;
        // SAFETY: each load and store touches exactly one complete four-lane array.
        unsafe {
            let mut s0 = zero;
            let mut s1 = zero;
            for i in 0..10 {
                s0 = _mm256_fmadd_pd(_mm256_loadu_pd(columns[2 * i].as_ptr()), factors[2 * i], s0);
                s1 = _mm256_fmadd_pd(
                    _mm256_loadu_pd(columns[2 * i + 1].as_ptr()),
                    factors[2 * i + 1],
                    s1,
                );
            }
            let sum = _mm256_max_pd(_mm256_add_pd(s0, s1), zero);
            let value = _mm256_fmadd_pd(
                sum,
                _mm256_loadu_pd(w.as_ptr()),
                _mm256_loadu_pd(d.as_ptr()),
            );
            _mm256_storeu_pd(d.as_mut_ptr(), value);
        }
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
#[allow(clippy::too_many_arguments)]
unsafe fn accumulate_fused(
    tiles: &[[f64; 80]],
    f0: &[f64; 20],
    f1: &[f64; 20],
    f2: &[f64; 20],
    weights: &[f64],
    p_dst: &mut [f64],
    d_dst: &mut [f64],
    h_dst: &mut [f64],
) -> bool {
    use std::arch::x86_64::*;
    let zero = _mm256_setzero_pd();
    let v0 = f0.map(|f| _mm256_set1_pd(f));
    let v1 = f1.map(|f| _mm256_set1_pd(f));
    let v2 = f2.map(|f| _mm256_set1_pd(f));
    let mut valid = true;
    for ((((tile, w), p), d), h) in tiles
        .iter()
        .zip(weights.as_chunks::<4>().0)
        .zip(p_dst.as_chunks_mut::<4>().0)
        .zip(d_dst.as_chunks_mut::<4>().0)
        .zip(h_dst.as_chunks_mut::<4>().0)
    {
        let columns = tile.as_chunks::<4>().0;
        // SAFETY: each load and store touches exactly one complete four-lane array.
        unsafe {
            let mut sp = zero;
            let mut sd = zero;
            let mut sh = zero;
            for i in 0..20 {
                let c = _mm256_loadu_pd(columns[i].as_ptr());
                sp = _mm256_fmadd_pd(c, v0[i], sp);
                sd = _mm256_fmadd_pd(c, v1[i], sd);
                sh = _mm256_fmadd_pd(c, v2[i], sh);
            }
            let mut check = [0.0_f64; 4];
            _mm256_storeu_pd(check.as_mut_ptr(), sp);
            if !check.iter().all(|&v| v > 0.0 && v.is_finite()) {
                valid = false;
            }
            let vw = _mm256_loadu_pd(w.as_ptr());
            _mm256_storeu_pd(
                p.as_mut_ptr(),
                _mm256_fmadd_pd(sp, vw, _mm256_loadu_pd(p.as_ptr())),
            );
            _mm256_storeu_pd(
                d.as_mut_ptr(),
                _mm256_fmadd_pd(sd, vw, _mm256_loadu_pd(d.as_ptr())),
            );
            _mm256_storeu_pd(
                h.as_mut_ptr(),
                _mm256_fmadd_pd(sh, vw, _mm256_loadu_pd(h.as_ptr())),
            );
        }
    }
    valid
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn mat_mul_20_neon(a: &[f64; 400], x: &[f64], y: &mut [f64]) {
    use std::arch::aarch64::*;
    let x_cols = x.as_chunks::<20>().0;
    let y_cols = y.as_chunks_mut::<20>().0;
    let pairs = x_cols.len() / 2;
    let a_ptr = a.as_ptr();

    for p in 0..pairs {
        let j0 = 2 * p;
        let j1 = j0 + 1;
        let x0 = &x_cols[j0];
        let x1 = &x_cols[j1];
        // SAFETY: all loads and stores stay strictly within 20-element columns and 400-element `a`.
        unsafe {
            let zero = vdupq_n_f64(0.0);
            let mut r = [zero; 10];
            let mut s = [zero; 10];
            for (k, &xk) in x0.iter().enumerate() {
                let ak = a_ptr.add(20 * k);
                let vx0 = vdupq_n_f64(xk);
                let vx1 = vdupq_n_f64(x1[k]);
                for (m, (rm, sm)) in r.iter_mut().zip(&mut s).enumerate() {
                    let av = vld1q_f64(ak.add(2 * m));
                    *rm = vfmaq_f64(*rm, vx0, av);
                    *sm = vfmaq_f64(*sm, vx1, av);
                }
            }
            let d0 = y_cols[j0].as_mut_ptr();
            let d1 = y_cols[j1].as_mut_ptr();
            for (m, (&rm, &sm)) in r.iter().zip(&s).enumerate() {
                vst1q_f64(d0.add(2 * m), rm);
                vst1q_f64(d1.add(2 * m), sm);
            }
        }
    }
    if x_cols.len() % 2 == 1 {
        let j = x_cols.len() - 1;
        let x0 = &x_cols[j];
        // SAFETY: last column has 20 elements and `a` has 400 elements.
        unsafe {
            let mut r = [vdupq_n_f64(0.0); 10];
            for (k, &xk) in x0.iter().enumerate() {
                let ak = a_ptr.add(20 * k);
                let vx0 = vdupq_n_f64(xk);
                for (m, rm) in r.iter_mut().enumerate() {
                    *rm = vfmaq_f64(*rm, vx0, vld1q_f64(ak.add(2 * m)));
                }
            }
            let d0 = y_cols[j].as_mut_ptr();
            for (m, &rm) in r.iter().enumerate() {
                vst1q_f64(d0.add(2 * m), rm);
            }
        }
    }
}

#[cfg(all(test, target_arch = "aarch64"))]
#[target_feature(enable = "neon")]
unsafe fn accumulate_neon(
    tiles: &[[f64; 80]],
    factors: &[f64; 20],
    weights: &[f64],
    dst: &mut [f64],
) {
    use std::arch::aarch64::*;
    let zero = vdupq_n_f64(0.0);
    let vf = factors.map(vdupq_n_f64);
    for ((tile, w), d) in tiles
        .iter()
        .zip(weights.as_chunks::<4>().0)
        .zip(dst.as_chunks_mut::<4>().0)
    {
        let columns = tile.as_chunks::<4>().0;
        // SAFETY: each load and store touches two consecutive 2-lane vectors within a 4-lane array.
        unsafe {
            let mut lo0 = zero;
            let mut hi0 = zero;
            let mut lo1 = zero;
            let mut hi1 = zero;
            for i in 0..10 {
                let c0 = columns[2 * i].as_ptr();
                let c1 = columns[2 * i + 1].as_ptr();
                lo0 = vfmaq_f64(lo0, vld1q_f64(c0), vf[2 * i]);
                hi0 = vfmaq_f64(hi0, vld1q_f64(c0.add(2)), vf[2 * i]);
                lo1 = vfmaq_f64(lo1, vld1q_f64(c1), vf[2 * i + 1]);
                hi1 = vfmaq_f64(hi1, vld1q_f64(c1.add(2)), vf[2 * i + 1]);
            }
            let sum_lo = vaddq_f64(lo0, lo1);
            let sum_hi = vaddq_f64(hi0, hi1);
            let dp = d.as_mut_ptr();
            let wp = w.as_ptr();
            vst1q_f64(dp, vfmaq_f64(vld1q_f64(dp), sum_lo, vld1q_f64(wp)));
            vst1q_f64(
                dp.add(2),
                vfmaq_f64(vld1q_f64(dp.add(2)), sum_hi, vld1q_f64(wp.add(2))),
            );
        }
    }
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn accumulate_clamped_neon(
    tiles: &[[f64; 80]],
    factors: &[f64; 20],
    weights: &[f64],
    dst: &mut [f64],
) {
    use std::arch::aarch64::*;
    let zero = vdupq_n_f64(0.0);
    let vf = factors.map(vdupq_n_f64);
    for ((tile, w), d) in tiles
        .iter()
        .zip(weights.as_chunks::<4>().0)
        .zip(dst.as_chunks_mut::<4>().0)
    {
        let columns = tile.as_chunks::<4>().0;
        // SAFETY: each load and store touches two consecutive 2-lane vectors within a 4-lane array.
        unsafe {
            let mut lo0 = zero;
            let mut hi0 = zero;
            let mut lo1 = zero;
            let mut hi1 = zero;
            for i in 0..10 {
                let c0 = columns[2 * i].as_ptr();
                let c1 = columns[2 * i + 1].as_ptr();
                lo0 = vfmaq_f64(lo0, vld1q_f64(c0), vf[2 * i]);
                hi0 = vfmaq_f64(hi0, vld1q_f64(c0.add(2)), vf[2 * i]);
                lo1 = vfmaq_f64(lo1, vld1q_f64(c1), vf[2 * i + 1]);
                hi1 = vfmaq_f64(hi1, vld1q_f64(c1.add(2)), vf[2 * i + 1]);
            }
            let sum_lo = vmaxq_f64(vaddq_f64(lo0, lo1), zero);
            let sum_hi = vmaxq_f64(vaddq_f64(hi0, hi1), zero);
            let dp = d.as_mut_ptr();
            let wp = w.as_ptr();
            vst1q_f64(dp, vfmaq_f64(vld1q_f64(dp), sum_lo, vld1q_f64(wp)));
            vst1q_f64(
                dp.add(2),
                vfmaq_f64(vld1q_f64(dp.add(2)), sum_hi, vld1q_f64(wp.add(2))),
            );
        }
    }
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
#[allow(clippy::too_many_arguments)]
unsafe fn accumulate_fused_neon(
    tiles: &[[f64; 80]],
    f0: &[f64; 20],
    f1: &[f64; 20],
    f2: &[f64; 20],
    weights: &[f64],
    p_dst: &mut [f64],
    d_dst: &mut [f64],
    h_dst: &mut [f64],
) -> bool {
    use std::arch::aarch64::*;
    let zero = vdupq_n_f64(0.0);
    let v0 = f0.map(vdupq_n_f64);
    let v1 = f1.map(vdupq_n_f64);
    let v2 = f2.map(vdupq_n_f64);
    let mut valid = true;
    for ((((tile, w), p), d), h) in tiles
        .iter()
        .zip(weights.as_chunks::<4>().0)
        .zip(p_dst.as_chunks_mut::<4>().0)
        .zip(d_dst.as_chunks_mut::<4>().0)
        .zip(h_dst.as_chunks_mut::<4>().0)
    {
        let columns = tile.as_chunks::<4>().0;
        // SAFETY: each load and store touches two consecutive 2-lane vectors within a 4-lane array.
        unsafe {
            let mut sp_lo = zero;
            let mut sp_hi = zero;
            let mut sd_lo = zero;
            let mut sd_hi = zero;
            let mut sh_lo = zero;
            let mut sh_hi = zero;
            for i in 0..20 {
                let cp = columns[i].as_ptr();
                let c_lo = vld1q_f64(cp);
                let c_hi = vld1q_f64(cp.add(2));
                sp_lo = vfmaq_f64(sp_lo, c_lo, v0[i]);
                sp_hi = vfmaq_f64(sp_hi, c_hi, v0[i]);
                sd_lo = vfmaq_f64(sd_lo, c_lo, v1[i]);
                sd_hi = vfmaq_f64(sd_hi, c_hi, v1[i]);
                sh_lo = vfmaq_f64(sh_lo, c_lo, v2[i]);
                sh_hi = vfmaq_f64(sh_hi, c_hi, v2[i]);
            }
            let mut check = [0.0_f64; 4];
            vst1q_f64(check.as_mut_ptr(), sp_lo);
            vst1q_f64(check.as_mut_ptr().add(2), sp_hi);
            if !check.iter().all(|&v| v > 0.0 && v.is_finite()) {
                valid = false;
            }
            let wp = w.as_ptr();
            let vw_lo = vld1q_f64(wp);
            let vw_hi = vld1q_f64(wp.add(2));
            let pp = p.as_mut_ptr();
            vst1q_f64(pp, vfmaq_f64(vld1q_f64(pp), sp_lo, vw_lo));
            vst1q_f64(pp.add(2), vfmaq_f64(vld1q_f64(pp.add(2)), sp_hi, vw_hi));
            let dp = d.as_mut_ptr();
            vst1q_f64(dp, vfmaq_f64(vld1q_f64(dp), sd_lo, vw_lo));
            vst1q_f64(dp.add(2), vfmaq_f64(vld1q_f64(dp.add(2)), sd_hi, vw_hi));
            let hp = h.as_mut_ptr();
            vst1q_f64(hp, vfmaq_f64(vld1q_f64(hp), sh_lo, vw_lo));
            vst1q_f64(hp.add(2), vfmaq_f64(vld1q_f64(hp.add(2)), sh_hi, vw_hi));
        }
    }
    valid
}

/// 4-state DNA matrix-vector batch multiply: `y[j] = a * x[j]` for column-major 4x4 `a`.
pub fn dna_mat_mul_4(a: &[f64; 16], x: &[[f64; 4]], y: &mut [[f64; 4]]) {
    assert_eq!(x.len(), y.len());
    #[cfg(target_arch = "x86_64")]
    if enabled() {
        // SAFETY: AVX2+FMA feature check above covers the entire target-feature function.
        unsafe {
            dna_mat_mul_4_avx2(a, x, y);
        }
        return;
    }
    dna_mat_mul_4_portable(a, x, y);
}

fn dna_mat_mul_4_portable(a: &[f64; 16], x: &[[f64; 4]], y: &mut [[f64; 4]]) {
    for (xv, yv) in x.iter().zip(y.iter_mut()) {
        let [x0, x1, x2, x3] = *xv;
        for i in 0..4 {
            yv[i] = a[i] * x0 + a[4 + i] * x1 + a[8 + i] * x2 + a[12 + i] * x3;
        }
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
unsafe fn dna_mat_mul_4_avx2(a: &[f64; 16], x: &[[f64; 4]], y: &mut [[f64; 4]]) {
    use std::arch::x86_64::*;
    // SAFETY: `a` has 16 f64s (4 columns of 4); `x` and `y` have identical lengths of `[f64; 4]`.
    unsafe {
        let c0 = _mm256_loadu_pd(a.as_ptr());
        let c1 = _mm256_loadu_pd(a.as_ptr().add(4));
        let c2 = _mm256_loadu_pd(a.as_ptr().add(8));
        let c3 = _mm256_loadu_pd(a.as_ptr().add(12));
        for (xv, yv) in x.iter().zip(y.iter_mut()) {
            let r = _mm256_fmadd_pd(
                c3,
                _mm256_set1_pd(xv[3]),
                _mm256_fmadd_pd(
                    c2,
                    _mm256_set1_pd(xv[2]),
                    _mm256_fmadd_pd(
                        c1,
                        _mm256_set1_pd(xv[1]),
                        _mm256_mul_pd(c0, _mm256_set1_pd(xv[0])),
                    ),
                ),
            );
            _mm256_storeu_pd(yv.as_mut_ptr(), r);
        }
    }
}

#[inline(always)]
fn rescale_dna_lazy(v: &mut [f64; 4], sc: &mut f64) {
    let mut mx = v[0].max(v[1]).max(v[2].max(v[3]));
    if mx > 0.0 && mx < SCALE_THRESHOLD {
        while mx < SCALE_THRESHOLD {
            v[0] *= SCALE_UP;
            v[1] *= SCALE_UP;
            v[2] *= SCALE_UP;
            v[3] *= SCALE_UP;
            mx *= SCALE_UP;
            *sc -= LOG_SCALE_UP;
        }
    }
}

/// Fused DNA leaf-leaf pruning with power-of-two lazy threshold scaling.
pub fn dna_combine_leaf_leaf(
    lut1: &[[f64; 4]; 16],
    lut2: &[[f64; 4]; 16],
    r1: &[u8],
    r2: &[u8],
    out: &mut [[f64; 4]],
    scale: &mut [f64],
) {
    let n = out.len();
    debug_assert_eq!(r1.len(), n);
    debug_assert_eq!(r2.len(), n);
    debug_assert_eq!(scale.len(), n);
    #[cfg(target_arch = "x86_64")]
    if enabled() {
        // SAFETY: AVX2+FMA feature check above covers the entire target-feature function.
        unsafe {
            dna_combine_leaf_leaf_avx2(lut1, lut2, r1, r2, out, scale);
        }
        return;
    }
    dna_combine_leaf_leaf_portable(lut1, lut2, r1, r2, out, scale);
}

fn dna_combine_leaf_leaf_portable(
    lut1: &[[f64; 4]; 16],
    lut2: &[[f64; 4]; 16],
    r1: &[u8],
    r2: &[u8],
    out: &mut [[f64; 4]],
    scale: &mut [f64],
) {
    for j in 0..out.len() {
        let a = lut1[r1[j] as usize];
        let b = lut2[r2[j] as usize];
        let mut x = [a[0] * b[0], a[1] * b[1], a[2] * b[2], a[3] * b[3]];
        let mut sc = 0.0;
        rescale_dna_lazy(&mut x, &mut sc);
        out[j] = x;
        scale[j] = sc;
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
unsafe fn dna_combine_leaf_leaf_avx2(
    lut1: &[[f64; 4]; 16],
    lut2: &[[f64; 4]; 16],
    r1: &[u8],
    r2: &[u8],
    out: &mut [[f64; 4]],
    scale: &mut [f64],
) {
    use std::arch::x86_64::*;
    // SAFETY: indices are bounded by `n` and LUT masks are in `0..16`.
    unsafe {
        let v_thresh = _mm256_set1_pd(SCALE_THRESHOLD);
        for j in 0..out.len() {
            let a = _mm256_loadu_pd(lut1.get_unchecked(*r1.get_unchecked(j) as usize).as_ptr());
            let b = _mm256_loadu_pd(lut2.get_unchecked(*r2.get_unchecked(j) as usize).as_ptr());
            let x = _mm256_mul_pd(a, b);
            _mm256_storeu_pd(out.get_unchecked_mut(j).as_mut_ptr(), x);
            let mut sc = 0.0;
            if _mm256_movemask_pd(_mm256_cmp_pd::<_CMP_LT_OQ>(x, v_thresh)) == 0xF {
                rescale_dna_lazy(out.get_unchecked_mut(j), &mut sc);
            }
            *scale.get_unchecked_mut(j) = sc;
        }
    }
}

/// Fused DNA leaf-internal pruning with power-of-two lazy threshold scaling.
#[allow(clippy::too_many_arguments)]
pub fn dna_combine_leaf_node(
    lut: &[[f64; 4]; 16],
    mat: &[f64; 16],
    rl: &[u8],
    child: &[[f64; 4]],
    child_scale: &[f64],
    out: &mut [[f64; 4]],
    scale: &mut [f64],
) {
    let n = out.len();
    debug_assert_eq!(rl.len(), n);
    debug_assert_eq!(child.len(), n);
    debug_assert_eq!(child_scale.len(), n);
    debug_assert_eq!(scale.len(), n);
    #[cfg(target_arch = "x86_64")]
    if enabled() {
        // SAFETY: AVX2+FMA feature check above covers the entire target-feature function.
        unsafe {
            dna_combine_leaf_node_avx2(lut, mat, rl, child, child_scale, out, scale);
        }
        return;
    }
    dna_combine_leaf_node_portable(lut, mat, rl, child, child_scale, out, scale);
}

#[allow(clippy::too_many_arguments)]
fn dna_combine_leaf_node_portable(
    lut: &[[f64; 4]; 16],
    mat: &[f64; 16],
    rl: &[u8],
    child: &[[f64; 4]],
    child_scale: &[f64],
    out: &mut [[f64; 4]],
    scale: &mut [f64],
) {
    for j in 0..out.len() {
        let [y0, y1, y2, y3] = child[j];
        let l = lut[rl[j] as usize];
        let mut x = [
            l[0] * (mat[0] * y0 + mat[4] * y1 + mat[8] * y2 + mat[12] * y3),
            l[1] * (mat[1] * y0 + mat[5] * y1 + mat[9] * y2 + mat[13] * y3),
            l[2] * (mat[2] * y0 + mat[6] * y1 + mat[10] * y2 + mat[14] * y3),
            l[3] * (mat[3] * y0 + mat[7] * y1 + mat[11] * y2 + mat[15] * y3),
        ];
        let mut sc = child_scale[j];
        rescale_dna_lazy(&mut x, &mut sc);
        out[j] = x;
        scale[j] = sc;
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
#[allow(clippy::too_many_arguments)]
unsafe fn dna_combine_leaf_node_avx2(
    lut: &[[f64; 4]; 16],
    mat: &[f64; 16],
    rl: &[u8],
    child: &[[f64; 4]],
    child_scale: &[f64],
    out: &mut [[f64; 4]],
    scale: &mut [f64],
) {
    use std::arch::x86_64::*;
    // SAFETY: `mat` has 16 f64s, slices have matching length `n`, masks are in `0..16`.
    unsafe {
        let c0 = _mm256_loadu_pd(mat.as_ptr());
        let c1 = _mm256_loadu_pd(mat.as_ptr().add(4));
        let c2 = _mm256_loadu_pd(mat.as_ptr().add(8));
        let c3 = _mm256_loadu_pd(mat.as_ptr().add(12));
        let v_thresh = _mm256_set1_pd(SCALE_THRESHOLD);
        for j in 0..out.len() {
            let y = child.get_unchecked(j);
            let p = _mm256_fmadd_pd(
                c3,
                _mm256_set1_pd(y[3]),
                _mm256_fmadd_pd(
                    c2,
                    _mm256_set1_pd(y[2]),
                    _mm256_fmadd_pd(
                        c1,
                        _mm256_set1_pd(y[1]),
                        _mm256_mul_pd(c0, _mm256_set1_pd(y[0])),
                    ),
                ),
            );
            let l = _mm256_loadu_pd(lut.get_unchecked(*rl.get_unchecked(j) as usize).as_ptr());
            let x = _mm256_mul_pd(p, l);
            _mm256_storeu_pd(out.get_unchecked_mut(j).as_mut_ptr(), x);
            let mut sc = *child_scale.get_unchecked(j);
            if _mm256_movemask_pd(_mm256_cmp_pd::<_CMP_LT_OQ>(x, v_thresh)) == 0xF {
                rescale_dna_lazy(out.get_unchecked_mut(j), &mut sc);
            }
            *scale.get_unchecked_mut(j) = sc;
        }
    }
}

/// Fused DNA internal-internal pruning with power-of-two lazy threshold scaling.
#[allow(clippy::too_many_arguments)]
pub fn dna_combine_node_node(
    m1: &[f64; 16],
    m2: &[f64; 16],
    c1: &[[f64; 4]],
    s1: &[f64],
    c2: &[[f64; 4]],
    s2: &[f64],
    out: &mut [[f64; 4]],
    scale: &mut [f64],
) {
    let n = out.len();
    debug_assert_eq!(c1.len(), n);
    debug_assert_eq!(s1.len(), n);
    debug_assert_eq!(c2.len(), n);
    debug_assert_eq!(s2.len(), n);
    debug_assert_eq!(scale.len(), n);
    #[cfg(target_arch = "x86_64")]
    if enabled() {
        // SAFETY: AVX2+FMA feature check above covers the entire target-feature function.
        unsafe {
            dna_combine_node_node_avx2(m1, m2, c1, s1, c2, s2, out, scale);
        }
        return;
    }
    dna_combine_node_node_portable(m1, m2, c1, s1, c2, s2, out, scale);
}

#[allow(clippy::too_many_arguments)]
fn dna_combine_node_node_portable(
    m1: &[f64; 16],
    m2: &[f64; 16],
    c1: &[[f64; 4]],
    s1: &[f64],
    c2: &[[f64; 4]],
    s2: &[f64],
    out: &mut [[f64; 4]],
    scale: &mut [f64],
) {
    for j in 0..out.len() {
        let [a0, a1, a2, a3] = c1[j];
        let [b0, b1, b2, b3] = c2[j];
        let mut x = [0.0; 4];
        for i in 0..4 {
            let p1 = m1[i] * a0 + m1[4 + i] * a1 + m1[8 + i] * a2 + m1[12 + i] * a3;
            let p2 = m2[i] * b0 + m2[4 + i] * b1 + m2[8 + i] * b2 + m2[12 + i] * b3;
            x[i] = p1 * p2;
        }
        let mut sc = s1[j] + s2[j];
        rescale_dna_lazy(&mut x, &mut sc);
        out[j] = x;
        scale[j] = sc;
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
#[allow(clippy::too_many_arguments)]
unsafe fn dna_combine_node_node_avx2(
    m1: &[f64; 16],
    m2: &[f64; 16],
    c1: &[[f64; 4]],
    s1: &[f64],
    c2: &[[f64; 4]],
    s2: &[f64],
    out: &mut [[f64; 4]],
    scale: &mut [f64],
) {
    use std::arch::x86_64::*;
    // SAFETY: `m1` and `m2` have 16 f64s and all slice lengths equal `out.len()`.
    unsafe {
        let a0 = _mm256_loadu_pd(m1.as_ptr());
        let a1 = _mm256_loadu_pd(m1.as_ptr().add(4));
        let a2 = _mm256_loadu_pd(m1.as_ptr().add(8));
        let a3 = _mm256_loadu_pd(m1.as_ptr().add(12));
        let b0 = _mm256_loadu_pd(m2.as_ptr());
        let b1 = _mm256_loadu_pd(m2.as_ptr().add(4));
        let b2 = _mm256_loadu_pd(m2.as_ptr().add(8));
        let b3 = _mm256_loadu_pd(m2.as_ptr().add(12));
        let v_thresh = _mm256_set1_pd(SCALE_THRESHOLD);
        for j in 0..out.len() {
            let u = c1.get_unchecked(j);
            let v = c2.get_unchecked(j);
            let p1 = _mm256_fmadd_pd(
                a3,
                _mm256_set1_pd(u[3]),
                _mm256_fmadd_pd(
                    a2,
                    _mm256_set1_pd(u[2]),
                    _mm256_fmadd_pd(
                        a1,
                        _mm256_set1_pd(u[1]),
                        _mm256_mul_pd(a0, _mm256_set1_pd(u[0])),
                    ),
                ),
            );
            let p2 = _mm256_fmadd_pd(
                b3,
                _mm256_set1_pd(v[3]),
                _mm256_fmadd_pd(
                    b2,
                    _mm256_set1_pd(v[2]),
                    _mm256_fmadd_pd(
                        b1,
                        _mm256_set1_pd(v[1]),
                        _mm256_mul_pd(b0, _mm256_set1_pd(v[0])),
                    ),
                ),
            );
            let x = _mm256_mul_pd(p1, p2);
            _mm256_storeu_pd(out.get_unchecked_mut(j).as_mut_ptr(), x);
            let mut sc = *s1.get_unchecked(j) + *s2.get_unchecked(j);
            if _mm256_movemask_pd(_mm256_cmp_pd::<_CMP_LT_OQ>(x, v_thresh)) == 0xF {
                rescale_dna_lazy(out.get_unchecked_mut(j), &mut sc);
            }
            *scale.get_unchecked_mut(j) = sc;
        }
    }
}

/// Fused 4-state DNA edge derivative accumulation (value, 1st and 2nd derivatives).
/// Processes 4 patterns per AVX2 iteration via in-register 4x4 transpose.
#[allow(clippy::too_many_arguments)]
pub fn dna_edge_derivs(
    coeff: &[[f64; 4]],
    f0: &[f64; 4],
    f1: &[f64; 4],
    f2: &[f64; 4],
    weights: &[f64],
    probs: &mut [f64],
    g: &mut [f64],
    h: &mut [f64],
) -> bool {
    let n = coeff.len();
    debug_assert_eq!(weights.len(), n);
    debug_assert_eq!(probs.len(), n);
    debug_assert_eq!(g.len(), n);
    debug_assert_eq!(h.len(), n);
    #[cfg(target_arch = "x86_64")]
    if enabled() {
        // SAFETY: AVX2+FMA feature check above covers the entire target-feature function.
        return unsafe { dna_edge_derivs_avx2(coeff, f0, f1, f2, weights, probs, g, h) };
    }
    dna_edge_derivs_portable(coeff, f0, f1, f2, weights, probs, g, h)
}

#[allow(clippy::too_many_arguments)]
fn dna_edge_derivs_portable(
    coeff: &[[f64; 4]],
    f0: &[f64; 4],
    f1: &[f64; 4],
    f2: &[f64; 4],
    weights: &[f64],
    probs: &mut [f64],
    g: &mut [f64],
    h: &mut [f64],
) -> bool {
    for j in 0..coeff.len() {
        let c = coeff[j];
        let vp = c[0] * f0[0] + c[1] * f0[1] + c[2] * f0[2] + c[3] * f0[3];
        if !(vp > 0.0 && vp.is_finite()) {
            return false;
        }
        let w = weights[j];
        probs[j] += w * vp;
        g[j] += w * (c[0] * f1[0] + c[1] * f1[1] + c[2] * f1[2] + c[3] * f1[3]);
        h[j] += w * (c[0] * f2[0] + c[1] * f2[1] + c[2] * f2[2] + c[3] * f2[3]);
    }
    true
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
#[allow(clippy::too_many_arguments)]
unsafe fn dna_edge_derivs_avx2(
    coeff: &[[f64; 4]],
    f0: &[f64; 4],
    f1: &[f64; 4],
    f2: &[f64; 4],
    weights: &[f64],
    probs: &mut [f64],
    g: &mut [f64],
    h: &mut [f64],
) -> bool {
    use std::arch::x86_64::*;
    let n = coeff.len();
    let end = n & !3;
    // SAFETY: `end <= n` and all slices have length `n`.
    unsafe {
        let zero = _mm256_setzero_pd();
        let a0 = _mm256_set1_pd(f0[0]);
        let a1 = _mm256_set1_pd(f0[1]);
        let a2 = _mm256_set1_pd(f0[2]);
        let a3 = _mm256_set1_pd(f0[3]);
        let b0 = _mm256_set1_pd(f1[0]);
        let b1 = _mm256_set1_pd(f1[1]);
        let b2 = _mm256_set1_pd(f1[2]);
        let b3 = _mm256_set1_pd(f1[3]);
        let d0 = _mm256_set1_pd(f2[0]);
        let d1 = _mm256_set1_pd(f2[1]);
        let d2 = _mm256_set1_pd(f2[2]);
        let d3 = _mm256_set1_pd(f2[3]);
        let mut j = 0usize;
        while j < end {
            // Load 4 patterns (rows) and transpose 4x4 in-register into 4 state vectors.
            let r0 = _mm256_loadu_pd(coeff.get_unchecked(j).as_ptr());
            let r1 = _mm256_loadu_pd(coeff.get_unchecked(j + 1).as_ptr());
            let r2 = _mm256_loadu_pd(coeff.get_unchecked(j + 2).as_ptr());
            let r3 = _mm256_loadu_pd(coeff.get_unchecked(j + 3).as_ptr());
            let t0 = _mm256_unpacklo_pd(r0, r1);
            let t1 = _mm256_unpackhi_pd(r0, r1);
            let t2 = _mm256_unpacklo_pd(r2, r3);
            let t3 = _mm256_unpackhi_pd(r2, r3);
            let s0 = _mm256_permute2f128_pd::<0x20>(t0, t2);
            let s1 = _mm256_permute2f128_pd::<0x20>(t1, t3);
            let s2 = _mm256_permute2f128_pd::<0x31>(t0, t2);
            let s3 = _mm256_permute2f128_pd::<0x31>(t1, t3);

            let vp = _mm256_fmadd_pd(
                s3,
                a3,
                _mm256_fmadd_pd(s2, a2, _mm256_fmadd_pd(s1, a1, _mm256_mul_pd(s0, a0))),
            );
            // Check all 4 lanes > 0 and finite (ordered GT against 0 filters NaN and <= 0; check < +inf).
            let pos = _mm256_cmp_pd::<_CMP_GT_OQ>(vp, zero);
            let fin = _mm256_cmp_pd::<_CMP_LT_OQ>(vp, _mm256_set1_pd(f64::INFINITY));
            if _mm256_movemask_pd(_mm256_and_pd(pos, fin)) != 0xF {
                return false;
            }
            let vg = _mm256_fmadd_pd(
                s3,
                b3,
                _mm256_fmadd_pd(s2, b2, _mm256_fmadd_pd(s1, b1, _mm256_mul_pd(s0, b0))),
            );
            let vh = _mm256_fmadd_pd(
                s3,
                d3,
                _mm256_fmadd_pd(s2, d2, _mm256_fmadd_pd(s1, d1, _mm256_mul_pd(s0, d0))),
            );
            let vw = _mm256_loadu_pd(weights.as_ptr().add(j));
            let pp = probs.as_mut_ptr().add(j);
            _mm256_storeu_pd(pp, _mm256_fmadd_pd(vp, vw, _mm256_loadu_pd(pp)));
            let gp = g.as_mut_ptr().add(j);
            _mm256_storeu_pd(gp, _mm256_fmadd_pd(vg, vw, _mm256_loadu_pd(gp)));
            let hp = h.as_mut_ptr().add(j);
            _mm256_storeu_pd(hp, _mm256_fmadd_pd(vh, vw, _mm256_loadu_pd(hp)));
            j += 4;
        }
    }
    dna_edge_derivs_portable(
        &coeff[end..],
        f0,
        f1,
        f2,
        &weights[end..],
        &mut probs[end..],
        &mut g[end..],
        &mut h[end..],
    )
}

/// Fused 4-state DNA edge likelihood evaluation (4 patterns per AVX2 iteration).
pub fn dna_edge_eval(coeff: &[[f64; 4]], f0: &[f64; 4], weights: &[f64], probs: &mut [f64]) {
    let n = coeff.len();
    debug_assert_eq!(weights.len(), n);
    debug_assert_eq!(probs.len(), n);
    #[cfg(target_arch = "x86_64")]
    if enabled() {
        // SAFETY: AVX2+FMA feature check above covers the entire target-feature function.
        unsafe {
            dna_edge_eval_avx2(coeff, f0, weights, probs);
        }
        return;
    }
    dna_edge_eval_portable(coeff, f0, weights, probs);
}

fn dna_edge_eval_portable(coeff: &[[f64; 4]], f0: &[f64; 4], weights: &[f64], probs: &mut [f64]) {
    for j in 0..coeff.len() {
        let c = coeff[j];
        let vp = (c[0] * f0[0] + c[1] * f0[1] + c[2] * f0[2] + c[3] * f0[3]).max(0.0);
        probs[j] += weights[j] * vp;
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
unsafe fn dna_edge_eval_avx2(
    coeff: &[[f64; 4]],
    f0: &[f64; 4],
    weights: &[f64],
    probs: &mut [f64],
) {
    use std::arch::x86_64::*;
    let n = coeff.len();
    let end = n & !3;
    // SAFETY: `end <= n` and all slices have length `n`.
    unsafe {
        let zero = _mm256_setzero_pd();
        let a0 = _mm256_set1_pd(f0[0]);
        let a1 = _mm256_set1_pd(f0[1]);
        let a2 = _mm256_set1_pd(f0[2]);
        let a3 = _mm256_set1_pd(f0[3]);
        let mut j = 0usize;
        while j < end {
            let r0 = _mm256_loadu_pd(coeff.get_unchecked(j).as_ptr());
            let r1 = _mm256_loadu_pd(coeff.get_unchecked(j + 1).as_ptr());
            let r2 = _mm256_loadu_pd(coeff.get_unchecked(j + 2).as_ptr());
            let r3 = _mm256_loadu_pd(coeff.get_unchecked(j + 3).as_ptr());
            let t0 = _mm256_unpacklo_pd(r0, r1);
            let t1 = _mm256_unpackhi_pd(r0, r1);
            let t2 = _mm256_unpacklo_pd(r2, r3);
            let t3 = _mm256_unpackhi_pd(r2, r3);
            let s0 = _mm256_permute2f128_pd::<0x20>(t0, t2);
            let s1 = _mm256_permute2f128_pd::<0x20>(t1, t3);
            let s2 = _mm256_permute2f128_pd::<0x31>(t0, t2);
            let s3 = _mm256_permute2f128_pd::<0x31>(t1, t3);
            let vp = _mm256_max_pd(
                zero,
                _mm256_fmadd_pd(
                    s3,
                    a3,
                    _mm256_fmadd_pd(s2, a2, _mm256_fmadd_pd(s1, a1, _mm256_mul_pd(s0, a0))),
                ),
            );
            let vw = _mm256_loadu_pd(weights.as_ptr().add(j));
            let pp = probs.as_mut_ptr().add(j);
            _mm256_storeu_pd(pp, _mm256_fmadd_pd(vp, vw, _mm256_loadu_pd(pp)));
            j += 4;
        }
    }
    dna_edge_eval_portable(&coeff[end..], f0, &weights[end..], &mut probs[end..]);
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn dna_simd_kernels_match_portable() {
        let mut rng = StdRng::seed_from_u64(4242);
        let mut lut1 = [[0.0; 4]; 16];
        let mut lut2 = [[0.0; 4]; 16];
        for i in 0..16 {
            for k in 0..4 {
                lut1[i][k] = rng.gen_range(0.01..1.0);
                lut2[i][k] = rng.gen_range(0.01..1.0);
            }
        }
        let mut m1 = [0.0; 16];
        let mut m2 = [0.0; 16];
        for i in 0..16 {
            m1[i] = rng.gen_range(0.01..0.5);
            m2[i] = rng.gen_range(0.01..0.5);
        }
        let n = 37;
        let r1: Vec<u8> = (0..n).map(|_| rng.gen_range(1..16)).collect();
        let r2: Vec<u8> = (0..n).map(|_| rng.gen_range(1..16)).collect();
        let mut o_fast = vec![[0.0; 4]; n];
        let mut s_fast = vec![0.0; n];
        let mut o_port = vec![[0.0; 4]; n];
        let mut s_port = vec![0.0; n];
        dna_combine_leaf_leaf(&lut1, &lut2, &r1, &r2, &mut o_fast, &mut s_fast);
        dna_combine_leaf_leaf_portable(&lut1, &lut2, &r1, &r2, &mut o_port, &mut s_port);
        for j in 0..n {
            assert!((s_fast[j] - s_port[j]).abs() < 1e-12);
            for k in 0..4 {
                assert!((o_fast[j][k] - o_port[j][k]).abs() < 1e-12);
            }
        }
        // Test underflow threshold path too.
        o_fast[3] = [1e-65, 2e-65, 1e-65, 0.5e-65];
        o_port[3] = o_fast[3];
        let mut n_fast = vec![[0.0; 4]; n];
        let mut ns_fast = vec![0.0; n];
        let mut n_port = vec![[0.0; 4]; n];
        let mut ns_port = vec![0.0; n];
        dna_combine_leaf_node(&lut1, &m1, &r1, &o_fast, &s_fast, &mut n_fast, &mut ns_fast);
        dna_combine_leaf_node_portable(
            &lut1,
            &m1,
            &r1,
            &o_port,
            &s_port,
            &mut n_port,
            &mut ns_port,
        );
        assert!(ns_fast[3] < -100.0);
        for j in 0..n {
            assert!((ns_fast[j] - ns_port[j]).abs() < 1e-12);
            for k in 0..4 {
                assert!((n_fast[j][k] - n_port[j][k]).abs() < 1e-12);
            }
        }
        let mut nn_fast = vec![[0.0; 4]; n];
        let mut nns_fast = vec![0.0; n];
        let mut nn_port = vec![[0.0; 4]; n];
        let mut nns_port = vec![0.0; n];
        dna_combine_node_node(
            &m1,
            &m2,
            &o_fast,
            &s_fast,
            &n_fast,
            &ns_fast,
            &mut nn_fast,
            &mut nns_fast,
        );
        dna_combine_node_node_portable(
            &m1,
            &m2,
            &o_port,
            &s_port,
            &n_port,
            &ns_port,
            &mut nn_port,
            &mut nns_port,
        );
        for j in 0..n {
            assert!((nns_fast[j] - nns_port[j]).abs() < 1e-12);
            for k in 0..4 {
                assert!((nn_fast[j][k] - nn_port[j][k]).abs() < 1e-12);
            }
        }
        // Test edge derivs and eval.
        let coeff: Vec<[f64; 4]> = (0..n)
            .map(|_| {
                [
                    rng.gen_range(0.1..1.0),
                    rng.gen_range(-0.1..0.2),
                    rng.gen_range(-0.1..0.2),
                    rng.gen_range(-0.1..0.2),
                ]
            })
            .collect();
        let f0 = [1.0, 0.8, 0.6, 0.4];
        let f1 = [0.0, -0.5, -1.0, -1.5];
        let f2 = [0.0, 0.25, 1.0, 2.25];
        let w: Vec<f64> = (0..n).map(|_| rng.gen_range(0.5..2.0)).collect();
        let (mut pf, mut gf, mut hf) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
        let (mut pp, mut gp, mut hp) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
        assert!(dna_edge_derivs(
            &coeff, &f0, &f1, &f2, &w, &mut pf, &mut gf, &mut hf
        ));
        assert!(dna_edge_derivs_portable(
            &coeff, &f0, &f1, &f2, &w, &mut pp, &mut gp, &mut hp
        ));
        for j in 0..n {
            assert!((pf[j] - pp[j]).abs() < 1e-12);
            assert!((gf[j] - gp[j]).abs() < 1e-12);
            assert!((hf[j] - hp[j]).abs() < 1e-12);
        }
        let (mut ef, mut ep) = (vec![0.0; n], vec![0.0; n]);
        dna_edge_eval(&coeff, &f0, &w, &mut ef);
        dna_edge_eval_portable(&coeff, &f0, &w, &mut ep);
        for j in 0..n {
            assert!((ef[j] - ep[j]).abs() < 1e-12);
        }
    }

    #[test]
    fn mat_mul_20_matches_naive_and_portable() {
        let mut rng = StdRng::seed_from_u64(2026);
        let mut a = [0.0; 400];
        for v in &mut a {
            *v = rng.gen_range(-1.5..1.5);
        }
        for cols in [0, 1, 2, 3, 7, 16, 33] {
            let x: Vec<f64> = (0..20 * cols).map(|_| rng.gen_range(-2.0..2.0)).collect();
            let mut fast = vec![0.0; 20 * cols];
            let mut port = vec![0.0; 20 * cols];
            mat_mul_20(&a, &x, &mut fast);
            mat_mul_20_portable(&a, &x, &mut port);
            for (u, v) in fast.iter().zip(&port) {
                assert!((u - v).abs() < 1e-12, "{u} vs {v}");
            }
        }
    }
}
