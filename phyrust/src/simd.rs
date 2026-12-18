//! Runtime-selected SIMD protein kernels (x86_64 AVX2/FMA and ARM64 NEON)
//! with portable scalar fallbacks. The rest of the binary retains the baseline
//! target, including machines without OS support for YMM state.
use std::sync::OnceLock;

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

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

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
