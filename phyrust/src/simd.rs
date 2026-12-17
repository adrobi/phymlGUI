//! Runtime-selected protein dot products. The rest of the binary retains
//! the baseline target, including machines without OS support for YMM state.
use std::sync::OnceLock;

pub fn enabled() -> bool {
    static USE: OnceLock<bool> = OnceLock::new();
    *USE.get_or_init(|| {
        #[cfg(target_arch = "x86_64")]
        if !cfg!(feature = "reference") && std::env::var_os("PHYRUST_PORTABLE").is_none() {
            return std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("fma");
        }
        false
    })
}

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
    #[cfg(not(target_arch = "x86_64"))]
    let _ = (coeff, factors, weights, dst);
    0
}

#[cfg(target_arch = "x86_64")]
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
        // SAFETY: each load and store touches exactly one complete four-lane
        // array. Neither the matrix nor the output needs aligned allocation.
        unsafe {
            let product =
                |i: usize| _mm256_mul_pd(_mm256_loadu_pd(columns[i].as_ptr()), factors[i]);
            let mut sum = _mm256_setzero_pd();
            for i in 0..4 {
                let left = _mm256_add_pd(product(i), product(i + 8));
                let right = _mm256_add_pd(product(i + 4), product(i + 12));
                sum = _mm256_add_pd(sum, _mm256_add_pd(left, right));
            }
            for i in 16..20 {
                sum = _mm256_add_pd(sum, product(i));
            }
            let value = _mm256_fmadd_pd(
                sum,
                _mm256_loadu_pd(w.as_ptr()),
                _mm256_loadu_pd(d.as_ptr()),
            );
            _mm256_storeu_pd(d.as_mut_ptr(), value);
        }
    }
}
