#![feature(generic_const_exprs)]
#![allow(incomplete_features)]

use std::f64::consts::PI;

use fourier_transforms::{
    Mdct, SpectrumScaling,
    scaling::{Mean, Orthogonal, Summed}
};

fn basis(n: usize, j: usize, k: usize) -> f64
{
    (PI / n as f64 * (j as f64 + 0.5 + n as f64 / 2.0) * (k as f64 + 0.5)).cos()
}

fn assert_scaled(actual: &[f64], expected: &[f64], scale: f64)
{
    assert_eq!(actual.len(), expected.len());
    for (i, (&a, &b)) in actual.iter().zip(expected).enumerate()
    {
        let b = b * scale;
        assert!((a - b).abs() < 1e-10, "sample {i}: {a} != {b}");
    }
}

#[test]
fn both_directions_match_the_cosine_definition()
{
    for n in [1, 2, 3, 4, 7, 8, 15, 16, 31, 101, 128]
    {
        let x: Vec<_> = (0..2 * n).map(|j| (0.37 * j as f64).sin() - 0.4).collect();
        let coefficients: Vec<_> = (0..n).map(|k| (0.73 * k as f64).cos() + 0.1).collect();
        let forward: Vec<_> = (0..n).map(|k| x.iter().enumerate().map(|(j, &v)| v * basis(n, j, k)).sum()).collect();
        let transpose: Vec<_> = (0..2 * n).map(|j| coefficients.iter().enumerate().map(|(k, &v)| v * basis(n, j, k)).sum()).collect();
        let scale = 2.0 / n as f64;
        assert_scaled(&x.clone().mdct::<Summed>(), &forward, 1.0);
        assert_scaled(&x.clone().mdct::<Mean>(), &forward, scale);
        assert_scaled(&x.mdct::<Orthogonal>(), &forward, scale.sqrt());
        assert_scaled(&coefficients.clone().imdct::<Summed>(), &transpose, scale);
        assert_scaled(&coefficients.clone().imdct::<Mean>(), &transpose, 1.0);
        assert_scaled(&coefficients.imdct::<Orthogonal>(), &transpose, scale.sqrt());
    }
}

fn overlap_add<S: SpectrumScaling>(n: usize)
{
    // Pad a nonperiodic signal by one hop at both ends so the test includes
    // attacks, tails and the seams between overlapping frames.
    let mut signal = vec![0.0_f32; 5 * n];
    for (j, x) in signal[n..4 * n].iter_mut().enumerate()
    {
        *x = ((j * j + 3 * j + 17) % 31) as f32 / 15.0 - 1.0;
    }
    let window: Vec<_> = (0..2 * n).map(|j| (PI * (j as f64 + 0.5) / (2 * n) as f64).sin() as f32).collect();
    let mut output = vec![0.0_f32; signal.len()];
    for start in (0..=3 * n).step_by(n)
    {
        let frame: Vec<_> = signal[start..start + 2 * n].iter().zip(&window).map(|(x, w)| x * w).collect();
        let block = frame.mdct::<S>().imdct::<S>();
        for (out, (sample, w)) in output[start..start + 2 * n].iter_mut().zip(block.into_iter().zip(&window))
        {
            *out += sample * w;
        }
    }
    for (a, b) in output[n..4 * n].iter().zip(&signal[n..4 * n])
    {
        assert!((a - b).abs() < 2e-5, "{a} != {b}");
    }
}

#[test]
fn windowed_blocks_reconstruct_at_half_overlap()
{
    for n in [1, 3, 8, 15, 32, 128]
    {
        overlap_add::<Summed>(n);
        overlap_add::<Mean>(n);
        overlap_add::<Orthogonal>(n);
    }
}

#[test]
fn odd_frame_does_not_double_its_center_sample()
{
    assert_eq!([0.0_f32, f32::MAX].mdct::<Summed>(), [-f32::MAX]);
}

#[test]
fn empty_blocks_stay_empty()
{
    assert!(Vec::<f32>::new().mdct::<Summed>().is_empty());
    assert!(Vec::<f32>::new().imdct::<Summed>().is_empty());
}

#[test]
#[should_panic(expected = "even input length")]
fn analysis_requires_two_equal_halves()
{
    let _ = [0.0, 1.0, 2.0].mdct::<Summed>();
}
