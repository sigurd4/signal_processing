use bulks::{Bulk, IntoBulk};
use num_complex::Complex;
use num_traits::{Float, FloatConst};

use crate::{DftInplace, SpectrumScaling, scaling::Summed};

/// Modified discrete cosine transform (MDCT) and its synthesis transform.
///
/// Unlike the DCT, the MDCT changes the sequence length: it maps a block of
/// 2N real samples to N real coefficients. For zero-based indices, the unscaled
/// coefficient is
/// `X[k] = sum(x[j] * cos(pi/N * (j + 1/2 + N/2) * (k + 1/2)))`.
///
/// A single block does not have an ordinary inverse. Perfect reconstruction
/// uses a suitable analysis/synthesis window and 50% overlap-add of adjacent
/// blocks (time-domain aliasing cancellation). Windowing and overlap-add are
/// left to the caller.
///
/// Both transforms return a vector because the output length differs from the
/// input length. They accept both even and odd N. Analysis/synthesis scale factors are
/// 1 and 2/N for [`Summed`], 2/N and 1 for [`Mean`](crate::scaling::Mean),
/// and sqrt(2/N) for both with [`Orthogonal`](crate::scaling::Orthogonal).
pub trait Mdct: IntoBulk<Item: Float + FloatConst>
{
    /// Transform a block of 2N samples to N coefficients, using the selected
    /// spectrum scaling. Empty input produces empty output.
    ///
    /// # Panics
    /// Panics if the input has an odd number of samples.
    #[must_use]
    fn mdct<S>(self) -> Vec<Self::Item>
    where
        S: SpectrumScaling;

    /// Synthesize 2N time-domain samples from N coefficients, with the inverse
    /// scaling of the corresponding forward transform.
    #[must_use]
    fn imdct<S>(self) -> Vec<Self::Item>
    where
        S: SpectrumScaling;
}

// DCT-IV pairs the even samples with the reversed odd samples. One FFT
// ordinate then gives two real coefficients. Splitting the quarter-sample
// phase equally on either side makes the same transform work in synthesis.
fn dct_iv<T: Float + FloatConst + 'static>(x: &mut [T])
{
    let n = x.len();
    let step = T::PI() / T::from(n).unwrap();
    let eighth = T::from(0.125).unwrap();
    let rotation = |j: usize| Complex::cis(-(T::from(j).unwrap() + eighth) * step);
    let mut packed: Vec<_> = (0..n / 2).map(|j| Complex::new(x[2 * j], x[n - 1 - 2 * j]) * rotation(j)).collect();
    packed.dft_inplace::<Summed>();
    for (j, z) in packed.into_iter().enumerate()
    {
        let w = z * rotation(j);
        x[2 * j] = w.re;
        x[n - 1 - 2 * j] = -w.im;
    }
}

// For odd N, the folded cosine matrix is DCT-II in synthesis and its
// transpose in analysis. Place even samples first and reversed odds last;
// rotating each bin of their N-point DFT yields exactly DCT-II. Transposing
// exchanges the reorder and rotation since the Fourier matrix is symmetric.
fn odd_cosines<T: Float + FloatConst + 'static, const TRANSPOSE: bool>(x: &mut [T])
{
    let n = x.len();
    let step = T::FRAC_PI_2() / T::from(n).unwrap();
    let rotation = |k: usize| Complex::cis(-T::from(k).unwrap() * step);
    let order = |j: usize| if j <= n / 2 { 2 * j } else { 2 * (n - j) - 1 };

    let mut bins: Vec<_> = (0..n)
        .map(|j| if TRANSPOSE { rotation(j) * x[j] } else { Complex::new(x[order(j)], T::zero()) })
        .collect();
    bins.dft_inplace::<Summed>();
    for (j, z) in bins.into_iter().enumerate()
    {
        if TRANSPOSE
        {
            x[order(j)] = z.re;
        }
        else
        {
            x[j] = (rotation(j) * z).re;
        }
    }
}

impl<B, T> Mdct for B
where
    B: IntoBulk<Item = T>,
    T: Float + FloatConst + 'static
{
    fn mdct<S>(self) -> Vec<T>
    where
        S: SpectrumScaling
    {
        let x = self.into_bulk();
        let len = x.len();
        assert!(len % 2 == 0, "MDCT requires an even input length");
        let n = len / 2;
        if n == 0
        {
            return Vec::new();
        }

        let x = x.into_iter().collect::<Vec<_>>();
        let (first, last) = x.split_at(n);
        let h = n / 2;
        let mut y = Vec::with_capacity(n);

        // Reflect each half about its midpoint. The first is antisymmetric
        // and the second symmetric. For odd N only the latter has a DC term.
        if n % 2 == 1
        {
            y.push(-last[h]);
        }
        y.extend((0..h).map(|i| -last[h - 1 - i] - last[n - h + i]));
        y.extend((0..h).map(|i| first[i] - first[n - 1 - i]));

        if n % 2 == 0
        {
            dct_iv(&mut y);
        }
        else
        {
            odd_cosines::<_, true>(&mut y);
        }
        if let Some(norm) = S::dft_half_norm::<T>(n)
        {
            y.iter_mut().for_each(|v| *v = *v / norm);
        }
        y
    }

    fn imdct<S>(self) -> Vec<T>
    where
        S: SpectrumScaling
    {
        let mut y = self.into_bulk().into_iter().collect::<Vec<_>>();
        let n = y.len();
        if n == 0
        {
            return y;
        }
        if n % 2 == 0
        {
            dct_iv(&mut y);
        }
        else
        {
            odd_cosines::<_, false>(&mut y);
        }
        if let Some(norm) = S::Inverse::dft_half_norm::<T>(n)
        {
            y.iter_mut().for_each(|v| *v = *v / norm);
        }

        // Transpose the two reflections above: the first half changes sign
        // across its midpoint, the second keeps it.
        let h = n / 2;
        let odd = n % 2;
        let (sum, diff) = y.split_at(h + odd);
        let mut x = Vec::with_capacity(2 * n);
        x.extend_from_slice(diff);
        if odd != 0
        {
            x.push(T::zero());
        }
        x.extend(diff.iter().rev().map(|&v| -v));
        x.extend(sum.iter().rev().map(|&v| -v));
        x.extend(sum[odd..].iter().map(|&v| -v));
        x
    }
}
