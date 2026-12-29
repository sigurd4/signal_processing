use core::borrow::Borrow;

use array_trait::length::{self, Length, LengthValue};
use bulks::{AsBulk, AsBulkMut, Bulk, DoubleEndedBulk, IntoBulk};
use num_complex::{Complex, ComplexFloat};
use num_traits::{Float, FloatConst, One, Zero};

use crate::{
    Dft, DftInplace, SpectrumScaling,
    scaling::Summed,
    util::{AddAssignSpec, CollectNearestComplex, DivAssignSpec, MulAssignSpec}
};

pub trait Czt: Dft
{
    #[must_use]
    fn czt<S>(self, point: Complex<<Self::Item as ComplexFloat>::Real>, ratio: Complex<<Self::Item as ComplexFloat>::Real>) -> Self::Output
    where
        S: SpectrumScaling;
    #[must_use]
    fn iczt<S>(self, point: Complex<<Self::Item as ComplexFloat>::Real>, ratio: Complex<<Self::Item as ComplexFloat>::Real>) -> Self::Output
    where
        S: SpectrumScaling;
}

/// # Chirp z-transform
///
/// Computes a chirp-response within the z-transform.
pub trait CztInplace: DftInplace
{
    /// The chirp z-transform.
    ///
    /// Computes a chirp-response within the z-transform.
    ///
    /// `point` is a point on the chirp's curve in the z-domain.
    /// `ratio` is the rate at which the curve grows for each bucket.
    ///
    /// A spectrum of z-domain response following a complex chirp-curve will be obtained from the time-series signal.
    ///
    /// # Comparison with the DFT (discrete fourier transform)
    ///
    /// If we set `ratio` to `e^(j2π/n)`, where `n` is the length of the sequence, and `point` to `1`, we obtain the DFT.
    /// The DFT is therefore a subset of the chirp-z-transform. Using [dft()](crate::Dft::dft) should be preferred in that case.
    ///
    /// The signal's z-transform is a function across a plane. Just like the DFT, this computes a one-dimensional spectrum of the z-transform along a curve.
    /// The difference is, here: the curve can be configured.
    /// The DFT follows the unit-circle in the z-domain, while the chirp-z-transform follows a configurable chirp-curve.
    fn czt_inplace<S>(&mut self, point: Complex<Self::ItemReal>, ratio: Complex<Self::ItemReal>)
    where
        S: SpectrumScaling;

    /// The inverse chirp z-transform.
    ///
    /// Implementation based on [Generalizing the inverse FFT off the unit circle (Vladimir Sukhoy & Alexander Stoytchev)](https://www.nature.com/articles/s41598-019-50234-9.pdf).
    ///
    /// Computes the inverse of the chirp z-transform. See [czt()](Czt::czt).
    ///
    /// # Comparison with the IDFT (inverse discrete fourier transform)
    ///
    /// If we set `ratio` to `e^(j2π/n)`, where `n` is the length of the sequence, and `point` to `1`, we obtain the IDFT.
    /// The IDFT is therefore a subset of the inverse chirp-z-transform. Using [idft()](crate::Dft::idft) should be preferred in that case.
    fn iczt_inplace<S>(&mut self, point: Complex<Self::ItemReal>, ratio: Complex<Self::ItemReal>)
    where
        S: SpectrumScaling;
}

impl<B, T> Czt for B
where
    B: IntoBulk<Item: ComplexFloat<Real = T>>,
    T: Float + FloatConst + 'static
{
    fn czt<S>(self, point: Complex<<Self::Item as ComplexFloat>::Real>, ratio: Complex<<Self::Item as ComplexFloat>::Real>) -> Self::Output
    where
        S: SpectrumScaling
    {
        let mut y = self.into_bulk().collect_nearest_complex();
        y.czt_inplace::<S>(point, ratio);
        y
    }

    fn iczt<S>(self, point: Complex<<Self::Item as ComplexFloat>::Real>, ratio: Complex<<Self::Item as ComplexFloat>::Real>) -> Self::Output
    where
        S: SpectrumScaling
    {
        let mut y = self.into_bulk().collect_nearest_complex();
        y.iczt_inplace::<S>(point, ratio);
        y
    }
}
impl<B, T> CztInplace for B
where
    B: for<'a> AsBulkMut<'a, Elem = Complex<T>> + ?Sized,
    T: Float + FloatConst + 'static
{
    fn czt_inplace<S>(&mut self, point: Complex<Self::ItemReal>, ratio: Complex<Self::ItemReal>)
    where
        S: SpectrumScaling
    {
        let this = unsafe { (&*self as *const Self).as_ref_unchecked() };
        let n = this.bulk().length();
        let nfft = length::value::next_power_of_two(length::value::convolved(n, n));

        let ratio_sqrt = ratio.sqrt();
        let w2 = bulks::range([(); 0], nfft)
            .map(|i| {
                let p = i as i32 + 1 - length::value::len(n) as i32;
                if let Some(pp) = p.checked_mul(p)
                {
                    ratio_sqrt.powi(pp)
                }
                else
                {
                    ratio_sqrt.powi(p).powi(p)
                }
            })
            .resize(nfft, Complex::zero())
            .collect_nearest_complex();
        let fw = w2.bulk().map(Complex::inv).resize(nfft, Complex::zero()).dft::<Summed>();

        let a_recip = point.recip();
        let mut apmk = Complex::one();
        let mut fg = this
            .bulk()
            .copied()
            .zip(&w2[length::value::len(n) - 1..])
            .map(|(mut g, &w)| {
                g = g * apmk * w;
                apmk = apmk * a_recip;
                g
            })
            .resize(nfft, Complex::zero())
            .dft::<Summed>();

        fg.bulk_mut().zip(fw).for_each(|(fg, fw)| *fg = *fg * fw);
        fg.idft_inplace::<Summed>();
        let gg = fg;
        //let gg = bulks::zip(fg, fw).map(|(fg, fw)| fg * fw).resize(nfft, Complex::zero()).idft::<Summed>();

        for (y, x) in gg
            .into_bulk()
            .zip(w2.bulk())
            .skip(length::value::saturating_sub(n, [(); 1]))
            .map(|(gg, w)| gg * w)
            .into_iter()
            .zip(self.bulk_mut())
        {
            *x = y
        }

        if let Some(norm) = S::dft_norm::<T>(n)
        {
            self.bulk_mut().for_each(|x| x._div_assign(norm))
        }
    }

    fn iczt_inplace<S>(&mut self, point: Complex<Self::ItemReal>, ratio: Complex<Self::ItemReal>)
    where
        S: SpectrumScaling
    {
        let this = unsafe { (&*self as *const Self).as_ref_unchecked() };
        let n = this.bulk().length();
        let nfft = length::value::next_power_of_two(length::value::convolved(n, n));
        let norm = S::dft_norm::<T>(n);

        let c = this
            .bulk_mut()
            .enumerate()
            .map(|(k, x)| {
                let wk = ratio.sqrt().powi(-(k as i32)).powi(k as i32);
                let scale = match norm
                {
                    Some(norm) => wk * norm,
                    None => wk
                };
                x._mul_assign(scale);
                wk
            })
            .collect_nearest_complex();

        let nn = length::value::len(n) as i32;
        let mut u = bulks::range([(); 0], n)
            .map(|k| {
                let uk = ratio.sqrt().powi(k as i32 * ((k as i32 - nn) * 2 + 1) + (nn - 1) * nn);
                if k % 2 == 0 { uk } else { -uk }
            })
            .resize(n, Zero::zero())
            .collect_nearest_complex();

        {
            let lp = {
                let mut p_sum = Complex::<T>::zero();
                let mut p_prod = Complex::<T>::one();
                bulks::once(Complex::<T>::one())
                    .chain(bulks::range([(); 1], n).map(|k| ratio.powi(k as i32) - Complex::<T>::one()))
                    .map(|p| {
                        let p_abs = p.norm();
                        p_sum._add_assign(Complex::from(p_abs).ln());
                        p_prod._mul_assign(p / p_abs);
                        p_sum
                            + Complex {
                                re: Zero::zero(),
                                im: p_prod.arg()
                            }
                    })
                    .resize(n, Zero::zero())
                    .collect_nearest_complex()
            };
            u.bulk_mut()
                .zip(lp.bulk().copied())
                .zip(lp.borrow().bulk().rev().copied())
                .for_each(|((u, lp), lp_rev): ((&mut Complex<T>, Complex<T>), Complex<T>)| u._div_assign((lp + lp_rev).exp()));
        }
        let u0 = u.bulk().first().copied().unwrap_or(Complex::zero());
        //println!("u = [{}]\n", u.bulk().map(|c| Complex {re: c.re.to_f64().unwrap(), im: c.im.to_f64().unwrap()}).map(|c| format!("{c:e}")).collect::<Vec<_>,
        // _>().join(", "));

        let uhat = bulks::once(Zero::zero())
            .chain(u.borrow().bulk().skip([(); 1]).copied().rev())
            .resize(n, Zero::zero())
            .collect_nearest_complex();
        let util = bulks::once(u0).resize(n, Zero::zero()).collect_nearest_complex();
        let z = bulks::repeat_n(Zero::zero(), n);

        let mut x1 = self.bulk().copied().resize(nfft, Zero::zero()).collect_nearest_complex();
        let mut x2 = x1.clone();
        //println!("x = [{}]\n", x1.bulk().map(|c| Complex {re: c.re.to_f64().unwrap(), im: c.im.to_f64().unwrap()}).map(|c| format!("{c:e}")).collect::<Vec<_>,
        // _>().join(", "));

        matmul_toeplitz(&mut x1, z.clone(), uhat.clone(), n);
        //println!("x1 = [{}]\n", x1.bulk().map(|c| Complex {re: c.re.to_f64().unwrap(), im: c.im.to_f64().unwrap()}).map(|c| format!("{c:e}")).collect::<Vec<_>,
        // _>().join(", "));

        matmul_toeplitz(&mut x1, uhat.clone(), z.clone(), n);
        //println!("x1 = [{}]\n", x1.bulk().map(|c| Complex {re: c.re.to_f64().unwrap(), im: c.im.to_f64().unwrap()}).map(|c| format!("{c:e}")).collect::<Vec<_>,
        // _>().join(", "));

        matmul_toeplitz(&mut x2, util.clone(), u.clone(), n);
        //println!("x2 = [{}]\n", x2.bulk().map(|c| Complex {re: c.re.to_f64().unwrap(), im: c.im.to_f64().unwrap()}).map(|c| format!("{c:e}")).collect::<Vec<_>,
        // _>().join(", "));

        matmul_toeplitz(&mut x2, u, util, n);
        //println!("x2 = [{}]\n", x2.bulk().map(|c| Complex {re: c.re.to_f64().unwrap(), im: c.im.to_f64().unwrap()}).map(|c| format!("{c:e}")).collect::<Vec<_>,
        // _>().join(", "));

        self.bulk_mut().zip(x1).zip(x2).for_each(|((x, x1), x2)| {
            *x = (x2 - x1) / u0;
        });
        let mut ak = Complex::<T>::one();
        self.bulk_mut().zip(c).for_each(|(x, wk)| {
            x._mul_assign(wk * ak);
            ak._mul_assign(point);
        })
    }
}

fn matmul_toeplitz<T, X, N>(x: &mut X, c: impl IntoBulk<Item = Complex<T>>, r: impl IntoBulk<Item = Complex<T>, IntoBulk: DoubleEndedBulk>, n: N)
where
    T: Float + FloatConst + 'static,
    X: for<'a> AsBulkMut<'a, Elem = Complex<T>>,
    N: LengthValue
{
    let nfft = x.bulk().length();
    let c = c.into_bulk();
    let r = r.into_bulk();
    let n = c.length();
    assert_eq!(n, r.length());
    let m = matmul_toeplitz_concat(c, r, nfft).dft::<Summed>().into_bulk();
    x.dft_inplace::<Summed>();
    assert_eq!(nfft, m.length());
    x.iter_mut().zip(m).for_each(|(x, m)| x._mul_assign(m));
    x.idft_inplace::<Summed>();
    x.bulk_mut().skip(n).for_each(|x| *x = Zero::zero());
}

fn matmul_toeplitz_concat<T, N, L1, L2>(
    c: impl IntoBulk<Item = T, IntoBulk: Bulk<MinLength = L1, MaxLength = L2>>,
    r: impl IntoBulk<Item = T, IntoBulk: DoubleEndedBulk<MinLength = L1, MaxLength = L2>>,
    nfft: N
) -> impl Bulk<Item = T, MinLength = N::Length<()>, MaxLength = N::Length<()>>
where
    T: Zero + Clone,
    N: LengthValue,
    L1: Length<Elem = ()>,
    L2: Length<Elem = ()>
{
    let c = c.into_bulk();
    let r = r.into_bulk();
    let cl = c.length();
    let rl = r.length();
    assert_eq!(cl, rl);
    let zeros = bulks::repeat_n(T::zero(), length::value::sub(length::value::add(nfft, [(); 1]), length::value::add(cl, rl)));
    c.chain(zeros).chain(r.skip(1).rev()).resize(nfft, Zero::zero())
}

#[cfg(test)]
mod test
{
    use core::f64::consts::TAU;

    use bulks::{Bulk, IntoBulk};
    use linspace::Linspace;
    use num_complex::Complex;
    use num_traits::One;

    use crate::{Czt, Dft, czt::matmul_toeplitz, scaling::Summed, tests};

    #[test]
    fn plot_czt()
    {
        const N: usize = 1024;
        const T: f64 = 1.0;
        const F: f64 = 220.0;
        const K: usize = 3;

        let x: [_; N] = core::array::from_fn(|i| (TAU * F * i as f64 / N as f64 * T).sin());

        let w = (0.0..TAU).linspace_array::<N>();
        let xf = core::array::from_fn::<_, K, _>(|i| {
            x.map(Complex::from)
                .czt::<Summed>(Complex::ONE * 2.0f64.powi(i as i32 + 1), Complex::cis(-TAU / N as f64))
        });

        ezplot::plot_curves("X(n*e^jw)", "plots/x_z_czt.png", xf.map(|xf| w.into_bulk().zip(xf.map(|xf| xf.norm())))).unwrap()
    }

    #[test]
    fn test_toeplitz()
    {
        let mut x = [1.0, 2.0, 3.0, 4.0].into_bulk().map(Complex::from).collect();
        let c = [0.5, 1.0, -0.5, -1.0].into_bulk().map(Complex::from).collect_array();
        let r = [0.5, 1.0, -0.5, -1.0].into_bulk().map(Complex::from).collect_array();

        matmul_toeplitz(&mut x, c, r, 32);

        println!("{x:?}")
    }

    #[test]
    fn test_czt()
    {
        fn czt_direct_unscaled(x: &mut [Complex<f64>], a: Complex<f64>, w: Complex<f64>)
        {
            let len = x.len();
            let mut zk = a;
            let y = (0..len)
                .map(|_| {
                    let mut zkn = Complex::one();
                    let y = x
                        .iter()
                        .map(|x| {
                            let y = x * zkn;
                            zkn /= zk;
                            y
                        })
                        .sum();
                    zk /= w;
                    y
                })
                .collect::<Vec<_>>();
            for (x, y) in x.iter_mut().zip(y)
            {
                *x = y
            }
        }

        let x = [1, 2, 3, 4, 5].map(|x| Complex::from(x as f64));

        let point = Complex::new(2.0, 0.0);
        let ratio = Complex::new(1.1, 0.1);

        let a = x.czt::<Summed>(point, ratio);
        let mut b = x;
        czt_direct_unscaled(&mut b, point, ratio);

        println!("{a:?}");
        println!("{b:?}");
        assert!(tests::approx_eq(&a, &b, 1e-5));
    }

    #[test]
    fn equals_dft()
    {
        let x = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11].map(|x| Complex::from(x as f64));

        let point = Complex::one();
        let rate = Complex::cis(-TAU / x.len() as f64);

        let y1 = x.dft::<Summed>();
        let y2 = x.czt::<Summed>(point, rate);

        println!("{y1:?}");
        println!("{y2:?}");
        assert!(tests::approx_eq(&y1, &y2, 1e-5))
    }

    #[test]
    fn identity()
    {
        let x = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11].map(|x| Complex::from(x as f64));

        let point = Complex::new(2.0, 0.0);
        let ratio = Complex::new(1.1, 0.1);

        let y = x.czt::<Summed>(point, ratio).iczt::<Summed>(point, ratio);

        println!("{y:?}");
        assert!(tests::approx_eq(&x, &y, 1e-5))
    }
}
