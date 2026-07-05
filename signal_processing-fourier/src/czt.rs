use core::borrow::{Borrow, BorrowMut};

use array_trait::length;
use bulks::{AsBulk, Bulk, CollectNearest, DoubleEndedBulk, IntoBulk};
use num_traits::{Float, FloatConst, One, Zero};
use num_complex::{Complex, ComplexFloat};

use crate::{Dft, SpectrumScaling, util::{AddAssignSpec, DivAssignSpec, MulAssignSpec}};

/// # Chirp z-transform
/// 
/// Computes a chirp-response within the z-transform.
pub trait Czt<T>: Dft<T>
where
    T: Float + FloatConst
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
    fn czt(&mut self, point: Complex<T>, ratio: Complex<T>)
    {
        self.czt_scaled(point, ratio, SpectrumScaling::default());
    }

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
    fn iczt(&mut self, point: Complex<T>, ratio: Complex<T>)
    {
        self.iczt_scaled(point, ratio, SpectrumScaling::default());
    }

    fn czt_scaled(&mut self, point: Complex<T>, ratio: Complex<T>, scaling: SpectrumScaling);
    fn iczt_scaled(&mut self, point: Complex<T>, ratio: Complex<T>, scaling: SpectrumScaling);
}
impl<B, T> Czt<T> for B
where
    for<'a> &'a mut B: IntoBulk<Item: BorrowMut<Complex<T>>>,
    B: ?Sized,
    T: Float + FloatConst + 'static
{
    fn czt_scaled(&mut self, point: Complex<T>, ratio: Complex<T>, scaling: SpectrumScaling)
    {
        let n = self.bulk_mut().length();
        let nfft = length::value::len(length::value::saturating_sub(length::value::mul(n, [(); 2]), [(); 1])).next_power_of_two();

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
            }).collect_nearest();
        let mut fw = w2.borrow()
            .bulk()
            .map(Complex::inv)
            .resize(nfft, Complex::zero())
            .collect::<Vec<_>, _>();
        fw.dft_scaled(SpectrumScaling::Summed);

        let a_recip = point.recip();
        let mut apmk = Complex::one();
        let mut fg: Vec<_> = self.bulk_mut()
            .map(|x| *x.borrow())
            .zip(&w2[length::value::len(n) - 1..])
            .map(|(mut g, &w)| {
                g = g*apmk*w;
                apmk = apmk*a_recip;
                g
            })
            .resize(nfft, Complex::zero())
            .collect();

        fg.dft_scaled(SpectrumScaling::Summed);
        let mut gg = fg.into_bulk()
            .zip(fw)
            .map(|(fg, fw)| fg*fw)
            .collect::<Vec<_>, _>();
        gg.idft_scaled(SpectrumScaling::Summed);

        for (y, mut x) in gg.into_bulk()
            .zip(w2.borrow())
            .skip(length::value::saturating_sub(n, [(); 1]))
            .map(|(gg, w)| gg*w)
            .into_iter()
            .zip(self.bulk_mut())
        {
            *x.borrow_mut() = y
        }

        if let Some(norm) = match scaling
        {
            SpectrumScaling::Summed => None,
            SpectrumScaling::Balanced => Some(Float::sqrt(T::from(length::value::len(n)).unwrap())),
            SpectrumScaling::Averaged => Some(T::from(length::value::len(n)).unwrap())
        }
        {
            self.bulk_mut().for_each(|mut x| x.borrow_mut()._div_assign(norm))
        }
    }
    fn iczt_scaled(&mut self, a: Complex<T>, w: Complex<T>, scaling: SpectrumScaling)
    {
        let len = self.bulk_mut().length();
        let nfft = length::value::len(length::value::saturating_sub(length::value::mul(len, [(); 2]), [(); 1])).next_power_of_two();

        if let Some(norm) = match scaling
        {
            SpectrumScaling::Summed => None,
            SpectrumScaling::Balanced => Some(Float::sqrt(T::from(length::value::len(len)).unwrap())),
            SpectrumScaling::Averaged => Some(T::from(length::value::len(len)).unwrap())
        }
        {
            self.bulk_mut().for_each(|mut x| x.borrow_mut()._mul_assign(norm))
        }
        
        let c = self.bulk_mut()
            .enumerate()
            .map(|(k, mut x)| {
                let wk = w.sqrt().powi(-(k as i32)).powi(k as i32);
                x.borrow_mut()._mul_assign(wk);
                wk
            }).collect::<Vec<_>, _>();

        let n = length::value::len(len);
        let mut u = bulks::range([(); 0], len)
            .map(|k| {
                let uk = w.sqrt().powi(k as i32*((k as i32 - n as i32)*2 + 1) + (n as i32 - 1) * n as i32);
                if k % 2 == 0
                {
                    uk
                }
                else
                {
                    -uk
                }
            }).collect::<Vec<_>, _>();

        let lp = {
            let mut p_sum = Complex::<T>::zero();
            let mut p_prod = Complex::<T>::one();
            bulks::once(Complex::<T>::one())
                .chain(bulks::range([(); 1], len)
                    .map(|k| w.powi(k as i32) - Complex::<T>::one())
                ).map(|p| {
                    let p_abs = p.norm();
                    p_sum._add_assign(Complex::from(p_abs).ln());
                    p_prod._mul_assign(p/p_abs);
                    p_sum + Complex { re: Zero::zero(), im: p_prod.arg() }
                }).collect::<Vec<_>, _>()
        };
        u.bulk_mut()
            .zip(lp.bulk())
            .zip(lp.bulk().rev())
            .for_each(|((u, lp), lp_rev)| u._div_assign((lp + lp_rev).exp()));
        let u0 = u.first().copied().unwrap_or(Complex::zero());
        //println!("u = [{}]\n", u.bulk().map(|c| Complex {re: c.re.to_f64().unwrap(), im: c.im.to_f64().unwrap()}).map(|c| format!("{c:e}")).collect::<Vec<_>, _>().join(", "));

        let uhat = bulks::once(Zero::zero())
            .chain(u.bulk()
                .skip([(); 1])
                .copied()
                .rev()
            ).collect::<Vec<_>, _>();
        let util = bulks::once(u0)
            .resize(len, Zero::zero())
            .collect::<Vec<_>, _>();
        let z = bulks::repeat_n(Zero::zero(), len);

        let mut x1 = self.bulk_mut()
            .map(|x| *x.borrow())
            .collect::<Vec<_>, _>();
        //println!("x = [{}]\n", x1.bulk().map(|c| Complex {re: c.re.to_f64().unwrap(), im: c.im.to_f64().unwrap()}).map(|c| format!("{c:e}")).collect::<Vec<_>, _>().join(", "));

        matmul_toeplitz(&mut x1, z.clone(), uhat.clone(), nfft);
        //println!("x1 = [{}]\n", x1.bulk().map(|c| Complex {re: c.re.to_f64().unwrap(), im: c.im.to_f64().unwrap()}).map(|c| format!("{c:e}")).collect::<Vec<_>, _>().join(", "));

        matmul_toeplitz(&mut x1, uhat.clone(), z.clone(), nfft);
        //println!("x1 = [{}]\n", x1.bulk().map(|c| Complex {re: c.re.to_f64().unwrap(), im: c.im.to_f64().unwrap()}).map(|c| format!("{c:e}")).collect::<Vec<_>, _>().join(", "));

        let mut x2 = self.bulk_mut()
            .map(|x| *x.borrow())
            .collect::<Vec<_>, _>();

        matmul_toeplitz(&mut x2, util.clone(), u.clone(), nfft);
        //println!("x2 = [{}]\n", x2.bulk().map(|c| Complex {re: c.re.to_f64().unwrap(), im: c.im.to_f64().unwrap()}).map(|c| format!("{c:e}")).collect::<Vec<_>, _>().join(", "));

        matmul_toeplitz(&mut x2, u, util, nfft);
        //println!("x2 = [{}]\n", x2.bulk().map(|c| Complex {re: c.re.to_f64().unwrap(), im: c.im.to_f64().unwrap()}).map(|c| format!("{c:e}")).collect::<Vec<_>, _>().join(", "));

        self.bulk_mut()
            .zip(x1)
            .zip(x2)
            .for_each(|((mut x, x1), x2)| {
                *x.borrow_mut() = (x2 - x1)/u0;
            });
        let mut ak = Complex::<T>::one();
        self.bulk_mut()
            .zip(c)
            .for_each(|(mut x, wk)| {
                x.borrow_mut()._mul_assign(wk*ak);
                ak._mul_assign(a);
            })
    }
}

fn matmul_toeplitz<T>(x: &mut Vec<Complex<T>>, c: impl IntoBulk<Item = Complex<T>>, r: impl IntoBulk<Item = Complex<T>, IntoBulk: DoubleEndedBulk>, nfft: usize)
where
    T: Float + FloatConst + 'static
{
    let n = x.len();
    let c = c.into_bulk();
    let r = r.into_bulk();
    assert_eq!(n, c.len());
    assert_eq!(n, r.len());
    x.resize(nfft, Zero::zero());
    let mut m = matmul_toeplitz_concat(c, r, nfft)
        .collect::<Vec<_>>();
    x.dft_scaled(SpectrumScaling::Summed);
    m.dft_scaled(SpectrumScaling::Summed);
    assert_eq!(x.len(), m.len());
    x.iter_mut()
        .zip(m)
        .for_each(|(x, m)| x._mul_assign(m));
    x.idft_scaled(SpectrumScaling::Summed);
    x.resize(n, Zero::zero());
}

fn matmul_toeplitz_concat<T>(c: impl IntoBulk<Item = T>, r: impl IntoBulk<Item = T, IntoBulk: DoubleEndedBulk>, nfft: usize) -> impl Iterator<Item = T>
where
    T: Zero + Clone
{
    let c = c.into_iter();
    let r = r.into_iter();
    assert_eq!(c.len(), r.len());
    let n = c.len() + r.len() - 1;
    c.chain(bulks::repeat_n(T::zero(), nfft - n)).chain(r.skip(1).rev())
}

fn poly2_product<I, T>(iter: I) -> Vec<T>
where
    I: IntoIterator<Item = [T; 2]>,
    T: ComplexFloat
{
    let mut m = iter.into_iter();
    if let Some([m0, m1]) = m.next()
    {
        m.fold(vec![m0, m1], |mut v, [m0, m1]| {
            if let Some(v0) = v.first_mut()
            {
                let mut v0 = core::mem::replace(v0, *v0*m0);
                for v1 in v.bulk_mut()
                    .skip([(); 1])
                {
                    let v0 = core::mem::replace(&mut v0, *v1);
                    v1._mul_assign(m0);
                    v1._add_assign(v0*m1)
                }
                v.push(v0*m1);
            }
            v
        })
    }
    else
    {
        vec![T::one()]
    }
}

#[cfg(test)]
mod test
{
    use core::f64::consts::TAU;

    use bulks::{Bulk, IntoBulk};
    use linspace::Linspace;
    use num_complex::Complex;
    use num_traits::One;

    use crate::{Czt, Dft, SpectrumScaling, czt::{matmul_toeplitz, poly2_product}, tests};

    #[test]
    fn plot_czt()
    {
        const N: usize = 1024;
        const T: f64 = 1.0;
        const F: f64 = 220.0;
        const K: usize = 3;
        
        let x: [_; N] = core::array::from_fn(|i| (TAU*F*i as f64/N as f64*T).sin());

        let w = (0.0..TAU).linspace_array::<N>();
        let xf = core::array::from_fn::<_, K, _>(|i| {
            let mut xf = x.map(Complex::from);
            xf.czt(Complex::ONE*2.0f64.powi(i as i32 + 1), Complex::cis(-TAU/N as f64));
            xf
        });

        ezplot::plot_curves("X(n*e^jw)", "plots/x_z_czt.png", xf.map(|xf| w.into_bulk().zip(xf.map(|xf| xf.norm())))).unwrap()
    }

    #[test]
    fn test_toeplitz()
    {
        let mut x = [1.0, 2.0, 3.0, 4.0].into_bulk().map(|x| Complex::from(x)).collect();
        let c = [0.5, 1.0, -0.5, -1.0].into_bulk().map(|x| Complex::from(x)).collect_array();
        let r = [0.5, 1.0, -0.5, -1.0].into_bulk().map(|x| Complex::from(x)).collect_array();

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
            let y = (0..len).map(|_| {
                let mut zkn = Complex::one();
                let y = x.iter()
                    .map(|x| {
                        let y = x*zkn;
                        zkn /= zk;
                        y
                    }).sum();
                zk /= w;
                y
            }).collect::<Vec<_>>();
            for (x, y) in x.iter_mut()
                .zip(y)
            {
                *x = y
            }
        }

        let mut x = [1, 2, 3, 4, 5].map(|x| Complex::from(x as f64));

        let mut y = x;

        let point = Complex::new(2.0, 0.0);
        let ratio = Complex::new(1.1, 0.1);

        x.czt_scaled(point, ratio, SpectrumScaling::Summed);
        czt_direct_unscaled(&mut y, point, ratio);

        println!("{x:?}");
        println!("{y:?}");
        assert!(tests::approx_eq(&x, &y, 1e-5));
    }

    #[test]
    fn equals_dft()
    {
        let x = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11].map(|x| Complex::from(x as f64));

        let point = Complex::one();
        let rate = Complex::cis(-TAU/x.len() as f64);

        let mut y1 = x;
        let mut y2 = x;
        y1.dft();
        y2.czt(point, rate);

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

        let mut y = x;
        y.czt(point, ratio);
        y.iczt(point, ratio);

        println!("{y:?}");
        assert!(tests::approx_eq(&x, &y, 1e-5))
    }

    #[test]
    fn test_poly2_product()
    {
        let a = [[1, 2], [1, 1], [1, -1]].map(|a| a.map(|x| x as f64));

        let b = poly2_product(a);

        println!("{b:?}")
    }
}