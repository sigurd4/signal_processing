use array_trait::length;
use bulks::{AsBulk, Bulk, IntoBulk};
use num_complex::{ComplexFloat};
use num_traits::One;
use crate::{Permute, SpectrumScaling, Temp, util::{CollectNearestFloat, Collection, RealDiv, RealMul, fst_i, fst_ii, fst_iii, fst_iv}};

pub trait Dst: IntoBulk<Item: ComplexFloat>
{
    type Output: DstInplace + Collection<Self::Item>;

    #[must_use]
    fn dst_i<S>(self) -> Self::Output
    where
        S: SpectrumScaling;
    #[must_use]
    fn idst_i<S>(self) -> Self::Output
    where
        S: SpectrumScaling;

    #[must_use]
    fn dst_ii<S>(self) -> Self::Output
    where
        S: SpectrumScaling;
    #[must_use]
    fn idst_ii<S>(self) -> Self::Output
    where
        S: SpectrumScaling;

    #[must_use]
    fn dst_iii<S>(self) -> Self::Output
    where
        S: SpectrumScaling;
    #[must_use]
    fn idst_iii<S>(self) -> Self::Output
    where
        S: SpectrumScaling;

    #[must_use]
    fn dst_iv<S>(self) -> Self::Output
    where
        S: SpectrumScaling;
    #[must_use]
    fn idst_iv<S>(self) -> Self::Output
    where
        S: SpectrumScaling;
}
/// # Discrete sine-transform
/// 
/// The discrete sine-transform is the real-valued fourier transform of the odd extension of a sequence.
/// 
/// While there is only one continuous sine-transform, due to the nature of how quantized signals can be mirrored there are four types of DSTs in total.
/// 
/// ## DST I
/// 
/// For input `[a, b, c]`, it's equivalent to the DFT of `[0, a, b, c, 0, -c, -b, -a]`.
/// 
/// The DST I is orthogonal, i.e. it's its own inverse (assuming balanced scaling).
/// 
/// ## DST II
/// 
/// The DST III is its inverse (assuming balanced scaling).
/// 
/// ## DST III
/// 
/// The DST II is its inverse (assuming balanced scaling).
/// 
/// ## DST IV
/// 
/// The DST IV is orthogonal, i.e. it's its own inverse (assuming balanced scaling).
pub trait DstInplace: Permute
{
    /// The type I discrete sine-transform.
    /// 
    /// The DST I is its own inverse (assuming balanced scaling).
    fn dst_i_inplace<S>(&mut self)
    where
        S: SpectrumScaling;
    fn idst_i_inplace<S>(&mut self)
    where
        S: SpectrumScaling
    {
        self.dst_i_inplace::<S::Inverse>()
    }
    /// The type II discrete sine-transform.
    /// 
    /// The DST III is its inverse (assuming balanced scaling).
    fn dst_ii_inplace<S>(&mut self)
    where
        S: SpectrumScaling;
    fn idst_ii_inplace<S>(&mut self)
    where
        S: SpectrumScaling
    {
        self.dst_iii_inplace::<S::Inverse>()
    }
    /// The type III discrete sine-transform.
    /// 
    /// The DST II is its inverse (assuming balanced scaling).
    fn dst_iii_inplace<S>(&mut self)
    where
        S: SpectrumScaling;
    fn idst_iii_inplace<S>(&mut self)
    where
        S: SpectrumScaling
    {
        self.dst_ii_inplace::<S::Inverse>()
    }
    /// The type IV discrete sine-transform.
    /// 
    /// The DST IV is its own inverse (assuming balanced scaling).
    fn dst_iv_inplace<S>(&mut self)
    where
        S: SpectrumScaling;
    fn idst_iv_inplace<S>(&mut self)
    where
        S: SpectrumScaling
    {
        self.dst_iv_inplace::<S::Inverse>()
    }
}

impl<B, T> Dst for B
where
    B: IntoBulk<Item = T>,
    T: ComplexFloat + 'static
{
    type Output = <B::IntoBulk as CollectNearestFloat>::Output;

    fn dst_i<S>(self) -> Self::Output
    where
        S: SpectrumScaling
    {
        let mut y = self.into_bulk()
            .collect_nearest_float();
        y.dst_i_inplace::<S>();
        y
    }
    fn idst_i<S>(self) -> Self::Output
    where
        S: SpectrumScaling
    {
        let mut y = self.into_bulk()
            .collect_nearest_float();
        y.idst_i_inplace::<S>();
        y
    }

    fn dst_ii<S>(self) -> Self::Output
    where
        S: SpectrumScaling
    {
        let mut y = self.into_bulk()
            .collect_nearest_float();
        y.dst_ii_inplace::<S>();
        y
    }
    fn idst_ii<S>(self) -> Self::Output
    where
        S: SpectrumScaling
    {
        let mut y = self.into_bulk()
            .collect_nearest_float();
        y.idst_ii_inplace::<S>();
        y
    }
    
    fn dst_iii<S>(self) -> Self::Output
    where
        S: SpectrumScaling
    {
        let mut y = self.into_bulk()
            .collect_nearest_float();
        y.dst_iii_inplace::<S>();
        y
    }
    fn idst_iii<S>(self) -> Self::Output
    where
        S: SpectrumScaling
    {
        let mut y = self.into_bulk()
            .collect_nearest_float();
        y.idst_iii_inplace::<S>();
        y
    }

    fn dst_iv<S>(self) -> Self::Output
    where
        S: SpectrumScaling
    {
        let mut y = self.into_bulk()
            .collect_nearest_float();
        y.dst_iv_inplace::<S>();
        y
    }
    fn idst_iv<S>(self) -> Self::Output
    where
        S: SpectrumScaling
    {
        let mut y = self.into_bulk()
            .collect_nearest_float();
        y.idst_iv_inplace::<S>();
        y
    }
}
impl<B, T> DstInplace for B
where
    for<'a> &'a mut B: IntoBulk<Item = &'a mut T>,
    B: ?Sized,
    T: ComplexFloat + 'static
{
    fn dst_i_inplace<S>(&mut self)
    where
        S: SpectrumScaling
    {
        let len = self.bulk_mut().length();
        let len_p1 = length::value::add(len, [(); 1]);

        fst_i::fst_i_unscaled(&mut Temp::new(self));
        
        if let Some(norm) = S::dft_half_norm(len_p1)
        {
            self.bulk_mut()
                .map(|x| (*x, x))
                .for_each(|(x, y)| *y = x._real_div(norm));
        }
    }
    fn dst_ii_inplace<S>(&mut self)
    where
        S: SpectrumScaling
    {
        let len = self.bulk_mut().length();
        let len_m1 = length::value::saturating_sub(len, [(); 1]);

        fst_ii::fst_ii_unscaled(&mut Temp::new(self));
        
        if let Some(norm) = S::ortho_term_norm()
        {
            self.bulk_mut()
                .skip(len_m1)
                .map(|x| (*x, x))
                .for_each(|(x, y)| *y = x._real_div(norm));
        }
        if let Some(norm) = S::dft_half_norm(len)
        {
            self.bulk_mut()
                .map(|x| (*x, x))
                .for_each(|(x, y)| *y = x._real_div(norm));
        }
    }
    fn dst_iii_inplace<S>(&mut self)
    where
        S: SpectrumScaling
    {
        let len = self.bulk_mut().length();
        let len_m1 = length::value::saturating_sub(len, [(); 1]);

        let one = T::Real::one();
        let two = one + one;

        self.bulk_mut()
            .take(len_m1)
            .map(|x| (*x, x))
            .for_each(|(x, y)| *y = x._real_mul(two));
        if let Some(norm) = S::ortho_term_norm()
        {
            self.bulk_mut()
                .skip(len_m1)
                .map(|x| (*x, x))
                .for_each(|(x, y)| *y = x._real_mul(norm));
        }

        fst_iii::fst_iii_unscaled(&mut Temp::new(self));
        
        if let Some(norm) = S::dft_half_norm(len)
        {
            self.bulk_mut()
                .map(|x| (*x, x))
                .for_each(|(x, y)| *y = x._real_div(norm));
        }
    }
    fn dst_iv_inplace<S>(&mut self)
    where
        S: SpectrumScaling
    {
        let len = self.bulk_mut().length();

        fst_iv::fst_iv_unscaled(&mut Temp::new(self));
        
        if let Some(norm) = S::dft_half_norm(len)
        {
            self.bulk_mut()
                .map(|x| (*x, x))
                .for_each(|(x, y)| *y = x._real_div(norm));
        }
    }
}

#[cfg(test)]
mod test
{
    use core::f64::consts::{PI, SQRT_2, TAU};

    use bulks::{AsBulk, Bulk, IntoBulk};
    use linspace::Linspace;

    use crate::{Dct, DctInplace, Dst, SpectrumScaling, scaling::{Mean, Orthogonal, Summed}, tests};

    #[test]
    fn plot_dst()
    {
        const N: usize = 1024;
        const T: f64 = 1.0;
        const F: f64 = 220.0;
        
        let x: [_; N] = core::array::from_fn(|i| (TAU*F*i as f64/N as f64*T).sin());

        let w = (0.0..TAU).linspace_array::<N>();
        let xf = [
            x.dst_i::<Summed>(),
            x.dst_ii::<Summed>(),
            x.dst_iii::<Summed>(),
            x.dst_iv::<Summed>()
        ];

        ezplot::plot_curves("X(e^jw)", "plots/x_z_dst.png", xf.map(|xf| w.into_bulk().zip(xf)))
            .unwrap()
    }

    fn identities<S>()
    where
        S: SpectrumScaling
    {
        let a = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]
            .into_bulk()
            .map(|x| x as f32)
            .collect_array();

        let b = a.dst_i::<S>().idst_i::<S>();

        println!("{b:?}");
        assert!(tests::approx_eq(&a, &b, 1e-5));

        let b = a.dst_ii::<S>().idst_ii::<S>();

        println!("{b:?}");
        assert!(tests::approx_eq(&a, &b, 1e-5));

        let b = a.dst_iii::<S>().idst_iii::<S>();

        println!("{b:?}");
        assert!(tests::approx_eq(&a, &b, 1e-5));

        let b = a.dst_iv::<S>().idst_iv::<S>();

        println!("{b:?}");
        assert!(tests::approx_eq(&a, &b, 1e-5));
    }

    #[test]
    fn identities_summed()
    {
        identities::<Summed>();
    }

    #[test]
    fn identities_orthogonal()
    {
        identities::<Orthogonal>();
    }

    #[test]
    fn identities_mean()
    {
        identities::<Mean>();
    }

    #[test]
    fn test_dst_i()
    {
        let a = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]
            .into_bulk()
            .map(|x| x as f64)
            .collect_array();

        fn dst_i_direct_unscaled(x: &mut [f64])
        {
            let l = x.len();
            let y: Vec<_> = (0..l)
                .map(|k| x.iter()
                        .enumerate()
                        .map(|(n, xn)| xn*(PI*(n + 1) as f64*(k + 1) as f64/(l + 1) as f64).sin())
                        .sum::<f64>()
                ).collect();
            
            for (x, y) in x.iter_mut()
                .zip(y)
            {
                *x = y
            }
        }
        fn dst_i_direct(x: &mut [f64])
        {
            let l = x.len();
            dst_i_direct_unscaled(x);
            for x in x
            {
                *x *= (2.0/(l + 1) as f64).sqrt()
            }
        }

        let b = a.dst_i::<Summed>();
        let mut c = a;
        dst_i_direct_unscaled(&mut c);

        println!("{b:?}");
        println!("{c:?}");
        assert!(tests::approx_eq(&b, &c, 1e-5));

        let b = a.dst_i::<Orthogonal>();
        let mut c = a;
        dst_i_direct(&mut c);

        println!("{b:?}");
        println!("{c:?}");
        assert!(tests::approx_eq(&b, &c, 1e-5));
    }

    #[test]
    fn test_dst_ii()
    {
        let a = [1, 2, 3, 4, 5, 6, 7, 8]
            .into_bulk()
            .map(|x| x as f64)
            .collect_array();

        fn dst_ii_direct_unscaled(x: &mut [f64])
        {
            let l = x.len();
            let y: Vec<_> = (0..l)
                .map(|k| x.iter()
                        .enumerate()
                        .map(|(n, xn)| xn*(PI*(n as f64 + 0.5)*(k + 1) as f64/l as f64).sin())
                        .sum::<f64>()
                ).collect();
            
            for (x, y) in x.iter_mut()
                .zip(y)
            {
                *x = y
            }
        }
        fn dst_ii_direct(x: &mut [f64])
        {
            let l = x.len();
            dst_ii_direct_unscaled(x);
            x[l - 1] /= SQRT_2;
            for x in x
            {
                *x *= (2.0/l as f64).sqrt()
            }
        }

        let b = a.dst_ii::<Summed>();
        let mut c = a;
        dst_ii_direct_unscaled(&mut c);

        println!("{b:?}");
        println!("{c:?}");
        assert!(tests::approx_eq(&b, &c, 1e-5));

        let b = a.dst_ii::<Orthogonal>();
        let mut c = a;
        dst_ii_direct(&mut c);

        println!("{b:?}");
        println!("{c:?}");
        assert!(tests::approx_eq(&b, &c, 1e-5));
    }

    #[test]
    fn test_dst_iii()
    {
        let a = [1, 2, 3, 4, 5, 6, 7, 8]
            .into_bulk()
            .map(|x| x as f64)
            .collect_array();

        fn dst_iii_direct_unscaled(x: &mut [f64])
        {
            let l = x.len();
            let first_term = [
                0.5*x[l - 1],
                -0.5*x[l - 1]
            ];
            let y: Vec<_> = (0..l)
                .map(|k| first_term[k % 2]
                    + x.iter()
                        .take(l - 1)
                        .enumerate()
                        .map(|(n, xn)| xn*(PI*(n + 1) as f64*(k as f64 + 0.5)/l as f64).sin())
                        .sum::<f64>()
                ).collect();
            
            for (x, y) in x.iter_mut()
                .zip(y)
            {
                *x = y
            }
        }
        fn dst_iii_direct(x: &mut [f64])
        {
            let l = x.len();
            x[l - 1] *= SQRT_2;
            dst_iii_direct_unscaled(x);
            for x in x
            {
                *x *= (2.0/l as f64).sqrt()
            }
        }

        let b = a.dst_iii::<Summed>();
        let mut c = a;
        dst_iii_direct_unscaled(&mut c);

        println!("{b:?}");
        println!("{c:?}");
        assert!(tests::approx_eq(&b, &c, 1e-5));

        let b = a.dst_iii::<Orthogonal>();
        let mut c = a;
        dst_iii_direct(&mut c);

        println!("{b:?}");
        println!("{c:?}");
        assert!(tests::approx_eq(&b, &c, 1e-5));
    }

    #[test]
    fn test_dst_iv()
    {
        let a = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]
            .into_bulk()
            .map(|x| x as f64)
            .collect_array();

        fn dst_iv_direct_unscaled(x: &mut [f64])
        {
            let l = x.len();
            let y: Vec<_> = (0..l)
                .map(|k| x.iter()
                        .enumerate()
                        .map(|(n, xn)| xn*(PI*(n as f64 + 0.5)*(k as f64 + 0.5)/l as f64).sin())
                        .sum::<f64>()
                ).collect();
            
            for (x, y) in x.iter_mut()
                .zip(y)
            {
                *x = y
            }
        }
        fn dst_iv_direct(x: &mut [f64])
        {
            let l = x.len();
            dst_iv_direct_unscaled(x);
            for x in x
            {
                *x *= (2.0/l as f64).sqrt()
            }
        }

        let b = a.dst_iv::<Summed>();
        let mut c = a;
        dst_iv_direct_unscaled(&mut c);

        println!("{b:?}");
        println!("{c:?}");
        assert!(tests::approx_eq(&b, &c, 1e-5));

        let b = a.dst_iv::<Orthogonal>();
        let mut c = a;
        dst_iv_direct(&mut c);

        println!("{b:?}");
        println!("{c:?}");
        assert!(tests::approx_eq(&b, &c, 1e-5));
    }

    #[test]
    fn from_dct_ii()
    {
        let a = [1, 2, 3, 4, 5, 6, 7, 8]
            .into_bulk()
            .map(|x| x as f32)
            .collect_array();

        let s = a.dst_ii::<Summed>();

        let mut c = a;
        c.bulk_mut()
            .skip(1)
            .step_by(2)
            .for_each(|x| *x = -*x);
        c.dct_ii_inplace::<Summed>();
        c.reverse();

        println!("{s:?}");
        println!("{c:?}");
        assert!(tests::approx_eq(&c, &s, 1e-5));
    }

    #[test]
    fn from_dct_iii()
    {
        let a = [1, 2, 3, 4, 5, 6]
            .into_bulk()
            .map(|x| x as f32)
            .collect_array();

        let s = a.dst_iii::<Summed>();

        let mut c = a.into_bulk()
            .rev()
            .dct_iii::<Summed>();
        c.bulk_mut()
            .skip(1)
            .step_by(2)
            .for_each(|x| *x = -*x);

        println!("{s:?}");
        println!("{c:?}");
        assert!(tests::approx_eq(&s, &c, 1e-5));
    }

    #[test]
    fn from_dct_iv()
    {
        let a = [1, 2, 3, 4, 5]
            .into_bulk()
            .map(|x| x as f32)
            .collect_array();

        let s = a.dst_iv::<Summed>();

        let mut c = a.into_bulk()
            .rev()
            .dct_iv::<Summed>();
        c.bulk_mut()
            .skip(1)
            .step_by(2)
            .for_each(|x| *x = -*x);

        println!("{s:?}");
        println!("{c:?}");
        assert!(tests::approx_eq(&s, &c, 1e-5));
    }
}
