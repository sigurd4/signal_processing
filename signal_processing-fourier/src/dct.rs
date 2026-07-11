use core::borrow::BorrowMut;

use array_trait::length;
use bulks::{AsBulk, Bulk, IntoBulk};
use num_complex::ComplexFloat;
use num_traits::One;
use crate::{Permute, SpectrumScaling, Temp, util::{RealDiv, RealMul, fct_i, fct_ii, fct_iii, fct_iv}};

/// # Discrete cosine-transform
/// 
/// The discrete cosine-transform is the real-valued fourier transform of the even extension of a sequence.
/// 
/// While there is only one continuous cosine-transform, due to the nature of how quantized signals can be mirrored there are four types of DCTs in total.
/// 
/// ## DCT I
/// 
/// For input `[a, b, c]`, it's equivalent to the DFT of `[a, b, c, b]`.
/// 
/// The DCT I is orthogonal, i.e. it's its own inverse (assuming balanced scaling).
/// 
/// ## DCT II
/// 
/// The DCT III is its inverse (assuming balanced scaling).
/// 
/// ## DCT III
/// 
/// The DCT II is its inverse (assuming balanced scaling).
/// 
/// ## DCT IV
/// 
/// The DCT IV is orthogonal, i.e. it's its own inverse (assuming balanced scaling).
pub trait Dct<T>: Permute<T>
where
    T: ComplexFloat
{
    /// The type I discrete cosine-transform.
    /// 
    /// The DCT I is its own inverse (assuming balanced scaling).
    fn dct_i<S>(&mut self)
    where
        S: SpectrumScaling;
    fn idct_i<S>(&mut self)
    where
        S: SpectrumScaling
    {
        self.dct_i::<S::Inverse>();
    }
    /// The type II discrete cosine-transform.
    /// 
    /// The DCT III is its inverse (assuming balanced scaling).
    fn dct_ii<S>(&mut self)
    where
        S: SpectrumScaling;
    fn idct_ii<S>(&mut self)
    where
        S: SpectrumScaling
    {
        self.dct_iii::<S::Inverse>();
    }
    /// The type III discrete cosine-transform.
    /// 
    /// The DCT II is its inverse (assuming balanced scaling).
    fn dct_iii<S>(&mut self)
    where
        S: SpectrumScaling;
    fn idct_iii<S>(&mut self)
    where
        S: SpectrumScaling
    {
        self.dct_ii::<S::Inverse>();
    }
    /// The type IV discrete cosine-transform.
    /// 
    /// The DCT IV is its own inverse (assuming balanced scaling).
    fn dct_iv<S>(&mut self)
    where
        S: SpectrumScaling;
    fn idct_iv<S>(&mut self)
    where
        S: SpectrumScaling
    {
        self.dct_iv::<S::Inverse>();
    }
}
impl<B, T> Dct<T> for B
where
    for<'a> &'a mut B: IntoBulk<Item: BorrowMut<T>>,
    B: ?Sized,
    T: ComplexFloat + 'static
{
    fn dct_i<S>(&mut self)
    where
        S: SpectrumScaling
    {
        let len = self.bulk_mut().length();
        let len_m1 = length::value::saturating_sub(len, [(); 1]);

        if let Some(norm) = S::ortho_term_norm()
        {
            self.bulk_mut()
                .map(|mut x| (*x.borrow_mut(), x))
                .step_by(len_m1)
                .for_each(|(x, mut y)| *y.borrow_mut() = x._real_mul(norm))
        }

        fct_i::fct_i_unscaled(&mut Temp::new(self));

        if let Some(norm) = S::ortho_term_norm()
        {
            self.bulk_mut()
                .map(|mut x| (*x.borrow_mut(), x))
                .step_by(len_m1)
                .for_each(|(x, mut y)| *y.borrow_mut() = x._real_div(norm))
        }
        if let Some(norm) = S::dft_half_norm(len_m1)
        {
            self.bulk_mut()
                .map(|mut x| (*x.borrow_mut(), x))
                .for_each(|(x, mut y)| *y.borrow_mut() = x._real_div(norm));
        }
    }
    fn dct_ii<S>(&mut self)
    where
        S: SpectrumScaling
    {
        let len = self.bulk_mut().length();

        fct_ii::fct_ii_unscaled(&mut Temp::new(self));

        if let Some(norm) = S::ortho_term_norm()
        {
            self.bulk_mut()
                .map(|mut x| (*x.borrow_mut(), x))
                .take([(); 1])
                .for_each(|(x, mut y)| *y.borrow_mut() = x._real_div(norm))
        }
        if let Some(norm) = S::dft_half_norm(len)
        {
            self.bulk_mut()
                .map(|mut x| (*x.borrow_mut(), x))
                .for_each(|(x, mut y)| *y.borrow_mut() = x._real_div(norm));
        }
    }
    fn dct_iii<S>(&mut self)
    where
        S: SpectrumScaling
    {
        let len = self.bulk_mut().length();

        let one = T::Real::one();
        let two = one + one;

        if let Some(norm) = S::ortho_term_norm()
        {
            self.bulk_mut()
                .map(|mut x| (*x.borrow_mut(), x))
                .take([(); 1])
                .for_each(|(x, mut y)| *y.borrow_mut() = x._real_mul(norm))
        }
        self.bulk_mut()
            .map(|mut x| (*x.borrow_mut(), x))
            .skip([(); 1])
            .for_each(|(x, mut y)| *y.borrow_mut() = x._real_mul(two));

        fct_iii::fct_iii_unscaled(&mut Temp::new(self));
        
        if let Some(norm) = S::dft_half_norm(len)
        {
            self.bulk_mut()
                .map(|mut x| (*x.borrow_mut(), x))
                .for_each(|(x, mut y)| *y.borrow_mut() = x._real_div(norm));
        }
    }
    fn dct_iv<S>(&mut self)
    where
        S: SpectrumScaling
    {
        let len = self.bulk_mut().length();

        fct_iv::fct_iv_unscaled(&mut Temp::new(self));
        
        if let Some(norm) = S::dft_half_norm(len)
        {
            self.bulk_mut()
                .map(|mut x| (*x.borrow_mut(), x))
                .for_each(|(x, mut y)| *y.borrow_mut() = x._real_div(norm));
        }
    }
}

#[cfg(test)]
mod test
{
    use core::f64::consts::{PI, SQRT_2, TAU};

    use bulks::{AsBulk, Bulk, IntoBulk};
    use linspace::Linspace;

    use crate::{Dct, Dst, SpectrumScaling, scaling::{Mean, Orthogonal, Summed}, tests};

    #[test]
    fn plot_dct()
    {
        const N: usize = 1024;
        const T: f64 = 1.0;
        const F: f64 = 220.0;
        
        let x: [_; N] = core::array::from_fn(|i| (TAU*F*i as f64/N as f64*T).sin());

        let w = (0.0..TAU).linspace_array::<N>();
        let xf = [
            { let mut y = x; y.dct_i::<Summed>(); y },
            { let mut y = x; y.dct_ii::<Summed>(); y },
            { let mut y = x; y.dct_iii::<Summed>(); y },
            { let mut y = x; y.dct_iv::<Summed>(); y }
        ];

        ezplot::plot_curves("X(e^jw)", "plots/x_z_dct.png", xf.map(|xf| w.into_bulk().zip(xf)))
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

        let mut b = a;
        b.dct_i::<S>();
        b.idct_i::<S>();

        println!("{b:?}");
        assert!(tests::approx_eq(&a, &b, 1e-5));

        let mut b = a;
        b.dct_ii::<S>();
        b.idct_ii::<S>();

        println!("{b:?}");
        assert!(tests::approx_eq(&a, &b, 1e-5));

        let mut b = a;
        b.dct_iii::<S>();
        b.idct_iii::<S>();

        println!("{b:?}");
        assert!(tests::approx_eq(&a, &b, 1e-5));

        let mut b = a;
        b.dct_iv::<S>();
        b.idct_iv::<S>();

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
    fn test_dct_i()
    {
        let a = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]
            .into_bulk()
            .map(|x| x as f64)
            .collect_array();

        fn dct_i_direct_unscaled(x: &mut [f64])
        {
            let l = x.len();
            if let Some(x_first) = x.first().copied()
                && let Some(x_last) = x.last().copied()
            {
                let first_term = [
                    x_first.midpoint(x_last),
                    x_first.midpoint(-x_last)
                ];
                let y: Vec<_> = (0..l)
                    .map(|k| first_term[k % 2]
                        + x[..l - 1].iter()
                            .enumerate()
                            .skip(1)
                            .map(|(n, xn)| xn*(PI*k as f64*n as f64/(l - 1) as f64).cos())
                            .sum::<f64>()
                    ).collect();
                
                for (x, y) in x.iter_mut()
                    .zip(y)
                {
                    *x = y
                }
            }
        }
        fn dct_i_direct(x: &mut [f64])
        {
            let l = x.len();
            x[0] *= SQRT_2;
            x[l - 1] *= SQRT_2;
            dct_i_direct_unscaled(x);
            for x in x.iter_mut()
            {
                *x *= (2.0/(l - 1) as f64).sqrt()
            }
            x[0] /= SQRT_2;
            x[l - 1] /= SQRT_2;
        }

        let mut b = a;
        let mut c = a;
        b.dct_i::<Summed>();
        dct_i_direct_unscaled(&mut c);

        println!("{b:?}");
        println!("{c:?}");
        assert!(tests::approx_eq(&b, &c, 1e-5));

        let mut b = a;
        let mut c = a;
        b.dct_i::<Orthogonal>();
        dct_i_direct(&mut c);

        println!("{b:?}");
        println!("{c:?}");
        assert!(tests::approx_eq(&b, &c, 1e-5));
    }

    #[test]
    fn test_dct_ii()
    {
        let a = [1, 2, 3, 4, 5, 6, 7, 8]
            .into_bulk()
            .map(|x| x as f64)
            .collect_array();

        fn dct_ii_direct_unscaled(x: &mut [f64])
        {
            let l = x.len();
            let y: Vec<_> = (0..l)
                .map(|k| x.iter()
                        .enumerate()
                        .map(|(n, xn)| xn*(PI*k as f64*(n as f64 + 0.5)/l as f64).cos())
                        .sum::<f64>()
                ).collect();
            
            for (x, y) in x.iter_mut()
                .zip(y)
            {
                *x = y
            }
        }
        fn dct_ii_direct(x: &mut [f64])
        {
            let l = x.len();
            dct_ii_direct_unscaled(x);
            for x in x.iter_mut()
            {
                *x *= (2.0/l as f64).sqrt()
            }
            x[0] /= SQRT_2;
        }
        
        let mut b = a;
        let mut c = a;
        b.dct_ii::<Summed>();
        dct_ii_direct_unscaled(&mut c);

        println!("{b:?}");
        println!("{c:?}");
        assert!(tests::approx_eq(&b, &c, 1e-5));
        
        let mut b = a;
        let mut c = a;
        b.dct_ii::<Orthogonal>();
        dct_ii_direct(&mut c);

        println!("{b:?}");
        println!("{c:?}");
        assert!(tests::approx_eq(&b, &c, 1e-5));
    }

    #[test]
    fn test_dct_iii()
    {
        let a = [1, 2, 3, 4, 5, 6, 7, 8]
            .into_bulk()
            .map(|x| x as f64)
            .collect_array();

        fn dct_iii_direct_unscaled(x: &mut [f64])
        {
            let l = x.len();
            let y: Vec<_> = (0..l)
                .map(|k| x[0]/2.0
                    + x.iter()
                        .enumerate()
                        .skip(1)
                        .map(|(n, xn)| xn*(PI*n as f64*(k as f64 + 0.5)/l as f64).cos())
                        .sum::<f64>()
                ).collect();
            
            for (x, y) in x.iter_mut()
                .zip(y)
            {
                *x = y
            }
        }
        fn dct_iii_direct(x: &mut [f64])
        {
            let l = x.len();
            x[0] *= SQRT_2;
            dct_iii_direct_unscaled(x);
            for x in x
            {
                *x *= (2.0/l as f64).sqrt()
            }
        }
        
        let mut b = a;
        let mut c = a;
        b.dct_iii::<Summed>();
        dct_iii_direct_unscaled(&mut c);

        println!("{b:?}");
        println!("{c:?}");
        assert!(tests::approx_eq(&b, &c, 1e-5));
        
        let mut b = a;
        let mut c = a;
        b.dct_iii::<Orthogonal>();
        dct_iii_direct(&mut c);

        println!("{b:?}");
        println!("{c:?}");
        assert!(tests::approx_eq(&b, &c, 1e-5));
    }

    #[test]
    fn test_dct_iv()
    {
        let a = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]
            .into_bulk()
            .map(|x| x as f64)
            .collect_array();

        fn dct_iv_direct_unscaled(x: &mut [f64])
        {
            let l = x.len();
            let y: Vec<_> = (0..l)
                .map(|k| x.iter()
                        .enumerate()
                        .map(|(n, xn)| xn*(PI*(n as f64 + 0.5)*(k as f64 + 0.5)/l as f64).cos())
                        .sum::<f64>()
                ).collect();
            
            for (x, y) in x.iter_mut()
                .zip(y)
            {
                *x = y
            }
        }
        fn dct_iv_direct(x: &mut [f64])
        {
            let l = x.len();
            dct_iv_direct_unscaled(x);
            for x in x
            {
                *x *= (2.0/l as f64).sqrt()
            }
        }

        let mut b = a;
        let mut c = a;
        b.dct_iv::<Summed>();
        dct_iv_direct_unscaled(&mut c);

        println!("{b:?}");
        println!("{c:?}");
        assert!(tests::approx_eq(&b, &c, 1e-5));

        let mut b = a;
        let mut c = a;
        b.dct_iv::<Orthogonal>();
        dct_iv_direct(&mut c);

        println!("{b:?}");
        println!("{c:?}");
        assert!(tests::approx_eq(&b, &c, 1e-5));
    }

    #[test]
    fn from_dst_ii()
    {
        let a = [1, 2, 3, 4, 5]
            .into_bulk()
            .map(|x| x as f32)
            .collect_array();

        let mut c = a;
        c.dct_ii::<Summed>();

        let mut s = a;
        s.bulk_mut()
            .skip(1)
            .step_by(2)
            .for_each(|x| *x = -*x);
        s.dst_ii::<Summed>();
        s.reverse();

        println!("{c:?}");
        println!("{s:?}");
        assert!(tests::approx_eq(&s, &c, 1e-5));
    }

    #[test]
    fn from_dst_iii()
    {
        let a = [1, 2, 3, 4, 5]
            .into_bulk()
            .map(|x| x as f32)
            .collect_array();

        let mut c = a;
        c.dct_iii::<Summed>();

        let mut s = a.into_bulk()
            .rev()
            .collect_array();
        s.dst_iii::<Summed>();
        s.bulk_mut()
            .skip(1)
            .step_by(2)
            .for_each(|x| *x = -*x);

        println!("{c:?}");
        println!("{s:?}");
        assert!(tests::approx_eq(&c, &s, 1e-5));
    }

    #[test]
    fn from_dst_iv()
    {
        let a = [1, 2, 3, 4, 5]
            .into_bulk()
            .map(|x| x as f32)
            .collect_array();

        let mut c = a;
        c.dct_iv::<Summed>();

        let mut s = a.into_bulk()
            .rev()
            .collect_array();
        s.dst_iv::<Summed>();
        s.bulk_mut()
            .skip(1)
            .step_by(2)
            .for_each(|x| *x = -*x);

        println!("{s:?}");
        println!("{c:?}");
        assert!(tests::approx_eq(&c, &s, 1e-5));
    }
}