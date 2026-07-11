use core::borrow::BorrowMut;

use bulks::{AsBulk, Bulk, IntoBulk};
use num_complex::Complex;
use num_traits::{Float, FloatConst};
use crate::{Permute, SpectrumScaling, Temp, util::{DivAssignSpec, fft}};

pub trait Dft<T>: Permute<Complex<T>>
where
    T: Float + FloatConst
{
    #[doc(alias = "fft")]
    fn dft<S>(&mut self)
    where
        S: SpectrumScaling;
    #[doc(alias = "ifft")]
    fn idft<S>(&mut self)
    where
        S: SpectrumScaling;
}
impl<B, T> Dft<T> for B
where
    for<'a> &'a mut B: IntoBulk<Item: BorrowMut<Complex<T>>>,
    B: ?Sized,
    T: Float + FloatConst + 'static
{
    fn dft<S>(&mut self)
    where
        S: SpectrumScaling
    {
        fft::fft_unscaled::<_, _, false>(&mut Temp::new(self));

        let bulk = self.bulk_mut();
        if let Some(norm) = S::dft_norm::<T>(bulk.length())
        {
            bulk.for_each(|mut x| x.borrow_mut()._div_assign(norm))
        }
    }
    
    fn idft<S>(&mut self)
    where
        S: SpectrumScaling
    {
        fft::fft_unscaled::<_, _, true>(&mut Temp::new(self));

        let bulk = self.bulk_mut();
        if let Some(norm) = S::Inverse::dft_norm::<T>(bulk.length())
        {
            bulk.for_each(|mut x| x.borrow_mut()._div_assign(norm))
        }
    }
}

#[cfg(test)]
mod test
{
    use core::f64::consts::TAU;

    use bulks::{Bulk, IntoBulk};
    use linspace::Linspace;
    use num_complex::Complex;

    use crate::{Dft, Temp, scaling::{Mean, Orthogonal, Summed}, tests, util};

    #[test]
    fn plot_dft()
    {
        const N: usize = 2048;
        const T: f64 = 1.0;
        const F: f64 = 220.0;
        
        let x: [_; N] = core::array::from_fn(|i| (TAU*F*i as f64/N as f64*T).sin());

        let w = (0.0..TAU).linspace_array::<N>();
        let mut xf = x.map(Complex::from);
        xf.dft::<Summed>();

        ezplot::plot_curves("X(e^jw)", "plots/x_z_dft.png", [w.into_bulk().zip(xf.map(|xf| xf.norm()))])
            .unwrap()
    }

    #[test]
    fn plot_idft()
    {
        const N: usize = 1024;
        const T: f64 = 0.1;
        const F: f64 = 220.0;
        
        let x: [_; N] = core::array::from_fn(|i| (TAU*F*i as f64/N as f64*T).sin());

        let t: [_; N] = (0.0..T).linspace_array::<N>();
        let mut y = x.map(Complex::from);
        y.dft::<Summed>();
        y.idft::<Summed>();

        ezplot::plot_curves("x(t)", "plots/x_t_idft.png", [t.into_bulk().zip(y.map(|y| y.re)), t.into_bulk().zip(x)])
            .unwrap()
    }

    #[test]
    fn test_dft()
    {
        let a = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]
            .into_bulk()
            .map(|x| x as f64)
            .map(Complex::from)
            .collect_array();

        fn dft_direct_unscaled(x: &mut [Complex<f64>])
        {
            util::fft::dft_unscaled::<[_], f64, false>(&mut Temp::new(x));
        }
        fn dft_direct(x: &mut [Complex<f64>])
        {
            let l = x.len();
            dft_direct_unscaled(x);
            for x in x
            {
                *x /= (l as f64).sqrt()
            }
        }

        let mut b = a;
        let mut c = a;
        b.dft::<Summed>();
        dft_direct_unscaled(&mut c);

        println!("{b:?}");
        println!("{c:?}");
        assert!(tests::approx_eq(&b, &c, 1e-5));

        let mut b = a;
        let mut c = a;
        b.dft::<Orthogonal>();
        dft_direct(&mut c);

        println!("{b:?}");
        println!("{c:?}");
        assert!(tests::approx_eq(&b, &c, 1e-5));
    }

    #[test]
    fn test_idft()
    {
        let a = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]
            .into_bulk()
            .map(|x| x as f64)
            .map(Complex::from)
            .collect_array();

        fn idft_direct_unscaled(x: &mut [Complex<f64>])
        {
            util::fft::dft_unscaled::<[_], f64, true>(&mut Temp::new(x));
        }
        fn idft_direct(x: &mut [Complex<f64>])
        {
            let l = x.len();
            idft_direct_unscaled(x);
            for x in x
            {
                *x /= (l as f64).sqrt()
            }
        }

        let mut b = a;
        let mut c = a;
        b.idft::<Orthogonal>();
        idft_direct(&mut c);

        println!("{b:?}");
        println!("{c:?}");
        assert!(tests::approx_eq(&b, &c, 1e-5));

        let mut b = a;
        let mut c = a;
        b.idft::<Mean>();
        idft_direct_unscaled(&mut c);

        println!("{b:?}");
        println!("{c:?}");
        assert!(tests::approx_eq(&b, &c, 1e-5))
    }
}