use core::ops::Range;

use bulks::{AsBulk, Bulk, IntoBulk};
use num_traits::{Float, FloatConst};
use num_complex::{Complex, ComplexFloat};

use crate::{Czt, CztInplace, SpectrumScaling};

/// # Zoom DFT
pub trait ZoomDft: Czt
{
    #[doc(alias = "zoom_fft")]
    #[must_use]
    fn zoom_dft<S>(self, angle: Range<<Self::Item as ComplexFloat>::Real>) -> Self::Output
    where
        S: SpectrumScaling;
    #[doc(alias = "zoom_ifft")]
    #[must_use]
    fn zoom_idft<S>(self, angle: Range<<Self::Item as ComplexFloat>::Real>) -> Self::Output
    where
        S: SpectrumScaling;
}
pub trait ZoomDftInplace: CztInplace
{
    #[doc(alias = "zoom_fft_inplace")]
    fn zoom_dft_inplace<S>(&mut self, angle: Range<Self::ItemReal>)
    where
        S: SpectrumScaling;

    #[doc(alias = "zoom_ifft_inplace")]
    fn zoom_idft_inplace<S>(&mut self, angle: Range<Self::ItemReal>)
    where
        S: SpectrumScaling;
}

impl<B, T> ZoomDft for B
where
    B: IntoBulk<Item: ComplexFloat<Real = T>>,
    T: Float + FloatConst + 'static 
{
    fn zoom_dft<S>(self, angle: Range<T>) -> Self::Output
    where
        S: SpectrumScaling
    {
        let x = self.into_bulk();
        let len = x.len();
        x.czt::<S>(Complex::cis(angle.start), Complex::cis((angle.start - angle.end)/T::from(len).unwrap()))
    }
    fn zoom_idft<S>(self, angle: Range<T>) -> Self::Output
    where
        S: SpectrumScaling
    {
        let x = self.into_bulk();
        let len = x.len();
        x.iczt::<S>(Complex::cis(angle.start), Complex::cis((angle.start - angle.end)/T::from(len).unwrap()))
    }
}
impl<B, T> ZoomDftInplace for B
where
    for<'a> &'a mut B: IntoBulk<Item = &'a mut Complex<T>>,
    B: ?Sized,
    T: Float + FloatConst + 'static
{
    fn zoom_dft_inplace<S>(&mut self, angle: Range<T>)
    where
        S: SpectrumScaling
    {
        let len = self.bulk_mut().len();
        self.czt_inplace::<S>(Complex::cis(angle.start), Complex::cis((angle.start - angle.end)/T::from(len).unwrap()));
    }
    fn zoom_idft_inplace<S>(&mut self, angle: Range<T>)
    where
        S: SpectrumScaling
    {
        let len = self.bulk_mut().len();
        self.iczt_inplace::<S>(Complex::cis(angle.start), Complex::cis((angle.start - angle.end)/T::from(len).unwrap()));
    }
}

#[cfg(test)]
mod test
{
    use core::f64::consts::TAU;

    use bulks::{Bulk, IntoBulk};
    use linspace::Linspace;
    use num_complex::Complex;

    use crate::{Dft, ZoomDft, scaling::Summed, tests};

    #[test]
    fn plot_zoom_dft()
    {
        const N: usize = 1024;
        const T: f64 = 1.0;
        const F: f64 = 220.0;
        const K: usize = 3;
        
        let x: [_; N] = core::array::from_fn(|i| (TAU*F*i as f64/N as f64*T).sin());

        let w = (0.0..TAU).linspace_array::<N>();
        let xf = core::array::from_fn::<_, K, _>(|i| {
            x.zoom_dft::<Summed>(0.0..TAU*2.0f64.powi(i as i32 + 1))
        });

        ezplot::plot_curves("X(e^jw)", "plots/x_z_zoom_dft.png", xf.map(|xf| w.into_bulk().zip(xf.map(|xf| xf.norm())))).unwrap()
    }

    #[test]
    fn equals_dft()
    {
        let x = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11].map(|x| Complex::from(x as f64));

        let y1 = x.dft::<Summed>();
        let y2 = x.zoom_dft::<Summed>(0.0..TAU);

        println!("{y1:?}");
        println!("{y2:?}");
        assert!(tests::approx_eq(&y1, &y2, 1e-5))
    }

    #[test]
    fn identity()
    {
        let x = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11].map(|x| Complex::from(x as f64));

        let angle = 0.0..TAU/0.33;

        let y = x.zoom_dft::<Summed>(angle.clone()).zoom_idft::<Summed>(angle);

        println!("{y:?}");
        assert!(tests::approx_eq(&x, &y, 1e-5))
    }
}
