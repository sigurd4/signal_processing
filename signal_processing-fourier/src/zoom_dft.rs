use core::{borrow::BorrowMut, ops::Range};

use bulks::{AsBulk, Bulk, IntoBulk};
use num_traits::{Float, FloatConst};
use num_complex::Complex;

use crate::{Czt, SpectrumScaling};

/// # Zoom DFT
pub trait ZoomDft<T>: Czt<T>
where
    T: Float + FloatConst
{
    #[doc(alias = "zoom_fft")]
    fn zoom_dft(&mut self, angle: Range<T>)
    {
        self.zoom_dft_scaled(angle, SpectrumScaling::default());
    }

    #[doc(alias = "zoom_ifft")]
    fn zoom_idft(&mut self, angle: Range<T>)
    {
        self.zoom_idft_scaled(angle, SpectrumScaling::default());
    }

    #[doc(alias = "zoom_fft_scaled")]
    fn zoom_dft_scaled(&mut self, angle: Range<T>, scaling: SpectrumScaling);
    #[doc(alias = "zoom_ifft_scaled")]
    fn zoom_idft_scaled(&mut self, angle: Range<T>, scaling: SpectrumScaling);
}
impl<B, T> ZoomDft<T> for B
where
    for<'a> &'a mut B: IntoBulk<Item: BorrowMut<Complex<T>>>,
    B: ?Sized,
    T: Float + FloatConst + 'static
{
    fn zoom_dft_scaled(&mut self, angle: Range<T>, scaling: SpectrumScaling)
    {
        let len = self.bulk_mut().len();
        self.czt_scaled(Complex::cis(angle.start), Complex::cis((angle.start - angle.end)/T::from(len).unwrap()), scaling);
    }
    fn zoom_idft_scaled(&mut self, angle: Range<T>, scaling: SpectrumScaling)
    {
        let len = self.bulk_mut().len();
        self.iczt_scaled(Complex::cis(angle.start), Complex::cis((angle.start - angle.end)/T::from(len).unwrap()), scaling);
    }
}

#[cfg(test)]
mod test
{
    use core::f64::consts::TAU;

    use bulks::{Bulk, IntoBulk};
    use linspace::Linspace;
    use num_complex::Complex;

    use crate::{Dft, ZoomDft, tests};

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
            let mut xf = x.map(Complex::from);
            xf.zoom_dft(0.0..TAU*2.0f64.powi(i as i32 + 1));
            xf
        });

        ezplot::plot_curves("X(e^jw)", "plots/x_z_zoom_dft.png", xf.map(|xf| w.into_bulk().zip(xf.map(|xf| xf.norm())))).unwrap()
    }

    #[test]
    fn equals_dft()
    {
        let x = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11].map(|x| Complex::from(x as f64));

        let mut y1 = x;
        let mut y2 = x;
        y1.dft();
        y2.zoom_dft(0.0..TAU);

        println!("{y1:?}");
        println!("{y2:?}");
        assert!(tests::approx_eq(&y1, &y2, 1e-5))
    }

    #[test]
    fn identity()
    {
        let x = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11].map(|x| Complex::from(x as f64));

        let angle = 0.0..TAU/0.33;

        let mut y = x;
        y.zoom_dft(angle.clone());
        y.zoom_idft(angle);

        println!("{y:?}");
        assert!(tests::approx_eq(&x, &y, 1e-5))
    }
}