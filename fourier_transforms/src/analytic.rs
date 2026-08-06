use core::borrow::{Borrow, BorrowMut};

use array_trait::length;
use bulks::{AsBulk, Bulk, IntoBulk};
use num_complex::Complex;
use num_traits::{Float, FloatConst, Zero};
use crate::{Dft, DftInplace, scaling::Summed, util::{CollectNearestComplex, AddAssignSpec, Collection, MulAssignSpec, TruncateIm}};

pub trait AnalyticSignal: IntoBulk<Item: Float + FloatConst>
{
    type Output: Collection<Complex<Self::Item>>;

    #[must_use]
    fn analytic_signal(self) -> Self::Output;
}

impl<B, T> AnalyticSignal for B
where
    B: IntoBulk<Item = T>,
    T: Float + FloatConst + 'static
{
    type Output = <B::IntoBulk as CollectNearestComplex>::Output;

    fn analytic_signal(self) -> Self::Output
    {
        let x = self.into_bulk();
        let n = x.length();
        let n_half = length::value::div(n, [(); 2]);
        
        let mut y = x.dft::<Summed>();
        
        let (y1, y2) = (y.borrow_mut() as &mut [Complex<_>])
            .bulk_mut()
            .skip([(); 1])
            .split_at(n_half);
        y1.for_each(|y| y._add_assign(*y));
        y2.for_each(|y| y.set_zero());
        
        y.idft_inplace::<Summed>();
        y
    }
}

#[cfg(test)]
mod test
{
    use core::f64::consts::TAU;

    use bulks::{Bulk, IntoBulk};
    use linspace::Linspace;
    use num_complex::Complex;

    use crate::{AnalyticSignal, Hilbert, tests};

    #[test]
    fn plot_hilbert()
    {
        const N: usize = 1024;
        const F: f64 = 220.0;
        const T: f64 = 4.0/F;
        
        let t = (0.0..T).linspace_array::<N>();
        let x: [_; N] = core::array::from_fn(|i| (TAU*F*i as f64/N as f64*T).sin()*(N - i - 1) as f64/N as f64);

        let z = x.analytic_signal();
        let i = z.map(|z| z.re);
        let q = z.map(|z| z.im);
        let e = z.map(|z| z.norm());

        ezplot::plot_curves("x(t), y(t)", "plots/xy_t_analytic_signal.png", [
                t.into_bulk().zip(i).collect_array(),
                t.into_bulk().zip(q).collect_array(),
                t.into_bulk().zip(e).collect_array()
            ])
            .unwrap()
    }

    #[test]
    fn comparison_with_hilbert()
    {
        let x = [1, 2, 3, 4, 5, 6, 7].map(|x| x as f64);

        let z1 = x.analytic_signal();
        let z2 = x.into_bulk()
            .zip(x.hilbert())
            .map(|(i, q)| Complex::new(i, q))
            .collect_array();

        assert!(tests::approx_eq(&z1, &z2, 1e-5))
    }
}
