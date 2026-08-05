use core::borrow::BorrowMut;

use num_traits::Zero;
use array_trait::length;
use bulks::{AsBulk, Bulk, IntoBulk};
use num_complex::{Complex, ComplexFloat};
use crate::{Dft, Permute, scaling::Summed, util::{CollectNearestFloat, Collection, MulAssignSpec, TruncateIm}};

pub trait Hilbert: IntoBulk<Item: ComplexFloat>
{
    type Output: HilbertInplace + Collection<Self::Item>;

    #[must_use]
    fn hilbert(self) -> Self::Output;
}
/// Discrete Hilbert transform
pub trait HilbertInplace: Permute
{
    /// Discrete Hilbert transform
    fn hilbert_inplace(&mut self);
}

impl<B, T> Hilbert for B
where
    B: IntoBulk<Item = T>,
    T: ComplexFloat + 'static
{
    type Output = <B::IntoBulk as CollectNearestFloat>::Output;

    fn hilbert(self) -> Self::Output
    {
        let mut y = self.into_bulk()
            .collect_nearest_float();
        y.hilbert_inplace();
        y
    }
}
impl<B, T> HilbertInplace for B
where
    for<'a> &'a mut B: IntoBulk<Item = &'a mut T>,
    B: ?Sized,
    T: ComplexFloat + 'static
{
    fn hilbert_inplace(&mut self)
    {
        let n = self.bulk_mut().length();
        let n_half = length::value::div(n, [(); 2]);
        
        let mut y = unsafe {(self as *mut Self).as_mut_unchecked()}
            .bulk_mut()
            .map(|x| *x)
            .dft::<Summed>();

        let (y0, y12) = (y.borrow_mut() as &mut [Complex<_>])
            .bulk_mut()
            .split_at([(); 1]);
        let (y1, y2) = y12.split_at(n_half);
        y0.for_each(|y| y.set_zero());
        y1.for_each(|y| y._mul_assign(-Complex::i()));
        y2.for_each(|y| y._mul_assign(Complex::i()));
        
        bulks::zip(y.idft::<Summed>(), self.bulk_mut())
            .for_each(|(y, x)| *x = T::truncate_im(y));
    }
}

#[cfg(test)]
mod test
{
    use core::f64::consts::TAU;

    use bulks::{Bulk, IntoBulk};
    use linspace::Linspace;

    use crate::Hilbert;

    #[test]
    fn plot_hilbert()
    {
        const N: usize = 1024;
        const F: f64 = 220.0;
        const T: f64 = 4.0/F;
        
        let t = (0.0..T).linspace_array::<N>();
        let x: [_; N] = core::array::from_fn(|i| (TAU*F*i as f64/N as f64*T).sin()*(N - i - 1) as f64/N as f64);

        let h = x.hilbert();

        let e: [_; N] = x.into_bulk().zip(h).map(|(x, h)| x.hypot(h)).collect_array();

        ezplot::plot_curves("x(t), y(t)", "plots/xy_t_hilbert.png", [
                t.into_bulk().zip(x).collect_array(),
                t.into_bulk().zip(h).collect_array(),
                t.into_bulk().zip(e).collect_array()
            ])
            .unwrap()
    }
}
