use bulks::{AsBulk, Bulk, IntoBulk};
use num_complex::{Complex, ComplexFloat};
use num_traits::{Float, FloatConst};
use crate::{Dft, Permute, SpectrumScaling, util::{CollectNearestFloat, Collection, IntoComplex, TruncateIm}};

fn hartley_point<T>(x: Complex<T>) -> T
where
    T: Float
{
    x.re - x.im
}

pub trait Dht: IntoBulk<Item: ComplexFloat>
{
    type Output: DhtInplace + Collection<<Self::Item as ComplexFloat>::Real>;

    #[must_use]
    fn dht<S>(self) -> Self::Output
    where
        S: SpectrumScaling;
    #[must_use]
    fn idht<S>(self) -> Self::Output
    where
        S: SpectrumScaling;
}
/// Discrete Hartley transform
pub trait DhtInplace: Permute
{
    /// Discrete Hartley transform
    fn dht_inplace<S>(&mut self)
    where
        S: SpectrumScaling;
    fn idht_inplace<S>(&mut self)
    where
        S: SpectrumScaling
    {
        self.dht_inplace::<S::Inverse>();
    }
}
impl<B, T> Dht for B
where
    B: IntoBulk<Item: ComplexFloat<Real = T>>,
    T: Float + FloatConst + 'static
{
    type Output = <bulks::Map<<<B as Dft>::Output as IntoBulk>::IntoBulk, fn(Complex<T>) -> T> as CollectNearestFloat>::Output;

    fn dht<S>(self) -> Self::Output
    where
        S: SpectrumScaling
    {
        self.dft::<S>()
            .into_bulk()
            .map(hartley_point as fn(_) -> _)
            .collect_nearest_float()
    }
    fn idht<S>(self) -> Self::Output
    where
        S: SpectrumScaling
    {
        self.dht::<S::Inverse>()
    }
}
impl<B, T> DhtInplace for B
where
    for<'a> &'a mut B: IntoBulk<Item = &'a mut T>,
    B: ?Sized,
    T: ComplexFloat<Real: 'static>
{
    fn dht_inplace<S>(&mut self)
    where
        S: SpectrumScaling
    {
        let y = (*unsafe {(self as *mut Self).as_mut_unchecked()})
            .bulk_mut()
            .map(|x| IntoComplex::into_complex(*x))
            .dft::<S>();

        for (y, x) in y.into_iter()
            .zip(self.bulk_mut())
        {
            *x = <T as TruncateIm>::from_real(hartley_point(y))
        }
    }
}

#[cfg(test)]
mod test
{
    use core::f64::consts::TAU;

    use bulks::{Bulk, IntoBulk};
    use linspace::Linspace;

    use crate::{Dht, SpectrumScaling, scaling::{Mean, Orthogonal, Summed}, tests};

    #[test]
    fn plot_dht()
    {
        const N: usize = 1024;
        const T: f64 = 1.0;
        const F: f64 = 220.0;
        
        let x: [_; N] = core::array::from_fn(|i| (TAU*F*i as f64/N as f64*T).sin());

        let xf = x.dht::<Summed>();

        let w = (0.0..TAU).linspace_array::<N>();

        ezplot::plot_curves("X(e^jw)", "plots/x_z_dht.png", [w.into_bulk().zip(xf).collect_array()])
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

        let b = a.dht::<S>().idht::<S>();

        assert!(tests::approx_eq(&a, &b, 1e-5))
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
    fn test_dht()
    {
        let a = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]
            .into_bulk()
            .map(|x| x as f32)
            .collect_array();

        let b = a.dht::<Summed>();

        println!("{b:?}")
    }
}
