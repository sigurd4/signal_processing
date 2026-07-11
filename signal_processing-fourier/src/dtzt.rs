use num_traits::{One, Zero};
use num_complex::{Complex, ComplexFloat};

use crate::{SpectrumScaling, util::IntoComplex};

/// Discrete-time z-transform
pub trait Dtzt: IntoIterator<Item: ComplexFloat>
{
    /// Discrete-time z-transform
    fn dtzt<S>(self, z: Complex<<Self::Item as ComplexFloat>::Real>) -> Complex<<Self::Item as ComplexFloat>::Real>
    where
        Self: Sized,
        S: SpectrumScaling;
}

impl<I, T> Dtzt for I
where
    I: IntoIterator<Item = T> + ?Sized,
    T: ComplexFloat
{
    fn dtzt<S>(self, z: Complex<<Self::Item as ComplexFloat>::Real>) -> Complex<<Self::Item as ComplexFloat>::Real>
    where
        Self: Sized,
        S: SpectrumScaling
    {
        let mut y = Complex::zero();
        let z1 = z;
        let mut z = Complex::one();
        let mut l = 0;
        for x in self
        {
            y = y + x.into_complex()*z;
            z = z/z1;
            l += 1;
        }
        if let Some(scale) = S::dft_norm::<T::Real>(l)
        {
            y = y/scale
        }
        y
    }
}

#[cfg(test)]
mod test
{
    use num_complex::Complex;

    use crate::{Czt, Dtzt, scaling::Summed, tests};

    #[test]
    fn equals_czt()
    {
        let x = [1, 2, 3, 4, 5, 6, 7, 8].map(|x| x as f64);

        let point = Complex::new(0.8, 0.6);
        let ratio = Complex::new(1.13, 0.95);

        let mut x_czt = x.map(|x| Complex::from(x));
        x_czt.czt::<Summed>(point, ratio);

        for (n, xf_czt) in x_czt.into_iter()
            .enumerate()
        {
            let z = point/ratio.powi(n as i32);

            let xf_dtzt = x.dtzt::<Summed>(z);

            println!("{xf_dtzt} == {xf_czt}");
            assert!(tests::approx_eq(&[xf_czt], &[xf_dtzt], 1e-5))
        }
    }
}