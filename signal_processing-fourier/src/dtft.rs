use num_complex::{Complex, ComplexFloat};

use crate::{Dtzt, SpectrumScaling};

/// Discrete-time Fourier transform
pub trait Dtft: IntoIterator<Item: ComplexFloat>
{
    /// Discrete-time Fourier transform
    fn dtft<S>(self, omega: <Self::Item as ComplexFloat>::Real) -> Complex<<Self::Item as ComplexFloat>::Real>
    where
        Self: Sized,
        S: SpectrumScaling;
}

impl<I, T> Dtft for I
where
    I: IntoIterator<Item = T> + ?Sized,
    T: ComplexFloat
{
    fn dtft<S>(self, omega: <Self::Item as ComplexFloat>::Real) -> Complex<<Self::Item as ComplexFloat>::Real>
    where
        Self: Sized,
        S: SpectrumScaling
    {
        let z = Complex::cis(-omega);
        self.dtzt::<S>(z)
    }
}

#[cfg(test)]
mod test
{
    use core::f64::consts::{FRAC_1_SQRT_2, TAU};

    use num_complex::Complex;

    use crate::{Dft, Dtft, scaling::Summed, tests};

    #[test]
    fn equals_dft()
    {
        let x = [1, 2, 3, 4, 5, 6, 7, 8].map(|x| x as f64);

        let mut x_dft = x.map(|x| Complex::from(x));
        x_dft.dft::<Summed>();

        for (n, xf_dft) in x_dft.into_iter()
            .enumerate()
        {
            let omega = TAU*n as f64/x.len() as f64;

            let xf_dtft = x.dtft::<Summed>(omega);

            println!("{xf_dtft}");
            assert!(tests::approx_eq(&[xf_dft], &[xf_dtft], 1e-5))
        }
    }

    #[test]
    fn filter_edge()
    {
        let omega = 0.01;

        // First order filter
        let b = [omega, omega];
        let a = [2.0 + omega, -2.0 + omega];

        let bf = b.dtft::<Summed>(omega);
        let af = a.dtft::<Summed>(omega);

        let gf = (bf/af).norm();

        println!("{}", gf);
        assert!((gf - FRAC_1_SQRT_2).abs() < 1e-2)
    }
}