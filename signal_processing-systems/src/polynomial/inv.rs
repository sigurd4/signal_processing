use bulks::Nearest;
use num_traits::{Inv, One};

use crate::{Polynomial, Tf, domain::SpectrumDomain};

impl<T, B, D> Inv for Polynomial<T, B, D>
where
    T: One,
    B: Nearest + ?Sized,
    D: SpectrumDomain
{
    type Output = Tf<T, [(); 1], B, D>;

    fn inv(self) -> Self::Output
    {
        Tf::new(bulks::once(T::one()), self.coefficients)
    }
}