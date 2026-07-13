use core::ops::Neg;

use bulks::Nearest;

use crate::{Tf, domain::SpectralDomain};

impl<T, B, A, D> Neg for Tf<T, B, A, D>
where
    T: Neg<Output = T>,
    B: Nearest + ?Sized,
    A: Nearest + ?Sized,
    D: SpectralDomain
{
    type Output = Tf<T, B, A, D>;

    fn neg(self) -> Self::Output
    {
        let Self { numer, denom } = self;
        Tf {
            numer: -numer,
            denom
        }
    }
}