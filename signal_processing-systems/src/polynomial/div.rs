use core::ops::Div;

use bulks::Nearest;

use crate::{Polynomial, Tf, domain::SpectralDomain};

impl<T, B1, B2, D> Div<Polynomial<T, B2, D>> for Polynomial<T, B1, D>
where
    B1: Nearest + ?Sized,
    B2: Nearest + ?Sized,
    D: SpectralDomain,
{
    type Output = Tf<T, B1, B2, D>;

    fn div(self, rhs: Polynomial<T, B2, D>) -> Self::Output
    {
        Tf {
            numer: self,
            denom: rhs
        }
    }
}