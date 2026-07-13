use bulks::Nearest;
use num_traits::Inv;

use crate::{Tf, domain::SpectralDomain};

impl<T, B, A, D> Inv for Tf<T, B, A, D>
where
    B: Nearest + ?Sized,
    A: Nearest + ?Sized,
    D: SpectralDomain
{
    type Output = Tf<T, A, B, D>;

    fn inv(self) -> Self::Output
    {
        let Self { numer, denom } = self;
        Tf {
            numer: denom,
            denom: numer
        }
    }
}