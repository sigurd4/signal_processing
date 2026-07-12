use core::ops::Neg;

use bulks::Nearest;

use crate::{Tf, domain::SpectrumDomain};

impl<T, B, A, D> Neg for Tf<T, B, A, D>
where
    T: Neg + Into<<T as Neg>::Output>,
    B: Nearest,
    A: Nearest,
    D: SpectrumDomain
{
    type Output = Tf<<T as Neg>::Output, B, A, D>;

    fn neg(self) -> Self::Output
    {
        let Self { numer, denom } = self;
        Tf {
            numer: -numer,
            denom: denom.coefficients.into_bulk()
                .map(Into::into)
                .collect()
        }
    }
}