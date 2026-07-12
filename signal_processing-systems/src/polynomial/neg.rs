use core::ops::Neg;

use bulks::{IntoBulk, Nearest};

use crate::{Polynomial, domain::SpectrumDomain};

impl<T, B, D> Neg for Polynomial<T, B, D>
where
    T: Neg,
    B: Nearest,
    D: SpectrumDomain
{
    type Output = Polynomial<<T as Neg>::Output, B, D>;

    fn neg(self) -> Self::Output
    {
        let Self { coefficients, domain } = self;
        Polynomial {
            coefficients: coefficients.into_bulk()
                .map(Neg::neg)
                .collect(),
            domain
        }
    }
}