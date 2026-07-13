use core::ops::Neg;

use array_trait::length::Length;
use bulks::{Bulk, IntoBulk, Nearest};

use crate::{Polynomial, domain::SpectrumDomain};

impl<T, B, D> Neg for Polynomial<T, B, D>
where
    T: Neg,
    B: Nearest,
    D: SpectrumDomain,
    <<B::Nearest<T> as IntoBulk>::IntoBulk as Bulk>::MinLength: Length<Intersect<B> = B>,
    <<B as Nearest>::Nearest<T> as IntoIterator>::IntoIter: ExactSizeIterator
{
    type Output = Polynomial<<T as Neg>::Output, B, D>;

    fn neg(self) -> Self::Output
    {
        let Self { coefficients, domain } = self;
        Polynomial {
            coefficients: coefficients.into_bulk()
                .map(Neg::neg)
                .collect_nearest()
                .into(),
            domain
        }
    }
}