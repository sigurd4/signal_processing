use core::ops::Neg;

use array_trait::length;
use bulks::{Bulk, IntoBulk, Nearest};

use crate::{Polynomial, domain::SpectralDomain};

impl<T, B, D> Neg for Polynomial<T, B, D>
where
    T: Neg,
    B: Nearest + ?Sized,
    D: SpectralDomain,
    <<B as Nearest>::Nearest<T> as IntoIterator>::IntoIter: ExactSizeIterator
{
    type Output = Polynomial<<T as Neg>::Output, B, D>;

    fn neg(self) -> Self::Output
    {
        let Self { coefficients, domain } = self;

        let bulk = coefficients.into_bulk();

        let len = length::value::or_len::<length::Value<B>>(bulk.len());

        Polynomial {
            coefficients: bulk.map(Neg::neg)
                .resize_with(len, || panic!())
                .collect(),
            domain
        }
    }
}