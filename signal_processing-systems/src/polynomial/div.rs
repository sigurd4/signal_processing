use core::ops::Div;

use bulks::{IntoBulk, Nearest};

use crate::{Polynomial, Tf, domain::SpectrumDomain};

impl<T1, T2, T3, B1, B2, D> Div<Polynomial<T2, B2, D>> for Polynomial<T1, B1, D>
where
    B1: Nearest + ?Sized,
    B2: Nearest + ?Sized,
    T1: Div<T2, Output = T3> + Into<T3>,
    T2: Into<T3>,
    D: SpectrumDomain,
{
    type Output = Tf<T3, B1, B2, D>;

    fn div(self, rhs: Polynomial<T2, B2, D>) -> Self::Output
    {
        Tf {
            numer: self.coefficients.into_bulk()
                .map(Into::into)
                .collect(),
            denom: rhs.coefficients.into_bulk()
                .map(Into::into)
                .collect()
        }
    }
}