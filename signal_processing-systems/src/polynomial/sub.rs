use core::ops::{Sub, SubAssign};

use array_trait::length;
use bulks::{Bulk, IntoBulk, Nearest};

use crate::{Polynomial, domain::SpectrumDomain};

impl<T1, T2, T3, B1, B2, D> Sub<Polynomial<T2, B2, D>> for Polynomial<T1, B1, D>
where
    B1: Nearest + ?Sized,
    B2: Nearest + ?Sized,
    length::Max<B1, B2>: Nearest,
    T1: Sub<T2, Output = T3>,
    T1: Into<T3>,
    T2: Into<T3>,
    D: SpectrumDomain,
{
    type Output = Polynomial<T3, length::Max<B1, B2>, D>;

    fn sub(self, rhs: Polynomial<T2, B2, D>) -> Self::Output
    {
        let Self { coefficients: lhs, domain: _ } = self;
        let Polynomial { coefficients: rhs, domain } = rhs;

        Polynomial {
            coefficients: lhs.into_bulk()
                .merge(rhs, Sub::sub)
                .collect(),
            domain
        }
    }
}
impl<T1, T2, B1, B2, D> SubAssign<Polynomial<T2, B2, D>> for Polynomial<T1, B1, D>
where
    B1: Nearest<Max<B2> = B1> + ?Sized,
    B2: Nearest + ?Sized,
    T1: Sub<T2, Output = T1>,
    D: SpectrumDomain,
{
    fn sub_assign(&mut self, rhs: Polynomial<T2, B2, D>)
    {
        let Self { coefficients: lhs, domain: _ } = self;
        let Polynomial { coefficients: rhs, domain } = rhs;

        lhs.bulk_mut()
            .zip(rhs)
            .for_each(|(lhs, rhs)| lhs._sub_assign(rhs))
    }
}