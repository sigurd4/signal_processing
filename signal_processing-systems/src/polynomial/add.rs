use core::ops::{Add, AddAssign};

use array_trait::length;
use bulks::{AsBulk, Bulk, IntoBulk, Nearest};

use crate::{Polynomial, domain::SpectrumDomain};

impl<T1, T2, T3, B1, B2, D> Add<Polynomial<T2, B2, D>> for Polynomial<T1, B1, D>
where
    B1: Nearest + ?Sized,
    B2: Nearest + ?Sized,
    length::Max<B1, B2>: Nearest,
    T1: Add<T2, Output = T3>,
    T1: Into<T3>,
    T2: Into<T3>,
    D: SpectrumDomain,
{
    type Output = Polynomial<T3, length::Max<B1, B2>, D>;

    fn add(self, rhs: Polynomial<T2, B2, D>) -> Self::Output
    {
        let Self { coefficients: lhs, domain: _ } = self;
        let Polynomial { coefficients: rhs, domain } = rhs;

        Polynomial {
            coefficients: lhs.into_bulk()
                .merge(rhs, Add::add)
                .collect(),
            domain
        }
    }
}
impl<T1, T2, B1, B2, D> AddAssign<Polynomial<T2, B2, D>> for Polynomial<T1, B1, D>
where
    B1: Nearest<Max<B2> = B1> + ?Sized,
    B2: Nearest + ?Sized,
    T1: Add<T2, Output = T1>,
    D: SpectrumDomain,
{
    fn add_assign(&mut self, rhs: Polynomial<T2, B2, D>)
    {
        let Self { coefficients: lhs, domain: _ } = self;
        let Polynomial { coefficients: rhs, domain } = rhs;

        lhs.bulk_mut()
            .zip(rhs)
            .for_each(|(lhs, rhs)| lhs._add_assign(rhs))
    }
}