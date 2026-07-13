use core::{borrow::BorrowMut, ops::{Sub, SubAssign}};

use array_trait::length;
use bulks::{AsBulk, Bulk, IntoBulk, Nearest};
use num_traits::Zero;

use crate::{Polynomial, domain::SpectrumDomain, util::SubAssignSpec};

impl<T1, T2, T3, B1, B2, D> Sub<Polynomial<T2, B2, D>> for Polynomial<T1, B1, D>
where
    B1: Nearest + ?Sized,
    B2: Nearest + ?Sized,
    length::Max<B1, B2>: Nearest,
    T1: Sub<T2, Output = T3>,
    T1: Into<T3>,
    T2: Into<T3>,
    T3: Zero,
    D: SpectrumDomain,
    <<B1 as Nearest>::Nearest<T1> as IntoIterator>::IntoIter: ExactSizeIterator,
    <<B2 as Nearest>::Nearest<T2> as IntoIterator>::IntoIter: ExactSizeIterator
{
    type Output = Polynomial<T3, length::Max<B1, B2>, D>;

    fn sub(self, rhs: Polynomial<T2, B2, D>) -> Self::Output
    {
        let Self { coefficients: lhs, domain: _ } = self;
        let Polynomial { coefficients: rhs, domain } = rhs;

        let bulk = lhs.into_bulk()
            .merge(rhs, Sub::sub);
        let len = length::value::or_len::<length::Value<length::Max<B1, B2>>>(bulk.len());

        Polynomial {
            coefficients: bulk.resize_with(len, Zero::zero)
                .collect(),
            domain
        }
    }
}
impl<T1, T2, B1, B2, D> SubAssign<Polynomial<T2, B2, D>> for Polynomial<T1, B1, D>
where
    B1: Nearest<Max<B2> = B1> + ?Sized,
    B2: Nearest + ?Sized,
    T1: Sub<T2, Output = T1> + Copy,
    D: SpectrumDomain,
    <<B2 as Nearest>::Nearest<T2> as IntoIterator>::IntoIter: ExactSizeIterator
{
    fn sub_assign(&mut self, rhs: Polynomial<T2, B2, D>)
    {
        let Self { coefficients: lhs, domain: _ } = self;
        let Polynomial { coefficients: rhs, domain: _ } = rhs;

        lhs.borrow_mut()
            .bulk_mut()
            .zip(rhs)
            .for_each(|(lhs, rhs)| lhs._sub_assign(rhs))
    }
}