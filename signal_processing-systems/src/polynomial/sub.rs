use core::{borrow::BorrowMut, ops::{Neg, Sub, SubAssign}};

use array_trait::length;
use bulks::{AsBulk, Bulk, IntoBulk, Nearest};
use num_traits::Zero;

use crate::{OverlayLength, Polynomial, domain::SpectralDomain, util::SubAssignSpec};

impl<T1, T2, T3, B1, B2, D> Sub<Polynomial<T2, B2, D>> for Polynomial<T1, B1, D>
where
    B1: Nearest + ?Sized,
    B2: Nearest + ?Sized,
    T1: Sub<T2, Output = T3>,
    T1: Into<T3>,
    T2: Neg<Output = T3>,
    T3: Zero,
    D: SpectralDomain,
    <<B1 as Nearest>::Nearest<T1> as IntoIterator>::IntoIter: ExactSizeIterator,
    <<B2 as Nearest>::Nearest<T2> as IntoIterator>::IntoIter: ExactSizeIterator
{
    type Output = Polynomial<T3, OverlayLength<B1, B2>, D>;

    fn sub(self, rhs: Polynomial<T2, B2, D>) -> Self::Output
    {
        let Self { coefficients: lhs, domain: _ } = self;
        let Polynomial { coefficients: rhs, domain } = rhs;

        struct Lhs<T>(T);
        struct Rhs<T>(T);
        struct Out<T>(T);

        impl<T> From<Rhs<T>> for Out<<T as Neg>::Output>
        where
            T: Neg
        {
            fn from(Rhs(value): Rhs<T>) -> Self
            {
                Out(-value)
            }
        }
        impl<T, O> From<Lhs<T>> for Out<O>
        where
            T: Into<O>
        {
            fn from(Lhs(value): Lhs<T>) -> Self
            {
                Out(value.into())
            }
        }
        impl<L, R> Sub<Rhs<R>> for Lhs<L>
        where
            L: Sub<R>
        {
            type Output = Out<L::Output>;

            fn sub(self, Rhs(rhs): Rhs<R>) -> Self::Output
            {
                let Lhs(lhs) = self;
                Out(lhs - rhs)
            }
        }

        let bulk = lhs.into_bulk()
            .map(Lhs)
            .merge(rhs.into_bulk().map(Rhs), Sub::sub)
            .map(|Out(out)| out);
        let len = length::value::or_len::<length::Value<OverlayLength<B1, B2>>>(bulk.len());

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
    D: SpectralDomain,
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