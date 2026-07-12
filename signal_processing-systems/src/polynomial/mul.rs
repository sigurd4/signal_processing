use core::{marker::PhantomData, ops::{Mul, MulAssign}};

use array_trait::length;
use bulks::{AsBulk, Bulk, Nearest};

use crate::{Polynomial, domain::SpectrumDomain};

impl<T1, T2, T3, B1, B2, D> Mul<Polynomial<T2, B2, D>> for Polynomial<T1, B1, D>
where
    B1: Nearest + ?Sized,
    B2: Nearest + ?Sized,
    length::SaturatingSub<length::Add<B1, B2>, [(); 1]>: Nearest,
    T1: Mul<T2, Output = T3>,
    D: SpectrumDomain,
{
    type Output = Polynomial<T3, length::SaturatingSub<length::Add<B1, B2>, [(); 1]>, D>;

    fn mul(self, rhs: Polynomial<T2, B2, D>) -> Self::Output
    {
        let Self { coefficients: lhs, domain: _ } = self;
        let Polynomial { coefficients: rhs, domain: _ } = rhs;

        let len = length::value::saturating_sub(length::value::add(lhs.bulk().length(), rhs.bulk().length()), [(); 1]);

        Polynomial::new(
            bulks::range([(); 0], len)
                .map(|i| {
                    lhs.bulk()
                        .skip(i)
                        .copied()
                        .zip(rhs.bulk().rev().copied())
                        .map(|(lhs, rhs)| lhs*rhs)
                        .sum()
                })
        )
    }
}
impl<T1, T2, B2, D> MulAssign<Polynomial<T2, B2, D>> for Polynomial<T1, [()], D>
where
    B2: Nearest + ?Sized,
    T1: Mul<T2, Output = T1>,
    D: SpectrumDomain,
{
    fn mul_assign(&mut self, rhs: Polynomial<T2, B2, D>)
    {
        let lhs = Polynomial {
            coefficients: core::mem::take(&mut self.coefficients),
            domain: PhantomData
        };
        *self = lhs + rhs
    }
}