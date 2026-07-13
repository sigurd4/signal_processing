use core::{borrow::Borrow, ops::{Mul, MulAssign}};

use array_trait::length;
use bulks::{AsBulk, Bulk, Nearest};
use num_traits::Zero;

use crate::{ConvolveLength, Polynomial, domain::SpectralDomain};

impl<T1, T2, T3, B1, B2, D> Mul<Polynomial<T2, B2, D>> for Polynomial<T1, B1, D>
where
    B1: Nearest + ?Sized,
    B2: Nearest + ?Sized,
    T1: Mul<T2, Output = T3> + Copy,
    T2: Copy,
    T3: Zero,
    D: SpectralDomain,
{
    type Output = Polynomial<T3, ConvolveLength<B1, B2>, D>;

    fn mul(self, rhs: Polynomial<T2, B2, D>) -> Self::Output
    {
        let rhs_len = rhs.length();
        let len = length::value::saturating_sub(length::value::add(self.length(), rhs.length()), [(); 1]);

        let Self { coefficients: lhs, domain: _ } = self;
        let Polynomial { coefficients: rhs, domain: _ } = rhs;

        Polynomial::new_truncated(
            bulks::range([(); 0], len)
                .map(|i| {
                    lhs.borrow()
                        .bulk()
                        .skip(length::value::saturating_sub(i + 1, rhs_len))
                        .copied()
                        .zip(rhs.borrow().bulk().take(i + 1).rev().copied())
                        .map(|(lhs, rhs)| lhs*rhs)
                        .sum_from(Zero::zero())
                })
        )
    }
}
impl<T1, T2, B2, D> MulAssign<Polynomial<T2, B2, D>> for Polynomial<T1, [()], D>
where
    B2: Nearest + ?Sized,
    T1: Mul<T2, Output = T1> + Copy + Zero,
    T2: Copy,
    D: SpectralDomain,
{
    fn mul_assign(&mut self, rhs: Polynomial<T2, B2, D>)
    {
        let rhs_len = rhs.length();
        let len = length::value::saturating_sub(length::value::add(self.length(), rhs.length()), [(); 1]);

        let Self { coefficients, domain: _ } = self;
        let lhs = core::mem::take(coefficients);
        let Polynomial { coefficients: rhs, domain: _ } = rhs;

        *self = Polynomial::new_truncated(
            bulks::range([(); 0], len)
                .map(|i| {
                    lhs.bulk()
                        .skip(length::value::saturating_sub(i + 1, rhs_len))
                        .copied()
                        .zip(rhs.borrow().bulk().take(i + 1).rev().copied())
                        .map(|(lhs, rhs)| lhs*rhs)
                        .sum_from(Zero::zero())
                })
            )
    }
}