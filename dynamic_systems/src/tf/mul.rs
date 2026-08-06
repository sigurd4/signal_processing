use core::ops::MulAssign;
use std::ops::Mul;

use bulks::Nearest;
use num_traits::Zero;

use crate::{ConvolveLength, Tf, domain::SpectralDomain};

impl<T1, T2, T3, B1, B2, A1, A2, D> Mul<Tf<T2, B2, A2, D>> for Tf<T1, B1, A1, D>
where
    B1: Nearest + ?Sized,
    B2: Nearest + ?Sized,
    A1: Nearest + ?Sized,
    A2: Nearest + ?Sized,
    T1: Mul<T2, Output = T3> + Copy,
    T2: Copy,
    T3: Zero,
    D: SpectralDomain,
{
    type Output = Tf<T3, ConvolveLength<B1, B2>, ConvolveLength<A1, A2>, D>;

    fn mul(self, rhs: Tf<T2, B2, A2, D>) -> Self::Output
    {
        let mut product = Tf {
            numer: self.numer*rhs.numer,
            denom: self.denom*rhs.denom
        };
        product.simplify();
        product
    }
}
impl<T1, T2, B2, A2, D> MulAssign<Tf<T2, B2, A2, D>> for Tf<T1, [()], [()], D>
where
    B2: Nearest + ?Sized,
    A2: Nearest + ?Sized,
    T1: Mul<T2, Output = T1> + Copy + Zero,
    T2: Copy,
    D: SpectralDomain,
{
    fn mul_assign(&mut self, rhs: Tf<T2, B2, A2, D>)
    {
        self.numer *= rhs.numer;
        self.denom *= rhs.denom;
        self.simplify();
    }
}