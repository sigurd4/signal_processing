use core::ops::{Div, DivAssign, Mul};

use bulks::Nearest;
use num_traits::Zero;

use crate::{ConvolveLength, Tf, domain::SpectralDomain};

impl<T1, T2, T3, B1, B2, A1, A2, D> Div<Tf<T2, B2, A2, D>> for Tf<T1, B1, A1, D>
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
    type Output = Tf<T3, ConvolveLength<B1, A2>, ConvolveLength<A1, B2>, D>;

    fn div(self, rhs: Tf<T2, B2, A2, D>) -> Self::Output
    {
        let mut product = Tf {
            numer: self.numer*rhs.denom,
            denom: self.denom*rhs.numer
        };
        product.simplify();
        product
    }
}
impl<T1, T2, B2, A2, D> DivAssign<Tf<T2, B2, A2, D>> for Tf<T1, [()], [()], D>
where
    B2: Nearest + ?Sized,
    A2: Nearest + ?Sized,
    T1: Mul<T2, Output = T1> + Copy + Zero,
    T2: Copy,
    D: SpectralDomain,
{
    fn div_assign(&mut self, rhs: Tf<T2, B2, A2, D>)
    {
        self.numer *= rhs.denom;
        self.denom *= rhs.numer;
        self.simplify();
    }
}