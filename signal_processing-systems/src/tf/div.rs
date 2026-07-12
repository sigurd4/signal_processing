use core::ops::{Div, Mul};

use array_trait::length;
use bulks::Nearest;

use crate::{Tf, domain::SpectrumDomain};

impl<T1, T2, T3, B1, B2, A1, A2, D> Div<Tf<T2, B2, A2, D>> for Tf<T1, B1, A1, D>
where
    B1: Nearest,
    B2: Nearest,
    A1: Nearest,
    A2: Nearest,
    length::SaturatingSub<length::Add<B1, A2>, [(); 1]>: Nearest,
    length::SaturatingSub<length::Add<A1, B2>, [(); 1]>: Nearest,
    T1: Mul<T2, Output = T3>,
    D: SpectrumDomain,
{
    type Output = Tf<T3, length::SaturatingSub<length::Add<B1, A2>, [(); 1]>, length::SaturatingSub<length::Add<A1, B2>, [(); 1]>, D>;

    fn div(self, rhs: Tf<T2, B2, A2, D>) -> Self::Output
    {
        let mut fraction = Tf {
            numer: self.numer*rhs.denom,
            denom: self.denom*rhs.numer
        };
        fraction.simplify();
        fraction
    }
}