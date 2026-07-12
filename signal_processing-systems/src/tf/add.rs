use core::ops::{Add, Mul};

use array_trait::length;
use bulks::{Bulk, IntoBulk, Nearest};

use crate::{Tf, domain::SpectrumDomain};

impl<T1, T2, T3, T4, B1, B2, A1, A2, D> Add<Tf<T2, B2, A2, D>> for Tf<T1, B1, A1, D>
where
    B1: Nearest,
    B2: Nearest,
    A1: Nearest,
    A2: Nearest,
    length::SaturatingSub<length::Add<B1, A2>, [(); 1]>: Nearest,
    length::SaturatingSub<length::Add<A1, B2>, [(); 1]>: Nearest,
    length::Max<length::SaturatingSub<length::Add<B1, A2>, [(); 1]>, length::SaturatingSub<length::Add<A1, B2>, [(); 1]>>: Nearest,
    length::SaturatingSub<length::Add<A1, A2>, [(); 1]>: Nearest,
    T1: Mul<T2, Output = T3>,
    T3: Add<Output = T4> + Into<T4>,
    D: SpectrumDomain,
{
    type Output = Tf<T4, length::Max<length::SaturatingSub<length::Add<B1, A2>, [(); 1]>, length::SaturatingSub<length::Add<A1, B2>, [(); 1]>>, length::SaturatingSub<length::Add<A1, A2>, [(); 1]>, D>;

    fn add(self, rhs: Tf<T2, B2, A2, D>) -> Self::Output
    {
        let mut product = Tf {
            numer: self.numer*rhs.denom + self.denom*rhs.numer,
            denom: (self.denom*rhs.denom).coefficients.into_bulk()
                .map(Into::into)
                .collect()
        };
        product.simplify();
        product
    }
}