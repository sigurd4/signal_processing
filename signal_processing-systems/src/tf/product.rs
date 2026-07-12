use std::{iter::Product, ops::Mul};

use bulks::Nearest;

use crate::{Tf, domain::SpectrumDomain};

impl<T1, T2, B, A, D> Product<Tf<T1, B, A, D>> for Tf<T2, [()], [()], D>
where
    B: Nearest,
    A: Nearest,
    T2: Mul<T1, Output = T2>,
    D: SpectrumDomain,
{
    fn product<I: Iterator<Item = Tf<T1, B, A, D>>>(iter: I) -> Self
    {
        iter.fold(Tf::one(), Mul::mul)
    }
}