use core::{iter::Sum, ops::Add};

use bulks::Nearest;

use crate::{Tf, domain::SpectrumDomain};

impl<T1, T2, B, A, D> Sum<Tf<T1, B, A, D>> for Tf<T2, [()], [()], D>
where
    B: Nearest,
    A: Nearest,
    D: SpectrumDomain,
{
    fn sum<I: Iterator<Item = Tf<T1, B, A, D>>>(iter: I) -> Self
    {
        iter.fold(Tf::one(), Add::add)
    }
}