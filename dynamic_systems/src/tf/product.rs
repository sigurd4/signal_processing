use core::ops::MulAssign;
use std::iter::Product;

use bulks::Nearest;
use num_traits::{One, Zero};

use crate::{Tf, domain::SpectralDomain};

impl<T1, T2, B, A, D> Product<Tf<T1, B, A, D>> for Tf<T2, [()], [()], D>
where
    B: Nearest + ?Sized,
    A: Nearest + ?Sized,
    D: SpectralDomain,
    T2: One + Zero,
    Tf<T2, [()], [()], D>: MulAssign<Tf<T1, B, A, D>>
{
    fn product<I: Iterator<Item = Tf<T1, B, A, D>>>(iter: I) -> Self
    {
        iter.fold(Tf::new_truncated(bulks::once(T2::one()), bulks::once(T2::one())), |mut a, b| {
            a *= b;
            a
        })
    }
}