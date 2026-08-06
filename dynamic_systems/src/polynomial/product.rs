use core::{iter::Product, ops::Mul};

use bulks::Nearest;
use num_traits::{One, Zero};

use crate::{Polynomial, domain::SpectralDomain};

impl<T1, T2, B, D> Product<Polynomial<T1, B, D>> for Polynomial<T2, [()], D>
where
    B: Nearest + ?Sized,
    T1: Copy,
    T2: Mul<T1, Output = T2> + Zero + One + Copy,
    D: SpectralDomain,
{
    fn product<I: Iterator<Item = Polynomial<T1, B, D>>>(iter: I) -> Self
    {
        iter.fold(Polynomial::new_truncated(bulks::once(T2::one())), |mut a, b| {
            a *= b;
            a
        })
    }
}