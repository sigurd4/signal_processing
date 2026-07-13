use core::{iter::Sum, ops::Add};

use bulks::Nearest;
use num_traits::Zero;

use crate::{Polynomial, domain::SpectralDomain};

impl<T1, T2, B1, B2, D> Sum<Polynomial<T1, B1, D>> for Polynomial<T2, B2, D>
where
    B1: Nearest + ?Sized,
    B2: Nearest<Max<B1> = B2> + ?Sized,
    T2: Add<T1, Output = T2> + Zero + Copy,
    D: SpectralDomain,
{
    fn sum<I: Iterator<Item = Polynomial<T1, B1, D>>>(iter: I) -> Self
    {
        iter.fold(Polynomial::new_truncated(bulks::empty()), |mut a, b| {
            a += b;
            a
        })
    }
}