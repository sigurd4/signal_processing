use bulks::Nearest;

use crate::{Polynomial, domain::SpectrumDomain};

impl<T, B, D> Default for Polynomial<T, B, D>
where
    B: Nearest<Max<[(); 1]> = B> + ?Sized,
    D: SpectrumDomain
{
    fn default() -> Self
    {
        Self::one()
    }
}