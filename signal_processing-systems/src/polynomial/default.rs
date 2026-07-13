use array_trait::length::Length;
use bulks::Nearest;
use num_traits::{One, Zero};

use crate::{Polynomial, domain::SpectrumDomain};

impl<T, B, D> Default for Polynomial<T, B, D>
where
    T: One + Zero,
    B: Nearest + ?Sized,
    [(); 1]: Length<Value = [(); 1], Max<B> = B>,
    D: SpectrumDomain
{
    fn default() -> Self
    {
        Self::one()
    }
}