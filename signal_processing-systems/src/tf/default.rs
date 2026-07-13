use array_trait::length::Length;
use bulks::Nearest;
use num_traits::{One, Zero};

use crate::{Tf, domain::SpectralDomain};

impl<T, B, A, D> Default for Tf<T, B, A, D>
where
    B: Nearest + ?Sized,
    A: Nearest + ?Sized,
    [(); 1]: Length<Value = [(); 1], Max<B> = B, Max<A> = A>,
    T: One + Zero,
    D: SpectralDomain
{
    fn default() -> Self
    {
        Self::one()
    }
}