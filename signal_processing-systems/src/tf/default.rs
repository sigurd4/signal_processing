use bulks::Nearest;
use num_traits::{One, Zero};

use crate::{Tf, domain::SpectrumDomain};

impl<T, B, A, D> Default for Tf<T, B, A, D>
where
    T: One + Zero,
    B: Nearest,
    A: Nearest,
    D: SpectrumDomain
{
    fn default() -> Self
    {
        Self::one()
    }
}