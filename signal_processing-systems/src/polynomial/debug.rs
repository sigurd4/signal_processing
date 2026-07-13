use core::fmt::Debug;

use bulks::Nearest;

use crate::{Polynomial, domain::SpectralDomain};

impl<T, B, D> Debug for Polynomial<T, B, D>
where
    B: Nearest<Nearest<T>: Debug> + ?Sized,
    D: SpectralDomain
{
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result
    {
        let Self { coefficients, domain: _ } = self;

        f.debug_struct("Polynomial")
            .field("coefficients", coefficients)
            .finish()
    }
}