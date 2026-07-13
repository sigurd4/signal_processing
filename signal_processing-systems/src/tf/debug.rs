use core::fmt::Debug;

use bulks::Nearest;

use crate::{Tf, domain::SpectralDomain};

impl<T, B, A, D> Debug for Tf<T, B, A, D>
where
    B: Nearest<Nearest<T>: Debug> + ?Sized,
    A: Nearest<Nearest<T>: Debug> + ?Sized,
    D: SpectralDomain
{
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result
    {
        let Self { numer, denom } = self;
        f.debug_struct("Tf")
            .field("numer", numer)
            .field("denom", denom)
            .finish()
    }
}