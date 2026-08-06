use bulks::Nearest;

use crate::{Tf, domain::SpectralDomain};

impl<T, B, A, D> Clone for Tf<T, B, A, D>
where
    T: Clone,
    B: Nearest + ?Sized,
    A: Nearest + ?Sized,
    D: SpectralDomain
{
    fn clone(&self) -> Self
    {
        let Self { numer, denom } = self;
        Self {
            numer: numer.clone(),
            denom: denom.clone()
        }
    }
    fn clone_from(&mut self, source: &Self)
    {
        let Self { numer, denom } = source;
        self.numer.clone_from(numer);
        self.denom.clone_from(denom);
    }
}