use core::marker::Destruct;

use bulks::Nearest;

use crate::{Polynomial, domain::SpectrumDomain};

const impl<T, B, D> Clone for Polynomial<T, B, D>
where
    B: Nearest<Nearest<T>: ~const Clone + ~const Destruct> + ?Sized,
    D: SpectrumDomain
{
    fn clone(&self) -> Self
    {
        let Self { coefficients, domain } = self;
        Self {
            coefficients: coefficients.clone(),
            domain: *domain
        }
    }
    fn clone_from(&mut self, source: &Self)
    where
        Self: ~const Destruct
    {
        let Self { coefficients, domain: _ } = source;
        self.coefficients.clone_from(coefficients);
    }
}