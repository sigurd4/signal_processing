use core::borrow::Borrow;

use bulks::{AsBulk, Bulk, Nearest};

use crate::{Polynomial, domain::SpectralDomain};

impl<T, B, D> Clone for Polynomial<T, B, D>
where
    T: Clone,
    B: Nearest + ?Sized,
    D: SpectralDomain
{
    default fn clone(&self) -> Self
    {
        let len = self.length();
        let Self { coefficients, domain } = self;
        Self {
            coefficients: coefficients.borrow()
                .bulk()
                .map(Clone::clone)
                .resize_with(len, || panic!())
                .collect(),
            domain: *domain
        }
    }
    default fn clone_from(&mut self, source: &Self)
    {
        *self = source.clone()
    }
}
impl<T, B, D> Clone for Polynomial<T, B, D>
where
    T: Clone,
    B: Nearest<Nearest<T>: Clone> + ?Sized,
    D: SpectralDomain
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
    {
        let Self { coefficients, domain: _ } = source;
        self.coefficients.clone_from(coefficients);
    }
}