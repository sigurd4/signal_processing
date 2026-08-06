use core::ops::Add;

use array_trait::length::Length;
use bulks::Nearest;
use num_traits::{One, Zero};

use crate::{Tf, domain::SpectralDomain, polynomial::Polynomial};

impl<T, B, A, D> Tf<T, B, A, D>
where
    B: Nearest + ?Sized,
    A: Nearest + ?Sized,
    [(); 1]: Length<Value = [(); 1], Max<A> = A>,
    T: One + Zero,
    D: SpectralDomain
{
    pub fn zero() -> Self
    {
        Self {
            numer: Polynomial::zero(),
            denom: Polynomial::one()
        }
    }
    pub fn is_zero(&self) -> bool
    {
        self.numer.is_zero() && !self.denom.is_zero()
    }
    pub fn set_zero(&mut self)
    {
        self.numer.set_zero();
        self.denom.set_one();
    }
}
impl<T, B, A, D> Zero for Tf<T, B, A, D>
where
    B: Nearest,
    A: Nearest,
    [(); 1]: Length<Value = [(); 1], Max<A> = A>,
    T: One + Zero,
    D: SpectralDomain,
    Self: Add<Output = Self>
{
    fn zero() -> Self
    {
        Self::zero()
    }
    fn is_zero(&self) -> bool
    {
        self.is_zero()
    }
    fn set_zero(&mut self)
    {
        self.set_zero();
    }
}