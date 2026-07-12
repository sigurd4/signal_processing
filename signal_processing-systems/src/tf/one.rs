use core::ops::Mul;

use bulks::Nearest;
use num_traits::{One, Zero};

use crate::{Tf, domain::SpectrumDomain, polynomial::Polynomial};

impl<T, B, A, D> Tf<T, B, A, D>
where
    B: Nearest,
    A: Nearest,
    T: One + Zero,
    D: SpectrumDomain
{
    pub fn one() -> Self
    {
        Polynomial::one()/Polynomial::one()
    }
    pub fn is_one(&self) -> bool
    where
        Self: PartialEq
    {
        !self.numer.is_zero() && !self.denom.is_zero() && self.denom == self.numer
    }
    pub fn set_one(&mut self)
    {
        self.numer.set_one();
        self.denom.set_one();
    }
}
impl<T, B, A, D> One for Tf<T, B, A, D>
where
    B: Nearest,
    A: Nearest,
    T: One + Zero,
    D: SpectrumDomain,
    Self: Mul<Output = Self>
{
    fn one() -> Self
    {
        Self::one()
    }
    fn is_one(&self) -> bool
    where
        Self: PartialEq
    {
        self.is_one()
    }
    fn set_one(&mut self)
    {
        self.set_one()
    }
}