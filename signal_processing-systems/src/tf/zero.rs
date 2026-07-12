use core::ops::Add;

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
    pub fn zero() -> Self
    {
        Polynomial::zero()/Polynomial::one()
    }
    pub fn is_zero(&self) -> bool
    where
        Self: PartialEq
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
    T: One + Zero,
    D: SpectrumDomain,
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