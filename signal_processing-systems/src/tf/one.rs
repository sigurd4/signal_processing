use core::ops::Mul;

use array_trait::length::Length;
use bulks::Nearest;
use num_traits::{One, Zero};

use crate::{Tf, domain::SpectralDomain, polynomial::Polynomial};

impl<T, B, A, D> Tf<T, B, A, D>
where
    B: Nearest + ?Sized,
    A: Nearest + ?Sized,
    [(); 1]: Length<Value = [(); 1], Max<B> = B, Max<A> = A>,
    T: One + Zero,
    D: SpectralDomain
{
    pub fn one() -> Self
    {
        Self {
            numer: Polynomial::one(),
            denom: Polynomial::one()
        }
    }
    pub fn is_one(&self) -> bool
    where
        Self: PartialEq
    {
        trait IsOne<T>
        {
            fn is_one(&self) -> bool;
        }
        impl<T, B, A, D> IsOne<T> for Tf<T, B, A, D>
        where
            T: One + Zero,
            B: Nearest + ?Sized,
            A: Nearest + ?Sized,
            [(); 1]: Length<Value = [(); 1], Max<B> = B, Max<A> = A>,
            D: SpectralDomain,
            Self: PartialEq
        {
            default fn is_one(&self) -> bool
            {
                *self == Self::one()
            }
        }
        impl<T, B, A, D> IsOne<T> for Tf<T, B, A, D>
        where
            T: One + Zero + PartialEq,
            B: Nearest + ?Sized,
            A: Nearest + ?Sized,
            [(); 1]: Length<Value = [(); 1], Max<B> = B, Max<A> = A>,
            D: SpectralDomain,
            Self: PartialEq
        {
            fn is_one(&self) -> bool
            {
                !self.numer.is_zero() && !self.denom.is_zero() && self.denom == self.numer
            }
        }

        IsOne::is_one(self)
    }
    pub fn set_one(&mut self)
    {
        self.numer.set_one();
        self.denom.set_one();
    }
}
impl<T, B, A, D> One for Tf<T, B, A, D>
where
    B: Nearest + ?Sized,
    A: Nearest + ?Sized,
    [(); 1]: Length<Value = [(); 1], Max<B> = B, Max<A> = A>,
    T: One + Zero,
    D: SpectralDomain,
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