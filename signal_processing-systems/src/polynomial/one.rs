use core::{borrow::BorrowMut, ops::Mul};
use std::alloc::Allocator;

use array_trait::{AsSlice, length::Length};
use bulks::Nearest;
use num_traits::{One, Zero};

use crate::{Polynomial, domain::SpectralDomain};

impl<T, B, D> Polynomial<T, B, D>
where
    T: One + Zero,
    B: Nearest + ?Sized,
    [(); 1]: Length<Value = [(); 1], Max<B> = B>,
    D: SpectralDomain
{
    pub fn one() -> Self
    {
        Self::new(bulks::once_with(T::one))
    }
    pub fn is_one(&self) -> bool
    where
        Self: PartialEq
    {
        trait IsOne<T>
        {
            fn is_one(&self) -> bool;
        }
        impl<T, B, D> IsOne<T> for Polynomial<T, B, D>
        where
            T: One + Zero,
            B: Nearest + ?Sized,
            [(); 1]: Length<Value = [(); 1], Max<B> = B>,
            D: SpectralDomain,
            Self: PartialEq
        {
            default fn is_one(&self) -> bool
            {
                *self == Self::one()
            }
        }
        impl<T, B, D> IsOne<T> for Polynomial<T, B, D>
        where
            T: One + Zero + PartialEq,
            B: Nearest + ?Sized,
            [(); 1]: Length<Value = [(); 1], Max<B> = B>,
            D: SpectralDomain,
            Self: PartialEq
        {
            fn is_one(&self) -> bool
            {
                let mut s = self.coefficients.as_slice();
                while let Some(e) = s.last() && e.is_zero()
                {
                    s = &s[..s.len() - 1]
                }
                s.len() == 1 && s[0].is_one()
            }
        }

        IsOne::is_one(self)
    }
    pub fn set_one(&mut self)
    {
        trait SetOne<T>: BorrowMut<[T]>
        {
            fn set_one(&mut self);
        }
        impl<T, C> SetOne<T> for C
        where
            C: BorrowMut<[T]>,
            T: One + Zero
        {
            default fn set_one(&mut self)
            {
                let slice = self.borrow_mut();
                slice.fill_with(T::zero);
                slice[0] = T::one();
            }
        }
        impl<T, A> SetOne<T> for Vec<T, A>
        where
            A: Allocator,
            T: One + Zero
        {
            fn set_one(&mut self)
            {
                self.truncate(1);
                self[0] = T::one();
            }
        }

        SetOne::set_one(&mut self.coefficients);
    }
}
impl<T, B, D> One for Polynomial<T, B, D>
where
    T: One + Zero,
    B: Nearest + ?Sized,
    [(); 1]: Length<Value = [(); 1], Max<B> = B>,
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
        self.set_one();
    }
}

