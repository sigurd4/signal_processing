use core::{borrow::BorrowMut, ops::Add};
use std::alloc::Allocator;

use array_trait::AsSlice;
use bulks::Nearest;
use num_traits::Zero;

use crate::{Polynomial, domain::SpectrumDomain};

impl<T, B, D> Polynomial<T, B, D>
where
    T: Zero,
    B: Nearest + ?Sized,
    D: SpectrumDomain
{
    pub fn zero() -> Self
    {
        Self::new_truncated(core::iter::empty())
    }
    pub fn is_zero(&self) -> bool
    where
        T: Zero
    {
        let mut s = self.coefficients.as_slice();
        while let Some(e) = s.last() && e.is_zero()
        {
            s = &s[..s.len() - 1]
        }
        s.is_empty()
    }
    pub fn set_zero(&mut self)
    {
        trait SetZero<T>: BorrowMut<[T]>
        {
            fn set_zero(&mut self);
        }
        impl<T, C> SetZero<T> for C
        where
            C: BorrowMut<[T]>,
            T: Zero
        {
            default fn set_zero(&mut self)
            {
                let slice = self.borrow_mut();
                slice.fill_with(T::zero);
            }
        }
        impl<T, A> SetZero<T> for Vec<T, A>
        where
            A: Allocator,
            T: Zero
        {
            fn set_zero(&mut self)
            {
                self.clear();
            }
        }

        SetZero::set_zero(&mut self.coefficients);
    }
}
impl<T, B, D> Zero for Polynomial<T, B, D>
where
    T: Zero,
    B: Nearest + ?Sized,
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
        self.set_zero()
    }
}