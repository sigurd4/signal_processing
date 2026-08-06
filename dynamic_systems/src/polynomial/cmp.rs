use core::borrow::Borrow;

use bulks::Nearest;
use num_traits::Zero;

use crate::{Polynomial, domain::SpectralDomain};

impl<T1, T2, B1, B2, D> PartialEq<Polynomial<T2, B2, D>> for Polynomial<T1, B1, D>
where
    T1: PartialEq<T2>,
    B1: Nearest + ?Sized,
    B2: Nearest + ?Sized,
    D: SpectralDomain
{
    fn eq(&self, other: &Polynomial<T2, B2, D>) -> bool
    {
        trait TrimZeros
        {
            fn trim_zeros(&self) -> &Self;
        }
        impl<T> TrimZeros for [T]
        {
            default fn trim_zeros(&self) -> &Self
            {
                self
            }
        }
        impl<T> TrimZeros for [T]
        where
            T: Zero
        {
            fn trim_zeros(&self) -> &Self
            {
                let mut slice = self;
                while let Some(last) = slice.last() && last.is_zero()
                {
                    slice = &slice[..slice.len() - 1];
                }
                slice
            }
        }

        let b_lhs = self.coefficients.borrow().trim_zeros();
        let b_rhs = other.coefficients.borrow().trim_zeros();

        b_lhs.iter()
            .eq(b_rhs)
    }
}