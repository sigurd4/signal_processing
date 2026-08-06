use core::{borrow::Borrow, ops::Div};

use bulks::Nearest;
use num_traits::Zero;

use crate::{Tf, domain::SpectralDomain};

impl<T1, T2, B1, B2, A1, A2, D> PartialEq<Tf<T2, B2, A2, D>> for Tf<T1, B1, A1, D>
where
    T1: PartialEq<T2>,
    B1: Nearest + ?Sized,
    B2: Nearest + ?Sized,
    A1: Nearest + ?Sized,
    A2: Nearest + ?Sized,
    D: SpectralDomain
{
    fn eq(&self, other: &Tf<T2, B2, A2, D>) -> bool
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

        trait DivFuzzy: Sized
        {
            fn div_fuzzy(&self, rhs: Option<&Self>) -> Result<Self, &Self>;
        }
        impl<T> DivFuzzy for T
        {
            default fn div_fuzzy(&self, _rhs: Option<&Self>) -> Result<Self, &Self>
            {
                Err(self)
            }
        }
        impl<T> DivFuzzy for T
        where
            T: Div<Output = Self> + Copy
        {
            fn div_fuzzy(&self, rhs: Option<&Self>) -> Result<Self, &Self>
            {
                rhs.map(|&rhs| *self/rhs).ok_or(self)
            }
        }

        let b_lhs = self.numer.coefficients.borrow().trim_zeros();
        let b_rhs = other.numer.coefficients.borrow().trim_zeros();
        let a_lhs = self.denom.coefficients.borrow().trim_zeros();
        let a_rhs = other.denom.coefficients.borrow().trim_zeros();

        let a0_lhs = a_lhs.first();
        let a0_rhs = a_rhs.first();

        b_lhs.iter()
            .map(|b| b.div_fuzzy(a0_lhs))
            .eq_by(b_rhs.iter().map(|b| b.div_fuzzy(a0_rhs)), |lhs, rhs| {
                let (Ok(lhs) | Err(lhs)) = lhs.as_ref().map_err(core::mem::copy);
                let (Ok(rhs) | Err(rhs)) = rhs.as_ref().map_err(core::mem::copy);
                *lhs == *rhs
            })
    }
} 