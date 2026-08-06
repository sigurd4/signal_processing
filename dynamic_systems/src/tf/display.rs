use core::{borrow::Borrow, fmt::Display};

use array_trait::length::{self, Length};
use bulks::Nearest;
use num_traits::{One, Signed, Zero};

use crate::{Polynomial, Tf, domain::SpectralDomain};

impl<T, B, A, D> Display for Tf<T, B, A, D>
where
    T: Display,
    B: Nearest + ?Sized,
    A: Nearest + ?Sized,
    D: SpectralDomain
{
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result
    {
        trait IsZero
        {
            fn _is_zero(&self) -> bool;
            fn _is_one_termed(&self) -> bool;
        }
        impl<T, B, D> IsZero for Polynomial<T, B, D>
        where
            B: Nearest + ?Sized,
            D: SpectralDomain
        {
            default fn _is_zero(&self) -> bool
            {
                length::value::eq(self.length(), [(); 0])
            }
            default fn _is_one_termed(&self) -> bool
            {
                self._is_zero()
            }
        }
        impl<T, B, D> IsZero for Polynomial<T, B, D>
        where
            T: Zero,
            B: Nearest + ?Sized,
            D: SpectralDomain
        {
            fn _is_zero(&self) -> bool
            {
                self.is_zero()
            }
            fn _is_one_termed(&self) -> bool
            {
                self.coefficients.borrow()
                    .iter()
                    .filter(|c| !c.is_zero())
                    .count() <= 1
            }
        }

        trait IsOne
        {
            fn _is_one(&self) -> bool;
        }
        impl<T, B, D> IsOne for Polynomial<T, B, D>
        where
            B: Nearest + ?Sized,
            D: SpectralDomain
        {
            default fn _is_one(&self) -> bool
            {
                false
            }
        }
        impl<T, B, D> IsOne for Polynomial<T, B, D>
        where
            T: One + Zero,
            B: Nearest + ?Sized,
            [(); 1]: Length<Value = [(); 1], Max<B> = B>,
            D: SpectralDomain,
            Self: PartialEq
        {
            fn _is_one(&self) -> bool
            {
                self.is_one()
            }
        }

        trait IsNeg: Sized
        {
            fn _is_neg(&self) -> Option<Self>;
        }
        impl<T, B, D> IsNeg for Polynomial<T, B, D>
        where
            B: Nearest + ?Sized,
            D: SpectralDomain
        {
            default fn _is_neg(&self) -> Option<Self>
            {
                None
            }
        }
        impl<T, B, D> IsNeg for Polynomial<T, B, D>
        where
            T: Signed + Zero + Clone,
            B: Nearest + ?Sized,
            D: SpectralDomain
        {
            fn _is_neg(&self) -> Option<Self>
            {
                let mut terms = self.coefficients.borrow();
                while let Some(term) = terms.first() && term.is_zero()
                {
                    terms = &terms[1..]
                }
                if let Some(term) = terms.first() && term.is_negative()
                {
                    Some(-self.clone())
                }
                else
                {
                    None
                }
            }
        }

        let Self { numer, denom } = self;

        match (numer._is_neg(), denom._is_neg())
        {
            (Some(numer), Some(denom)) => match (numer._is_one_termed(), denom._is_one_termed())
            {
                (true, true) | (false, true) if denom._is_one() =>  write!(f, "{numer}"),
                (true, true) => write!(f, "{numer}/{denom}"),
                (false, true) => write!(f, "({numer})/{denom}"),
                (true, false) => write!(f, "{numer}/({denom})"),
                (false, false) => write!(f, "({numer})/({denom})")
            },
            (None, None) => match (numer._is_one_termed(), denom._is_one_termed())
            {
                (true, true) | (false, true) if denom._is_one() =>  write!(f, "{numer}"),
                (true, true) => write!(f, "{numer}/{denom}"),
                (false, true) => write!(f, "({numer})/{denom}"),
                (true, false) => write!(f, "{numer}/({denom})"),
                (false, false) => write!(f, "({numer})/({denom})")
            },
            (Some(numer_abs), None) => match (numer_abs._is_one_termed(), denom._is_one_termed())
            {
                (true, true) | (false, true) if denom._is_one() =>  write!(f, "{numer}"),
                (true, true) => write!(f, "{numer}/{denom}"),
                (false, true) => write!(f, "({numer})/{denom}"),
                (true, false) => write!(f, "{numer}/({denom})"),
                (false, false) => write!(f, "({numer})/({denom})")
            },
            (None, Some(denom_abs)) => match (numer._is_one_termed(), denom_abs._is_one_termed())
            {
                (true, true) | (false, true) if denom_abs._is_one() =>  write!(f, "-({numer})"),
                (true, true) => write!(f, "{numer}/({denom})"),
                (false, true) => write!(f, "({numer})/({denom})"),
                (true, false) => write!(f, "{numer}/({denom})"),
                (false, false) => write!(f, "({numer})/({denom})")
            }
        }
    }
}