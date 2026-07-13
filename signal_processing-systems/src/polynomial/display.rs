use core::{borrow::Borrow, fmt::Display};

use bulks::Nearest;
use num_traits::{One, Signed, Zero};

use crate::{Polynomial, domain::SpectralDomain};

impl<T, B, D> Display for Polynomial<T, B, D>
where
    T: Display,
    B: Nearest + ?Sized,
    D: SpectralDomain
{
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result
    {
        trait IsZero
        {
            fn _is_zero(&self) -> bool;
        }
        impl<T> IsZero for T
        {
            default fn _is_zero(&self) -> bool
            {
                false
            }
        }
        impl<T> IsZero for T
        where
            T: Zero
        {
            fn _is_zero(&self) -> bool
            {
                self.is_zero()
            }
        }

        trait IsOne
        {
            fn _is_one(&self) -> bool;
        }
        impl<T> IsOne for T
        {
            default fn _is_one(&self) -> bool
            {
                false
            }
        }
        impl<T> IsOne for T
        where
            T: One + PartialEq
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
        impl<T> IsNeg for T
        {
            default fn _is_neg(&self) -> Option<Self>
            {
                None
            }
        }
        impl<T> IsNeg for T
        where
            T: Signed
        {
            fn _is_neg(&self) -> Option<Self>
            {
                if self.is_negative()
                {
                    Some(self.abs())
                }
                else
                {
                    None
                }
            }
        }

        let Self { coefficients, domain: _ } = self;

        let mut coefficients = coefficients.borrow().iter();
        if let Some(coeff) = coefficients.next()
        {
            let mut empty = true;
            if !coeff._is_zero()
            {
                match coeff._is_neg()
                {
                    None => write!(f, "{coeff}")?,
                    Some(coeff) => write!(f, "-{coeff}")?
                }
                empty = false
            }
            if let Some(coeff) = coefficients.next()
            {
                if !coeff._is_zero()
                {
                    if empty
                    {
                        match coeff._is_neg()
                        {
                            None => if coeff._is_one()
                            {
                                write!(f, "s")?
                            }
                            else
                            {
                                write!(f, "{coeff}*s")?
                            },
                            Some(coeff) => if coeff._is_one()
                            {
                                write!(f, "-s")?
                            }
                            else
                            {
                                write!(f, "-{coeff}*s")?
                            }
                        }
                    }
                    else
                    {
                        match coeff._is_neg()
                        {
                            None => if coeff._is_one()
                            {
                                write!(f, " + s")?
                            }
                            else
                            {
                                write!(f, " + {coeff}*s")?
                            },
                            Some(coeff) => if coeff._is_one()
                            {
                                write!(f, " - s")?
                            }
                            else
                            {
                                write!(f, " - {coeff}*s")?
                            }
                        }
                    }
                    empty = false
                }
                let mut power = 2;
                for coeff in coefficients
                {
                    if !coeff._is_zero()
                    {
                        if empty
                        {
                            if coeff._is_one()
                            {
                                write!(f, "s^{power}")?;
                            }
                            else
                            {
                                write!(f, "{coeff}*s^{power}")?
                            }
                        }
                        else
                        {
                            match coeff._is_neg()
                            {
                                None => if coeff._is_one()
                                {
                                    write!(f, " + s^{power}")?
                                }
                                else
                                {
                                    write!(f, " + {coeff}*s^{power}")?
                                },
                                Some(coeff) => if coeff._is_one()
                                {
                                    write!(f, " - s^{power}")?
                                }
                                else
                                {
                                    write!(f, " - {coeff}*s^{power}")?
                                }
                            }
                        }
                        empty = false
                    }
                    power += 1
                }
            }
            if empty
            {
                write!(f, "{coeff}")?;
            }
        }
        Ok(())
    }
}