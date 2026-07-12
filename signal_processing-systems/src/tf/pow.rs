use core::ops::{BitAnd, Shr};

use bulks::{Bulk, IntoBulk, Nearest};
use num_integer::Integer;
use num_traits::{One, Pow};

use crate::{Tf, domain::SpectrumDomain};

impl<T, B, A, D, I> Pow<I> for Tf<T, B, A, D>
where
    B: Nearest,
    A: Nearest,
    I: Integer + BitAnd<I, Output = I> + Shr<usize, Output = I> + Copy,
    D: SpectrumDomain
{
    type Output = Tf<T, [()], [()], D>;

    fn pow(self, mut n: I) -> Self::Output
    {
        let mut x = if n < I::zero()
        {
            Tf {
                numer: self.denom.coefficients.into_bulk()
                    .collect(),
                denom: self.numer.coefficients.into_bulk()
                    .collect()
            }
        }
        else
        {
            Tf {
                numer: self.numer.coefficients.into_bulk()
                    .collect(),
                denom: self.denom.coefficients.into_bulk()
                    .collect()
            }
        };
        let mut r = if (n & I::one()) == I::one()
        {
            x.clone()
        }
        else
        {
            One::one()
        };
    
        let two = I::one() + I::one();
        loop
        {
            n = n/two;
            if n == I::zero()
            {
                break;
            }
            x = x.as_view()*x.as_view();
            if (n & I::one()) == I::one()
            {
                r = r*x.as_view();
            }
        }
    
        r
    }
}