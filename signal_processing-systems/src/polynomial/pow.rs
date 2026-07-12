use core::ops::{BitAnd, Shr};

use bulks::{Bulk, IntoBulk, Nearest};
use num_integer::Integer;
use num_traits::{One, Pow, Unsigned};

use crate::{Polynomial, domain::SpectrumDomain};

impl<T, B, D, I> Pow<I> for Polynomial<T, B, D>
where
    B: Nearest,
    I: Unsigned + Integer + BitAnd<I, Output = I> + Shr<usize, Output = I> + Copy,
    D: SpectrumDomain
{
    type Output = Polynomial<T, [()], D>;

    fn pow(self, mut n: I) -> Self::Output
    {
        let mut x = self.coefficients.into_bulk()
            .collect();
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