use core::ops::{BitAnd, Shr};

use bulks::Nearest;
use num_integer::Integer;
use num_traits::{One, Pow, Unsigned, Zero};

use crate::{Polynomial, domain::SpectralDomain};

impl<T, B, D, I> Pow<I> for Polynomial<T, B, D>
where
    T: Clone + One + Zero + Copy,
    B: Nearest + ?Sized,
    I: Unsigned + Integer + BitAnd<I, Output = I> + Shr<usize, Output = I> + Copy,
    D: SpectralDomain
{
    type Output = Polynomial<T, [()], D>;

    fn pow(self, mut n: I) -> Self::Output
    {
        let Self { coefficients, domain } = self;
        let mut x = Polynomial {
            coefficients: coefficients.into_iter()
                .collect(),
            domain
        };
        let mut r = if (n & I::one()) == I::one()
        {
            x.clone()
        }
        else
        {
            Polynomial {
                coefficients: vec![T::one()],
                domain
            }
        };
    
        let two = I::one() + I::one();
        loop
        {
            n = n/two;
            if n == I::zero()
            {
                break;
            }
            x *= x.clone();
            if (n & I::one()) == I::one()
            {
                r *= x.clone();
            }
        }
    
        r
    }
}