use core::{marker::PhantomData, ops::{BitAnd, Shr}};

use bulks::Nearest;
use num_integer::Integer;
use num_traits::{Inv, One, Pow, Zero};

use crate::{Polynomial, Tf, domain::SpectralDomain};

impl<T, B, A, D, I> Pow<I> for Tf<T, B, A, D>
where
    T: Clone + One + Copy + Zero,
    B: Nearest + ?Sized,
    A: Nearest + ?Sized,
    I: Integer + BitAnd<I, Output = I> + Shr<usize, Output = I> + Copy,
    D: SpectralDomain
{
    type Output = Tf<T, [()], [()], D>;

    fn pow(self, mut n: I) -> Self::Output
    {
        let x = Tf {
            numer: Polynomial {
                coefficients: self.numer.coefficients.into_iter()
                    .collect(),
                domain: PhantomData
            },
            denom: Polynomial {
                coefficients: self.denom.coefficients.into_iter()
                    .collect(),
                domain: PhantomData
            }
        };
        let mut x = if n < I::zero()
        {
            x.inv()
        }
        else
        {
            x
        };
        x.simplify();
        let mut r = if (n & I::one()) == I::one()
        {
            x.clone()
        }
        else
        {
            Tf {
                numer: Polynomial {
                    coefficients: vec![T::one()],
                    domain: PhantomData
                },
                denom: Polynomial {
                    coefficients: vec![T::one()],
                    domain: PhantomData
                }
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