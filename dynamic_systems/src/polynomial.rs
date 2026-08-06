use core::{borrow::Borrow, marker::PhantomData};

use array_trait::length::{self, Length, LengthValue};
use bulks::{Bulk, IntoBulk, Nearest};
use num_traits::{One, Zero};

use crate::{domain::{self, SpectralDomain}, util::IsApproximateZero};

moddef::moddef!(
    mod {
        add,
        clone,
        cmp,
        debug,
        default,
        display,
        div,
        euclid,
        inv,
        mul,
        neg,
        one,
        pow,
        product,
        sub,
        sum,
        zero
    }
);

#[derive(Copy)]
pub struct Polynomial<T, B, D>
where
    B: Nearest + ?Sized,
    D: SpectralDomain
{
    pub coefficients: B::Nearest<T>,
    pub(crate) domain: PhantomData<D>
}

impl<T, B, D> Polynomial<T, B, D>
where
    B: Nearest + ?Sized,
    D: SpectralDomain,
{
    pub fn new<I>(coefficients: I) -> Self
    where
        T: Zero,
        I: IntoBulk<Item = T, IntoBulk: Bulk<MinLength: Length<Max<B> = B>, MaxLength: Length<Max<B> = B>>>
    {
        Self::new_truncated(coefficients)
    }
    pub fn new_truncated<I>(coefficients: I) -> Self
    where
        T: Zero,
        I: IntoBulk<Item = T>
    {
        let bulk = coefficients.into_bulk();

        let len = length::value::or_len::<length::Value<B>>(bulk.len());

        Polynomial {
            coefficients: bulk.resize_with(len, Zero::zero)
                .collect(),
            domain: PhantomData
        }
    }
    pub fn truncate<N>(self, terms: N) -> Polynomial<T, N::Length<()>, D>
    where
        T: Zero,
        N: LengthValue<Length<()>: Nearest>,
        <<B as Nearest>::Nearest<T> as IntoIterator>::IntoIter: ExactSizeIterator
    {
        let Self { coefficients: b, domain } = self;

        Polynomial {
            coefficients: b.into_bulk()
                .resize_with(terms, T::zero)
                .collect(),
            domain
        }
    }
    pub fn length(&self) -> B::Value
    {
        length::value::or_len(self.coefficients.borrow().len())
    }

    pub fn into_dyn(self) -> Polynomial<T, [()], D>
    {
        let Self { coefficients: b, domain } = self;

        Polynomial {
            coefficients: b.into_iter()
                .collect(),
            domain
        }
    }

    pub fn gcd<B2>(self, other: Polynomial<T, B2, D>) -> Polynomial<T, [()], D>
    where
        T: Zero + One,
        B2: Nearest + ?Sized
    {
        let mut a = self.into_dyn();
        let mut b = other.into_dyn();

        while !b.coefficients
            .iter()
            .all(|b| b.is_approximate_zero())
        {
            let r = a.rem_euclid(&b);
            a = b;
            b = r;
        }
        if a.is_zero()
        {
            Polynomial::one()
        }
        else
        {
            let norm = a[0];
            a.div_assign_all(norm);
            a
        }

        todo!()
    }

    pub fn simplify(&mut self)
    {
        trait TrimZeros
        {
            fn trim_zeros(&mut self);
        }
        impl<T> TrimZeros for T
        where
            T: ?Sized
        {
            default fn trim_zeros(&mut self)
            {
                
            }
        }
        impl<T> TrimZeros for Vec<T>
        where
            T: Zero
        {
            fn trim_zeros(&mut self)
            {
                while self.last().is_some_and(|x| x.is_approximate_zero())
                {
                    self.truncate(self.len() - 1);
                }
            }
        }

        TrimZeros::trim_zeros(&mut self.coefficients);
    }
}

impl<T, B> Polynomial<T, B, domain::S>
where
    T: Zero + One,
    B: Nearest + ?Sized,
    [(); 2]: Length<Value = [(); 2], Max<B> = B>
{
    pub fn s() -> Self
    {
        Self::new([T::zero(), T::one()])
    }
}
impl<T, B> Polynomial<T, B, domain::Z>
where
    T: Zero + One,
    B: Nearest + ?Sized,
    [(); 2]: Length<Value = [(); 2], Max<B> = B>
{
    pub fn z() -> Self
    {
        Self::new([T::zero(), T::one()])
    }
}

pub macro polynomial {
    ($t:path[$s:ident]= {$e:expr}) => {
        {
            use crate::domain::s;
            Polynomial::<$t, [(); 2], s!($s)>::$s();
            let e: Polynomial<$t, _, s!($s)> = $e;
            e
        }
    },
    ($t:path[$s:ident]=) => {
        {
            use crate::domain::s;
            Polynomial::<$t, [(); 0], s!($s)>::zero()
        }
    },
    ($t:path[$s:ident]= $ss:ident) => {
        {
            use crate::domain::s;
            #[allow(unused)]
            let $s: Polynomial::<$t, [(); 2], s!($s)> = Polynomial::$s();
            Polynomial::<$t, [(); 2], s!($ss)>::from($ss)
        }
    },
    ($t:path[$s:ident]= $ss:ident^$ps:literal) => {
        {
            use crate::domain::s;
            #[allow(unused)]
            let $s: Polynomial::<$t, [(); 2], s!($s)> = Polynomial::$s();
            num_traits::Pow::pow(Polynomial::<$t, [(); 2], s!($ss)>::from($ss), $ps as u32)
        }
    },
    ($t:path[$s:ident]= -($($lhs:tt)*)^$lp:literal $($op:tt ($($rhs:tt)*))?) => {
        -num_traits::Pow::pow(polynomial!($t[$s]= $($lhs)*), $lp as u32)$($op polynomial!($t[$s]= $($rhs)*))*
    },
    ($t:path[$s:ident]= -($($lhs:tt)*) $($op:tt ($($rhs:tt)*))?) => {
        -polynomial!($t[$s]= $($lhs)*)$($op polynomial!($t[$s]= $($rhs)*))*
    },
    ($t:path[$s:ident]= -$lhs:tt$(^$lp:literal)? $($op:tt $rhs:tt$(^$rp:literal)?)*) => {
        -polynomial!($t[$s]= $lhs$(^$lp)?)$($op polynomial!($t[$s]= $rhs$(^$rp)?))*
    },
    ($t:path[$s:ident]= $c:literal) => {
        {
            use crate::domain::s;
            Polynomial::<$t, [(); 1], s!($s)>::new(
                bulks::once(<$t as num_traits::NumCast>::from($c).unwrap())
            )
        }
    },
    ($t:path[$s:ident]= $c:literal + $ci:literal j) => {
        {
            use crate::domain::s;
            Polynomial::<num_complex::Complex<<$t as num_complex::ComplexFloat>::Real>, [(); 2], s!($s)>::new(
                [num_complex::Complex::new(<$t as num_traits::NumCast>::from($c).unwrap(), <$t as num::NumCast>::from($ci).unwrap())]
            )
        }
    },
    ($t:path[$s:ident]= $c:literal - $ci:literal j) => {
        {
            use crate::domain::s;
            Polynomial::<num::Complex<<$t as num::complex::ComplexFloat>::Real>, [(); 2], s!($s)>::new(
                [num::Complex::new(<$t as num::NumCast>::from($c).unwrap(), -<$t as num::NumCast>::from($ci).unwrap())]
            )
        }
    },
    ($t:path[$s:ident]= $ci:literal j) => {
        {
            use crate::domain::s;
            Polynomial::<num::Complex<<$t as num::complex::ComplexFloat>::Real>, [(); 1], s!($s)>::new(
                bulks::once(num_complex::Complex::new(<$t as num::NumCast>::from(0).unwrap(), <$t as num::NumCast>::from($ci).unwrap()))
            )
        }
    },
    ($t:path[$s:ident]= $c:literal^$pc:literal) => {
        {
            use crate::domain::s;
            num::traits::Pow::pow(Polynomial::<$t, [(); 1], s!($s)>::new(
                bulks::once(<$t as num::NumCast>::from($c).unwrap())
            ), $pc as u32)
        }
    },
    ($t:path[$s:ident]= ($($lhs:tt)*)^$lp:literal $($op:tt ($($rhs:tt)*))?) => {
        num_traits::Pow::pow(polynomial!($t[$s]= $($lhs)*), $lp as u32)$($op polynomial!($t[$s]= $($rhs)*))*
    },
    ($t:path[$s:ident]= ($($lhs:tt)*) $($op:tt ($($rhs:tt)*))?) => {
        polynomial!($t[$s]= $($lhs)*)$($op polynomial!($t[$s]= $($rhs)*))*
    },
    ($t:path[$s:ident]= $lhs:tt$(^$lp:literal)? $($op:tt $rhs:tt$(^$rp:literal)?)*) => {
        polynomial!($t[$s]= $lhs$(^$lp)?)$($op polynomial!($t[$s]= $rhs$(^$rp)?))*
    },
}

#[cfg(test)]
mod test
{
    use crate::polynomial;

    #[test]
    fn it_works()
    {
        let p = polynomial!(f64[s] = -s + 1 - 2 + 2*(s^3));

        println!("{p}")
    }
}
