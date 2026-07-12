use array_trait::length::{self, Length};
use bulks::{Bulk, IntoBulk, Nearest};
use num_traits::{One, Zero};

use crate::{domain::{self, SpectrumDomain}, polynomial::Polynomial};

moddef::moddef!(
    mod {
        add,
        default,
        div,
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

#[derive(Debug, Clone/*, Copy*/)]
pub struct Tf<T, B, A, D>
where
    B: Nearest + ?Sized,
    A: Nearest + ?Sized,
    D: SpectrumDomain
{
    pub numer: Polynomial<T, B, D>,
    pub denom: Polynomial<T, A, D>
}

impl<T, B, A, D> Tf<T, B, A, D>
where
    B: Nearest + ?Sized,
    A: Nearest + ?Sized,
    D: SpectrumDomain
{
    pub const fn new<BB, AA>(numer: BB, denom: AA) -> Self
    where
        BB: ~const IntoBulk<Item = T, IntoBulk: Bulk<MinLength: Length<Min<B> = B>>>,
        AA: ~const IntoBulk<Item = T, IntoBulk: Bulk<MinLength: Length<Min<A> = A>>>,
        T: Zero
    {
        Self {
            numer: numer.into_bulk().collect(),
            denom: denom.into_bulk().collect()
        }
    }
    pub fn truncate<'a, N, M>(&'a self, numer: N, denom: M) -> Tf<T, N, M, D>
    where
        N: Nearest,
        M: Nearest
    {
        let Self { numer: b, denom: a } = self;

        let b = b.into_bulk();
        let a = a.into_bulk();

        let b_len = length::value::or_len(b.len());
        let a_len = length::value::or_len(a.len());

        Tf::new(
            b.into_bulk().resize_with(b_len, T::zero).collect(),
            a.into_bulk().resize_with(a_len, T::zero).collect(),
        )
    }
    pub fn simplify(&mut self)
    {
        
    }
}

impl<T, B, A> Tf<T, B, A, domain::S>
where
    B: Nearest + ?Sized,
    A: Nearest + ?Sized
{
    pub fn s() -> Self
    {
        Self::new([T::one(), T::zero()], [T::one()])
    }
}
impl<T, B, A> Tf<T, B, A, domain::Z>
where
    B: Nearest + ?Sized,
    A: Nearest + ?Sized
{
    pub fn z() -> Self
    {
        Self::new([T::one(), T::zero()], [T::one()])
    }
}

#[allow(unused)]
macro s {
    (s) => {crate::domain::S},
    (z) => {crate::domain::Z},
}
pub macro tf {
    ($t:path[$s:ident]= {$e:expr}) => {
        {
            Tf::<$t, [(); 2], [(); 1], s!($s)>::$s();
            let e: Tf<$t, _, _, s!($s)> = $e;
            e
        }
    },
    ($t:path[$s:ident]=) => {
        {
            Tf::<$t, [(); 0], [(); 1], s!($s)>::zero()
        }
    },
    ($t:path[$s:ident]= $c:literal) => {
        {
            Tf::<$t, [(); 1], [(); 1], s!($s)>::new(
                bulks::once(<$t as num_traits::NumCast>::from($c).unwrap()),
                bulks::once_with(One::one)
            )
        }
    },
    ($t:path[$s:ident]= $c:literal + $ci:literal j) => {
        {
            Tf::<num_complex::Complex<<$t as num_complex::ComplexFloat>::Real>, [(); 2], [(); 1], s!($s)>::new(
                [num_complex::Complex::new(<$t as num_traits::NumCast>::from($c).unwrap(), <$t as num::NumCast>::from($ci).unwrap())],
                bulks::once_with(One::one)
            )
        }
    },
    ($t:path[$s:ident]= $c:literal - $ci:literal j) => {
        {
            Tf::<num::Complex<<$t as num::complex::ComplexFloat>::Real>, [(); 2], [(); 1], s!($s)>::new(
                [num::Complex::new(<$t as num::NumCast>::from($c).unwrap(), -<$t as num::NumCast>::from($ci).unwrap())],
                bulks::once_with(One::one)
            )
        }
    },
    ($t:path[$s:ident]= $ci:literal j) => {
        {
            Tf::<num::Complex<<$t as num::complex::ComplexFloat>::Real>, [(); 1], [(); 1]>::new(
                bulks::once(num_complex::Complex::new(<$t as num::NumCast>::from(0).unwrap(), <$t as num::NumCast>::from($ci).unwrap())),
                bulks::once_with(One::one)
            )
        }
    },
    ($t:path[$s:ident]= $ss:ident) => {
        {
            #[allow(unused)]
            let $s: Tf::<$t, [(); 2], [(); 1], s!($s)> = Tf::$s();
            Tf::<$t, [(); 2], [(); 1], s!($ss)>::from($ss)
        }
    },
    ($t:path[$s:ident]= $c:literal^$pc:literal) => {
        {
            num::traits::Pow::pow(Tf::<$t, [(); 1], [(); 1], s!($s)>::new(
                bulks::once(<$t as num::NumCast>::from($c).unwrap()),
                bulks::once_with(One::one)
            ), $pc)
        }
    },
    ($t:path[$s:ident]= $ss:ident^$ps:literal) => {
        {
            #[allow(unused)]
            let $s: Tf::<$t, [(); 2], [(); 1], s!($s)> = Tf::$s();
            num_traits::Pow::pow(Tf::<$t, [(); 2], [(); 1], s!($ss)>::from($ss), $ps)
        }
    },
    ($t:path[$s:ident]= ($($lhs:tt)*)^$lp:literal $($op:tt ($($rhs:tt)*))?) => {
        num_traits::Pow::pow(tf!($t[$s]= $($lhs)*), $lp)$($op tf!($t[$s]= $($rhs)*))*
    },
    ($t:path[$s:ident]= ($($lhs:tt)*) $($op:tt ($($rhs:tt)*))?) => {
        tf!($t[$s]= $($lhs)*)$($op tf!($t[$s]= $($rhs)*))*
    },
    ($t:path[$s:ident]= $lhs:tt$(^$lp:literal)? $($op:tt $rhs:tt$(^$rp:literal)?)*) => {
        tf!($t[$s]= $lhs$(^$lp)?)$($op tf!($t[$s]= $rhs$(^$rp)?))*
    },
}

#[cfg(test)]
mod test
{
    use super::tf;

    #[test]
    fn test_tf()
    {
        let h = tf!(f64[s] = (((2*(s^-3))^-2) + 1 + 2*(s^2))/(s + 1)*2);
        let h2 = tf!(f64[s] = {h}*2);

        println!("{:?}", h2);
    }
}