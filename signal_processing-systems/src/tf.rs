use array_trait::length::{Length, LengthValue};
use bulks::{Bulk, IntoBulk, Nearest};
use num_traits::{One, Zero};

use crate::{domain::{self, SpectralDomain}, polynomial::Polynomial};

moddef::moddef!(
    mod {
        add,
        clone,
        cmp,
        debug,
        default,
        display,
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

pub struct Tf<T, B, A, D>
where
    B: Nearest + ?Sized,
    A: Nearest + ?Sized,
    D: SpectralDomain
{
    pub numer: Polynomial<T, B, D>,
    pub denom: Polynomial<T, A, D>
}

impl<T, B, A, D> Tf<T, B, A, D>
where
    B: Nearest + ?Sized,
    A: Nearest + ?Sized,
    D: SpectralDomain
{
    pub fn new<BB, AA>(numer: BB, denom: AA) -> Self
    where
        BB: IntoBulk<Item = T, IntoBulk: Bulk<MinLength: Length<Max<B> = B>, MaxLength: Length<Max<B> = B>>>,
        AA: IntoBulk<Item = T, IntoBulk: Bulk<MinLength: Length<Max<A> = A>, MaxLength: Length<Max<A> = A>>>,
        T: Zero
    {
        Self {
            numer: Polynomial::new(numer),
            denom: Polynomial::new(denom)
        }
    }
    pub fn new_truncated<BB, AA>(numer: BB, denom: AA) -> Self
    where
        BB: IntoBulk<Item = T>,
        AA: IntoBulk<Item = T>,
        T: Zero
    {
        Self {
            numer: Polynomial::new_truncated(numer),
            denom: Polynomial::new_truncated(denom)
        }
    }
    pub fn truncate<N, M>(self, numer: N, denom: M) -> Tf<T, N::Length<()>, M::Length<()>, D>
    where
        N: LengthValue<Length<()>: Nearest>,
        M: LengthValue<Length<()>: Nearest>,
        T: Zero
    {
        let Self { numer: b, denom: a } = self;

        Tf {
            numer: b.truncate(numer),
            denom: a.truncate(denom)
        }
    }
    pub fn simplify(&mut self)
    {
        
    }
}

impl<T, B, A> Tf<T, B, A, domain::S>
where
    T: Zero + One,
    B: Nearest + ?Sized,
    A: Nearest + ?Sized,
    [(); 2]: Length<Value = [(); 2], Max<B> = B>,
    [(); 1]: Length<Value = [(); 1], Max<A> = A>
{
    pub fn s() -> Self
    {
        Self::new([T::zero(), T::one()], [T::one()])
    }
}
impl<T, B, A> Tf<T, B, A, domain::Z>
where
    T: Zero + One,
    B: Nearest + ?Sized,
    A: Nearest + ?Sized,
    [(); 2]: Length<Value = [(); 2], Max<B> = B>,
    [(); 1]: Length<Value = [(); 1], Max<A> = A>
{
    pub fn z() -> Self
    {
        Self::new([T::zero(), T::one()], [T::one()])
    }
}

pub macro tf {
    ($t:path[$s:ident]= {$e:expr}) => {
        {
            use crate::domain::s;
            Tf::<$t, [(); 2], [(); 1], s!($s)>::$s();
            let e: Tf<$t, _, _, s!($s)> = $e;
            e
        }
    },
    ($t:path[$s:ident]=) => {
        {
            use crate::domain::s;
            Tf::<$t, [(); 0], [(); 1], s!($s)>::zero()
        }
    },
    ($t:path[$s:ident]= $ss:ident) => {
        {
            use crate::domain::s;
            #[allow(unused)]
            let $s: Tf::<$t, [(); 2], [(); 1], s!($s)> = Tf::$s();
            Tf::<$t, [(); 2], [(); 1], s!($ss)>::from($ss)
        }
    },
    ($t:path[$s:ident]= $ss:ident^$ps:literal) => {
        {
            use crate::domain::s;
            #[allow(unused)]
            let $s: Tf::<$t, [(); 2], [(); 1], s!($s)> = Tf::$s();
            num_traits::Pow::pow(Tf::<$t, [(); 2], [(); 1], s!($ss)>::from($ss), $ps)
        }
    },
    ($t:path[$s:ident]= -($($lhs:tt)*)^$lp:literal $($op:tt ($($rhs:tt)*))?) => {
        -num_traits::Pow::pow(tf!($t[$s]= $($lhs)*), $lp)$($op tf!($t[$s]= $($rhs)*))*
    },
    ($t:path[$s:ident]= -($($lhs:tt)*) $($op:tt ($($rhs:tt)*))?) => {
        -tf!($t[$s]= $($lhs)*)$($op tf!($t[$s]= $($rhs)*))*
    },
    ($t:path[$s:ident]= -$lhs:tt$(^$lp:literal)? $($op:tt $rhs:tt$(^$rp:literal)?)*) => {
        -tf!($t[$s]= $lhs$(^$lp)?)$($op tf!($t[$s]= $rhs$(^$rp)?))*
    },
    ($t:path[$s:ident]= $c:literal) => {
        {
            use crate::domain::s;
            Tf::<$t, [(); 1], [(); 1], s!($s)>::new(
                bulks::once(<$t as num_traits::NumCast>::from($c).unwrap()),
                bulks::once_with(One::one)
            )
        }
    },
    ($t:path[$s:ident]= $c:literal + $ci:literal j) => {
        {
            use crate::domain::s;
            Tf::<num_complex::Complex<<$t as num_complex::ComplexFloat>::Real>, [(); 2], [(); 1], s!($s)>::new(
                [num_complex::Complex::new(<$t as num_traits::NumCast>::from($c).unwrap(), <$t as num::NumCast>::from($ci).unwrap())],
                bulks::once_with(One::one)
            )
        }
    },
    ($t:path[$s:ident]= $c:literal - $ci:literal j) => {
        {
            use crate::domain::s;
            Tf::<num::Complex<<$t as num::complex::ComplexFloat>::Real>, [(); 2], [(); 1], s!($s)>::new(
                [num::Complex::new(<$t as num::NumCast>::from($c).unwrap(), -<$t as num::NumCast>::from($ci).unwrap())],
                bulks::once_with(One::one)
            )
        }
    },
    ($t:path[$s:ident]= $ci:literal j) => {
        {
            use crate::domain::s;
            Tf::<num::Complex<<$t as num::complex::ComplexFloat>::Real>, [(); 1], [(); 1], s!($s)>::new(
                bulks::once(num_complex::Complex::new(<$t as num::NumCast>::from(0).unwrap(), <$t as num::NumCast>::from($ci).unwrap())),
                bulks::once_with(One::one)
            )
        }
    },
    ($t:path[$s:ident]= $c:literal^$pc:literal) => {
        {
            use crate::domain::s;
            num::traits::Pow::pow(Tf::<$t, [(); 1], [(); 1], s!($s)>::new(
                bulks::once(<$t as num::NumCast>::from($c).unwrap()),
                bulks::once_with(One::one)
            ), $pc)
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

        println!("{h2}");
    }
}