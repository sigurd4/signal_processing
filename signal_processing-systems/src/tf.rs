use core::{fmt::Debug, marker::Destruct};

use array_trait::length::{self, Length, LengthValue};
use bulks::{Bulk, IntoBulk, Nearest};
use num_traits::{One, Zero};

use crate::{domain::{self, SpectrumDomain}, polynomial::Polynomial};

moddef::moddef!(
    mod {
        //add,
        //default,
        //div,
        //inv,
        //mul,
        //neg,
        //one,
        //pow,
        //product,
        //sub,
        //sum,
        //zero
    }
);

pub struct Tf<T, B, A, D>
where
    B: Nearest + ?Sized,
    A: Nearest + ?Sized,
    D: SpectrumDomain
{
    pub numer: Polynomial<T, B, D>,
    pub denom: Polynomial<T, A, D>
}
const impl<T, B, A, D> Clone for Tf<T, B, A, D>
where
    B: Nearest<Nearest<T>: ~const Clone + ~const Destruct> + ?Sized,
    A: Nearest<Nearest<T>: ~const Clone + ~const Destruct> + ?Sized,
    D: SpectrumDomain
{
    fn clone(&self) -> Self
    {
        let Self { numer, denom } = self;
        Self {
            numer: numer.clone(),
            denom: denom.clone()
        }
    }
    fn clone_from(&mut self, source: &Self)
    where
        Self: ~const Destruct
    {
        let Self { numer, denom } = source;
        self.numer.clone_from(numer);
        self.denom.clone_from(denom);
    }
}
impl<T, B, A, D> Debug for Tf<T, B, A, D>
where
    B: Nearest<Nearest<T>: Debug> + ?Sized,
    A: Nearest<Nearest<T>: Debug> + ?Sized,
    D: SpectrumDomain
{
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result
    {
        write!(f, "{:?}/{:?}", self.numer, self.denom)
    }
}

impl<T, B, A, D> Tf<T, B, A, D>
where
    B: Nearest + ?Sized,
    A: Nearest + ?Sized,
    D: SpectrumDomain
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

/*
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
}*/

#[cfg(test)]
mod test
{
    //use super::tf;

    #[test]
    fn test_tf()
    {
        /*let h = tf!(f64[s] = (((2*(s^-3))^-2) + 1 + 2*(s^2))/(s + 1)*2);
        let h2 = tf!(f64[s] = {h}*2);

        println!("{:?}", h2);*/
    }
}