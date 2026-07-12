use core::{marker::{Destruct, PhantomData}, ops::{Residual, Try}};

use array_trait::length::{self, Length};
use bulks::{Bulk, CollectionAdapter, CollectionStrategy, FromBulk, IntoBulk, Nearest, ResizeWith, TryCollectionStrategy};
use num_traits::Zero;

use crate::domain::SpectrumDomain;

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
        sub,
        zero
    }
);

#[derive(Debug, Clone, Copy)]
pub struct Polynomial<T, B, D>
where
    B: Nearest + ?Sized,
    D: SpectrumDomain
{
    pub coefficients: B::Nearest<T>,
    domain: PhantomData<D>
}

impl<T, B, D> CollectionAdapter for Polynomial<T, B, D>
where
    B: Nearest + ?Sized,
    D: SpectrumDomain
{
    type Elem = T;
    type Strategy<BB, TT> = ResizeWith<BB, fn() -> BB::Item, B>
    where
        BB: Bulk;
    type TryStrategy<BB, TT> = ResizeWith<BB, fn() -> BB::Item, B>
    where
        BB: Bulk<Item: Try<Residual: Residual<TT>>>;
}
const impl<T, B, D, LMIN, LMAX> CollectionStrategy<LMIN, LMAX, Polynomial<T, B, D>> for Polynomial<T, B, D>
where
    B: Nearest + ?Sized,
    D: SpectrumDomain,
    LMIN: Length<Elem = (), Min<B> = B>,
    LMAX: Length<Elem = (), Min<B> = B>
{
    fn adapt<BB>(bulk: BB) -> <Self as CollectionAdapter>::Strategy<BB, Self>
    where
        BB: ~const Bulk<Item = <Self as CollectionAdapter>::Elem, MinLength = LMIN, MaxLength = LMAX>
    {
        let bulk = bulk.into_bulk();

        let len = length::value::or_len(bulk.len());

        bulk.resize_with(len, T::zero as fn() -> B::Item)
    }
}
const impl<T, B, D, LMIN, LMAX> TryCollectionStrategy<LMIN, LMAX, Polynomial<T, B, D>> for Polynomial<T, B, D>
where
    B: Nearest + ?Sized,
    D: SpectrumDomain,
    LMIN: Length<Elem = (), Min<B> = B>,
    LMAX: Length<Elem = (), Min<B> = B>
{
    fn try_adapt<BB>(bulk: BB) -> <Self as CollectionAdapter>::TryStrategy<BB, Self>
    where
        BB: ~const Bulk<Item: ~const Try<Output = <Self as CollectionAdapter>::Elem, Residual: ~const Residual<Self> + ~const Residual<()> + ~const Destruct> + ~const Destruct, MinLength = LMIN, MaxLength = LMAX>
    {
        let bulk = bulk.into_bulk();

        let len = length::value::or_len(bulk.len());

        fn try_zero<T>() -> T
        where
            T: Try<Output: Zero>
        {
            T::from_output(Zero::zero())
        }

        bulk.resize_with(len, try_zero as fn() -> B::Item)
    }
}

const impl<T, B, D> FromBulk<Self> for Polynomial<T, B, D>
where
    B: Nearest + ?Sized,
    D: SpectrumDomain
{
    fn from_bulk<I>(bulk: I) -> Self
    where
        I: ~const IntoBulk<IntoBulk: ~const bulks::Bulk, Item = <Self as CollectionAdapter>::Elem>,
        Self: ~const CollectionStrategy<<I::IntoBulk as Bulk>::MinLength, <I::IntoBulk as Bulk>::MaxLength, Self>
    {
        Self {
            coefficients: Self::adapt(bulk).collect_nearest(),
            domain: PhantomData
        }
    }
    fn try_from_bulk<I>(bulk: I) -> <<I::Item as Try>::Residual as Residual<Self>>::TryType
    where
        I: ~const IntoBulk<IntoBulk: ~const Bulk, Item: ~const Try<Output = T, Residual: ~const Residual<()> + ~const Residual<Self, TryType: ~const Try> + ~const Destruct> + ~const Destruct>,
        Self: ~const TryCollectionStrategy<<I::IntoBulk as Bulk>::MinLength, <I::IntoBulk as Bulk>::MaxLength, Self>
    {
        Try::from_output(Self {
            coefficients: Self::try_adapt(bulk).try_collect_nearest()?,
            domain: PhantomData
        })
    }
}

impl<T, B, D> Polynomial<T, B, D>
where
    B: Nearest + ?Sized,
    D: SpectrumDomain,
{
    pub const fn new<I>(coefficients: I) -> Self
    where
        I: IntoBulk<Item = T>
    {
        coefficients.into_bulk()
            .collect()
    }
}