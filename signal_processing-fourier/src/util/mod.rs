use core::borrow::BorrowMut;
use std::{borrow::Borrow, ops::{Index, IndexMut, Range, RangeInclusive, RangeFrom, RangeFull, RangeTo, RangeToInclusive}};

use array_trait::{AsSlice, length::{self, LengthValue}, same::Same};
use bulks::{AsBulk, Bulk, BulkLength, IntoBulk, Nearest};
use moddef::moddef;
use num_complex::{Complex, ComplexFloat};
use num_traits::{Float, FloatConst};

use crate::{CztInplace, DctInplace, DftInplace, DhtInplace, DstInplace, DwhtInplace, HilbertInplace, util};

moddef!(
    pub(crate) mod {
        fct_i,
        fct_ii,
        fct_iii,
        fct_iv,
        fst_i,
        fst_ii,
        fst_iii,
        fst_iv,
        fft
    },
    flat(pub(crate)) mod {
        assign,
        radix,
        is_prime,
        to_complex,
        indirect_reffable
    }
);

pub trait CollectNearestComplex: Bulk<Item: ComplexFloat>
{
    type Output: Collection<Complex<<Self::Item as ComplexFloat>::Real>> + DftInplace<ItemReal = <Self::Item as ComplexFloat>::Real> + CztInplace;

    fn collect_nearest_complex(self) -> Self::Output;
}
impl<B, T> CollectNearestComplex for B
where
    B: Bulk<Item: ComplexFloat<Real = T>>,
    T: Float + FloatConst + 'static
{
    default type Output = Vec<Complex<T>>;

    default fn collect_nearest_complex(self) -> Self::Output
    {
        self.map(IntoComplex::into_complex)
            .collect::<Vec<_>, _>()
            .same()
            .ok()
            .unwrap()
    }
}
impl<B, T> CollectNearestComplex for B
where
    B: Bulk<Item: ComplexFloat<Real = T>>,
    BulkLength<B>: Nearest,
    <BulkLength<B> as Nearest>::Nearest<Complex<T>>: IntoIterator<IntoIter: ExactSizeIterator>,
    for<'a> &'a mut <BulkLength<B> as Nearest>::Nearest<Complex<T>>: IntoBulk<Item = &'a mut Complex<T>>,
    T: Float + FloatConst + 'static
{
    type Output = <BulkLength< B> as Nearest>::Nearest<Complex<T>>;

    fn collect_nearest_complex(self) -> Self::Output
    {
        self.map(IntoComplex::into_complex)
            .collect_nearest()
            .into()
    } 
}
pub trait CollectNearestFloat: Bulk<Item: ComplexFloat>
{
    type Output: Collection<Self::Item> + DctInplace + DstInplace + DhtInplace + DwhtInplace + HilbertInplace;

    fn collect_nearest_float(self) -> Self::Output;
}
impl<B, T> CollectNearestFloat for B
where
    B: Bulk<Item = T>,
    T: ComplexFloat + 'static
{
    default type Output = Vec<T>;

    default fn collect_nearest_float(self) -> Self::Output
    {
        self.collect::<Vec<_>, _>()
            .same()
            .ok()
            .unwrap()
    }
}
impl<B, T> CollectNearestFloat for B
where
    B: Bulk<Item = T>,
    BulkLength<B>: Nearest,
    <BulkLength<B> as Nearest>::Nearest<T>: IntoIterator<IntoIter: ExactSizeIterator>,
    for<'a> &'a mut <BulkLength<B> as Nearest>::Nearest<T>: IntoBulk<Item = &'a mut T>,
    T: ComplexFloat + 'static
{
    type Output = <BulkLength<B> as Nearest>::Nearest<T>;

    fn collect_nearest_float(self) -> Self::Output
    {
        self.collect_nearest()
            .into()
    }
}

pub(crate) const trait Collection<T> = ~const IntoBulk<Item = T>
    + ~const AsBulk
    + ~const AsSlice<Elem = T>
    + ~const AsRef<[T]>
    + ~const AsMut<[T]>
    + ~const Borrow<[T]>
    + ~const BorrowMut<[T]>
    + ~const IndexMut<usize, Output = <[T] as Index<usize>>::Output>
    + ~const IndexMut<Range<usize>, Output = <[T] as Index<Range<usize>>>::Output>
    + ~const IndexMut<RangeInclusive<usize>, Output = <[T] as Index<RangeInclusive<usize>>>::Output>
    + ~const IndexMut<RangeFrom<usize>, Output = <[T] as Index<RangeFrom<usize>>>::Output>
    + ~const IndexMut<RangeTo<usize>, Output = <[T] as Index<RangeTo<usize>>>::Output>
    + ~const IndexMut<RangeToInclusive<usize>, Output = <[T] as Index<RangeToInclusive<usize>>>::Output>
    + ~const IndexMut<RangeFull, Output = <[T] as Index<RangeFull>>::Output>;

pub fn recurse_buffer<B, T>(buffer: &mut B) -> Option<&mut [T]>
where
    B: ?Sized,
    for<'a> &'a mut B: IntoBulk<Item = &'a mut T>,
{
    trait Recurse<T>
    {
        fn buffer(&mut self) -> Option<&mut [T]>;
    }
    impl<B, T> Recurse<T> for B
    where
        B: ?Sized
    {
        default fn buffer(&mut self) -> Option<&mut [T]>
        {
            None
        }
    }
    impl<B, T> Recurse<T> for B
    where
        B: BorrowMut<[T]> + ?Sized
    {
        fn buffer(&mut self) -> Option<&mut [T]>
        {
            Some(self.borrow_mut())
        }
    }

    Recurse::buffer(buffer)
}

pub const fn closest_prime(x: usize) -> Option<usize>
{
    if x == 0
    {
        return None;
    }
    let mut n = x;
    let mut m = x - 1;
    while m != 0 || n != usize::MAX
    {
        if util::is_prime(n)
        {
            return Some(n)
        }
        if util::is_prime(m)
        {
            return Some(m)
        }
        n = n.saturating_add(1);
        m = m.saturating_sub(1);
    }
    None
}

#[inline]
pub const fn is_power_of<L, R>(n: L, r: R) -> bool
where
    L: LengthValue,
    R: LengthValue
{
    length::value::eq(length::value::len(r).pow(length::value::len(n).ilog(length::value::len(r))), n)
}
