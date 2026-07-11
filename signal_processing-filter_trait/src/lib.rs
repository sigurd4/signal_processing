#![feature(const_trait_impl)]
#![feature(impl_trait_in_assoc_type)]
#![feature(const_ops)]
#![feature(const_destruct)]
#![feature(try_trait_v2)]
#![feature(const_try)]
#![feature(const_clone)]
#![feature(fn_traits)]
#![feature(const_iter)]
#![feature(const_precise_live_drops)]
#![feature(unboxed_closures)]
#![feature(derive_const)]
#![feature(const_convert)]
#![feature(rustc_attrs)]

use core::{borrow::{Borrow, BorrowMut}, marker::{Destruct, PhantomData}, ops::Mul};

use array_trait::length::{self, Length, LengthValue};
use bulks::{AsBulk, Bulk, IntoBulk, Nearest};
use num_complex::ComplexFloat;
use num_traits::Zero;

pub /*const*/ trait Filter
{
    type BufferLength: Length<Elem = (), Intersect<Self::BufferLength> = Self::BufferLength> + Nearest;
    type Coefficient: ComplexFloat;

    fn filter_once<'b, T, B>(&self, sample: &mut T, buffer: &'b mut B)
    where
        T: ComplexFloat<Real = <Self::Coefficient as ComplexFloat>::Real>,
        &'b mut B: IntoBulk<Item: BorrowMut<T>, IntoBulk: Bulk<MinLength: Length<Intersect<<<&'b mut B as IntoBulk>::IntoBulk as Bulk>::MaxLength> = Self::BufferLength>>>,
        B: ?Sized;
    fn filter_fourier<T, S>(&self, signal: &mut S)
    where
        T: ComplexFloat<Real = <Self::Coefficient as ComplexFloat>::Real>,
        for<'a> &'a mut S: IntoBulk<Item: BorrowMut<T>>,
        S: ?Sized;
    fn filter<'a, T, B>(&'a self, signal: impl IntoIterator<Item: BorrowMut<T>>, buffer: &'a mut B)
    where
        T: ComplexFloat<Real = <Self::Coefficient as ComplexFloat>::Real>,
        for<'b> &'b mut B: IntoBulk<Item: BorrowMut<T>, IntoBulk: Bulk<MinLength: Length<Intersect<<<&'b mut B as IntoBulk>::IntoBulk as Bulk>::MaxLength> = Self::BufferLength>>>,
        B: ?Sized
    {
        struct Functor<'a, F, T, B>(&'a F, &'a mut B, PhantomData<T>)
        where
            F: ?Sized,
            B: ?Sized;
        /*~const*/ impl<'a, F, R, T, B> FnOnce<(R,)> for Functor<'a, F, T, B>
        where
            F: /*~const*/ Filter + ?Sized,
            T: ComplexFloat<Real = <F::Coefficient as ComplexFloat>::Real>,
            for<'b> &'b mut B: IntoBulk<Item: BorrowMut<T>, IntoBulk: Bulk<MinLength: Length<Intersect<<<&'b mut B as IntoBulk>::IntoBulk as Bulk>::MaxLength> = <F as Filter>::BufferLength>>>,
            B: ?Sized,
            R: /*~const*/ BorrowMut<T> + /*~const*/ Destruct
        {
            type Output = ();

            extern "rust-call" fn call_once(mut self, args: (R, )) -> Self::Output
            {
                self.call_mut(args)
            }
        }
        /*const*/ impl<'a, F, R, T, B> FnMut<(R,)> for Functor<'a, F, T, B>
        where
            F: /*~const*/ Filter + ?Sized,
            T: ComplexFloat<Real = <F::Coefficient as ComplexFloat>::Real>,
            for<'b> &'b mut B: IntoBulk<Item: BorrowMut<T>, IntoBulk: Bulk<MinLength: Length<Intersect<<<&'b mut B as IntoBulk>::IntoBulk as Bulk>::MaxLength> = <F as Filter>::BufferLength>>>,
            B: ?Sized,
            R: /*~const*/ BorrowMut<T> + /*~const*/ Destruct
        {
            extern "rust-call" fn call_mut(&mut self, (mut sample,): (R,)) -> Self::Output
            {
                self.0.filter_once(sample.borrow_mut(), &mut *self.1);
            }
        }

        signal.into_iter()
            .for_each(Functor(self, buffer, PhantomData))
    }
    fn filter_tail<'a, T, B>(&'a self, buffer: &'a mut B) -> impl Iterator<Item = T> + 'a
    where
        T: ComplexFloat<Real = <Self::Coefficient as ComplexFloat>::Real>,
        for<'b> &'b mut B: IntoBulk<Item: BorrowMut<T>, IntoBulk: Bulk<MinLength: Length<Intersect<<<&'b mut B as IntoBulk>::IntoBulk as Bulk>::MaxLength> = Self::BufferLength>>>,
        B: ?Sized
    {
        let maximum_tail_length = self.maximum_tail_length();
        let mut i = 0;
        core::iter::from_fn(move || {
                if maximum_tail_length.is_none_or(|len| i < len)
                    && !buffer.bulk_mut().all(|x| x.borrow().is_zero())
                {
                    i += 1;
                    let mut x = T::zero();
                    self.filter_once(&mut x, buffer);
                    Some(x)
                }
                else
                {
                    None
                }
            })
    }
    fn maximum_tail_length(&self) -> Option<usize>;

    fn buffer_length(&self) -> length::Value<Self::BufferLength>;

    fn filter_impulse_response<T, L>(&self, len: L) -> <L::Length<()> as Nearest>::Nearest<bulks::ResizeWith<bulks::Once<T>, fn() -> T, L::Length<()>>>
    where
        T: ComplexFloat<Real = <Self::Coefficient as ComplexFloat>::Real> + Mul<Self::Coefficient, Output = T>,
        L: LengthValue<Length<()>: Nearest>,
        for<'b> &'b mut <Self::BufferLength as Nearest>::Nearest<bulks::RepeatNWith<fn() -> T, Self::BufferLength>>: IntoBulk<Item = &'b mut T, IntoBulk: Bulk<MinLength = Self::BufferLength, MaxLength = Self::BufferLength>>
    {
        let buffer_len = self.buffer_length();

        let mut impulse = bulks::once(T::one())
            .resize_with(len, T::zero as fn() -> _)
            .collect_nearest();

        let mut state = bulks::repeat_n_with(T::zero as fn() -> _, buffer_len)
            .collect_nearest();
        self.filter(impulse.borrow_mut() as &mut [T], &mut state);
        impulse
    }
}