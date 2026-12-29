#![feature(impl_trait_in_assoc_type)]
#![feature(unboxed_closures)]
#![feature(fn_traits)]
#![feature(specialization)]
#![feature(generic_const_exprs)]

use std::{borrow::Borrow, ops::Mul};

use array_trait::length;
#[cfg(feature = "fourier")]
use bulks::IntoBulk;
use bulks::{AsBulk, Bulk, BulkLength};
#[cfg(feature = "fourier")]
use fourier_transforms::{Dft, scaling};
#[cfg(feature = "fourier")]
use num_complex::{Complex, ComplexFloat};
#[cfg(feature = "fourier")]
use num_traits::One;
use num_traits::Zero;

use crate::util::CollectNearestSliceable;
#[cfg(feature = "fourier")]
use crate::util::TruncateIm;

moddef::moddef!(
    mod {
        util
    },
    flat(pub) mod {
        deconv,
        conv
    }
);

pub trait ConvMethod<Lhs, Rhs = Lhs>
where
    Lhs: Mul<Rhs, Output: Zero>
{
    type Conv<L, R>: Bulk<Item = <Lhs as Mul<Rhs>>::Output>
    where
        L: Bulk<Item = Lhs>,
        R: Bulk<Item = Rhs>;
    type Deconv<L, R>: Bulk<Item = <Lhs as Mul<Rhs>>::Output>
    where
        L: Bulk<Item = Lhs>,
        R: Bulk<Item = Rhs>;
    type DeconvRem<L, R>: Bulk<Item = <Lhs as Mul<Rhs>>::Output>
    where
        L: Bulk<Item = Lhs>,
        R: Bulk<Item = Rhs>;

    fn conv<L, R>(lhs: L, rhs: R) -> Self::Conv<L, R>
    where
        L: Bulk<Item = Lhs>,
        R: Bulk<Item = Rhs>;
    fn deconv<L, R>(lhs: L, rhs: R) -> Option<(Self::Deconv<L, R>, Self::DeconvRem<L, R>)>
    where
        L: Bulk<Item = Lhs>,
        R: Bulk<Item = Rhs>;
}

impl<Lhs, Rhs, T> ConvMethod<Lhs, Rhs> for method::Direct
where
    Lhs: Mul<Rhs, Output = T> + Copy,
    Rhs: Copy,
    T: Zero
{
    type Conv<L, R>
        = bulks::Map<bulks::range::Range<[(); 0], length::SaturatingSub<length::Add<BulkLength<L>, BulkLength<R>>, [(); 1]>>, impl Fn(usize) -> T>
    where
        L: Bulk<Item = Lhs>,
        R: Bulk<Item = Rhs>;

    type Deconv<L, R> // N + 1 - M
        = impl Bulk<Item = T>
    where
        L: Bulk<Item = Lhs>,
        R: Bulk<Item = Rhs>;
    type DeconvRem<L, R> // N
        = impl Bulk<Item = T>
    where
        L: Bulk<Item = Lhs>,
        R: Bulk<Item = Rhs>;

    fn conv<L, R>(lhs: L, rhs: R) -> Self::Conv<L, R>
    where
        L: Bulk<Item = Lhs>,
        R: Bulk<Item = Rhs>
    {
        let lhs_len = lhs.length();
        let rhs_len = rhs.length();
        let len = length::value::or_len::<length::Value<length::SaturatingSub<length::Add<BulkLength<L::IntoBulk>, BulkLength<R::IntoBulk>>, [(); 1]>>>(
            length::value::len(length::value::saturating_sub(length::value::add(lhs_len, rhs_len), [(); 1]))
        );

        struct Functor<Lhs, Rhs>
        {
            lhs: Lhs,
            rhs: Rhs
        }
        impl<Lhs, Rhs, L, R, T> FnOnce<(usize,)> for Functor<Lhs, Rhs>
        where
            Lhs: IntoBulk<Item = L> + Borrow<[L]>,
            Rhs: IntoBulk<Item = R> + Borrow<[R]>,
            L: Copy + Mul<R, Output = T>,
            R: Copy,
            T: Zero
        {
            type Output = T;

            extern "rust-call" fn call_once(self, args: (usize,)) -> Self::Output
            {
                self.call(args)
            }
        }
        impl<Lhs, Rhs, L, R, T> FnMut<(usize,)> for Functor<Lhs, Rhs>
        where
            Lhs: IntoBulk<Item = L> + Borrow<[L]>,
            Rhs: IntoBulk<Item = R> + Borrow<[R]>,
            L: Copy + Mul<R, Output = T>,
            R: Copy,
            T: Zero
        {
            extern "rust-call" fn call_mut(&mut self, args: (usize,)) -> Self::Output
            {
                self.call(args)
            }
        }
        impl<Lhs, Rhs, L, R, T> Fn<(usize,)> for Functor<Lhs, Rhs>
        where
            Lhs: IntoBulk<Item = L> + Borrow<[L]>,
            Rhs: IntoBulk<Item = R> + Borrow<[R]>,
            L: Copy + Mul<R, Output = T>,
            R: Copy,
            T: Zero
        {
            extern "rust-call" fn call(&self, (i,): (usize,)) -> Self::Output
            {
                let rhs_len = length::value::or_len::<length::Value<BulkLength<Rhs::IntoBulk>>>(self.rhs.borrow().len());

                self.lhs
                    .borrow()
                    .bulk()
                    .copied()
                    .zip(bulks::range_inclusive([(); 0], i).rev().map(|k| self.rhs.borrow().bulk().nth(k).copied()))
                    .skip(length::value::saturating_sub(i + 1, rhs_len))
                    .map(|(lhs, rhs)| rhs.map(|rhs| lhs * rhs).unwrap_or_else(Zero::zero))
                    .sum_from(Zero::zero())
            }
        }

        let lhs = lhs.collect_nearest_sliceable();
        let rhs = rhs.collect_nearest_sliceable();

        bulks::range([(); 0], len).map(Functor { lhs, rhs })
    }

    fn deconv<L, R>(lhs: L, rhs: R) -> Option<(Self::Deconv<L, R>, Self::DeconvRem<L, R>)>
    where
        L: Bulk<Item = Lhs>,
        R: Bulk<Item = Rhs>
    {
        todo!()
    }
}

#[cfg(feature = "fourier")]
impl<Lhs, Rhs, T> ConvMethod<Lhs, Rhs> for method::Dft
where
    Lhs: Mul<Rhs, Output = T> + ComplexFloat<Real: 'static>,
    Rhs: ComplexFloat<Real: 'static>,
    T: ComplexFloat<Real: 'static>,
    Complex<Lhs::Real>: Mul<Complex<Rhs::Real>, Output = Complex<T::Real>>
{
    type Conv<L, R> = bulks::Map<<<bulks::Map<bulks::Zip<
        <<bulks::Resize<L::IntoBulk, length::SaturatingSub<length::Add<BulkLength<L::IntoBulk>, BulkLength<R::IntoBulk>>, [(); 1]>> as Dft>::Output as IntoBulk>::IntoBulk,
        <<bulks::Resize<R::IntoBulk, length::SaturatingSub<length::Add<BulkLength<L::IntoBulk>, BulkLength<R::IntoBulk>>, [(); 1]>> as Dft>::Output as IntoBulk>::IntoBulk
    >, fn((Complex<Lhs::Real>, Complex<Rhs::Real>)) -> Complex<T::Real>> as Dft>::Output as IntoBulk>::IntoBulk, fn(Complex<T::Real>) -> T>
    where
        L: Bulk<Item = Lhs>,
        R: Bulk<Item = Rhs>;
    type Deconv<L, R>
        = impl Bulk<Item = T>
    where
        L: Bulk<Item = Lhs>,
        R: Bulk<Item = Rhs>;
    type DeconvRem<L, R>
        = impl Bulk<Item = T>
    where
        L: Bulk<Item = Lhs>,
        R: Bulk<Item = Rhs>;

    fn conv<L, R>(lhs: L, rhs: R) -> Self::Conv<L, R>
    where
        L: Bulk<Item = Lhs>,
        R: Bulk<Item = Rhs>
    {
        let len = length::value::saturating_sub(length::value::add(lhs.length(), rhs.length()), [(); 1]);
        let len = length::value::or_len::<length::Value<length::SaturatingSub<length::Add<BulkLength<L::IntoBulk>, BulkLength<R::IntoBulk>>, [(); 1]>>>(
            length::value::len(len)
        );

        let lhs = lhs.resize(len, Zero::zero()).dft::<scaling::Summed>();
        let rhs = rhs.resize(len, Zero::zero()).dft::<scaling::Summed>();

        fn mul_tuple<L, R>((lhs, rhs): (L, R)) -> <L as Mul<R>>::Output
        where
            L: Mul<R>
        {
            lhs * rhs
        }

        lhs.into_bulk()
            .zip(rhs)
            .map(mul_tuple as fn((Complex<Lhs::Real>, Complex<Rhs::Real>)) -> Complex<T::Real>)
            .idft::<scaling::Summed>()
            .into_bulk()
            .map(T::truncate_im as fn(Complex<T::Real>) -> T)
    }

    fn deconv<L, R>(lhs: L, rhs: R) -> Option<(Self::Deconv<L, R>, Self::DeconvRem<L, R>)>
    where
        L: Bulk<Item = Lhs>,
        R: Bulk<Item = Rhs>
    {
        let lhs_len = lhs.length();
        let rhs_len = rhs.length();
        let len = length::value::saturating_sub(length::value::add(lhs_len, [(); 1]), rhs_len);
        let mut q = bulks::once_with(One::one).resize(len, Zero::zero()).collect_nearest_sliceable();

        let lhs = lhs.collect_nearest_sliceable();
        let rhs = rhs.collect_nearest_sliceable();

        {
            let buf_len = length::value::saturating_sub(length::value::max(lhs_len, rhs_len), [(); 1]);
            let mut w = bulks::repeat_n(Zero::zero(), buf_len).collect_nearest_sliceable();
            let a = rhs.borrow().trim_zeros_front();
            let b = lhs.borrow().trim_zeros_front();
            let a0 = *a.first()?;

            for q in q.iter_mut()
            {
                let mut w0 = *q;
                for (&w, &a) in w.iter().zip(a.iter().skip(1))
                {
                    w0 -= w * (a / a0)
                }
                *q = w0 * b[0];
                for (&w, &b) in w.iter().zip(b.iter().skip(1))
                {
                    *q += w * b
                }

                w.shift_right(w0);
            }
        }

        let qa: [_; N] = q.convolve_fft(rhs).try_reformulate_length().ok().unwrap();

        let r = self.sub_each(qa);

        Some((q, r))
    }
}

pub mod method
{
    pub enum Direct {}

    #[cfg(feature = "fourier")]
    pub enum Dft {}
}
