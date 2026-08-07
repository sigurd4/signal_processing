use std::{borrow::Borrow, ops::Mul};

use array_trait::length::{self, Length};
use bulks::{AsBulk, Bulk, BulkLength, DoubleEndedBulk, IntoBulk};
use fourier_transforms::{Dft, scaling::Summed};
use num_complex::{Complex, ComplexFloat};
use num_traits::{Float, FloatConst, Zero};

use crate::{ConvMethod, method, util::TruncateIm};

pub trait Conv<M, Rhs = Self>: IntoBulk
where
    Rhs: IntoBulk,
    M: ConvMethod
{
    type Output: Bulk;

    fn conv(self, rhs: Rhs) -> Self::Output;
}

impl<Lhs, Rhs, L, R, T> Conv<method::Dft, Rhs> for Lhs
where
    Lhs: IntoBulk<Item: ComplexFloat<Real = L> + Mul<Rhs::Item, Output = T>>,
    Rhs: IntoBulk<Item: ComplexFloat<Real = R>>,
    L: Float + FloatConst + 'static,
    R: Float + FloatConst + 'static,
    T: ComplexFloat + 'static,
    Complex<L>: Mul<Complex<R>, Output = Complex<T::Real>>
{
    type Output = bulks::Map<<<bulks::Map<bulks::Zip<
        <<bulks::Resize<Self::IntoBulk, length::SaturatingSub<length::Add<BulkLength<Self::IntoBulk>, BulkLength<Rhs::IntoBulk>>, [(); 1]>> as Dft>::Output as IntoBulk>::IntoBulk,
        <<bulks::Resize<Rhs::IntoBulk, length::SaturatingSub<length::Add<BulkLength<Self::IntoBulk>, BulkLength<Rhs::IntoBulk>>, [(); 1]>> as Dft>::Output as IntoBulk>::IntoBulk
    >, fn((Complex<L>, Complex<R>)) -> Complex<T::Real>> as Dft>::Output as IntoBulk>::IntoBulk, fn(Complex<T::Real>) -> T>;

    fn conv(self, rhs: Rhs) -> Self::Output
    {
        let lhs = self.into_bulk();
        let rhs = rhs.into_bulk();

        let len = length::value::saturating_sub(length::value::add(lhs.length(), rhs.length()), [(); 1]);
        let len = length::value::or_len::<length::Value<length::SaturatingSub<length::Add<BulkLength<Self::IntoBulk>, BulkLength<Rhs::IntoBulk>>, [(); 1]>>>(length::value::len(len));

        let lhs = lhs.resize(len, Zero::zero())
            .dft::<Summed>();
        let rhs = rhs.resize(len, Zero::zero())
            .dft::<Summed>();
       
        fn mul_tuple<L, R>((lhs, rhs): (L, R)) -> <L as Mul<R>>::Output
        where
            L: Mul<R>
        {
            lhs*rhs
        }

        lhs.into_bulk()
            .zip(rhs)
            .map(mul_tuple as fn((Complex<L>, Complex<R>)) -> Complex<T::Real>)
            .idft::<Summed>()
            .into_bulk()
            .map(T::truncate_im as fn(Complex<T::Real>) -> T)
    }
}

impl<'a, Lhs, Rhs, L, R, T1, T2, T3> Conv<method::Direct, &'a Rhs> for &'a Lhs
where
    &'a Lhs: IntoBulk<Item = &'a T1, IntoBulk: Bulk<MinLength: Length<Intersect<<<&'a Lhs as IntoBulk>::IntoBulk as Bulk>::MaxLength> = L>>>,
    &'a Rhs: IntoBulk<Item = &'a T2, IntoBulk: Bulk<MinLength: Length<Intersect<<<&'a Rhs as IntoBulk>::IntoBulk as Bulk>::MaxLength> = R>>>,
    Lhs: ?Sized + 'a,
    Rhs: ?Sized + 'a,
    T1: Copy + Mul<T2, Output = T3> + 'a,
    T2: Copy + 'a,
    T3: Zero,
    L: Length<Elem = ()> + ?Sized,
    R: Length<Elem = ()> + ?Sized
{
    type Output = bulks::Map<bulks::range::Range<[(); 0], length::SaturatingSub<length::Add<L, R>, [(); 1]>>, impl Fn(usize) -> T3 + 'a>;
    
    fn conv(self, rhs: &'a Rhs) -> Self::Output
    {
        struct Functor<'a, Lhs, Rhs>
        where
            Lhs: ?Sized + 'a,
            Rhs: ?Sized + 'a
        {
            lhs: &'a Lhs,
            rhs: &'a Rhs
        }
        impl<'a, Lhs, Rhs, T1, T2, T3> FnOnce<(usize,)> for Functor<'a, Lhs, Rhs>
        where
            Lhs: ?Sized + 'a,
            Rhs: ?Sized + 'a,
            &'a Lhs: IntoBulk<Item = &'a T1>,
            &'a Rhs: IntoBulk<Item = &'a T2>,
            T1: Copy + Mul<T2, Output = T3> + 'a,
            T2: Copy + 'a,
            T3: Zero
        {
            type Output = T3;

            extern "rust-call" fn call_once(self, args: (usize,)) -> Self::Output
            {
                self.call(args)
            }
        }
        impl<'a, Lhs, Rhs, T1, T2, T3> FnMut<(usize,)> for Functor<'a, Lhs, Rhs>
        where
            Lhs: ?Sized + 'a,
            Rhs: ?Sized + 'a,
            &'a Lhs: IntoBulk<Item = &'a T1>,
            &'a Rhs: IntoBulk<Item = &'a T2>,
            T1: Copy + Mul<T2, Output = T3> + 'a,
            T2: Copy + 'a,
            T3: Zero
        {
            extern "rust-call" fn call_mut(&mut self, args: (usize,)) -> Self::Output
            {
                self.call(args)
            }
        }
        impl<'a, Lhs, Rhs, T1, T2, T3> Fn<(usize,)> for Functor<'a, Lhs, Rhs>
        where
            Lhs: ?Sized + 'a,
            Rhs: ?Sized + 'a,
            &'a Lhs: IntoBulk<Item = &'a T1>,
            &'a Rhs: IntoBulk<Item = &'a T2>,
            T1: Copy + Mul<T2, Output = T3> + 'a,
            T2: Copy + 'a,
            T3: Zero
        {
            extern "rust-call" fn call(&self, (i,): (usize,)) -> Self::Output
            {
                trait ConvolveOnce<Y>
                {
                    fn convolve_once(&self, i: usize) -> Y;
                }
                impl<'a, Lhs, Rhs, T1, T2, T3> ConvolveOnce<T3> for Functor<'a, Lhs, Rhs>
                where
                    Lhs: ?Sized + 'a,
                    Rhs: ?Sized + 'a,
                    &'a Lhs: IntoBulk<Item = &'a T1>,
                    &'a Rhs: IntoBulk<Item = &'a T2>,
                    T1: Copy + Mul<T2, Output = T3> + 'a,
                    T2: Copy + 'a,
                    T3: Zero
                {
                    default fn convolve_once(&self, i: usize) -> T3
                    {
                        let rhs_len = self.rhs.bulk().length();
                        
                        self.lhs.bulk()
                            .skip(length::value::saturating_sub(i + 1, rhs_len))
                            .copied()
                            .zip(bulks::range([(); 0], i + 1).rev().map(|k| self.rhs.borrow().bulk().nth(k).unwrap()).copied())
                            .map(|(lhs, rhs)| lhs*rhs)
                            .sum_from(Zero::zero())
                    }
                }
                impl<'a, Lhs, Rhs, T1, T2, T3> ConvolveOnce<T3> for Functor<'a, Lhs, Rhs>
                where
                    Lhs: ?Sized + 'a,
                    Rhs: ?Sized + 'a,
                    &'a Lhs: IntoBulk<Item = &'a T1>,
                    &'a Rhs: IntoBulk<Item = &'a T2, IntoBulk: DoubleEndedBulk>,
                    T1: Copy + Mul<T2, Output = T3> + 'a,
                    T2: Copy + 'a,
                    T3: Zero
                {
                    fn convolve_once(&self, i: usize) -> T3
                    {
                        let rhs_len = self.rhs.bulk().length();
                        
                        self.lhs.bulk()
                            .skip(length::value::saturating_sub(i + 1, rhs_len))
                            .copied()
                            .zip(self.rhs.borrow().bulk().take(i + 1).rev().copied())
                            .map(|(lhs, rhs)| lhs*rhs)
                            .sum_from(Zero::zero())
                    }
                }

                ConvolveOnce::convolve_once(self, i)
            }
        }

        let lhs_len = self.bulk().length();
        let rhs_len = rhs.bulk().length();
        let len = length::value::or_len::<length::Value<length::SaturatingSub<length::Add<L, R>, [(); 1]>>>(length::value::len(length::value::saturating_sub(length::value::add(lhs_len, rhs_len), [(); 1])));

        bulks::range([(); 0], len)
            .map(Functor {
                lhs: self,
                rhs
            })
    }
}

#[cfg(test)]
mod test
{
    use bulks::Bulk;

use crate::Conv;

    #[test]
    fn test_conv_direct()
    {
        let a = [1, 2, 3];
        let b = [1, 0, 0, 1, -1];

        let c = a.conv(&b)
            .collect::<[_; _], _>();

        println!("{c:?}")
    }

    #[test]
    fn test_conv_dft()
    {
        let a = [1, 2, 3].map(|x| x as f64);
        let b = [1, 0, 0, 1, -1].map(|x| x as f64);

        let c = a.conv(b)
            .collect::<[_; _], _>();

        println!("{c:?}")
    }
}
