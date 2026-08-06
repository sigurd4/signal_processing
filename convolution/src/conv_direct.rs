use core::{borrow::Borrow, ops::Mul};

use array_trait::length::{self, Length};
use bulks::{AsBulk, Bulk, DoubleEndedBulk, IntoBulk};
use num_traits::Zero;

pub trait ConvDirect<'a, Rhs>: 'a
where
    Rhs: ?Sized + 'a
{
    type Output: Bulk + 'a;

    fn conv_direct(&'a self, rhs: &'a Rhs) -> Self::Output;
}

impl<'a, Lhs, Rhs, L, R, T1, T2, T3> ConvDirect<'a, Rhs> for Lhs
where
    &'a Lhs: IntoBulk<Item = &'a T1, IntoBulk: Bulk<MinLength: Length<Intersect<<<&'a Lhs as IntoBulk>::IntoBulk as Bulk>::MaxLength> = L>>>,
    &'a Rhs: IntoBulk<Item = &'a T2, IntoBulk: Bulk<MinLength: Length<Intersect<<<&'a Rhs as IntoBulk>::IntoBulk as Bulk>::MaxLength> = R>>>,
    Lhs: ?Sized + 'a,
    Rhs: ?Sized + 'a,
    T1: Copy + Mul<T2, Output = T3> + 'a,
    T2: Copy + 'a,
    T3: Zero,
    L: Length<Elem = ()> + ?Sized,
    R: Length<Elem = ()> + ?Sized,
    length::SaturatingSub<length::Add<L, R>, [(); 1]>: 'a
{
    type Output = bulks::Map<bulks::range::Range<[(); 0], length::SaturatingSub<length::Add<L, R>, [(); 1]>>, impl Fn(usize) -> T3 + 'a>;
    
    fn conv_direct(&'a self, rhs: &'a Rhs) -> Self::Output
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
