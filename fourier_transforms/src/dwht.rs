use core::ops::{Add, Sub};

use array_trait::length;
use bulks::{AsBulk, Bulk, IntoBulk};
use num_complex::ComplexFloat;
use num_traits::{Float, FloatConst};

use crate::{Permute, SpectrumScaling, util::{CollectNearestFloat, Collection, RealMul}};

pub enum WhtOrdering
{
    Sequency,
    Hadamard,
    Dyadic
}

pub trait Dwht: IntoBulk<Item: ComplexFloat>
{
    type Output: DwhtInplace + Collection<Self::Item>;

    #[must_use]
    fn dwht<S>(self, ordering: WhtOrdering) -> Self::Output
    where
        S: SpectrumScaling;
    #[must_use]
    fn idwht<S>(self, ordering: WhtOrdering) -> Self::Output
    where
        S: SpectrumScaling;
}
pub trait DwhtInplaceUnscaled: Permute
{
    fn dwht_unscaled_inplace(&mut self, ordering: WhtOrdering);
}
pub trait DwhtInplace: DwhtInplaceUnscaled
{
    fn dwht_inplace<S>(&mut self, ordering: WhtOrdering)
    where
        S: SpectrumScaling;
    fn idwht_inplace<S>(&mut self, ordering: WhtOrdering)
    where
        S: SpectrumScaling
    {
        self.dwht_inplace::<S::Inverse>(ordering);
    }
}

impl<B, T> Dwht for B
where
    B: IntoBulk<Item = T>,
    T: ComplexFloat + 'static
{
    type Output = <B::IntoBulk as CollectNearestFloat>::Output;

    fn dwht<S>(self, ordering: WhtOrdering) -> Self::Output
    where
        S: SpectrumScaling
    {
        let mut y = self.into_bulk()
            .collect_nearest_float();
        y.dwht_inplace::<S>(ordering);
        y
    }
    fn idwht<S>(self, ordering: WhtOrdering) -> Self::Output
    where
        S: SpectrumScaling
    {
        let mut y = self.into_bulk()
            .collect_nearest_float();
        y.idwht_inplace::<S>(ordering);
        y
    }
}
impl<B, T> DwhtInplaceUnscaled for B
where
    for<'a> &'a mut B: IntoBulk<Item = &'a mut T>,
    T: Copy + Add<Output = T> + Sub<Output = T>,
    B: ?Sized
{
    fn dwht_unscaled_inplace(&mut self, ordering: WhtOrdering)
    {
        let len = self.bulk_mut().length();
        if length::value::le(len, [(); 2])
        {
            return;
        }
        assert!(length::value::len(len).is_power_of_two(), "Length must be a power of two.");

        let mut h = 1;
        while length::value::lt(h, len)
        {
            for i in bulks::range([(); 0], len).step_by(h*2)
            {
                for j in i..i + h
                {
                    let [p, q] = self.bulk_mut()
                        .skip(j)
                        .step_by(h)
                        .map(Some)
                        .resize_with([(); 2], || None)
                        .try_collect_array()
                        .unwrap();

                    let x = *p;
                    let y = *q;
                    *p = x + y;
                    *q = x - y;
                }
            }
            h *= 2;
        }
        match ordering
        {
            WhtOrdering::Sequency => {
                self.bit_rev_permutation();
                self.grey_code_permutation();
            },
            WhtOrdering::Hadamard => (),
            WhtOrdering::Dyadic => {
                self.bit_rev_permutation()
            },
        }
    }
}
impl<B, T> DwhtInplace for B
where
    for<'a> &'a mut B: IntoBulk<Item = &'a mut T>,
    T: ComplexFloat<Real: 'static>,
    B: ?Sized
{
    fn dwht_inplace<S>(&mut self, ordering: WhtOrdering)
    where
        S: SpectrumScaling
    {
        self.dwht_unscaled_inplace(ordering);
        let len = self.bulk_mut().len();
        let power = len.ilog2() as i32 + S::wht_norm_exp();
        let scale: T::Real = Float::powi(FloatConst::FRAC_1_SQRT_2(), power);
        self.bulk_mut()
            .for_each(|x| x._real_mul_assign(scale));
    }
}

#[cfg(test)]
mod test
{
    use crate::{Dwht, SpectrumScaling, WhtOrdering, scaling::{Mean, Orthogonal, Summed}, tests};

    #[test]
    fn test_dwht()
    {
        let x = [19, -1, 11, -9, -7, 13, -15, 5].map(|x| x as f32);

        let xf = x.dwht::<Summed>(WhtOrdering::Sequency);
        
        println!("{:?}", xf);
    }

    fn identity<S>()
    where
        S: SpectrumScaling
    {
        let a = [19, -1, 11, -9, -7, 13, -15, 5].map(|x| x as f32);

        let b = a.dwht::<S>(WhtOrdering::Sequency).idwht::<S>(WhtOrdering::Sequency);
        
        println!("{:?}", b);
        assert!(tests::approx_eq(&a, &b, 1e-5))
    }
    #[test]
    fn identity_summed()
    {
        identity::<Summed>();
    }
    #[test]
    fn identity_orthogonal()
    {
        identity::<Orthogonal>();
    }
    #[test]
    fn identity_mean()
    {
        identity::<Mean>();
    }
}
