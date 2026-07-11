use core::{borrow::BorrowMut, ops::{Add, Sub}};

use array_trait::length;
use bulks::{AsBulk, Bulk, IntoBulk};
use num_traits::{Float, FloatConst};

use crate::{Permute, SpectrumScaling, util::MulAssignSpec};

pub enum WhtOrdering
{
    Sequency,
    Hadamard,
    Dyadic
}

pub trait Dwht<T>: Permute<T>
where
    T: Copy + Add<Output = T> + Sub<Output = T>
{
    fn dwht_unscaled(&mut self, ordering: WhtOrdering);

    fn dwht<S>(&mut self, ordering: WhtOrdering)
    where
        T: Float + FloatConst,
        S: SpectrumScaling;
    fn idwht<S>(&mut self, ordering: WhtOrdering)
    where
        T: Float + FloatConst,
        S: SpectrumScaling
    {
        self.dwht::<S::Inverse>(ordering);
    }
}
impl<B, T> Dwht<T> for B
where
    for<'a> &'a mut B: IntoBulk<Item: BorrowMut<T>>,
    T: Copy + Add<Output = T> + Sub<Output = T>,
    B: ?Sized
{
    fn dwht_unscaled(&mut self, ordering: WhtOrdering)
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
                    let [mut p, mut q] = self.bulk_mut()
                        .skip(j)
                        .step_by(h)
                        .map(Some)
                        .resize_with([(); 2], || None)
                        .try_collect_array()
                        .unwrap();

                    let x = *p.borrow_mut();
                    let y = *q.borrow_mut();
                    *p.borrow_mut() = x + y;
                    *q.borrow_mut() = x - y;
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

    fn dwht<S>(&mut self, ordering: WhtOrdering)
    where
        T: Float + FloatConst,
        S: SpectrumScaling
    {
        self.dwht_unscaled(ordering);
        let len = self.bulk_mut().len();
        let power = len.ilog2() as i32 + S::wht_norm_exp();
        let scale = Float::powi(FloatConst::FRAC_1_SQRT_2(), power);
        self.bulk_mut()
            .for_each(|mut x| x.borrow_mut()._mul_assign(scale));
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

        let mut xf = x;
        xf.dwht::<Summed>(WhtOrdering::Sequency);
        
        println!("{:?}", xf);
    }

    fn identity<S>()
    where
        S: SpectrumScaling
    {
        let a = [19, -1, 11, -9, -7, 13, -15, 5].map(|x| x as f32);

        let mut b = a;
        b.dwht::<S>(WhtOrdering::Sequency);
        b.idwht::<S>(WhtOrdering::Sequency);
        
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