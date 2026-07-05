use core::{borrow::BorrowMut, ops::{Add, Sub}};

use array_trait::length;
use bulks::{AsBulk, Bulk, IntoBulk};
use num_traits::{Float, FloatConst, Inv};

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

    fn dwht(&mut self, ordering: WhtOrdering)
    where
        T: Float + FloatConst
    {
        self.dwht_scaled(ordering, SpectrumScaling::default());
    }
    fn idwht(&mut self, ordering: WhtOrdering)
    where
        T: Float + FloatConst
    {
        self.idwht_scaled(ordering, SpectrumScaling::default());
    }

    fn dwht_scaled(&mut self, ordering: WhtOrdering, scaling: SpectrumScaling)
    where
        T: Float + FloatConst;

    fn idwht_scaled(&mut self, ordering: WhtOrdering, scaling: SpectrumScaling)
    where
        T: Float + FloatConst
    {
        self.dwht_scaled(ordering, scaling.inv())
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
                        .resize_with([(); _], || None)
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
                self.bit_rev_permute();
                self.grey_code_permute();
            },
            WhtOrdering::Hadamard => (),
            WhtOrdering::Dyadic => {
                self.bit_rev_permute()
            },
        }
    }

    fn dwht_scaled(&mut self, ordering: WhtOrdering, scaling: SpectrumScaling)
    where
        T: Float + FloatConst
    {
        self.dwht_unscaled(ordering);
        let len = self.bulk_mut().len();
        let power = match scaling
        {
            SpectrumScaling::Summed => len.ilog2() as i32 + 3,
            SpectrumScaling::Balanced => len.ilog2() as i32,
            SpectrumScaling::Averaged => len.ilog2() as i32 - 3
        };
        let scale = Float::powi(FloatConst::FRAC_1_SQRT_2(), power);
        self.bulk_mut()
            .for_each(|mut x| x.borrow_mut()._mul_assign(scale));
    }
}

#[cfg(test)]
mod test
{
    use crate::{Dwht, SpectrumScaling, WhtOrdering, tests};

    #[test]
    fn test_dwht()
    {
        let x = [19, -1, 11, -9, -7, 13, -15, 5].map(|x| x as f32);

        let mut xf = x;
        xf.dwht(WhtOrdering::Sequency);
        
        println!("{:?}", xf);
    }

    #[test]
    fn identity()
    {
        let a = [19, -1, 11, -9, -7, 13, -15, 5].map(|x| x as f32);

        let mut b = a;
        b.dwht(WhtOrdering::Sequency);
        b.idwht(WhtOrdering::Sequency);
        
        println!("{:?}", b);
        assert!(tests::approx_eq(&a, &b, 1e-5))
    }

    #[test]
    fn identity_summed()
    {
        let a = [19, -1, 11, -9, -7, 13, -15, 5].map(|x| x as f32);

        let mut b = a;
        b.dwht_scaled(WhtOrdering::Sequency, SpectrumScaling::Summed);
        b.idwht_scaled(WhtOrdering::Sequency, SpectrumScaling::Summed);
        
        println!("{:?}", b);
        assert!(tests::approx_eq(&a, &b, 1e-5))
    }

    #[test]
    fn identity_balanced()
    {
        let a = [19, -1, 11, -9, -7, 13, -15, 5].map(|x| x as f32);

        let mut b = a;
        b.dwht_scaled(WhtOrdering::Sequency, SpectrumScaling::Balanced);
        b.idwht_scaled(WhtOrdering::Sequency, SpectrumScaling::Balanced);
        
        println!("{:?}", b);
        assert!(tests::approx_eq(&a, &b, 1e-5))
    }

    #[test]
    fn identity_averaged()
    {
        let a = [19, -1, 11, -9, -7, 13, -15, 5].map(|x| x as f32);

        let mut b = a;
        b.dwht_scaled(WhtOrdering::Sequency, SpectrumScaling::Averaged);
        b.idwht_scaled(WhtOrdering::Sequency, SpectrumScaling::Averaged);
        
        println!("{:?}", b);
        assert!(tests::approx_eq(&a, &b, 1e-5))
    }
}