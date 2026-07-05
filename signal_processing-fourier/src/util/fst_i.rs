use core::{borrow::BorrowMut, f64::consts::PI};

use crate::{Dft, SpectrumScaling, Temp, util::{AddAssignSpec, IntoComplex, MulAssignSpec, RealDiv, RealMul, TruncateIm}};

use array_trait::length;
use bulks::{AsBulk, Bulk, IntoBulk};
use num_complex::{Complex, ComplexFloat};
use num_traits::{Float, FloatConst, NumCast, Zero};

pub fn fst_i_unscaled<B, C, T>(temp: &mut Temp<B, C>)
where
    for<'a> &'a mut B: IntoBulk<Item: BorrowMut<C>>,
    B: ?Sized,
    C: ComplexFloat<Real = T>,
    T: Float + FloatConst + 'static
{
    if dst_i_fft_unscaled(temp)
    {
        return
    }
    dst_i_direct_unscaled(temp);
}

pub fn dst_i_fft_unscaled<B, C, T>(temp: &mut Temp<B, C>) -> bool
where
    for<'a> &'a mut B: IntoBulk<Item: BorrowMut<C>>,
    B: ?Sized,
    C: ComplexFloat<Real = T>,
    T: Float + FloatConst + 'static
{
    let len = temp.data_length();
    if length::value::le(len, [(); 1])
    {
        return false
    }
    
    let len_p1 = length::value::add(len, [(); 1]);
    let len_p2 = length::value::add(len, [(); 2]);
    let len_buf = length::value::mul(len_p1, [(); 2]);
    
    let mut temp = temp.convert::<Complex<T>, _>();
    let (mut sequence, scratch_space) = temp.data_with_scratch_space(len_buf);

    let one = T::one();
    let two = one + one;

    sequence.bulk_mut()
        .map(|mut x| (*x.borrow_mut(), x))
        .for_each(|(x, mut y)| *y.borrow_mut() = x._real_div(two));
    scratch_space[0] = Complex::zero();
    sequence.bulk_mut()
        .map(|mut x| *x.borrow_mut())
        .zip(scratch_space.bulk_mut().skip([(); 1]).take(len))
        .for_each(|(x, y)| *y = x.into_complex());
    scratch_space[length::value::len(len_p1)] = Complex::zero();
    sequence.bulk_mut()
        .map(|mut x| *x.borrow_mut())
        .zip(scratch_space.bulk_mut().skip(len_p2).rev())
        .for_each(|(x, y)| *y = -x.into_complex());
    scratch_space.dft_scaled(SpectrumScaling::Summed);
    let (y1, y2) = (*scratch_space).bulk()
        .split_at([(); 1]).1
        .split_at(len);
    
    y1.zip(y2.rev())
        .map(|(y1, y2)| C::truncate_im((*y1 - *y2)*Complex::i())._real_div(two))
        .zip(sequence.bulk_mut())
        .for_each(|(y, mut x)| *x.borrow_mut() = y);
    true
}

pub fn dst_i_direct_unscaled<B, C, T>(temp: &mut Temp<B, C>)
where
    for<'a> &'a mut B: IntoBulk<Item: BorrowMut<C>>,
    B: ?Sized,
    C: ComplexFloat<Real = T>,
    T: Float + FloatConst + 'static
{
    let len = temp.data_length();
    let len_p1 = length::value::add(len, [(); 1]);

    let wn = Complex::cis(<T as NumCast>::from(
        PI/length::value::len(len_p1) as f64
    ).unwrap());
    let mut wnk = wn;

    let (mut sequence, scratch_space) = temp.data_with_scratch_space(len);
    sequence.bulk_mut()
        .zip(scratch_space.borrow_mut())
        .for_each(|(mut src, dst)| { *dst = core::mem::replace(src.borrow_mut(), Zero::zero()); });
        
    sequence.bulk_mut()
        .for_each(|mut y| {
            let mut wnki = wnk;
            (*scratch_space).bulk()
                .for_each(|x| {
                    y.borrow_mut()._add_assign(x._real_mul(wnki.im));
                    wnki._mul_assign(wnk);
                });
            wnk._mul_assign(wn);
        });
}