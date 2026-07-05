use core::{borrow::BorrowMut, f64::consts::FRAC_PI_4};

use crate::{Dft, SpectrumScaling, Temp, util::{AddAssignSpec, IntoComplex, MulAssignSpec, RealDiv, RealMul, TruncateIm}};

use array_trait::length;
use bulks::{AsBulk, Bulk, IntoBulk};
use num_complex::{Complex, ComplexFloat};
use num_traits::{Float, FloatConst, NumCast, Zero};

pub fn fct_iv_unscaled<B, C, T>(temp: &mut Temp<B, C>)
where
    for<'a> &'a mut B: IntoBulk<Item: BorrowMut<C>>,
    B: ?Sized,
    C: ComplexFloat<Real = T> + 'static,
    T: Float + FloatConst + 'static
{
    if //fct_iv_radix2_unscaled(temp) ||
        dct_iv_fft_unscaled(temp)
    {
        return
    }
    dct_iv_direct_unscaled(temp);
}

pub fn dct_iv_fft_unscaled<B, C, T>(temp: &mut Temp<B, C>) -> bool
where
    for<'a> &'a mut B: IntoBulk<Item: BorrowMut<C>>,
    B: ?Sized,
    C: ComplexFloat<Real = T> + 'static,
    T: Float + FloatConst + 'static
{
    let len = temp.data_length();
    if length::value::le(len, [(); 1])
    {
        return false
    }
    let len_buf = length::value::mul(len, [(); 2]);
    
    let mut temp = temp.convert::<Complex<T>, _>();
    let (mut sequence, scratch_space) = temp.data_with_scratch_space(len_buf);

    let lenf = <T as NumCast>::from(length::value::len(len)).unwrap();

    let frac_pi_2 = T::FRAC_PI_2();
    let one = T::one();
    let two = one + one;

    let m = bulks::range_inclusive([(); 1], len)
        .map(|i| {
            let i = <<T as ComplexFloat>::Real as NumCast>::from(i).unwrap();
            Complex::cis(i*frac_pi_2/lenf)
        });

    sequence.bulk_mut()
        .map(|mut x| (*x.borrow_mut(), x))
        .for_each(|(x, mut y)| *y.borrow_mut() = x._real_div(two));
    sequence.bulk_mut()
        .map(|mut x| *x.borrow_mut())
        .zip(scratch_space.bulk_mut().take(len))
        .for_each(|(x, y)| *y = x.into_complex());
    sequence.bulk_mut()
        .map(|mut x| *x.borrow_mut())
        .zip(scratch_space.bulk_mut().skip(len).rev())
        .for_each(|(x, y)| *y = x.into_complex());
    let (y0, y1) = scratch_space.bulk_mut()
        .split_at(len);
    y0.skip([(); 1])
        .zip(m.clone())
        .for_each(|(y, m)| {
            y._mul_assign(m);
        });
    y1.rev()
        .zip(m.clone())
        .for_each(|(y, m)| {
            y._mul_assign(m.conj());
        });
    scratch_space.idft_scaled(SpectrumScaling::Averaged);
    let shift = Complex::cis(T::FRAC_PI_4()/lenf);
    scratch_space.bulk_mut()
        .for_each(|y| y._mul_assign(shift));
    let (y1, y2) = (*scratch_space).bulk()
        .split_at(len);
    let (y0, y1) = y1.split_at([(); 1]);
    bulks::zip(
        y0.map(|y| *y)
            .chain(
                y1.zip(m.clone())
                    .map(|(y, m)| y*m)
            ),
        y2.rev()
            .zip(m)
            .map(|(y, m)| y*m.conj())
    ).map(|(y1, y2)| C::truncate_im((y1 + y2)/two))
        .zip(sequence.bulk_mut())
        .for_each(|(y, mut x)| *x.borrow_mut() = y);

    true
}

pub fn dct_iv_direct_unscaled<B, C, T>(temp: &mut Temp<B, C>)
where
    for<'a> &'a mut B: IntoBulk<Item: BorrowMut<C>>,
    B: ?Sized,
    C: ComplexFloat<Real = T> + 'static,
    T: Float + FloatConst + 'static
{
    let len = temp.data_length();
    let (mut sequence, scratch_space) = temp.data_with_scratch_space(len);

    let wn_quarter = Complex::cis(<T as NumCast>::from(
        FRAC_PI_4/length::value::len(len) as f64
    ).unwrap());
    let wn_half = wn_quarter*wn_quarter;
    let mut wnk_half = wn_quarter;

    sequence.bulk_mut()
        .zip(scratch_space.borrow_mut())
        .for_each(|(mut src, dst)| { *dst = core::mem::replace(src.borrow_mut(), Zero::zero()); });
        
    sequence.bulk_mut()
        .for_each(|mut y| {
            let mut wnki = wnk_half;
            let wnk = wnk_half*wnk_half;
            (*scratch_space).bulk()
                .for_each(|x| {
                    y.borrow_mut()._add_assign(x._real_mul(wnki.re));
                    wnki._mul_assign(wnk);
                });
            wnk_half._mul_assign(wn_half);
        });
}