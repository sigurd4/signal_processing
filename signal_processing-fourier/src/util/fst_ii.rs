use core::{borrow::BorrowMut, f64::consts::FRAC_PI_2};

use crate::{Dft, Temp, scaling::Summed, util::{AddAssignSpec, IntoComplex, MulAssignSpec, RealDiv, RealMul, TruncateIm}};

use array_trait::length::{self, LengthValue};
use bulks::{AsBulk, Bulk, IntoBulk};
use num_complex::{Complex, ComplexFloat};
use num_traits::{Float, FloatConst, NumCast, Zero};

pub fn fst_ii_unscaled<B, C, T>(temp: &mut Temp<B, C>)
where
    for<'a> &'a mut B: IntoBulk<Item: BorrowMut<C>>,
    B: ?Sized,
    C: ComplexFloat<Real = T> + 'static,
    T: Float + FloatConst + 'static
{
    if fst_ii_radix2_unscaled(temp)
        || dst_ii_fft_unscaled(temp)
    {
        return
    }
    dst_ii_direct_unscaled(temp);
}
pub fn partial_fst_ii_unscaled<B, C, T, M>(temp: &mut Temp<B, C>, m: M)
where
    for<'a> &'a mut B: IntoBulk<Item: BorrowMut<C>>,
    B: ?Sized,
    C: ComplexFloat<Real = T> + 'static,
    T: Float + FloatConst + 'static,
    M: LengthValue
{
    temp.recurse(|mut temp| fst_ii_unscaled::<[_], C, T>(&mut temp), m);
}
/// Algorithm by Byeong Gi Lee, 1984. For details, see:
/// See: http://citeseerx.ist.psu.edu/viewdoc/download?doi=10.1.1.118.3056&rep=rep1&type=pdf#page=34
pub fn fst_ii_radix2_unscaled<B, C, T>(temp: &mut Temp<B, C>) -> bool
where
    for<'a> &'a mut B: IntoBulk<Item: BorrowMut<C>>,
    B: ?Sized,
    C: ComplexFloat<Real = T> + 'static,
    T: Float + FloatConst + 'static
{
    let len = temp.data_length();
    if length::value::eq(length::value::rem(len, [(); 2]), [(); 0])
    {
        // Recursive FFT

        let ldiv = length::value::len(len)/2;
        let wn_half = Complex::cis(<T as NumCast>::from(FRAC_PI_2/length::value::len(len) as f64).unwrap());
        let wn = wn_half*wn_half;
        let mut wn_pk = wn_half;

        {
            let (mut sequence, scratch_space) = temp.data_with_scratch_space(len);
            let x = scratch_space.chunks_mut(ldiv)
                .into_bulk()
                .map(Some)
                .resize_with([(); 2], || None)
                .try_collect_nearest()
                .unwrap();
            for k in 0..ldiv
            {
                let [x1, x2] = sequence.bulk_mut()
                    .skip(k)
                    .step_by(length::value::len(len) - k*2 - 1)
                    .map(|mut x| *x.borrow_mut())
                    .map(Some)
                    .resize_with([(); 2], || None)
                    .try_collect_array()
                    .unwrap();
                
                let p = x1 - x2;
                let q = x1 + x2;

                x[0][k] = p;
                x[1][k] = q._real_div(wn_pk.re + wn_pk.re);

                wn_pk._mul_assign(wn);
            }
        }

        partial_fst_ii_unscaled(temp, [(); 2]);

        let (mut sequence, scratch_space) = temp.data_with_scratch_space(len);
        let x = scratch_space.chunks(ldiv)
            .into_bulk()
            .map(Some)
            .resize_with([(); 2], || None)
            .try_collect_nearest()
            .unwrap();
        for k in (1..ldiv).rev()
        {
            let p = x[0][k];
            let q = x[1][k];
            let r = x[1][k - 1];

            let [mut x2, mut x1] = sequence.bulk_mut()
                .skip(k*2)
                .map(Some)
                .resize_with([(); 2], || None)
                .try_collect_array()
                .unwrap();
            
            *x1.borrow_mut() = p;
            *x2.borrow_mut() = q + r;
        }
        if ldiv > 0
        {
            let p = x[0][0];
            let q = x[1][0];

            let [mut x2, mut x1] = sequence.bulk_mut()
                .map(Some)
                .resize_with([(); 2], || None)
                .try_collect_array()
                .unwrap();
            
            *x1.borrow_mut() = p;
            *x2.borrow_mut() = q;
        }
        return true;
    }
    false
}
pub fn dst_ii_fft_unscaled<B, C, T>(temp: &mut Temp<B, C>) -> bool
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
    let lenf = <<T as ComplexFloat>::Real as NumCast>::from(length::value::len(len)).unwrap();
    
    let len_buf = length::value::mul(len, [(); 2]);

    let frac_pi_2 = <T as ComplexFloat>::Real::FRAC_PI_2();
    let one = T::one();
    let two = one + one;

    let m = bulks::range([(); 1], len)
        .map(|i| {
            let i = <<T as ComplexFloat>::Real as NumCast>::from(i).unwrap();
            Complex::cis(i*frac_pi_2/lenf)
        });
    
    let mut temp = temp.convert::<Complex<T>, _>();
    let (mut sequence, scratch_space) = temp.data_with_scratch_space(len_buf);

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
        .for_each(|(x, y)| *y = -x.into_complex());
    scratch_space.dft::<Summed>();
    let (y1, y2) = (*scratch_space).bulk()
        .split_at(len);
    let (_, y1) = y1.split_at([(); 1]);
    let (y3, y2) = y2.split_at([(); 1]);
    
    y1.zip(y2.rev())
        .zip(m)
        .map(|((y1, y2), m)| C::truncate_im((*y1*m.conj() - *y2*m)*Complex::i())._real_div(two))
        .chain(y3.map(|y| C::from_real(y.re)))
        .zip(sequence.bulk_mut())
        .for_each(|(y, mut x)| *x.borrow_mut() = y);
    true
}

pub fn dst_ii_direct_unscaled<B, C, T>(temp: &mut Temp<B, C>)
where
    for<'a> &'a mut B: IntoBulk<Item: BorrowMut<C>>,
    B: ?Sized,
    C: ComplexFloat<Real = T>,
    T: Float + FloatConst + 'static
{
    let len = temp.data_length();

    let wn_half = Complex::cis(<T as NumCast>::from(
        FRAC_PI_2/length::value::len(len) as f64
    ).unwrap());
    let mut wnk_half = wn_half;

    let (mut sequence, scratch_space) = temp.data_with_scratch_space(len);
    sequence.bulk_mut()
        .zip(scratch_space.borrow_mut())
        .for_each(|(mut src, dst)| { *dst = core::mem::replace(src.borrow_mut(), Zero::zero()); });
        
    sequence.bulk_mut()
        .for_each(|mut y| {
            let mut wnki = wnk_half;
            let wnk = wnk_half*wnk_half;
            (*scratch_space).bulk()
                .for_each(|x| {
                    y.borrow_mut()._add_assign(x._real_mul(wnki.im));
                    wnki._mul_assign(wnk);
                });
            wnk_half._mul_assign(wn_half);
        });
}