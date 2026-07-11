use core::{borrow::BorrowMut, f64::consts::FRAC_PI_2};

use crate::{Dft, Temp, scaling::Mean, util::{AddAssignSpec, IntoComplex, MulAssignSpec, RealDiv, RealMul, TruncateIm}};

use array_trait::length::{self, LengthValue};
use bulks::{AsBulk, Bulk, IntoBulk};
use num_complex::{Complex, ComplexFloat};
use num_traits::{Float, FloatConst, NumCast, Zero};

pub fn fst_iii_unscaled<B, C, T>(temp: &mut Temp<B, C>)
where
    for<'a> &'a mut B: IntoBulk<Item: BorrowMut<C>>,
    B: ?Sized,
    C: ComplexFloat<Real = T> + 'static,
    T: Float + FloatConst + 'static
{
    if fst_iii_radix2_unscaled(temp)
        || dst_iii_fft_unscaled(temp)
    {
        return
    }
    dst_iii_direct_unscaled(temp);
}

pub fn partial_fst_iii_unscaled<B, C, T, M>(temp: &mut Temp<B, C>, m: M)
where
    for<'a> &'a mut B: IntoBulk<Item: BorrowMut<C>>,
    B: ?Sized,
    C: ComplexFloat<Real = T> + 'static,
    T: Float + FloatConst + 'static,
    M: LengthValue
{
    temp.recurse(|mut temp| fst_iii_unscaled::<[_], C, T>(&mut temp), m);
}

/// Algorithm by Byeong Gi Lee, 1984. For details, see:
/// https://www.nayuki.io/res/fast-discrete-cosine-transform-algorithms/lee-new-algo-discrete-cosine-transform.pdf
pub fn fst_iii_radix2_unscaled<B, C, T>(temp: &mut Temp<B, C>) -> bool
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
        {
            let (mut sequence, scratch_space) = temp.data_with_scratch_space(len);
            let x = scratch_space.chunks_mut(ldiv)
                .into_bulk()
                .map(Some)
                .resize_with([(); 2], || None)
                .try_collect_nearest()
                .unwrap();
            {
                let [q, p] = sequence.bulk_mut()
                    .skip(2*ldiv - 2)
                    .map(|mut x| *x.borrow_mut())
                    .map(Some)
                    .resize_with([(); 2], || None)
                    .try_collect_array()
                    .unwrap();

                x[0][ldiv - 1] = p;
                x[1][ldiv - 1] = q;
            }
            for k in 0..ldiv - 1
            {
                let [r, q, p] = sequence.bulk_mut()
                    .skip(2*k)
                    .map(|mut x| *x.borrow_mut())
                    .map(Some)
                    .resize_with([(); 3], || None)
                    .try_collect_array()
                    .unwrap();

                x[0][k] = q;
                x[1][k] = p + r;
            }
        }

        partial_fst_iii_unscaled(temp, [(); 2]);

        let wn_half = Complex::cis(<T as NumCast>::from(FRAC_PI_2/length::value::len(len) as f64).unwrap());
        let wn = wn_half*wn_half;
        let mut wn_pk = wn_half;

        let (mut sequence, scratch_space) = temp.data_with_scratch_space(len);
        let x = scratch_space.chunks(ldiv)
            .into_bulk()
            .map(Some)
            .resize_with([(); 2], || None)
            .try_collect_nearest()
            .unwrap();
        for k in 0..ldiv
        {
            let p = x[0][k];
            let q = x[1][k]._real_div(wn_pk.re + wn_pk.re);

            let [mut x1, mut x2] = sequence.bulk_mut()
                .skip(k)
                .step_by(length::value::len(len) - k*2 - 1)
                .map(Some)
                .resize_with([(); 2], || None)
                .try_collect_array()
                .unwrap();
            
            *x1.borrow_mut() = p + q;
            *x2.borrow_mut() = -p + q;

            wn_pk._mul_assign(wn);
        }
        return true;
    }
    false
}

pub fn dst_iii_fft_unscaled<B, C, T>(temp: &mut Temp<B, C>) -> bool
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
    let len_m1 = length::value::saturating_sub(len, [(); 1]);
    let len_buf = length::value::mul(len, [(); 2]);
    
    let mut temp = temp.convert::<Complex<T>, _>();
    let (mut sequence, scratch_space) = temp.data_with_scratch_space(len_buf);

    let lenf = <T as NumCast>::from(length::value::len(len)).unwrap();

    let frac_pi_2 = T::FRAC_PI_2();
    let one = T::one();
    let two = one + one;
    let four = two + two;

    let m = bulks::range([(); 1], len)
        .map(|i| {
            let i = <<T as ComplexFloat>::Real as NumCast>::from(i).unwrap();
            Complex::cis(i*frac_pi_2/lenf)
        });

    sequence.bulk_mut()
        .take(len_m1)
        .map(|mut x| (*x.borrow_mut(), x))
        .into_bulk()
        .for_each(|(x, mut y)| *y.borrow_mut() = x._real_div(two));
    scratch_space[0] = Complex::zero();
    sequence.bulk_mut()
        .map(|mut x| *x.borrow_mut())
        .zip(scratch_space.bulk_mut().skip([(); 1]).take(len))
        .for_each(|(x, y)| *y = x.into_complex());
    sequence.bulk_mut()
        .take(len_m1)
        .map(|mut x| *x.borrow_mut())
        .zip(scratch_space.bulk_mut().rev().take(len_m1))
        .for_each(|(x, y)| *y = x.into_complex());
    let (y1, y2) = (*scratch_space).bulk_mut()
        .skip([(); 1])
        .split_at(len_m1);
    let (y3, y2) = y2.split_at([(); 1]);
    y3.for_each(|y| y._mul_assign(Complex::i()));
    y1.zip(y2.rev())
        .zip(m)
        .for_each(|((y1, y2), m)| {
            y1._mul_assign(m);
            y2._mul_assign(-m.conj());
        });
    scratch_space.idft::<Mean>();
    let (y1, y2) = (*scratch_space).bulk()
        .split_at(len);
    bulks::zip(y1, y2.rev())
        .map(|(y1, y2)| C::truncate_im(-(y1 - y2)*Complex::i())._real_div(four))
        .zip(sequence.bulk_mut())
        .for_each(|(y, mut x)| *x.borrow_mut() = y);

    true
}

pub fn dst_iii_direct_unscaled<B, C, T>(temp: &mut Temp<B, C>)
where
    for<'a> &'a mut B: IntoBulk<Item: BorrowMut<C>>,
    B: ?Sized,
    C: ComplexFloat<Real = T>,
    T: Float + FloatConst + 'static
{
    let len = temp.data_length();
    let len_m1 = length::value::saturating_sub(len, [(); 1]);
    
    let (mut sequence, scratch_space) = temp.data_with_scratch_space(len);
    let x_last = match sequence.bulk_mut().last().map(|mut x| *x.borrow_mut())
    {
        Some(x_last) => x_last,
        None => return
    };

    let wn_half = Complex::cis(<T as NumCast>::from(
        FRAC_PI_2/length::value::len(len) as f64
    ).unwrap());
    let wn = wn_half*wn_half;
    let mut wnk = wn_half;
    let two = <T as NumCast>::from(2).unwrap();

    let mut first_term = [
        x_last._real_div(two),
        -x_last._real_div(two)
    ].into_iter()
        .cycle();

    sequence.bulk_mut()
        .zip(scratch_space.borrow_mut())
        .for_each(|(mut src, dst)| { *dst = core::mem::replace(src.borrow_mut(), first_term.next().unwrap())._real_div(two); });
        
    sequence.bulk_mut()
        .for_each(|mut y| {
            let mut wnki = wnk;
            (*scratch_space).bulk()
                .take(len_m1)
                .for_each(|x| {
                    y.borrow_mut()._add_assign(x._real_mul(wnki.im));
                    wnki._mul_assign(wnk);
                });
            wnk._mul_assign(wn);
        });
}