use core::{borrow::BorrowMut, f64::consts::{FRAC_PI_2, SQRT_2}};

use crate::{Dft, Temp, scaling::Summed, util::{AddAssignSpec, IntoComplex, MulAssignSpec, RealDiv, RealMul, TruncateIm}};

use array_trait::length::{self, LengthValue};
use bulks::{AsBulk, Bulk, IntoBulk};
use num_complex::{Complex, ComplexFloat};
use num_traits::{Float, FloatConst, NumCast, One, Zero};

pub fn fct_ii_unscaled<B, C, T>(temp: &mut Temp<B, C>)
where
    for<'a> &'a mut B: IntoBulk<Item: BorrowMut<C>>,
    B: ?Sized,
    C: ComplexFloat<Real = T> + 'static,
    T: Float + FloatConst + 'static
{
    if //fct_ii_8_unscaled(temp) ||
        fct_ii_radix2_unscaled(temp) ||
        dct_ii_fft_unscaled(temp)
    {
        return
    }
    dct_ii_direct_unscaled(temp);
}

pub fn partial_fct_ii_unscaled<B, C, T, M>(temp: &mut Temp<B, C>, m: M)
where
    for<'a> &'a mut B: IntoBulk<Item: BorrowMut<C>>,
    B: ?Sized,
    C: ComplexFloat<Real = T> + 'static,
    T: Float + FloatConst + 'static,
    M: LengthValue
{
    temp.recurse(|mut temp| fct_ii_unscaled::<[_], C, T>(&mut temp), m);
}

// Algorithm by Arai, Agui, Nakajima, 1988. For details, see:
// https://web.stanford.edu/class/ee398a/handouts/lectures/07-TransformCoding.pdf#page=30
#[allow(unused)]
pub fn fct_ii_8_unscaled<B, C, T>(temp: &mut Temp<B, C>) -> bool
where
    for<'a> &'a mut B: IntoBulk<Item: BorrowMut<C>>,
    B: ?Sized,
    C: ComplexFloat<Real = T>,
    T: Float + FloatConst + 'static
{
    const S: [f64; 8] = [
        0.353553390593273762200422*2.0*SQRT_2.next_down(),
        0.254897789552079584470970*2.0,
        0.270598050073098492199862*2.0,
        0.300672443467522640271861*2.0,
        0.353553390593273762200422*2.0,
        0.449988111568207852319255*2.0,
        0.653281482438188263928322*2.0,
        1.281457723870753089398043*2.0,
    ];

    const A: [f64; 5] = [
        0.707106781186547524400844,
        0.541196100146196984399723,
        0.707106781186547524400844,
        1.306562964876376527856643,
        0.382683432365089771728460,
    ];

    let len = temp.data_length();

    if length::value::eq(len, [(); 8])
        && let Some(mut sequence) = temp.data()
        .bulk_mut()
        .map(Some)
        .resize_with([(); 8], || None)
        .try_collect::<[_; 8], _>()
    {
        let (x1, x2) = sequence.bulk_mut()
            .map(|x| *x.borrow_mut())
            .split_at([(); 4]);
        let [[v0, v7], [v1, v6], [v2, v5], [v3, v4]] = x1.zip(x2.rev())
            .map(|(x1, x2)| [x1 + x2, x1 - x2])
            .collect_array();

        let v8 = v0 + v3;
        let v9 = v1 + v2;
        let v10 = v1 - v2;
        let v11 = v0 - v3;
        let v12 = -v4 - v5;
        let v13 = (v5 + v6)._real_mul(T::from(A[2]).unwrap());
        let v14 = v6 + v7;
        
        let v15 = v8 + v9;
        let v16 = v8 - v9;
        let v17 = (v10 + v11)._real_mul(T::from(A[0]).unwrap());
        let v18 = (v12 + v14)._real_mul(T::from(A[4]).unwrap());
        
        let v19 = -v12._real_mul(T::from(A[1]).unwrap()) - v18;
        let v20 = v14._real_mul(T::from(A[3]).unwrap()) - v18;
        
        let v21 = v17 + v11;
        let v22 = v11 - v17;
        let v23 = v13 + v7;
        let v24 = v7 - v13;
        
        let v25 = v19 + v24;
        let v26 = v23 + v20;
        let v27 = v23 - v20;
        let v28 = v24 - v19;

        let v = [v15, v26, v21, v28, v16, v25, v22, v27];
        v.into_bulk()
            .zip(S)
            .map(|(v, s)| v._real_mul(T::from(s).unwrap()))
            .zip(sequence)
            .for_each(|(x, mut y)| *y.borrow_mut() = x);
        return true
    }
    false
}

/// Algorithm by Byeong Gi Lee, 1984. For details, see:
/// See: http://citeseerx.ist.psu.edu/viewdoc/download?doi=10.1.1.118.3056&rep=rep1&type=pdf#page=34
pub fn fct_ii_radix2_unscaled<B, C, T>(temp: &mut Temp<B, C>) -> bool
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

        let (mut sequence, scratch_space) = temp.data_with_scratch_space(len);
        {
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
                
                let p = x1 + x2;
                let q = x1 - x2;

                x[0][k] = p;
                x[1][k] = q._real_div(wn_pk.re + wn_pk.re);

                wn_pk._mul_assign(wn);
            }
        }

        partial_fct_ii_unscaled(temp, [(); 2]);

        let (mut sequence, scratch_space) = temp.data_with_scratch_space(len);
        let x = scratch_space.chunks(ldiv)
            .into_bulk()
            .map(Some)
            .resize_with([(); 2], || None)
            .try_collect_nearest()
            .unwrap();
        for k in 0..ldiv.saturating_sub(1)
        {
            let p = x[0][k];
            let q = x[1][k];
            let r = x[1][k + 1];

            let [mut x1, mut x2] = sequence.bulk_mut()
                .skip(k*2)
                .map(Some)
                .resize_with([(); 2], || None)
                .try_collect_array()
                .unwrap();
            
            *x1.borrow_mut() = p;
            *x2.borrow_mut() = q + r;
        }
        if let Some(k) = ldiv.checked_sub(1)
        {
            let p = x[0][k];
            let q = x[1][k];

            let [mut x1, mut x2] = sequence.bulk_mut()
                .skip(k*2)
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
pub fn dct_ii_fft_unscaled<B, C, T>(temp: &mut Temp<B, C>) -> bool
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
    let len_buf = length::value::mul(len, [(); 2]);

    let mut temp = temp.convert::<Complex<T>, _>();
    let (mut sequence, scratch_space) = temp.data_with_scratch_space(len_buf);

    let lenf = <T as NumCast>::from(length::value::len(len)).unwrap();

    let frac_pi_2 = T::FRAC_PI_2();
    let one = T::one();
    let two = one + one;

    let m = bulks::range([(); 1], len)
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
    scratch_space.dft::<Summed>();
    let (y1, y2) = (*scratch_space).bulk()
        .split_at(len);
    let (y0, y1) = y1.split_at([(); 1]);
    y0.map(|y| C::truncate_im(*y))
        .chain(
            bulks::zip(y1, y2.rev())
                .zip(m)
                .map(|((y1, y2), m)| C::truncate_im(y1*m.conj() + y2*m)._real_div(two))
        )
        .zip(sequence.bulk_mut())
        .for_each(|(y, mut x)| *x.borrow_mut() = y);

    true
}

pub fn dct_ii_direct_unscaled<B, C, T>(temp: &mut Temp<B, C>)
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
    let mut wnk_half = Complex::one();

    let (mut sequence, scratch_space) = temp.data_with_scratch_space(len);
    sequence.bulk_mut()
        .zip(scratch_space.bulk_mut())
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