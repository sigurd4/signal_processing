#![feature(unboxed_closures)]
#![feature(const_trait_impl)]
#![feature(const_convert)]
#![feature(const_option_ops)]
#![feature(macro_metavar_expr_concat)]
#![feature(const_ops)]
#![feature(const_destruct)]
#![feature(const_index)]
#![feature(allocator_api)]
#![feature(ptr_metadata)]
#![feature(const_clone)]
#![feature(generic_const_exprs)]
#![feature(specialization)]

moddef::moddef!(
    flat(pub) mod {
        permute
    },
    flat(pub) mod {
        czt,
        dct_2d for cfg(feature = "ndarray"),
        dct,
        dft_2d for cfg(feature = "ndarray"),
        dft,
        dht,
        dst_2d for cfg(feature = "ndarray"),
        dst,
        hilbert_2d for cfg(feature = "ndarray"),
        hilbert,
        dtft,
        dtzt,
        dwht,
        zoom_dft
    },
    mod {
        util
    },
    flat mod {
        scratch_space
    }
);

pub trait SpectrumScaling
{
    type Inverse: SpectrumScaling<Inverse = Self>;

    fn dft_norm<'a, T>(len: impl LengthValue) -> Option<T>
    where
        T: Float + FloatConst;
    fn dft_half_norm<'a, T>(len: impl LengthValue) -> Option<T>
    where
        T: Float + FloatConst;
    fn ortho_term_norm<'a, T>() -> Option<T>
    where
        T: Float + FloatConst;
    fn wht_norm_exp() -> i32;
}
pub mod scaling
{
    use array_trait::length::{self, LengthValue};
    use num_traits::{Float, FloatConst, NumCast};

    use crate::SpectrumScaling;

    pub enum Summed {}
    impl SpectrumScaling for Summed
    {
        type Inverse = Mean;

        fn dft_norm<'a, T>(len: impl LengthValue) -> Option<T>
        where
            T: Float + FloatConst
        {
            None
        }
        fn dft_half_norm<'a, T>(len: impl LengthValue) -> Option<T>
        where
            T: Float + FloatConst
        {
            None
        }
        fn ortho_term_norm<'a, T>() -> Option<T>
        where
            T: Float + FloatConst
        {
            None
        }
        fn wht_norm_exp() -> i32
        {
            3
        }
    }
    pub enum Orthogonal {}
    impl SpectrumScaling for Orthogonal
    {
        type Inverse = Orthogonal;

        fn dft_norm<'a, T>(len: impl LengthValue) -> Option<T>
        where
            T: Float + FloatConst
        {
            Some(<T as NumCast>::from(length::value::len(len)).unwrap().sqrt())
        }
        fn dft_half_norm<'a, T>(len: impl LengthValue) -> Option<T>
        where
            T: Float + FloatConst
        {
            Some(<T as NumCast>::from(length::value::len(len)).unwrap().sqrt()/T::SQRT_2())
        }
        fn ortho_term_norm<'a, T>() -> Option<T>
        where
            T: Float + FloatConst
        {
            Some(T::SQRT_2())
        }
        fn wht_norm_exp() -> i32
        {
            0
        }
    }
    pub enum Mean {}
    impl SpectrumScaling for Mean
    {
        type Inverse = Summed;

        fn dft_norm<'a, T>(len: impl LengthValue) -> Option<T>
        where
            T: Float + FloatConst
        {
            Some(<T as NumCast>::from(length::value::len(len)).unwrap())
        }
        fn dft_half_norm<'a, T>(len: impl LengthValue) -> Option<T>
        where
            T: Float + FloatConst
        {
            Some(<T as NumCast>::from(length::value::len(len)).unwrap()/(T::one() + T::one()))
        }
        fn ortho_term_norm<'a, T>() -> Option<T>
        where
            T: Float + FloatConst
        {
            None
        }
        fn wht_norm_exp() -> i32
        {
            -3
        }
    }
}

struct Temp<'a, B, E, L = <<<&'a mut B as IntoBulk>::IntoBulk as Bulk>::Length as Length>::Value>
where
    for<'b> &'b mut B: IntoBulk,
    B: ?Sized,
    E: Copy,
    L: LengthValue
{
    len: length::Value<<<&'a mut B as IntoBulk>::IntoBulk as Bulk>::Length>,
    data: &'a mut B,
    scratch_space: Option<Result<<L as ScratchLength<E>>::ScratchSpace, &'a mut [E]>>
}
struct TempData<'a, B, L>
where
    B: ?Sized,
    L: LengthValue
{
    len: L,
    data: &'a mut B
}
impl<'a, B, L> TempData<'a, B, L>
where
    B: ?Sized + 'a,
    L: LengthValue
{
    fn bulk_mut<'b>(&'b mut self) -> bulks::Take<<&'b mut B as IntoBulk>::IntoBulk, L::Length<()>>
    where
        &'b mut B: IntoBulk
    {
        self.data.bulk_mut().take(self.len)
    }

    fn digit_rev_permute<R, T>(&mut self, radix: R)
    where
        R: LengthValue,
        B: Permute<T>
    {
        self.data.digit_rev_permute(radix);
    }

    fn bit_rev_permute<T>(&mut self)
    where
        B: Permute<T>
    {
        self.data.bit_rev_permute();
    }
}

impl<'a, B, E> Temp<'a, B, E>
where
    for<'b> &'b mut B: IntoBulk,
    B: ?Sized,
    E: Copy
{
    pub fn swap_temp<'b>(&'b mut self) -> Temp<'b, [E], E, length::Value<<<&'a mut B as IntoBulk>::IntoBulk as Bulk>::Length>>
    where
        for<'c> <&'c mut B as IntoIterator>::Item: BorrowMut<E>,
        E: Zero + 'static
    {
        let len = self.data_length();
        
        let data = unsafe { &mut *(self as *mut Self) }.scratch_space(len);
        let scratch_space = util::recurse_buffer::<_, E>(&mut unsafe { &mut *(self as *mut Self) }.data);

        Temp::<[E], E, _> {
            len: length::value::or_len(length::value::len(len)),
            data,
            scratch_space: scratch_space.map(Err)
        }
    }

    pub fn recurse<'b, M>(&'b mut self, mut recurse: impl FnMut(Temp<'b, [E], E>), m: M)
    where
        for<'c> <&'c mut B as IntoIterator>::Item: BorrowMut<E>,
        E: Zero + 'static,
        M: LengthValue
    {
        let len = self.data_length();
        let n = length::value::div(len, length::value::max(m, [(); 1]));
        let r = length::value::rem(len, length::value::max(m, [(); 1]));
        
        let mut temp = self.swap_temp();

        let (mut data, scratch_space) = temp.data_with_scratch_space(len);
        let mut iter = data.bulk_mut()
            .zip(scratch_space)
            .step_by(n)
            .into_iter();
        
        for (temp, bulk) in iter.by_ref()
            .take(length::value::len(m))
        {
            recurse(Temp::<[E], E> {
                len: length::value::or_len(length::value::len(n)),
                data: unsafe { core::slice::from_raw_parts_mut(temp, length::value::len(n)) },
                scratch_space: Some(Err(unsafe { core::slice::from_raw_parts_mut(bulk, length::value::len(n)) }))
            })
        }
        if length::value::gt(r, [(); 0]) && let Some((temp, bulk)) = iter.next()
        {
            recurse(Temp::<[E], E> {
                len: length::value::or_len(length::value::len(r)),
                data: unsafe { core::slice::from_raw_parts_mut(temp, length::value::len(r)) },
                scratch_space: Some(Err(unsafe { core::slice::from_raw_parts_mut(bulk, length::value::len(r)) }))
            })
        }
    }
}
impl<'a, B, E, L> Temp<'a, B, E, L>
where
    for<'b> &'b mut B: IntoBulk,
    B: ?Sized,
    E: Copy,
    L: LengthValue
{
    pub fn new(data: &'a mut B) -> Self
    {
        let len = data.bulk_mut().len();
        Self {
            len: length::value::or_len(len),
            data,
            scratch_space: None
        }
    }

    pub fn data_length<'b>(&'b self) -> length::Value<<<&'a mut B as IntoBulk>::IntoBulk as Bulk>::Length>
    {
        self.len
    }

    pub fn data<'b>(&'b mut self) -> TempData<'b, B, length::Value<<<&'a mut B as IntoBulk>::IntoBulk as Bulk>::Length>>
    {
        TempData::<B, _> { len: self.len, data: self.data }
    }

    pub fn scratch_space<'b>(&'b mut self, scratch_len: L) -> &'b mut [E]
    where
        E: Zero,
        'a: 'b
    {
        TempSpec::<E, L>::scratch_space(&mut *self.data, &mut self.scratch_space, self.len, scratch_len)
    }

    pub fn data_with_scratch_space<'b>(&'b mut self, scratch_len: L) -> (TempData<'b, B, length::Value<<<&'a mut B as IntoBulk>::IntoBulk as Bulk>::Length>>, &'b mut [E])
    where
        E: Zero,
        'a: 'b
    {
        let scratch_space = unsafe {
            (&mut *(self as *mut Self)).scratch_space(scratch_len)
        };
        let data = unsafe {
            (&mut *(self as *mut Self)).data()
        };
        (data, scratch_space)
    }

    pub fn by_ref<'b, LL>(&'b mut self) -> Temp<'b, B, E, LL>
    where
        LL: LengthValue
    {
        Temp::<B, E, LL> {
            len: length::value::or_len(length::value::len(self.len)),
            data: self.data,
            scratch_space: match &mut self.scratch_space
            {
                Some(scratch_space) => {
                    let slice = match scratch_space
                    {
                        Ok(buffer) => buffer.borrow_mut(),
                        Err(slice) => slice
                    };

                    Some(Err(slice))
                },
                None => None,
            }
        }
    }

    pub fn convert<'b, EE, LL>(&'b mut self) -> Temp<'b, B, EE, LL>
    where
        EE: Copy + Zero,
        LL: LengthValue
    {
        trait Preserve<E>: Sized
        {
            fn preserve(slice: &mut [E]) -> Option<&mut [Self]>;
        }
        impl<T, E> Preserve<E> for T
        {
            default fn preserve(slice: &mut [E]) -> Option<&mut [Self]>
            {
                trait _Preserve<E>: Sized
                {
                    fn _preserve(slice: &mut [E]) -> Option<&mut [Self]>;
                }
                impl<T, E> _Preserve<E> for T
                {
                    default fn _preserve(slice: &mut [E]) -> Option<&mut [Self]>
                    {
                        None
                    }
                }
                impl<T> _Preserve<T> for T
                {
                    fn _preserve(slice: &mut [T]) -> Option<&mut [Self]>
                    {
                        Some(slice)
                    }
                }
                _Preserve::_preserve(slice)
            }
        }
        impl<T, E> Preserve<E> for T
        where
            T: Pod,
            E: Pod
        {
            fn preserve(slice: &mut [E]) -> Option<&mut [Self]>
            {
                let len = slice.len();
                let m = core::mem::size_of::<E>()/core::mem::size_of::<T>();
                let slice = unsafe {
                    core::slice::from_raw_parts_mut(slice.as_mut_ptr().cast(), len/m)
                };
                Some(slice)
            }
        }

        Temp {
            len: length::value::or_len(length::value::len(self.len)),
            data: self.data,
            scratch_space: match &mut self.scratch_space
            {
                Some(scratch_space) => {
                    let slice = match scratch_space
                    {
                        Ok(buffer) => buffer.borrow_mut(),
                        Err(slice) => slice
                    };

                    Preserve::preserve(slice).map(Err)
                },
                None => None,
            }
        }
    }
}
impl<'a, B, E, L> Drop for Temp<'a, B, E, L>
where
    for<'b> &'b mut B: IntoBulk,
    B: ?Sized,
    E: Copy,
    L: LengthValue
{
    fn drop(&mut self)
    {
        TempSpec::<E, L>::return_data(self.data, self.len);
    }
}

trait TempSpec<E, L>
where
    for<'b> &'b mut Self: IntoBulk,
    E: Copy,
    L: LengthValue
{
    fn scratch_space<'a, 'b, N>(data: &'a mut Self, scratch_space: &'a mut Option<Result<<L as ScratchLength<E>>::ScratchSpace, &'b mut [E]>>, len: N, scratch_len: L)
        -> &'a mut [E]
    where
        E: Copy + Zero + 'a,
        N: LengthValue;

    fn return_data<N>(data: &mut Self, len: N)
    where
        N: LengthValue
    {

    }
}
impl<E, L, B> TempSpec<E, L> for B
where
    for<'b> &'b mut B: IntoBulk,
    B: ?Sized,
    E: Copy,
    L: LengthValue
{
    default fn scratch_space<'a, 'b, N>(data: &'a mut Self, scratch_space: &'a mut Option<Result<<L as ScratchLength<E>>::ScratchSpace, &'b mut [E]>>, len: N, scratch_len: L)
        -> &'a mut [E]
    where
        E: Copy + Zero + 'a,
        N: LengthValue
    {
        let temp = scratch_space.get_or_insert_with(|| Ok(ScratchLength::scratch_space(scratch_len, Zero::zero())));
        ScratchLength::resize_scratch_space(temp, scratch_len, Zero::zero())
    }

    default fn return_data<N>(data: &mut Self, len: N)
    where
        N: LengthValue
    {
        
    }
}
impl<E, T, A> TempSpec<E, usize> for Vec<T, A>
where
    E: Pod,
    T: Pod,
    A: Allocator
{
    fn scratch_space<'a, 'b, N>(data: &'a mut Self, scratch_space: &'a mut Option<Result<<usize as ScratchLength<E>>::ScratchSpace, &'b mut [E]>>, len: N, scratch_len: usize)
        -> &'a mut [E]
    where
        E: Copy + Zero + 'a,
        N: LengthValue
    {
        {
            let scratch_len = length::value::len(scratch_len);
            if scratch_space.as_ref().is_none_or(|scratch_space| match scratch_space
            {
                Ok(_buf) => false,
                Err(slice) => slice.len() < scratch_len
            })
            {
                let len = length::value::len(len);
                let m = core::mem::size_of::<E>().div_ceil(core::mem::size_of::<T>());
                let old_len = (data.len() - len)/m;
                data.resize(len + scratch_len*m, T::zeroed());
                let new_len = (data.len() - len)/m;

                unsafe {
                    let slice = core::slice::from_raw_parts_mut((&mut data[len] as *mut T).cast::<E>(), scratch_len);
                    for ptr in slice[old_len..new_len].iter_mut()
                    {
                        core::ptr::write(ptr, Zero::zero())
                    }
                    return slice
                }
            }
        }

        let temp = scratch_space.get_or_insert_with(|| Ok(ScratchLength::scratch_space(scratch_len, Zero::zero())));
        ScratchLength::resize_scratch_space(temp, scratch_len, Zero::zero())
    }

    fn return_data<N>(data: &mut Self, len: N)
    where
        N: LengthValue
    {
        let len = length::value::len(len);
        if data.len() > len
        {
            let m = core::mem::size_of::<E>().div_ceil(core::mem::size_of::<T>());
            let scratch_len = (data.len() - len)/m;
            unsafe {
                let slice = core::slice::from_raw_parts_mut((&mut data[len] as *mut T).cast::<E>(), scratch_len);
                core::ptr::drop_in_place(slice);
            }
            data.truncate(len);
        }
    }
}

use core::{borrow::{Borrow, BorrowMut}, ptr::Thin};
use std::alloc::Allocator;

use array_trait::{AsSlice, length::{self, Length, LengthValue}};
use bulks::{AsBulk, Bulk, IntoBulk};
use bytemuck::{AnyBitPattern, NoUninit, Pod};
use num_complex::ComplexFloat;
use num_traits::{Float, FloatConst, Inv, Zero};

pub mod asm
{
    use num_complex::Complex;

use crate::{Dft, SpectrumScaling, scaling::Summed};

    #[unsafe(no_mangle)]
    pub fn asm_dft(a: &mut [Complex<f64>; 2])
    {
        a.dft::<Summed>();
    }
}

#[cfg(test)]
mod tests
{
    use num_complex::ComplexFloat;

    pub(crate) fn approx_eq<T>(lhs: &[T], rhs: &[T], diff: T::Real) -> bool
    where
        T: ComplexFloat
    {
        if lhs.len() != rhs.len()
        {
            return false
        }
        lhs.iter()
            .zip(rhs)
            .all(|(a, b)| (*a - *b).abs() <= diff)
    }

    #[test]
    fn it_works()
    {
        
    }
}