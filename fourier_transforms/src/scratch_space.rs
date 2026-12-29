use core::borrow::BorrowMut;

use array_trait::{
    length::{self, LengthValue},
    same::Same
};
use bulks::{AsBulkMut, IntoBulk};

pub(crate) const trait ScratchLength<T = <Self as IntoIterator>::Item>: LengthValue
where
    T: Copy
{
    type ScratchSpace: [const] BorrowMut<[T]> + Sized + IntoBulk<Item = T> + for<'a> AsBulkMut<'a, Elem = T>;

    fn resize_scratch_space<'a>(scratch_space: &'a mut Result<Self::ScratchSpace, &mut [T]>, len: Self, fill: T) -> &'a mut [T];
    fn scratch_space(len: Self, fill: T) -> Self::ScratchSpace;
}
impl<I, T> ScratchLength<T> for I
where
    I: LengthValue,
    T: Copy + 'static
{
    default type ScratchSpace = Vec<T>;

    default fn resize_scratch_space<'a>(scratch_space: &'a mut Result<Self::ScratchSpace, &mut [T]>, len: Self, fill: T) -> &'a mut [T]
    {
        ResizeSpec::resize_spec(scratch_space, length::value::len(len), fill)
    }

    default fn scratch_space(len: Self, fill: T) -> Self::ScratchSpace
    {
        vec![fill; length::value::len(len)].same().ok().unwrap()
    }
}
const impl<T, const N: usize> ScratchLength<T> for [(); N]
where
    T: Copy + 'static
{
    type ScratchSpace = [T; N];

    fn resize_scratch_space<'a>(scratch_space: &'a mut Result<Self::ScratchSpace, &mut [T]>, len: Self, fill: T) -> &'a mut [T]
    {
        ResizeSpec::resize_spec(scratch_space, length::value::len(len), fill)
    }

    fn scratch_space(_len: Self, fill: T) -> Self::ScratchSpace
    {
        [fill; _]
    }
}

const trait ResizeSpec<T>: BorrowMut<[T]> + Sized
where
    T: Copy
{
    fn resize_spec<'a>(scratch_space: &'a mut Result<Self, &mut [T]>, len: usize, fill: T) -> &'a mut [T];
}
impl<S, T> ResizeSpec<T> for S
where
    S: BorrowMut<[T]>,
    T: Copy
{
    default fn resize_spec<'a, 'b>(scratch_space: &'a mut Result<Self, &'b mut [T]>, len: usize, _fill: T) -> &'a mut [T]
    {
        match scratch_space
        {
            Ok(buf) => &mut buf.borrow_mut()[..len],
            Err(slice) => &mut slice[..len]
        }
    }
}
impl<T> ResizeSpec<T> for Vec<T>
where
    T: Copy
{
    fn resize_spec<'a>(scratch_space: &'a mut Result<Self, &mut [T]>, len: usize, fill: T) -> &'a mut [T]
    {
        if match scratch_space
        {
            Ok(vec) =>
            {
                if vec.len() < len
                {
                    vec.resize(len, fill);
                }
                false
            }
            Err(slice) => slice.len() < len
        }
        {
            *scratch_space = Ok(vec![fill; len]);
        }
        match scratch_space
        {
            Ok(buf) => &mut buf[..len],
            Err(slice) => &mut slice[..len]
        }
    }
}
const impl<T, const N: usize> ResizeSpec<T> for [T; N]
where
    T: Copy
{
    fn resize_spec<'a>(scratch_space: &'a mut Result<Self, &mut [T]>, len: usize, fill: T) -> &'a mut [T]
    {
        if match scratch_space
        {
            Ok(_) => false,
            Err(slice) => slice.len() < len && slice.len() < N
        }
        {
            *scratch_space = Ok([fill; N]);
        }
        match scratch_space
        {
            Ok(buf) => &mut buf[..len],
            Err(slice) => &mut slice[..len]
        }
    }
}
