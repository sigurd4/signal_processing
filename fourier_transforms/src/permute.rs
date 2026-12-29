use core::marker::Destruct;

use array_trait::{length::{self, LengthValue}};
use bulks::{AsBulk, AsBulkMut, Bulk, BulkLength, IntoBulk};

use crate::util;

pub const trait Permute: for<'a> AsBulkMut<'a>
{
    /// Performs the digit-reverse permutation with any radix. Length must be a power of the radix.
    /// 
    /// # Example
    /// 
    /// ```rust
    /// use fourier_transforms::Permute;
    /// 
    /// let mut arr = [0b000, 0b001, 0b010, 0b011, 0b100, 0b101, 0b110, 0b111];
    /// 
    /// arr.digit_rev_permutation(2);
    /// 
    /// assert_eq!(arr, [0b000, 0b100, 0b010, 0b110, 0b001, 0b101, 0b011, 0b111])
    /// ```
    fn digit_rev_permutation<R>(&mut self, radix: R)
    where
        R: LengthValue;

    /// Performs the bit-reverse permutation. Length must be a power of 2.
    /// 
    /// # Example
    /// 
    /// ```rust
    /// # #![feature(generic_const_exprs)]
    /// use fourier_transforms::Permute;
    /// 
    /// let mut arr = [0b000, 0b001, 0b010, 0b011, 0b100, 0b101, 0b110, 0b111];
    /// 
    /// arr.bit_rev_permutation();
    /// 
    /// assert_eq!(arr, [0b000, 0b100, 0b010, 0b110, 0b001, 0b101, 0b011, 0b111])
    /// ```
    fn bit_rev_permutation(&mut self)
    {
        self.digit_rev_permutation([(); 2])
    }

    /// Performs the grey code permutation. Length must be a power of 2.
    /// 
    /// # Example
    /// 
    /// ```rust
    /// use fourier_transforms::Permute;
    /// 
    /// let mut arr = [0b000, 0b001, 0b010, 0b011, 0b100, 0b101, 0b110, 0b111];
    /// 
    /// arr.as_mut_slice().grey_code_permutation();
    /// 
    /// assert_eq!(arr, [0b000, 0b001, 0b011, 0b010, 0b110, 0b111, 0b101, 0b100])
    /// ```
    fn grey_code_permutation(&mut self);
}

const impl<B, T> Permute for B
where
    B: for<'a> ~const AsBulkMut<'a, Elem = T, AsBulkMut: ~const Bulk + ~const Destruct> + ?Sized
{
    fn digit_rev_permutation<R>(&mut self, radix: R)
    where
        R: LengthValue
    {
        let bulk = self.bulk_mut();
        let len = length::value::or_len::<length::Value<BulkLength<B::AsBulkMut>>>(bulk.len());
        core::mem::drop(bulk);

        if length::value::le(len, radix)
        {
            return;
        }
        assert!(util::is_power_of(len, radix), "Length must be a power of radix.");
        assert!(length::value::ne(radix, [(); 0]), "Radix must be nonzero!");

        let j0 = length::value::div(len, length::value::max(radix, [(); 1]));
        let rm1 = length::value::saturating_sub(radix, 1);
        let mut i = 1;
        let mut j = length::value::len(j0);
        while length::value::lt(i, length::value::saturating_sub(len, 1))
        {
            if i < j
            {
                self.bulk_mut().swap::<T>(i, j);
            }
            let mut k = length::value::len(j0);
            let mut kk = length::value::len(length::value::mul(j0, rm1));
            while kk <= j
            {
                j -= kk;
                k /= length::value::len(radix);
                kk = k*length::value::len(rm1);
            }
            j += k;
            i += 1;
        }
    }
 
    fn grey_code_permutation(&mut self)
    {
        let bulk = self.bulk_mut();
        let len = length::value::or_len::<length::Value<BulkLength<B::AsBulkMut>>>(bulk.len());
        core::mem::drop(bulk);

        if length::value::le(len, [(); 2])
        {
            return;
        }
        assert!(length::value::len(len).is_power_of_two(), "Length must be a power of two.");

        let mut i = 2;
        while length::value::lt(i, len)
        {
            let mut j = i ^ (i >> 1);
            while j < i
            {
                j = j ^ (j >> 1);
            }
            if j != i
            {
                self.bulk_mut()
                    .swap::<T>(i, j);
            }
            i += 1;
        }
    }

}

#[cfg(test)]
mod test
{
    use super::Permute;

    #[test]
    fn it_works()
    {
        let mut a = [0u8, 1, 2, 3, 4, 5, 6, 7];

        a.bit_rev_permutation();
        for x in a
        {
            print!("{x:03b} ")
        }
    }
}
