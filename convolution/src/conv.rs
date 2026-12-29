use std::{borrow::Borrow, ops::Mul};

use bulks::{AsBulk, Bulk, BulkLength, DoubleEndedBulk, IntoBulk, Nearest};
use fourier_transforms::{Dft, scaling::Summed};
use num_complex::{Complex, ComplexFloat};
use num_traits::{Float, FloatConst, Zero};

use crate::{ConvMethod, method, util::TruncateIm};

pub trait Conv<Rhs = Self>: IntoBulk<Item: Mul<Rhs::Item, Output: Zero>>
where
    Rhs: IntoBulk
{
    fn conv<M>(self, rhs: Rhs) -> M::Conv<Self::IntoBulk, Rhs::IntoBulk>
    where
        M: ConvMethod<Self::Item, Rhs::Item>;
}
impl<Lhs, Rhs> Conv<Rhs> for Lhs
where
    Lhs: IntoBulk<Item: Mul<Rhs::Item, Output: Zero>>,
    Rhs: IntoBulk
{
    fn conv<M>(self, rhs: Rhs) -> M::Conv<Self::IntoBulk, <Rhs as IntoBulk>::IntoBulk>
    where
        M: ConvMethod<Self::Item, <Rhs>::Item>
    {
        M::conv(self.into_bulk(), rhs.into_bulk())
    }
}

#[cfg(test)]
mod test
{
    use bulks::{Bulk, IntoBulk};

    use crate::{Conv, method};

    #[test]
    fn test_conv_direct()
    {
        let a = [1, 2, 3];
        let b = [1, 0, 0, 1, -1];

        let c = a.conv::<method::Direct>(b).collect::<[_; _], _>();

        println!("{c:?}");
        assert_eq!(c, [1, 2, 3, 1, 1, 1, -3])
    }

    #[test]
    fn test_conv_dft()
    {
        let a = [1, 2, 3].map(|x| x as f64);
        let b = [1, 0, 0, 1, -1].map(|x| x as f64);

        let c = a.conv::<method::Dft>(b).collect::<[_; _], _>();
        let c_direct = a.conv::<method::Direct>(b).collect::<[_; _], _>();
        let error = c.into_bulk().zip(c_direct).map(|(a, b)| (a - b).abs()).reduce(f64::max).unwrap_or(0.0);

        println!("{c:?}");
        assert!(error < 1e-7)
    }
}
