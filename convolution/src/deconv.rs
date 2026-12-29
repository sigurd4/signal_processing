use std::{borrow::Borrow, ops::Mul};

use bulks::{AsBulk, Bulk, BulkLength, DoubleEndedBulk, IntoBulk, Nearest};
use fourier_transforms::{Dft, scaling::Summed};
use num_complex::{Complex, ComplexFloat};
use num_traits::{Float, FloatConst, Zero};

use crate::{ConvMethod, method, util::TruncateIm};

pub trait Deconv<Rhs = Self>: IntoBulk<Item: Mul<Rhs::Item, Output: Zero>>
where
    Rhs: IntoBulk
{
    fn deconv<M>(self, rhs: Rhs) -> Option<(M::Deconv<Self::IntoBulk, Rhs::IntoBulk>, M::DeconvRem<Self::IntoBulk, Rhs::IntoBulk>)>
    where
        M: ConvMethod<Self::Item, Rhs::Item>;
}
impl<Lhs, Rhs> Deconv<Rhs> for Lhs
where
    Lhs: IntoBulk<Item: Mul<Rhs::Item, Output: Zero>>,
    Rhs: IntoBulk
{
    fn deconv<M>(self, rhs: Rhs) -> Option<(M::Deconv<Self::IntoBulk, Rhs::IntoBulk>, M::DeconvRem<Self::IntoBulk, Rhs::IntoBulk>)>
    where
        M: ConvMethod<Self::Item, <Rhs>::Item>
    {
        M::deconv(self.into_bulk(), rhs.into_bulk())
    }
}

#[cfg(test)]
mod test
{
    use bulks::{Bulk, IntoBulk};

    use crate::{Deconv, method};

    #[test]
    fn test_deconv_direct()
    {
        let a = [1, 2, 3, 1, 1, 1, -3];
        let b = [1, 2, 3];

        let (c, _) = a.deconv::<method::Direct>(b).unwrap();
        let c = c.collect();

        println!("{c:?}");
        assert_eq!(c, [1, 0, 0, 1, -1])
    }

    #[test]
    fn test_deconv_dft()
    {
        let a = [1, 2, 3, 1, 1, 1, -3].map(|x| x as f64);
        let b = [1, 2, 3].map(|x| x as f64);

        let (c, d) = a.deconv::<method::Dft>(b).unwrap();
        let (c, d) = (c.collect::<[_; _], _>(), d.collect::<[_; _], _>());
        let (c_direct, d_direct) = a.deconv::<method::Direct>(b).unwrap();
        let (c_direct, d_direct) = (c_direct.collect::<[_; _], _>(), d_direct.collect::<[_; _], _>());
        let c_error = c.into_bulk().zip(c_direct).map(|(a, b)| (a - b).abs()).reduce(f64::max).unwrap_or(0.0);
        let d_error = d.into_bulk().zip(d_direct).map(|(a, b)| (a - b).abs()).reduce(f64::max).unwrap_or(0.0);

        println!("{c:?}");
        assert!(c_error < 1e-7);
        assert!(d_error < 1e-7)
    }
}
