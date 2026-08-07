use bulks::IntoBulk;
use num_complex::ComplexFloat;
use num_traits::{Float, FloatConst};

use crate::{Permute, SpectrumScaling};

pub trait DwtInplace: Permute
{
    type ItemReal: Float + FloatConst;

    fn dwt_inplace<S>(&mut self, wavelet: impl IntoBulk<Item: ComplexFloat<Real = Self::ItemReal>>)
    where
        S: SpectrumScaling;
    fn idwt_inplace<S>(&mut self, wavelet: impl IntoBulk<Item: ComplexFloat<Real = Self::ItemReal>>)
    where
        S: SpectrumScaling;
}
