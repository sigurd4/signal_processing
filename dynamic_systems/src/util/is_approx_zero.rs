use num_traits::{Float, Zero};
use num_complex::ComplexFloat;

pub(crate) trait IsApproximateZero: Zero
{
    fn is_approximate_zero(&self) -> bool;
}
impl<T> IsApproximateZero for T
where
    T: Zero
{
    default fn is_approximate_zero(&self) -> bool
    {
        self.is_zero()
    }
}
impl<T> IsApproximateZero for T
where
    T: ComplexFloat
{
    fn is_approximate_zero(&self) -> bool
    {
        self.is_zero() || self.abs() < <T::Real as Float>::epsilon()
    }
}