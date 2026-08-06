use core::ops::{Add, AddAssign, Div, DivAssign, Mul, MulAssign, Sub, SubAssign};

use num_complex::{Complex, ComplexFloat};

use crate::util::{IntoComplex, TruncateIm};

pub trait RealMul: ComplexFloat
{
    fn _real_mul(self, real: Self::Real) -> Self;
}
impl<C> RealMul for C
where
    C: ComplexFloat
{
    default fn _real_mul(self, real: Self::Real) -> Self
    {
        self*TruncateIm::from_real(real)
    }
}
impl<C> RealMul for C
where
    C: ComplexFloat + Mul<C::Real, Output = Self>
{
    fn _real_mul(self, real: Self::Real) -> Self
    {
        self*real
    }
}

pub trait ComplexMul: ComplexFloat
{
    fn _complex_mul(self, complex: Complex<Self::Real>) -> Complex<Self::Real>;
}
impl<C> ComplexMul for C
where
    C: ComplexFloat
{
    default fn _complex_mul(self, complex: Complex<Self::Real>) -> Complex<Self::Real>
    {
        self.into_complex()*complex
    }
}
impl<C> ComplexMul for C
where
    C: ComplexFloat,
    Complex<C::Real>: Mul<C, Output = Complex<C::Real>>
{
    fn _complex_mul(self, complex: Complex<Self::Real>) -> Complex<Self::Real>
    {
        complex*self
    }
}

pub trait RealDiv: ComplexFloat
{
    fn _real_div(self, real: Self::Real) -> Self;
}
impl<C> RealDiv for C
where
    C: ComplexFloat
{
    default fn _real_div(self, real: Self::Real) -> Self
    {
        self/TruncateIm::from_real(real)
    }
}
impl<C> RealDiv for C
where
    C: ComplexFloat + Div<C::Real, Output = Self>
{
    fn _real_div(self, real: Self::Real) -> Self
    {
        self/real
    }
}

pub const trait AddAssignSpec<Rhs>: ~const Add<Rhs, Output = Self> + Copy
{
    fn _add_assign(&mut self, rhs: Rhs);
}
const impl<T, Rhs> AddAssignSpec<Rhs> for T
where
    T: ~const Add<Rhs, Output = Self> + Copy
{
    default fn _add_assign(&mut self, rhs: Rhs)
    {
        *self = *self + rhs
    }
}
const impl<T, Rhs> AddAssignSpec<Rhs> for T
where
    T: ~const Add<Rhs, Output = Self> + Copy + ~const AddAssign<Rhs>
{
    fn _add_assign(&mut self, rhs: Rhs)
    {
        *self += rhs
    }
}

pub const trait SubAssignSpec<Rhs>: ~const Sub<Rhs, Output = Self> + Copy
{
    fn _sub_assign(&mut self, rhs: Rhs);
}
const impl<T, Rhs> SubAssignSpec<Rhs> for T
where
    T: ~const Sub<Rhs, Output = Self> + Copy
{
    default fn _sub_assign(&mut self, rhs: Rhs)
    {
        *self = *self - rhs
    }
}
const impl<T, Rhs> SubAssignSpec<Rhs> for T
where
    T: ~const Sub<Rhs, Output = Self> + Copy + ~const SubAssign<Rhs>
{
    fn _sub_assign(&mut self, rhs: Rhs)
    {
        *self -= rhs
    }
}

pub const trait MulAssignSpec<Rhs>: ~const Mul<Rhs, Output = Self> + Copy
{
    fn _mul_assign(&mut self, rhs: Rhs);
}
const impl<T, Rhs> MulAssignSpec<Rhs> for T
where
    T: ~const Mul<Rhs, Output = Self> + Copy
{
    default fn _mul_assign(&mut self, rhs: Rhs)
    {
        *self = *self * rhs
    }
}
const impl<T, Rhs> MulAssignSpec<Rhs> for T
where
    T: ~const Mul<Rhs, Output = Self> + Copy + ~const MulAssign<Rhs>
{
    fn _mul_assign(&mut self, rhs: Rhs)
    {
        *self *= rhs
    }
}

pub const trait DivAssignSpec<Rhs = Self>: ~const Div<Rhs, Output = Self> + Copy
{
    fn _div_assign(&mut self, rhs: Rhs);
}
const impl<T, Rhs> DivAssignSpec<Rhs> for T
where
    T: ~const Div<Rhs, Output = Self> + Copy
{
    default fn _div_assign(&mut self, rhs: Rhs)
    {
        *self = *self / rhs
    }
}
const impl<T, Rhs> DivAssignSpec<Rhs> for T
where
    T: ~const Div<Rhs, Output = Self> + Copy + ~const DivAssign<Rhs>
{
    fn _div_assign(&mut self, rhs: Rhs)
    {
        *self /= rhs
    }
}