use core::ops::{Mul, Neg, Sub, SubAssign};

use bulks::Nearest;
use num_traits::Zero;

use crate::{ConvolveLength, OverlayLength, Polynomial, Tf, domain::SpectralDomain};

impl<T1, T2, T3, B1, B2, A1, A2, D> Sub<Tf<T2, B2, A2, D>> for Tf<T1, B1, A1, D>
where
    B1: Nearest + ?Sized,
    B2: Nearest + ?Sized,
    A1: Nearest<Nearest<T1>: Clone> + ?Sized,
    A2: Nearest<Nearest<T2>: Clone> + ?Sized,
    T1: Mul<T2, Output = T3> + Copy,
    T2: Copy,
    T3: Zero + Sub<Output = T3> + Neg<Output = T3>,
    D: SpectralDomain,
{
    type Output = Tf<T3, OverlayLength<ConvolveLength<B1, A2>, ConvolveLength<A1, B2>>, ConvolveLength<A1, A2>, D>;

    fn sub(self, rhs: Tf<T2, B2, A2, D>) -> Self::Output
    {
        let mut product = Tf {
            numer: self.numer*rhs.denom.clone() - self.denom.clone()*rhs.numer,
            denom: self.denom*rhs.denom
        };
        product.simplify();
        product
    }
}
impl<T1, T2, B2, A2, D> SubAssign<Tf<T2, B2, A2, D>> for Tf<T1, [()], [()], D>
where
    B2: Nearest + ?Sized,
    A2: Nearest + ?Sized,
    T1: Mul<T2, Output = T1> + Copy + Zero,
    T2: Copy,
    Polynomial<T2, A2, D>: Clone,
    Polynomial<T1, [()], D>: SubAssign<Polynomial<T1, ConvolveLength<[()], B2>, D>>,
    D: SpectralDomain,
{
    fn sub_assign(&mut self, rhs: Tf<T2, B2, A2, D>)
    {
        self.numer *= rhs.denom.clone();
        self.numer -= self.denom.clone()*rhs.numer;
        self.denom *= rhs.denom;
        self.simplify();
    }
}