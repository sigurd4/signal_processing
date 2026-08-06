use bulks::Nearest;
use num_traits::Euclid;

use crate::{Polynomial, domain::SpectralDomain};

impl<T, B, D> Polynomial<T, B, D>
where
    B: Nearest + ?Sized,
    D: SpectralDomain
{
    fn div_euclid(self, v: Self) -> Self
    {
        let (q, _) = self.div_rem_euclid(v);
        q
    }

    fn rem_euclid(self, v: Self) -> Self
    {
        let (_, r) = self.div_rem_euclid(v);
        r
    }

    fn div_rem_euclid(self, v: Self) -> (Self, Self)
    {
        
    }
}

impl<T, B, D> Euclid for Polynomial<T, B, D>
where
    B: Nearest + ?Sized,
    D: SpectralDomain
{
    fn div_euclid(&self, v: &Self) -> Self
    {
        let (q, _) = self.clone().div_rem_euclid(v.clone());
        q
    }

    fn rem_euclid(&self, v: &Self) -> Self
    {
        let (_, r) = self.clone().div_rem_euclid(v.clone());
        r
    }

    fn div_rem_euclid(&self, v: &Self) -> (Self, Self)
    {
        self.clone().div_rem_euclid(v.clone())
    }
}