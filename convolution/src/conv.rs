use bulks::IntoBulk;

pub trait Conv<Rhs>
where
    Rhs: ?Sized
{
    type Output: Bulk;

    fn conv(self, rhs: Rhs) -> Self::Output;
}

impl<Lhs, Rhs> Conv<Rhs> for Lhs
where
    Lhs: IntoBulk,
    Rhs: IntoBulk
{
    type Output = bulks::vec::IntoBulk<T>

    fn conv(self, rhs: Rhs) -> Self::Output
    {
        
    }
}
