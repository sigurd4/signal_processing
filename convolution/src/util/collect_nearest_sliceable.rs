use std::borrow::Borrow;

use array_trait::same::Same;
use bulks::{Bulk, BulkLength, IntoBulk, Nearest};

pub(crate) trait CollectNearestSliceable: Bulk
{
    type Output: IntoBulk<Item = Self::Item> + Borrow<[Self::Item]>;

    fn collect_nearest_sliceable(self) -> Self::Output;
}
impl<B> CollectNearestSliceable for B
where
    B: Bulk
{
    default type Output = Vec<B::Item>;

    default fn collect_nearest_sliceable(self) -> Self::Output
    {
        self.collect::<Vec<B::Item>, _>().same().ok().unwrap()
    }
}
impl<B> CollectNearestSliceable for B
where
    B: Bulk,
    BulkLength<B>: Nearest,
    <BulkLength<B> as Nearest>::Nearest<B::Item>: IntoIterator<IntoIter: ExactSizeIterator>
{
    type Output = <BulkLength<B> as Nearest>::Nearest<B::Item>;

    fn collect_nearest_sliceable(self) -> Self::Output
    {
        self.collect_nearest().into()
    }
}
