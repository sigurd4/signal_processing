#![feature(const_trait_impl)]
#![feature(try_trait_v2)]
#![feature(try_trait_v2_residual)]
#![feature(const_try)]
#![feature(const_try_residual)]
#![feature(const_destruct)]
#![feature(mem_copy_fn)]
#![feature(unwrap_infallible)]
#![feature(decl_macro)]
#![feature(const_ops)]
#![feature(const_clone)]
#![feature(iter_order_by)]
#![feature(allocator_api)]
#![feature(formatting_options)]
#![feature(specialization)]
#![feature(generic_const_exprs)]

moddef::moddef!(
    flat(pub) mod {
        //ar,
        //rpk,
        //rtf,
        //sos,
        //ss,
        tf,
        polynomial
        //zpk
    },
    mod {
        util
    }
);

pub mod domain
{
    pub trait SpectralDomain
    {

    }
    pub enum Z {}
    impl SpectralDomain for Z
    {
        
    }
    pub enum S {}
    impl SpectralDomain for S
    {
        
    }

    #[allow(unused)]
    pub(crate) macro s {
        (s) => {crate::domain::S},
        (z) => {crate::domain::Z},
    }
}

mod private
{
    use array_trait::length;
    use bulks::Nearest;

    pub trait ConvolveLength<L>: Nearest
    where
        L: Nearest + ?Sized
    {
        type Output: Nearest + ?Sized;
    }
    impl<L, R> ConvolveLength<R> for L
    where
        L: Nearest + ?Sized,
        R: Nearest + ?Sized
    {
        default type Output = [()];
    }
    impl<L, R> ConvolveLength<R> for L
    where
        L: Nearest + ?Sized,
        R: Nearest + ?Sized,
        length::SaturatingSub<length::Add<L, R>, [(); 1]>: Nearest
    {
        type Output = length::SaturatingSub<length::Add<L, R>, [(); 1]>;
    }

    pub trait OverlayLength<L>: Nearest
    where
        L: Nearest + ?Sized
    {
        type Output: Nearest + ?Sized;
    }
    impl<L, R> OverlayLength<R> for L
    where
        L: Nearest + ?Sized,
        R: Nearest + ?Sized
    {
        default type Output = [()];
    }
    impl<L, R> OverlayLength<R> for L
    where
        L: Nearest + ?Sized,
        R: Nearest + ?Sized,
        length::Max<L, R>: Nearest
    {
        type Output = length::Max<L, R>;
    }
}

pub type ConvolveLength<L, R> = <L as private::ConvolveLength<R>>::Output;
pub type OverlayLength<L, R> = <L as private::OverlayLength<R>>::Output;