#![feature(impl_trait_in_assoc_type)]
#![feature(unboxed_closures)]
#![feature(fn_traits)]
#![feature(specialization)]
#![feature(generic_const_exprs)]

moddef::moddef!(
    mod {
        util
    },
    flat(pub) mod {
        deconv,
        conv
    }
);

pub trait ConvMethod
{

}

impl ConvMethod for method::Direct
{

}
#[cfg(feature = "fourier")]
impl ConvMethod for method::Dft
{

}

pub mod method
{
    pub enum Direct {}

    #[cfg(feature = "fourier")]
    pub enum Dft {}
}
