#![feature(const_trait_impl)]
#![feature(try_trait_v2)]
#![feature(try_trait_v2_residual)]
#![feature(const_try)]
#![feature(const_try_residual)]
#![feature(const_destruct)]
#![feature(decl_macro)]
#![feature(allocator_api)]
#![feature(specialization)]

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
    }
);

pub mod domain
{
    pub trait SpectrumDomain
    {

    }
    pub enum Z {}
    impl SpectrumDomain for Z
    {
        
    }
    pub enum S {}
    impl SpectrumDomain for S
    {
        
    }
}

pub enum IrType
{
    FIR,
    IIR
}