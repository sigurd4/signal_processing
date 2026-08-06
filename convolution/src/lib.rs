#![feature(impl_trait_in_assoc_type)]
#![feature(unboxed_closures)]
#![feature(fn_traits)]
#![feature(specialization)]

moddef::moddef!(
    flat(pub) mod {
        deconv,
        deconv_direct,
        conv,
        conv_direct
    }
);
