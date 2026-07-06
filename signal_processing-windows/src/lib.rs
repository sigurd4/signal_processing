#![feature(impl_trait_in_assoc_type)]
#![feature(const_trait_impl)]
#![feature(unboxed_closures)]
#![feature(generic_const_exprs)]

moddef::moddef!(
    flat(pub) mod {
        barthann,
        blackman_harris,
        blackman_nuttall,
        blackman,
        bohman,
        boxcar,
        confined_gaussian,
        confined_normal,
        dolph_chebyshev,
        flat_top,
        gaussian,
        hamming,
        hann,
        kaiser,
        normal,
        nuttall,
        parzen,
        planck_taper,
        power_of_sine,
        sine,
        triangular,
        tukey,
        ultraspherical,
        welch
    },
    pub(crate) mod {
        util
    }
);

#[cfg(test)]
mod tests
{
    use core::f64::consts::PI;

    use bulks::*;
    use linspace::Linspace;
    use num_complex::Complex;
    use num_traits::Zero;
    use signal_processing_fourier::{Dft, scaling::Summed};
    use signal_processing_window_trait::{Shape, Window, WindowFn};
    use to_snake_case::ToSnakeCase;
    
    const N: usize = 1024;

    pub fn plot_window<W>(w: W)
    where
        W: WindowFn<[f64]> + WindowFn<[f64; N/2]>
    {
        let type_name = core::any::type_name::<W>().split("::").last().unwrap().split("<").next().unwrap().to_snake_case();

        let w = bulks::repeat_n(1.0, [(); N/2]).window(w, Shape::Symmetric)
            .collect_array();

        let data = (0.0..1.0).linspace(w.len()).zip(w);

        ezplot::plot_curves("g(n/N)", &format!("plots/windows/g_n_{type_name}.png"), [data]).unwrap();

        let mut w_f = w.into_bulk()
            .map(Complex::from)
            .chain([Complex::zero(); N/2])
            .collect_array();
        w_f.dft::<Summed>();
        w_f.rotate_right(N/4);
        let data = (-PI..PI).linspace(w.len()).zip(w_f.into_bulk().map(|w| 20.0*w.norm().log10()));
        
        ezplot::plot_curves("G(e^jw)", &format!("plots/windows/g_f_{type_name}.png"), [data]).unwrap();
    }
}