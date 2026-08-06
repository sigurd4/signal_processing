use ndarray::{Array2, ArrayBase, Data, DataMut, Ix2};
use num_complex::ComplexFloat;

use crate::{DstInplace, SpectrumScaling};

pub trait Dst2D: Sized
{
    type Output: Dst2DInplace + Dst2D<Output = Self::Output>;

    fn dst_i_2d<S>(self) -> Self::Output
    where
        S: SpectrumScaling;
    fn dst_ii_2d<S>(self) -> Self::Output
    where
        S: SpectrumScaling;
    fn dst_iii_2d<S>(self) -> Self::Output
    where
        S: SpectrumScaling;
    fn dst_iv_2d<S>(self) -> Self::Output
    where
        S: SpectrumScaling;
    
    fn idst_i_2d<S>(self) -> Self::Output
    where
        S: SpectrumScaling
    {
        self.dst_i_2d::<S::Inverse>()
    }
    fn idst_ii_2d<S>(self) -> Self::Output
    where
        S: SpectrumScaling
    {
        self.dst_iii_2d::<S::Inverse>()
    }
    fn idst_iii_2d<S>(self) -> Self::Output
    where
        S: SpectrumScaling
    {
        self.dst_ii_2d::<S::Inverse>()
    }
    fn idst_iv_2d<S>(self) -> Self::Output
    where
        S: SpectrumScaling
    {
        self.dst_iv_2d::<S::Inverse>()
    }
}
pub trait Dst2DInplace
{
    fn dst_i_2d_inplace<S>(&mut self)
    where
        S: SpectrumScaling;
    fn dst_ii_2d_inplace<S>(&mut self)
    where
        S: SpectrumScaling;
    fn dst_iii_2d_inplace<S>(&mut self)
    where
        S: SpectrumScaling;
    fn dst_iv_2d_inplace<S>(&mut self)
    where
        S: SpectrumScaling;

    fn idst_i_2d_inplace<S>(&mut self)
    where
        S: SpectrumScaling
    {
        self.dst_i_2d_inplace::<S::Inverse>();
    }
    fn idst_ii_2d_inplace<S>(&mut self)
    where
        S: SpectrumScaling
    {
        self.dst_iii_2d_inplace::<S::Inverse>();
    }
    fn idst_iii_2d_inplace<S>(&mut self)
    where
        S: SpectrumScaling
    {
        self.dst_ii_2d_inplace::<S::Inverse>();
    }
    fn idst_iv_2d_inplace<S>(&mut self)
    where
        S: SpectrumScaling
    {
        self.dst_iv_2d_inplace::<S::Inverse>();
    }
}

impl<S, A> Dst2D for ArrayBase<S, Ix2, A>
where
    S: Data<Elem = A>,
    A: ComplexFloat + 'static
{
    type Output = Array2<A>;

    fn dst_i_2d<SS>(self) -> Self::Output
    where
        SS: SpectrumScaling
    {
        let mut y = self.into_owned();
        y.dst_i_2d_inplace::<SS>();
        y
    }
    fn dst_ii_2d<SS>(self) -> Self::Output
    where
        SS: SpectrumScaling
    {
        let mut y = self.into_owned();
        y.dst_ii_2d_inplace::<SS>();
        y    
    }
    fn dst_iii_2d<SS>(self) -> Self::Output
    where
        SS: SpectrumScaling
    {
        let mut y = self.into_owned();
        y.dst_iii_2d_inplace::<SS>();
        y
    }
    fn dst_iv_2d<SS>(self) -> Self::Output
    where
        SS: SpectrumScaling
    {
        let mut y = self.into_owned();
        y.dst_iv_2d_inplace::<SS>();
        y
    }
}
impl<S, A> Dst2DInplace for ArrayBase<S, Ix2, A>
where
    S: DataMut<Elem = A>,
    A: ComplexFloat + 'static
{
    fn dst_i_2d_inplace<SS>(&mut self)
    where
        SS: SpectrumScaling
    {
        for mut row in self.rows_mut()
        {
            row.dst_i_inplace::<SS>();
        }
        for mut column in self.columns_mut()
        {
            column.dst_i_inplace::<SS>();
        }
    }
    fn dst_ii_2d_inplace<SS>(&mut self)
    where
        SS: SpectrumScaling
    {
        for mut row in self.rows_mut()
        {
            row.dst_ii_inplace::<SS>();
        }
        for mut column in self.columns_mut()
        {
            column.dst_ii_inplace::<SS>();
        }
    }
    fn dst_iii_2d_inplace<SS>(&mut self)
    where
        SS: SpectrumScaling
    {
        for mut row in self.rows_mut()
        {
            row.dst_iii_inplace::<SS>();
        }
        for mut column in self.columns_mut()
        {
            column.dst_iii_inplace::<SS>();
        }
    }
    fn dst_iv_2d_inplace<SS>(&mut self)
    where
        SS: SpectrumScaling
    {
        for mut row in self.rows_mut()
        {
            row.dst_iv_inplace::<SS>();
        }
        for mut column in self.columns_mut()
        {
            column.dst_iv_inplace::<SS>();
        }
    }
}

#[cfg(test)]
mod test
{
    use bulks::{Bulk, IntoBulk};
    use image::{GenericImage, GenericImageView, Rgba};
    use ndarray::Array2;

    use crate::{Dst2D, Dst2DInplace, scaling::Summed};

    #[test]
    fn it_works()
    {
        let a = [
            [1, 2, 3],
            [4, 5, 6]
        ].into_bulk()
            .map(|r| r.into_bulk().map(|e| e as f64).collect_array())
            .collect_array();

        let b = ndarray::arr2(&a).dst_i_2d::<Summed>();
        
        println!("{b:?}");
    }

    #[test]
    fn lena() -> Result<(), std::io::Error>
    {
        const M: usize = 64;
        const N: usize = 64;

        let mut img = image::ImageReader::open("images/lena.png")?.decode().unwrap();

        let n = img.width() as usize;
        let m = img.height() as usize;

        let [mut r, mut g, mut b]: [_; 3] = core::array::from_fn(|c| {
            Array2::from_shape_fn((n as usize, m as usize), |(i, j)| {
                let p = img.get_pixel(i as u32, j as u32);
                p.0[c] as f64/255.0
            })
        });
        
        println!("DST-II begin.");
        r.dst_ii_2d_inplace::<Summed>();
        println!("DST-II done.");
        g.dst_ii_2d_inplace::<Summed>();
        println!("DST-II done.");
        b.dst_ii_2d_inplace::<Summed>();
        println!("DST-II done.");

        for i in 0..n
        {
            for j in 0..m
            {
                let r = (r[(i, j)]*255.0).max(0.0).min(255.0) as u8;
                let g = (g[(i, j)]*255.0).max(0.0).min(255.0) as u8;
                let b = (b[(i, j)]*255.0).max(0.0).min(255.0) as u8;
                img.put_pixel(i as u32, j as u32, Rgba([r, g, b, 255]))
            }
        }

        img.save("images/lena_dst_2d_transformed.png").unwrap();

        // Truncate
        for j in M..m
        {
            for i in 0..n
            {
                r[(i, j)] = 0.0;
                g[(i, j)] = 0.0;
                b[(i, j)] = 0.0;
            }
        }
        for i in N..n
        {
            for j in 0..M
            {
                r[(i, j)] = 0.0;
                g[(i, j)] = 0.0;
                b[(i, j)] = 0.0;
            }
        }

        println!("DST-III begin.");
        r.idst_ii_2d_inplace::<Summed>();
        println!("DST-III done.");
        g.idst_ii_2d_inplace::<Summed>();
        println!("DST-III done.");
        b.idst_ii_2d_inplace::<Summed>();

        for i in 0..n
        {
            for j in 0..m
            {
                let r = (r[(i, j)]*255.0).max(0.0).min(255.0) as u8;
                let g = (g[(i, j)]*255.0).max(0.0).min(255.0) as u8;
                let b = (b[(i, j)]*255.0).max(0.0).min(255.0) as u8;
                img.put_pixel(i as u32, j as u32, Rgba([r, g, b, 255]))
            }
        }

        img.save("images/lena_dst_2d.png").unwrap();

        Ok(())
    }
}
