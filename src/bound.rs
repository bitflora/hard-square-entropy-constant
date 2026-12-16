#![allow(dead_code)]
//! Chan & Rechnitzer variational lower bound (arXiv:1210.5189, sec. III-A):
//! for ANY set of matrices F(a,b) = F(b,a)^T,
//!     kappa >= eta / xi,
//! where xi, eta are the dominant eigenvalues of the linear maps
//!     X(a)   -> sum_b F(a,b) X(b) F(b,a)                       (eq. 19)
//!     Y(a,b) -> sum_{c,d} w(a b; c d) F(a,c) Y(c,d) F(d,b)     (eq. 20)
//! We start the power iteration from the CTM fixed point X = A^2, Y = A F A
//! (eq. 21) and report Rayleigh quotients. With exact eigenvalues this is a
//! rigorous lower bound; here it is used as a second, differently-computed
//! estimator from the same F (the bound must sit just below eq. 24).

use crate::ctmrg::State;
use crate::float::Float;
use crate::linalg::Mat;

pub struct BoundResult<T> {
    pub xi: T,
    pub eta: T,
    pub bound: T,
    pub iters: usize,
    pub log10_change: f64,
}

fn apply_x<T: Float>(st: &State<T>, x0: &Mat<T>, x1: &Mat<T>) -> (Mat<T>, Mat<T>) {
    let f10 = st.f01.transpose();
    // X'(0) = F00 X0 F00 + F01 X1 F10 ; X'(1) = F10 X0 F01
    let y0 = st.f00.matmul(x0).matmul(&st.f00).add(&st.f01.matmul(x1).matmul(&f10));
    let y1 = f10.matmul(x0).matmul(&st.f01);
    (y0, y1)
}

fn apply_y<T: Float>(st: &State<T>, y00: &Mat<T>, y01: &Mat<T>) -> (Mat<T>, Mat<T>) {
    let z4 = st.z4;
    let z2 = z4 * z4;
    let f10 = st.f01.transpose();
    let y10 = y01.transpose();
    // Y'(0,0) = F00 Y00 F00 + z4 (F00 Y01 F10 + F01 Y10 F00)
    let t = st.f00.matmul(y01).matmul(&f10);
    let n00 = st.f00.matmul(y00).matmul(&st.f00).add(&t.add(&t.transpose()).scale(z4));
    // Y'(0,1) = z4 F00 Y00 F01 + z2 F01 Y10 F01
    let n01 = st.f00.matmul(y00).matmul(&st.f01).scale(z4).add(&st.f01.matmul(&y10).matmul(&st.f01).scale(z2));
    (n00, n01)
}

/// Inner products for the two vector spaces (Y(1,0) = Y(0,1)^T counted twice).
fn ip_x<T: Float>(a: &(Mat<T>, Mat<T>), b: &(Mat<T>, Mat<T>)) -> T {
    a.0.frob_dot(&b.0) + a.1.frob_dot(&b.1)
}
fn ip_y<T: Float>(a: &(Mat<T>, Mat<T>), b: &(Mat<T>, Mat<T>)) -> T {
    a.0.frob_dot(&b.0) + a.1.frob_dot(&b.1) * T::from_f64(2.0)
}

pub fn lower_bound<T: Float>(st: &State<T>, log10_tol: f64, max_iter: usize) -> BoundResult<T> {
    let a0sq: Vec<T> = st.a0.iter().map(|x| *x * *x).collect();
    let a1sq: Vec<T> = st.a1.iter().map(|x| *x * *x).collect();
    let mut x = (diag(&a0sq), diag(&a1sq));
    let mut y = (
        st.f00.scale_rows(&st.a0).scale_cols(&st.a0),
        st.f01.scale_rows(&st.a0).scale_cols(&st.a1),
    );
    let mut xi_old = T::zero();
    let mut eta_old = T::zero();
    let mut it = 0;
    let mut change;
    loop {
        it += 1;
        let nx = ip_x(&x, &x).sqrt();
        x = (x.0.scale(T::one() / nx), x.1.scale(T::one() / nx));
        let ny = ip_y(&y, &y).sqrt();
        y = (y.0.scale(T::one() / ny), y.1.scale(T::one() / ny));
        let xx = apply_x(st, &x.0, &x.1);
        let yy = apply_y(st, &y.0, &y.1);
        let xi = ip_x(&x, &xx); // Rayleigh quotient (x normalised)
        let eta = ip_y(&y, &yy);
        let c1 = (xi - xi_old).abs().log10_abs() - xi.log10_abs();
        let c2 = (eta - eta_old).abs().log10_abs() - eta.log10_abs();
        change = c1.max(c2);
        xi_old = xi;
        eta_old = eta;
        x = xx;
        y = yy;
        if (it > 2 && change < log10_tol) || it >= max_iter {
            return BoundResult { xi, eta, bound: eta / xi, iters: it, log10_change: change };
        }
    }
}

fn diag<T: Float>(v: &[T]) -> Mat<T> {
    let mut m = Mat::zeros(v.len(), v.len());
    for (i, x) in v.iter().enumerate() {
        m.set(i, i, *x);
    }
    m
}
