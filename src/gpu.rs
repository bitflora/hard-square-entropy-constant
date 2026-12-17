//! Optional CUDA offload of the multiprecision GEMMs (gpu/mpgemm.dll, built by
//! gpu/build.bat). Loaded at run time; without it everything runs on the CPU.

use std::ffi::c_void;
use std::sync::OnceLock;

type GemmFn = unsafe extern "C" fn(
    l: i32,
    bnn: i32,
    m: i32,
    n: i32,
    k: i32,
    a: *const c_void,
    lda: i64,
    b: *const c_void,
    ldb: i64,
    lower: i32,
    out: *mut c_void,
) -> i32;
type InfoFn = unsafe extern "C" fn(buf: *mut u8, len: i32) -> i32;
type TriBeginFn = unsafe extern "C" fn(l: i32, n: i64, packed: *const c_void) -> i32;
type TriGetFn = unsafe extern "C" fn(start: i64, len: i64, host: *mut c_void) -> i32;
type TriMatvecFn = unsafe extern "C" fn(i: i64, u: *const c_void, spl: i32, rec: *mut c_void) -> i32;
type TriUpdateFn = unsafe extern "C" fn(i: i64, q: *const c_void, nq: *const c_void, nu: *const c_void) -> i32;
type TriEndFn = unsafe extern "C" fn(packed: *mut c_void) -> i32;

#[link(name = "kernel32")]
unsafe extern "system" {
    fn LoadLibraryA(name: *const u8) -> *mut c_void;
    fn GetProcAddress(h: *mut c_void, name: *const u8) -> *mut c_void;
}

pub struct Gpu {
    gemm: GemmFn,
    pub tri_begin: TriBeginFn,
    pub tri_get: TriGetFn,
    pub tri_matvec: TriMatvecFn,
    pub tri_update: TriUpdateFn,
    pub tri_end: TriEndFn,
    pub sync: unsafe extern "C" fn() -> i32,
    pub info: String,
}
unsafe impl Sync for Gpu {}
unsafe impl Send for Gpu {}

static GPU: OnceLock<Option<Gpu>> = OnceLock::new();
static WANT: OnceLock<bool> = OnceLock::new();

/// Enable (or not) GPU use; call once at start-up before any GEMM.
pub fn enable(on: bool) {
    let _ = WANT.set(on);
}

pub fn get() -> Option<&'static Gpu> {
    if !*WANT.get_or_init(|| false) {
        return None;
    }
    GPU.get_or_init(|| {
        let path = std::env::var("HSQ_GPU_DLL").unwrap_or_else(|_| "gpu\\mpgemm.dll".into());
        let c = format!("{path}\0");
        unsafe {
            let h = LoadLibraryA(c.as_ptr());
            if h.is_null() {
                eprintln!("# GPU: cannot load {path}; using CPU");
                return None;
            }
            let g = GetProcAddress(h, b"mpg_gemm\0".as_ptr());
            let i = GetProcAddress(h, b"mpg_info\0".as_ptr());
            if g.is_null() || i.is_null() {
                eprintln!("# GPU: {path} lacks entry points; using CPU");
                return None;
            }
            let info_fn: InfoFn = std::mem::transmute(i);
            let mut buf = vec![0u8; 256];
            let info = if info_fn(buf.as_mut_ptr(), 256) == 0 {
                let end = buf.iter().position(|&c| c == 0).unwrap_or(0);
                String::from_utf8_lossy(&buf[..end]).into_owned()
            } else {
                eprintln!("# GPU: no CUDA device; using CPU");
                return None;
            };
            let sym = |name: &[u8]| {
                let p = GetProcAddress(h, name.as_ptr());
                assert!(!p.is_null(), "GPU DLL lacks {}", String::from_utf8_lossy(name));
                p
            };
            Some(Gpu {
                gemm: std::mem::transmute(g),
                tri_begin: std::mem::transmute(sym(b"mpg_tri_begin\0")),
                tri_get: std::mem::transmute(sym(b"mpg_tri_get\0")),
                tri_matvec: std::mem::transmute(sym(b"mpg_tri_matvec\0")),
                tri_update: std::mem::transmute(sym(b"mpg_tri_update\0")),
                tri_end: std::mem::transmute(sym(b"mpg_tri_end\0")),
                sync: std::mem::transmute(sym(b"mpg_sync\0")),
                info,
            })
        }
    })
    .as_ref()
}

impl Gpu {
    /// Raw accumulator records ((L+4) u64 each, row-major m x n) for
    /// C = A B^T (bnn = false) or A B (bnn = true).
    #[allow(clippy::too_many_arguments)]
    pub unsafe fn gemm_raw(
        &self,
        limbs: usize,
        bnn: bool,
        m: usize,
        n: usize,
        k: usize,
        a: *const c_void,
        lda: usize,
        b: *const c_void,
        ldb: usize,
        lower: bool,
        out: &mut [u64],
    ) {
        assert!(out.len() >= m * n * (limbs + 4));
        let r = unsafe {
            (self.gemm)(
                limbs as i32,
                bnn as i32,
                m as i32,
                n as i32,
                k as i32,
                a,
                lda as i64,
                b,
                ldb as i64,
                lower as i32,
                out.as_mut_ptr() as *mut c_void,
            )
        };
        assert_eq!(r, 0, "GPU gemm failed ({r})");
    }
}
