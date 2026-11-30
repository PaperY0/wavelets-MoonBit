///|
fn c_close(a : Complex, b : Complex) -> Bool {
  let dr = a.re - b.re
  let di = a.im - b.im
  let dr = if dr < 0.0 { -dr } else { dr }
  let di = if di < 0.0 { -di } else { di }
  dr < 1.0e-9 && di < 1.0e-9
}

///|
test "fft_rec matches naive DFT" {
  let n = 8
  let x = Array::makei(n, i => {
    Complex::new(@math.sin(i.to_double() * 1.3), @math.cos(i.to_double() * 0.7))
  })
  let f = fft_rec(x, false)
  for k = 0; k < n; k = k + 1 {
    let mut acc = cplx_zero()
    for t = 0; t < n; t = t + 1 {
      let ang = -2.0 *
        3.141592653589793 *
        k.to_double() *
        t.to_double() /
        n.to_double()
      acc = acc.add(x[t].mul(Complex::new(@math.cos(ang), @math.sin(ang))))
    }
    assert_true(c_close(f[k], acc))
  }
}

///|
test "cwt_complex conv vs fft agree" {
  let x = Array::makei(32, i => @math.sin(i.to_double() * 0.4))
  let scales = [1.0, 2.0, 4.0]
  for name in ["cgau2", "cmor1.5-1.0", "shan1.5-1.0", "fbsp2-1.0-0.5"] {
    let cw = CWavelet::new(name)
    let (rc, _) = cwt_complex(x, scales, cw, algo="conv")
    let (rf, _) = cwt_complex(x, scales, cw, algo="fft")
    for i = 0; i < rc.re.to_rows().length(); i = i + 1 {
      for j = 0; j < rc.re.to_rows()[0].length(); j = j + 1 {
        assert_true(
          c_close(
            Complex::new(rc.re.get(i, j), rc.im.get(i, j)),
            Complex::new(rf.re.get(i, j), rf.im.get(i, j)),
          ),
        )
      }
    }
  }
}

///|
test "cmor psi closed form" {
  let cw = CWavelet::new("cmor1.5-1.0")
  let x = 0.7
  let amp = @math.exp(-x * x / 1.5) / (3.141592653589793 * 1.5).sqrt()
  let ang = 2.0 * 3.141592653589793 * 1.0 * x
  assert_true(
    c_close(cw.psi(x), Complex::new(@math.cos(ang), @math.sin(ang)).scale(amp)),
  )
}
