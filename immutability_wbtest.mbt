///|
fn imm_close(a : Array[Double], b : Array[Double]) -> Bool {
  if a.length() != b.length() {
    return false
  }
  for i = 0; i < a.length(); i = i + 1 {
    let d = a[i] - b[i]
    let d = if d < 0.0 { -d } else { d }
    if d > 1.0e-9 {
      return false
    }
  }
  true
}

///|
test "mutating filter_bank output does not corrupt registry or later wavelets" {
  let w1 = Wavelet::new("db2")
  let orig0 = w1.dec_lo[0]
  let (lo, hi, rl, rh) = w1.filter_bank()
  // 调用方原地修改公开返回的滤波器数组
  for i = 0; i < lo.length(); i = i + 1 {
    lo[i] = 0.0
    hi[i] = 0.0
    rl[i] = 0.0
    rh[i] = 0.0
  }
  // 同一实例与后续新建实例均不受影响
  assert_true(w1.dec_lo[0] == orig0)
  let w2 = Wavelet::new("db2")
  assert_true(w2.dec_lo[0] == orig0)
  let x = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]
  let (a, d) = dwt(x, w2)
  let r = idwt(Some(a), Some(d), w2)
  assert_true(imm_close(r, x))
}

///|
test "mutating a wavelet's own public field does not affect later wavelets" {
  let w1 = Wavelet::new("db4")
  let orig0 = w1.dec_lo[0]
  w1.dec_lo[0] = 99.0
  let w2 = Wavelet::new("db4")
  assert_true(w2.dec_lo[0] == orig0)
  let x = Array::makei(10, i => @math.sin(i.to_double() * 0.3))
  let (a, d) = dwt(x, w2)
  let r = idwt(Some(a), Some(d), w2)
  assert_true(imm_close(r, x))
}

///|
test "default roundtrip on ordinary signals stays correct" {
  for n in [6, 8, 10, 12] {
    let x = Array::makei(n, i => (i * i).to_double() * 0.1 - 3.0)
    let w = Wavelet::new("sym4")
    let (a, d) = dwt(x, w)
    let r = idwt(Some(a), Some(d), w)
    assert_true(imm_close(r, x))
  }
}
