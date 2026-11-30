///|
fn swt_close(a : Double, b : Double) -> Bool {
  let d = a - b
  let d = if d < 0.0 { -d } else { d }
  d < 1.0e-6
}

///|
fn swt_arr_close(a : Array[Double], b : Array[Double]) -> Bool {
  if a.length() != b.length() {
    return false
  }
  for i = 0; i < a.length(); i = i + 1 {
    if !swt_close(a[i], b[i]) {
      return false
    }
  }
  true
}

///|
test "swt db2 level1 matches pywt" {
  let x = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]
  let w = Wavelet::new("db2")
  let c = swt(x, w, 1)
  let (a, d) = c[0]
  assert_true(
    swt_arr_close(a, [
      4.760279, 2.310789, 3.725003, 5.139216, 6.55343, 7.967643, 10.417133, 10.038196,
    ]),
  )
  assert_true(
    swt_arr_close(d, [-1.035276, 0.0, 0.0, 0.0, 0.0, 0.0, 3.863703, -2.828427]),
  )
}

///|
test "swt db2 level2 matches pywt" {
  let x = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]
  let w = Wavelet::new("db2")
  let c = swt(x, w, 2)
  let (a2, d2) = c[0]
  assert_true(
    swt_arr_close(a2, [
      9.0, 6.901924, 5.535898, 5.901924, 9.0, 11.098076, 12.464102, 12.098076,
    ]),
  )
  assert_true(
    swt_arr_close(d2, [
      -2.464102, -1.366025, -1.0, 0.366025, 4.464102, 4.830127, -1.0, -3.830127,
    ]),
  )
}

///|
test "iswt roundtrip db2 level3" {
  let x = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]
  let w = Wavelet::new("db2")
  let c = swt(x, w, 3)
  let r = iswt(c, w)
  assert_true(swt_arr_close(r, x))
}

///|
test "swt2 haar level1 matches pywt" {
  let m = Matrix::from_rows([
    [0.0, 1.0, 2.0, 3.0],
    [4.0, 5.0, 6.0, 7.0],
    [8.0, 9.0, 10.0, 11.0],
    [12.0, 13.0, 14.0, 15.0],
  ])
  let w = Wavelet::new("haar")
  let c = swt2(m, w, 1)
  let (a, (dv, dh, dd)) = c[0]
  assert_true(swt_arr_close(a.to_rows()[0], [5.0, 7.0, 9.0, 7.0]))
  assert_true(swt_arr_close(dv.to_rows()[0], [-4.0, -4.0, -4.0, -4.0]))
  assert_true(swt_arr_close(dh.to_rows()[0], [-1.0, -1.0, -1.0, 3.0]))
  let r = iswt2(c, w)
  for i = 0; i < 4; i = i + 1 {
    assert_true(swt_arr_close(r.to_rows()[i], m.to_rows()[i]))
  }
  assert_true(swt_close(dd.get(0, 0), 0.0))
}

///|
test "iswt2 roundtrip db2 level2" {
  let rows = Array::makei(8, r => Array::makei(8, c => (r * 8 + c).to_double()))
  let m = Matrix::from_rows(rows)
  let w = Wavelet::new("db2")
  let c = swt2(m, w, 2)
  let r = iswt2(c, w)
  for i = 0; i < 8; i = i + 1 {
    assert_true(swt_arr_close(r.to_rows()[i], m.to_rows()[i]))
  }
}
