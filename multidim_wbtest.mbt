///|
fn nd_close(a : NDArray, b : NDArray) -> Bool {
  if a.shape.length() != b.shape.length() {
    return false
  }
  for i = 0; i < a.shape.length(); i = i + 1 {
    if a.shape[i] != b.shape[i] {
      return false
    }
  }
  for i = 0; i < a.data.length(); i = i + 1 {
    let d = a.data[i] - b.data[i]
    let d = if d < 0.0 { -d } else { d }
    if d > 1.0e-6 {
      return false
    }
  }
  true
}

///|
test "dwtn haar 2D matches pywt" {
  let m = NDArray::from_rows([
    [0.0, 1.0, 2.0, 3.0],
    [4.0, 5.0, 6.0, 7.0],
    [8.0, 9.0, 10.0, 11.0],
    [12.0, 13.0, 14.0, 15.0],
  ])
  let w = Wavelet::new("haar")
  let c = dwtn(m, w)
  let aa = NDArray::from_rows([[5.0, 9.0], [21.0, 25.0]])
  let ad = NDArray::from_rows([[-1.0, -1.0], [-1.0, -1.0]])
  let da = NDArray::from_rows([[-4.0, -4.0], [-4.0, -4.0]])
  assert_true(nd_close(c.get("aa").unwrap(), aa))
  assert_true(nd_close(c.get("ad").unwrap(), ad))
  assert_true(nd_close(c.get("da").unwrap(), da))
  let r = idwtn(c, w)
  assert_true(nd_close(r, m))
}

///|
test "idwtn roundtrip db2 2D" {
  let rows = Array::makei(8, r => Array::makei(8, c => (r * 8 + c).to_double()))
  let m = NDArray::from_rows(rows)
  let w = Wavelet::new("db2")
  let r = idwtn(dwtn(m, w), w)
  assert_true(nd_close(r, m))
}

///|
test "idwtn roundtrip db2 3D" {
  let data = Array::makei(4 * 4 * 4, i => i.to_double())
  let m = NDArray::new([4, 4, 4], data)
  let w = Wavelet::new("db2")
  let c = dwtn(m, w)
  assert_true(c.length() == 8)
  let r = idwtn(c, w)
  assert_true(nd_close(r, m))
}
