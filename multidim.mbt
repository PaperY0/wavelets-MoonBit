///|
/// n 维离散小波变换 dwtn / idwtn（单层的 separable 逐轴变换）。
/// 与 pywt.dwtn / idwtn 数值一致；系数以 'a'/'d' 逐轴字符串为键（如 2D 的
/// "aa"/"ad"/"da"/"dd"，3D 的 "aaa"…"ddd"）。

///|
/// 轻量 n 维行主序数组。
pub struct NDArray {
  shape : Array[Int32]
  data : Array[Double]
}

///|
pub fn NDArray::new(
  shape : Array[Int32],
  data : Array[Double],
) -> NDArray raise WaveletError {
  let mut n = 1
  for d in shape {
    if d < 1 {
      raise WaveletError::InvalidArgument("NDArray dims must be >= 1")
    }
    n = n * d
  }
  if n != data.length() {
    raise WaveletError::ShapeMismatch("NDArray data length != product(shape)")
  }
  { shape, data, }
}

///|
pub fn NDArray::from_rows(
  rows : Array[Array[Double]],
) -> NDArray raise WaveletError {
  if rows.length() == 0 {
    raise WaveletError::InvalidArgument("empty rows")
  }
  let cols = rows[0].length()
  let data : Array[Double] = []
  for r in rows {
    if r.length() != cols {
      raise WaveletError::ShapeMismatch("ragged rows")
    }
    for v in r {
      data.push(v)
    }
  }
  NDArray::new([rows.length(), cols], data)
}

///|
pub fn NDArray::to_rows(self : NDArray) -> Array[Array[Double]] {
  let rows = self.shape[0]
  let cols = if self.shape.length() > 1 { self.shape[1] } else { 1 }
  Array::makei(rows, r => Array::makei(cols, c => self.data[r * cols + c]))
}

///|
fn nd_strides(shape : Array[Int32]) -> Array[Int32] {
  let n = shape.length()
  let s = Array::make(n, 1)
  for i = n - 2; i >= 0; i = i - 1 {
    s[i] = s[i + 1] * shape[i + 1]
  }
  s
}

///|
fn nd_index(
  shape : Array[Int32],
  strides : Array[Int32],
  coords : Array[Int32],
) -> Int32 {
  let mut idx = 0
  for i = 0; i < shape.length(); i = i + 1 {
    idx = idx + coords[i] * strides[i]
  }
  idx
}

///|
/// 沿 axis 做 1D dwt，返回 (approx, detail) 两个 NDArray。
fn split_axis(
  arr : NDArray,
  axis : Int32,
  w : Wavelet,
  mode : Mode,
) -> (NDArray, NDArray) raise WaveletError {
  let shape = arr.shape
  let nd = shape.length()
  let strides = nd_strides(shape)
  let len = shape[axis]
  // 其它轴的维度与总线条数
  let other_dims : Array[Int32] = []
  let other_axes : Array[Int32] = []
  for i = 0; i < nd; i = i + 1 {
    if i != axis {
      other_dims.push(shape[i])
      other_axes.push(i)
    }
  }
  let mut lines = 1
  for d in other_dims {
    lines = lines * d
  }
  // 先跑一条确定输出长度
  let coords = Array::make(nd, 0)
  let probe = Array::makei(len, i => {
    coords[axis] = i
    arr.data[nd_index(shape, strides, coords)]
  })
  let (pa, _) = dwt(probe, w, mode~)
  let out_len = pa.length()
  let shape_a = Array::makei(nd, i => if i == axis { out_len } else { shape[i] })
  let a_data = Array::make(lines * out_len, 0.0)
  let d_data = Array::make(lines * out_len, 0.0)
  let strides_a = nd_strides(shape_a)
  for t = 0; t < lines; t = t + 1 {
    // 解码其它轴坐标
    let mut rem = t
    for k = other_axes.length() - 1; k >= 0; k = k - 1 {
      let ax = other_axes[k]
      coords[ax] = rem % other_dims[k]
      rem = rem / other_dims[k]
    }
    let line = Array::makei(len, i => {
      coords[axis] = i
      arr.data[nd_index(shape, strides, coords)]
    })
    let (la, ld) = dwt(line, w, mode~)
    for i = 0; i < out_len; i = i + 1 {
      coords[axis] = i
      let oi = nd_index(shape_a, strides_a, coords)
      a_data[oi] = la[i]
      d_data[oi] = ld[i]
    }
  }
  (NDArray::new(shape_a, a_data), NDArray::new(shape_a, d_data))
}

///|
/// 沿 axis 做 1D idwt，合并 approx/detail。
fn combine_axis(
  a : NDArray,
  d : NDArray,
  axis : Int32,
  w : Wavelet,
  mode : Mode,
) -> NDArray raise WaveletError {
  let shape = a.shape
  let nd = shape.length()
  let strides = nd_strides(shape)
  let len = shape[axis]
  let other_dims : Array[Int32] = []
  let other_axes : Array[Int32] = []
  for i = 0; i < nd; i = i + 1 {
    if i != axis {
      other_dims.push(shape[i])
      other_axes.push(i)
    }
  }
  let mut lines = 1
  for dd in other_dims {
    lines = lines * dd
  }
  let coords = Array::make(nd, 0)
  let probe_a = Array::makei(len, i => {
    coords[axis] = i
    a.data[nd_index(shape, strides, coords)]
  })
  let probe_d = Array::makei(len, i => {
    coords[axis] = i
    d.data[nd_index(shape, strides, coords)]
  })
  let pr = idwt(Some(probe_a), Some(probe_d), w, mode~)
  let out_len = pr.length()
  let shape_o = Array::makei(nd, i => if i == axis { out_len } else { shape[i] })
  let o_data = Array::make(lines * out_len, 0.0)
  let strides_o = nd_strides(shape_o)
  for t = 0; t < lines; t = t + 1 {
    let mut rem = t
    for k = other_axes.length() - 1; k >= 0; k = k - 1 {
      let ax = other_axes[k]
      coords[ax] = rem % other_dims[k]
      rem = rem / other_dims[k]
    }
    let la = Array::makei(len, i => {
      coords[axis] = i
      a.data[nd_index(shape, strides, coords)]
    })
    let ld = Array::makei(len, i => {
      coords[axis] = i
      d.data[nd_index(shape, strides, coords)]
    })
    let lr = idwt(Some(la), Some(ld), w, mode~)
    for i = 0; i < out_len; i = i + 1 {
      coords[axis] = i
      o_data[nd_index(shape_o, strides_o, coords)] = lr[i]
    }
  }
  NDArray::new(shape_o, o_data)
}

///|
fn dwtn_rec(
  arr : NDArray,
  axis : Int32,
  w : Wavelet,
  mode : Mode,
) -> Map[String, NDArray] raise WaveletError {
  let nd = arr.shape.length()
  if axis == nd {
    return Map::from_array([("", arr)])
  }
  let (a, d) = split_axis(arr, axis, w, mode)
  let ma = dwtn_rec(a, axis + 1, w, mode)
  let md = dwtn_rec(d, axis + 1, w, mode)
  let out : Map[String, NDArray] = Map([])
  for k, v in ma {
    out["a" + k] = v
  }
  for k, v in md {
    out["d" + k] = v
  }
  out
}

///|
fn idwtn_rec(
  coeffs : Map[String, NDArray],
  prefix : String,
  axis : Int32,
  nd : Int32,
  w : Wavelet,
  mode : Mode,
) -> NDArray raise WaveletError {
  if axis == nd {
    match coeffs.get(prefix) {
      Some(v) => return v
      None =>
        raise WaveletError::ShapeMismatch("missing coefficient key: " + prefix)
    }
  }
  let a = idwtn_rec(coeffs, prefix + "a", axis + 1, nd, w, mode)
  let d = idwtn_rec(coeffs, prefix + "d", axis + 1, nd, w, mode)
  combine_axis(a, d, axis, w, mode)
}

///|
/// n 维单层离散小波变换。返回键为逐轴 'a'/'d' 字符串的系数表。
pub fn dwtn(
  data : NDArray,
  wavelet : Wavelet,
  mode? : Mode,
) -> Map[String, NDArray] raise WaveletError {
  let m = match mode {
    Some(x) => x
    None => Symmetric
  }
  dwtn_rec(data, 0, wavelet, m)
}

///|
/// n 维单层逆离散小波变换。
pub fn idwtn(
  coeffs : Map[String, NDArray],
  wavelet : Wavelet,
  mode? : Mode,
) -> NDArray raise WaveletError {
  if coeffs.length() == 0 {
    raise WaveletError::InvalidArgument("empty coefficients")
  }
  let nd = coeffs.iter().next().unwrap().0.length()
  let m = match mode {
    Some(x) => x
    None => Symmetric
  }
  idwtn_rec(coeffs, "", 0, nd, wavelet, m)
}
