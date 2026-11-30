///|
/// 平稳（非抽取 / à-trous）小波变换 SWT / ISWT / SWT2 / ISWT2。
/// 与 pywt.swt / iswt / swt2 / iswt2 数值一致。要求变换轴长度为 2^level 的倍数。

///|
/// 2 的 n 次幂（n≥0）。
fn pow2(n : Int32) -> Int32 {
  let mut r = 1
  for i = 0; i < n; i = i + 1 {
    r = r * 2
  }
  r
}

///|
/// 上采样滤波器：相邻 taps 间插入 step-1 个零。
fn upsample_filter(filt : Array[Double], step : Int32) -> Array[Double] {
  let n = (filt.length() - 1) * step + 1
  let out = Array::make(n, 0.0)
  for t = 0; t < filt.length(); t = t + 1 {
    out[t * step] = filt[t]
  }
  out
}

///|
fn reverse_arr(a : Array[Double]) -> Array[Double] {
  let n = a.length()
  let out = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    out[i] = a[n - 1 - i]
  }
  out
}

///|
/// SWT 最大分解层数：floor(log2(N))。
pub fn swt_max_level(data_len : Int32) -> Int32 {
  if data_len < 1 {
    return 0
  }
  let mut lv = 0
  let mut n = data_len
  while n >= 2 {
    n = n / 2
    lv = lv + 1
  }
  lv
}

///|
/// 单层 à-trous：反转上采样分解滤波器的循环卷积，shift = -step。
fn swt_step(
  prev : Array[Double],
  dec_lo : Array[Double],
  dec_hi : Array[Double],
  step : Int32,
) -> (Array[Double], Array[Double]) {
  let n = prev.length()
  let rl = reverse_arr(upsample_filter(dec_lo, step))
  let rh = reverse_arr(upsample_filter(dec_hi, step))
  let shift = step * ((dec_lo.length() - 2) / 2)
  let a = Array::make(n, 0.0)
  let d = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let mut sa = 0.0
    let mut sd = 0.0
    for k = 0; k < rl.length(); k = k + 1 {
      let idx = (i + k - shift) % n
      let idx = if idx < 0 { idx + n } else { idx }
      sa = sa + rl[k] * prev[idx]
      sd = sd + rh[k] * prev[idx]
    }
    a[i] = sa
    d[i] = sd
  }
  (a, d)
}

///|
/// 多层 1D 平稳小波变换。返回 [(cA_L,cD_L), …, (cA_1,cD_1)]。
pub fn swt(
  data : Array[Double],
  wavelet : Wavelet,
  level : Int32,
) -> Array[(Array[Double], Array[Double])] raise WaveletError {
  if level < 1 {
    raise WaveletError::InvalidLevel(level.to_string())
  }
  let n = data.length()
  if n % pow2(level) != 0 {
    raise WaveletError::InvalidArgument(
      "swt requires length multiple of 2^level, got " + n.to_string(),
    )
  }
  let (dec_lo, dec_hi, _, _) = wavelet.filter_bank()
  let mut prev = data
  let out : Array[(Array[Double], Array[Double])] = []
  for j = 1; j <= level; j = j + 1 {
    let step = pow2(j - 1)
    let (a, d) = swt_step(prev, dec_lo, dec_hi, step)
    out.push((a, d))
    prev = a
  }
  // out 目前为 L1..L，反转为 L..L1
  let rev : Array[(Array[Double], Array[Double])] = []
  for i = out.length() - 1; i >= 0; i = i - 1 {
    rev.push(out[i])
  }
  rev
}

///|
/// iswt 单层逆：x[p] = ½·Σ_t (rec_lo[t]·cA[p-t·step] + rec_hi[t]·cD[p-t·step])（循环）。
fn iswt_step(
  cA : Array[Double],
  cD : Array[Double],
  rec_lo : Array[Double],
  rec_hi : Array[Double],
  step : Int32,
) -> Array[Double] {
  let n = cA.length()
  let shift = step * ((rec_lo.length() - 2) / 2)
  let x = Array::make(n, 0.0)
  for p = 0; p < n; p = p + 1 {
    let mut s = 0.0
    for t = 0; t < rec_lo.length(); t = t + 1 {
      let idx = (p - t * step + shift) % n
      let idx = if idx < 0 { idx + n } else { idx }
      s = s + rec_lo[t] * cA[idx] + rec_hi[t] * cD[idx]
    }
    x[p] = 0.5 * s
  }
  x
}

///|
/// 多层 1D 逆平稳小波变换。coeffs 顺序 [(cA_L,cD_L), …, (cA_1,cD_1)]。
pub fn iswt(
  coeffs : Array[(Array[Double], Array[Double])],
  wavelet : Wavelet,
) -> Array[Double] raise WaveletError {
  if coeffs.length() == 0 {
    raise WaveletError::InvalidLevel("empty coefficients")
  }
  let (_, _, rec_lo, rec_hi) = wavelet.inverse_filter_bank()
  let level = coeffs.length()
  let mut x = coeffs[0].0
  for j = level; j >= 1; j = j - 1 {
    let step = pow2(j - 1)
    let cD = coeffs[level - j].1
    x = iswt_step(x, cD, rec_lo, rec_hi, step)
  }
  x
}

///|
/// 对矩阵的某轴（0=行方向/逐列? 这里 axis0=沿行索引方向）做 1D swt_step。
fn swt_step_axis(
  m : Matrix,
  dec_lo : Array[Double],
  dec_hi : Array[Double],
  step : Int32,
  axis : Int32,
) -> (Matrix, Matrix) raise WaveletError {
  let (rows, cols) = m.shape()
  let len = if axis == 0 { rows } else { cols }
  let other = if axis == 0 { cols } else { rows }
  let a = Matrix::zeros(rows, cols)
  let d = Matrix::zeros(rows, cols)
  for o = 0; o < other; o = o + 1 {
    let line = Array::make(len, 0.0)
    for i = 0; i < len; i = i + 1 {
      line[i] = if axis == 0 { m.get(i, o) } else { m.get(o, i) }
    }
    let (la, ld) = swt_step(line, dec_lo, dec_hi, step)
    for i = 0; i < len; i = i + 1 {
      if axis == 0 {
        a.set(i, o, la[i])
        d.set(i, o, ld[i])
      } else {
        a.set(o, i, la[i])
        d.set(o, i, ld[i])
      }
    }
  }
  (a, d)
}

///|
fn iswt_step_axis(
  cA : Matrix,
  cD : Matrix,
  rec_lo : Array[Double],
  rec_hi : Array[Double],
  step : Int32,
  axis : Int32,
) -> Matrix raise WaveletError {
  let (rows, cols) = cA.shape()
  let len = if axis == 0 { rows } else { cols }
  let other = if axis == 0 { cols } else { rows }
  let out = Matrix::zeros(rows, cols)
  for o = 0; o < other; o = o + 1 {
    let la = Array::make(len, 0.0)
    let ld = Array::make(len, 0.0)
    for i = 0; i < len; i = i + 1 {
      la[i] = if axis == 0 { cA.get(i, o) } else { cA.get(o, i) }
      ld[i] = if axis == 0 { cD.get(i, o) } else { cD.get(o, i) }
    }
    let lx = iswt_step(la, ld, rec_lo, rec_hi, step)
    for i = 0; i < len; i = i + 1 {
      if axis == 0 {
        out.set(i, o, lx[i])
      } else {
        out.set(o, i, lx[i])
      }
    }
  }
  out
}

///|
/// 2D 平稳小波变换。返回 [(cA_L,(dv_L,dh_L,dd_L)), …, L1]。
pub fn swt2(
  data : Matrix,
  wavelet : Wavelet,
  level : Int32,
) -> Array[(Matrix, (Matrix, Matrix, Matrix))] raise WaveletError {
  if level < 1 {
    raise WaveletError::InvalidLevel(level.to_string())
  }
  let (rows, cols) = data.shape()
  if rows % pow2(level) != 0 || cols % pow2(level) != 0 {
    raise WaveletError::InvalidArgument(
      "swt2 requires both dims multiple of 2^level",
    )
  }
  let (dec_lo, dec_hi, _, _) = wavelet.filter_bank()
  let mut prev = data
  let out : Array[(Matrix, (Matrix, Matrix, Matrix))] = []
  for j = 1; j <= level; j = j + 1 {
    let step = pow2(j - 1)
    let (a0, d0raw) = swt_step_axis(prev, dec_lo, dec_hi, step, 0)
    let (aa, dh) = swt_step_axis(a0, dec_lo, dec_hi, step, 1)
    let (dv, dd) = swt_step_axis(d0raw, dec_lo, dec_hi, step, 1)
    out.push((aa, (dv, dh, dd)))
    prev = aa
  }
  let rev : Array[(Matrix, (Matrix, Matrix, Matrix))] = []
  for i = out.length() - 1; i >= 0; i = i - 1 {
    rev.push(out[i])
  }
  rev
}

///|
/// 2D 逆平稳小波变换。
pub fn iswt2(
  coeffs : Array[(Matrix, (Matrix, Matrix, Matrix))],
  wavelet : Wavelet,
) -> Matrix raise WaveletError {
  if coeffs.length() == 0 {
    raise WaveletError::InvalidLevel("empty coefficients")
  }
  let (_, _, rec_lo, rec_hi) = wavelet.inverse_filter_bank()
  let level = coeffs.length()
  let mut x = coeffs[0].0
  for j = level; j >= 1; j = j - 1 {
    let step = pow2(j - 1)
    let (dv, dh, dd) = coeffs[level - j].1
    let ta = iswt_step_axis(x, dh, rec_lo, rec_hi, step, 1)
    let td = iswt_step_axis(dv, dd, rec_lo, rec_hi, step, 1)
    x = iswt_step_axis(ta, td, rec_lo, rec_hi, step, 0)
  }
  x
}
