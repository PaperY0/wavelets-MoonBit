///|
/// 复连续小波（cgau / cmor / shan / fbsp）与复系数 CWT、FFT 卷积基础设施。
/// 与 pywt 的复 ContinuousWavelet / cwt(algo="fft") 数值一致。
/// 复数走独立 CWavelet / CMatrix 类型，不改动实值 Wavelet（见 known-deviations）。

///|
pub(all) struct Complex {
  re : Double
  im : Double
}

///|
pub fn Complex::new(re : Double, im : Double) -> Complex {
  { re, im, }
}

///|
pub fn Complex::add(self : Complex, o : Complex) -> Complex {
  { re: self.re + o.re, im: self.im + o.im, }
}

///|
pub fn Complex::sub(self : Complex, o : Complex) -> Complex {
  { re: self.re - o.re, im: self.im - o.im, }
}

///|
pub fn Complex::mul(self : Complex, o : Complex) -> Complex {
  { re: self.re * o.re - self.im * o.im, im: self.re * o.im + self.im * o.re, }
}

///|
pub fn Complex::scale(self : Complex, s : Double) -> Complex {
  { re: self.re * s, im: self.im * s, }
}

///|
pub fn Complex::conj(self : Complex) -> Complex {
  { re: self.re, im: -self.im, }
}

///|
pub fn Complex::abs2(self : Complex) -> Double {
  self.re * self.re + self.im * self.im
}

///|
/// 复系数矩阵（实部 / 虚部各一个行主序 Matrix）。
pub struct CMatrix {
  re : Matrix
  im : Matrix
}

///|
pub fn CMatrix::shape(self : CMatrix) -> (Int32, Int32) {
  self.re.shape()
}

///|
fn cplx_zero() -> Complex {
  Complex::new(0.0, 0.0)
}

///|
fn next_pow2(n : Int32) -> Int32 {
  let mut p = 1
  while p < n {
    p = p * 2
  }
  p
}

///|
/// 递归 radix-2 复 FFT（n 为 2 的幂）。invert=true 时不做 1/n 缩放。
fn fft_rec(a : Array[Complex], invert : Bool) -> Array[Complex] {
  let n = a.length()
  if n == 1 {
    return a
  }
  let half = n / 2
  let even = Array::makei(half, i => a[2 * i])
  let odd = Array::makei(half, i => a[2 * i + 1])
  let fe = fft_rec(even, invert)
  let fo = fft_rec(odd, invert)
  let out = Array::make(n, cplx_zero())
  let sign = if invert { 2.0 } else { -2.0 }
  for k = 0; k < half; k = k + 1 {
    let ang = sign * 3.141592653589793 * k.to_double() / n.to_double()
    let w = Complex::new(@math.cos(ang), @math.sin(ang))
    let t = w.mul(fo[k])
    out[k] = fe[k].add(t)
    out[k + half] = fe[k].sub(t)
  }
  out
}

///|
/// 零填充线性卷积（FFT 法），返回长度 a.len + b.len - 1。
fn conv_fft(a : Array[Complex], b : Array[Complex]) -> Array[Complex] {
  let need = a.length() + b.length() - 1
  let size = next_pow2(need)
  let pa = Array::makei(size, i => {
    if i < a.length() {
      a[i]
    } else {
      cplx_zero()
    }
  })
  let pb = Array::makei(size, i => {
    if i < b.length() {
      b[i]
    } else {
      cplx_zero()
    }
  })
  let fa = fft_rec(pa, false)
  let fb = fft_rec(pb, false)
  let prod = Array::makei(size, i => fa[i].mul(fb[i]))
  let inv = fft_rec(prod, true)
  let s = 1.0 / size.to_double()
  Array::makei(need, i => inv[i].scale(s))
}

///|
/// 直接复卷积（conv 法）。
fn conv_full_complex(a : Array[Complex], b : Array[Complex]) -> Array[Complex] {
  let n = a.length()
  let m = b.length()
  let out = Array::make(n + m - 1, cplx_zero())
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < m; j = j + 1 {
      out[i + j] = out[i + j].add(a[i].mul(b[j]))
    }
  }
  out
}

///|
/// cgau 归一化常数（与上游逐位一致，脚本探得）。
fn cgau_norm(n : Int32) -> Double {
  match n {
    1 => 0.63161877774606467
    2 => 0.28246850458110645
    3 => 0.10246209573884187
    4 => 0.032316428010773071
    5 => 0.0091664184230419721
    6 => 0.0023859996791455833
    7 => 0.00057773339697810716
    8 => 0.00013140666247036688
    _ => 0.0
  }
}

///|
/// 复连续小波。family ∈ {cgau, cmor, shan, fbsp}。
pub struct CWavelet {
  name : String
  family : String
  order : Int32
  fb : Double
  fc : Double
  lower : Double
  upper : Double
}

///|
fn parse_param(s : String) -> Double raise WaveletError {
  @string.parse_double(s[:]) catch {
    _ => raise WaveletError::UnknownWavelet(s)
  }
}

///|
fn parse_order(s : String) -> Int32 raise WaveletError {
  @string.parse_int(s[:]) catch {
    _ => raise WaveletError::UnknownWavelet(s)
  }
}

///|
pub fn CWavelet::new(name : String) -> CWavelet raise WaveletError {
  if name.has_prefix("cgau") {
    let n = parse_order(name[4:].to_string())
    if n < 1 || n > 8 {
      raise WaveletError::UnknownWavelet(name)
    }
    return {
      name,
      family: "cgau",
      order: n,
      fb: 0.0,
      fc: 0.0,
      lower: -5.0,
      upper: 5.0,
    }
  }
  let (family, rest) = if name.has_prefix("cmor") {
    ("cmor", name[4:].to_string())
  } else if name.has_prefix("shan") {
    ("shan", name[4:].to_string())
  } else if name.has_prefix("fbsp") {
    ("fbsp", name[4:].to_string())
  } else {
    raise WaveletError::UnknownWavelet(name)
  }
  let parts = rest.split("-").to_array()
  match family {
    "fbsp" => {
      let (m, fb, fc) = if rest == "" {
        (2, 1.0, 0.5)
      } else {
        if parts.length() != 3 {
          raise WaveletError::UnknownWavelet(name)
        }
        (
          parse_order(parts[0].to_owned()),
          parse_param(parts[1].to_owned()),
          parse_param(parts[2].to_owned()),
        )
      }
      { name, family, order: m, fb, fc, lower: -20.0, upper: 20.0, }
    }
    _ => {
      let (fb, fc) = if rest == "" {
        if family == "cmor" {
          (1.0, 0.5)
        } else {
          (0.5, 1.0)
        }
      } else {
        if parts.length() != 2 {
          raise WaveletError::UnknownWavelet(name)
        }
        (parse_param(parts[0].to_owned()), parse_param(parts[1].to_owned()))
      }
      let lower = if family == "cmor" { -8.0 } else { -20.0 }
      { name, family, order: 0, fb, fc, lower, upper: -lower, }
    }
  }
}

///|
fn pow_int(base : Double, n : Int32) -> Double {
  let mut r = 1.0
  for i = 0; i < n; i = i + 1 {
    r = r * base
  }
  r
}

///|
fn sinc(t : Double) -> Double {
  if t == 0.0 {
    return 1.0
  }
  let pt = 3.141592653589793 * t
  @math.sin(pt) / pt
}

///|
/// cgau 的复多项式 p_N（递推 p_{k+1} = p_k' + (-2x - i) p_k），最高次在前。
fn cgau_poly(n : Int32) -> Array[Complex] {
  let mut p : Array[Complex] = [Complex::new(1.0, 0.0)]
  for k = 0; k < n; k = k + 1 {
    // derivative
    let deg = p.length() - 1
    let dp : Array[Complex] = []
    for i = 0; i < deg; i = i + 1 {
      dp.push(p[i].scale((deg - i).to_double()))
    }
    if dp.length() == 0 {
      dp.push(cplx_zero())
    }
    // multiply p by (-2x - i)
    let q : Array[Complex] = Array::make(p.length() + 1, cplx_zero())
    for i = 0; i < p.length(); i = i + 1 {
      q[i] = q[i].add(p[i].scale(-2.0))
      q[i + 1] = q[i + 1].add(p[i].mul(Complex::new(0.0, -1.0)))
    }
    // add dp (align highest degree)
    let out : Array[Complex] = Array::make(q.length(), cplx_zero())
    for i = 0; i < q.length(); i = i + 1 {
      out[i] = q[i]
    }
    let offset = q.length() - dp.length()
    for i = 0; i < dp.length(); i = i + 1 {
      out[offset + i] = out[offset + i].add(dp[i])
    }
    p = out
  }
  p
}

///|
fn poly_eval(p : Array[Complex], x : Double) -> Complex {
  let mut acc = cplx_zero()
  for c in p {
    acc = acc.scale(x).add(c)
  }
  acc
}

///|
/// 复小波 psi(x)。
pub fn CWavelet::psi(self : CWavelet, x : Double) -> Complex {
  match self.family {
    "cgau" => {
      let p = cgau_poly(self.order)
      let env = Complex::new(@math.cos(-x), @math.sin(-x))
      poly_eval(p, x).scale(@math.exp(-x * x) * cgau_norm(self.order)).mul(env)
    }
    "cmor" => {
      let amp = @math.exp(-x * x / self.fb) /
        (3.141592653589793 * self.fb).sqrt()
      let ang = 2.0 * 3.141592653589793 * self.fc * x
      Complex::new(@math.cos(ang), @math.sin(ang)).scale(amp)
    }
    "shan" => {
      let amp = self.fb.sqrt() * sinc(self.fb * x)
      let ang = 2.0 * 3.141592653589793 * self.fc * x
      Complex::new(@math.cos(ang), @math.sin(ang)).scale(amp)
    }
    "fbsp" => {
      let s = sinc(self.fb * x / self.order.to_double())
      let amp = self.fb.sqrt() * pow_int(s, self.order)
      let ang = 2.0 * 3.141592653589793 * self.fc * x
      Complex::new(@math.cos(ang), @math.sin(ang)).scale(amp)
    }
    _ => cplx_zero()
  }
}

///|
/// 复小波 wavefun：2^precision 点网格上的 psi 与 x。
pub fn CWavelet::wavefun(
  self : CWavelet,
  precision~ : Int32 = 8,
) -> (Array[Complex], Array[Double]) {
  let n = pow2c(precision)
  let step = (self.upper - self.lower) / (n - 1).to_double()
  let x = Array::makei(n, i => self.lower + i.to_double() * step)
  let psi = Array::makei(n, i => self.psi(x[i]))
  (psi, x)
}

///|
fn pow2c(n : Int32) -> Int32 {
  let mut r = 1
  for i = 0; i < n; i = i + 1 {
    r = r * 2
  }
  r
}

///|
/// 复 psi 的矩形法累积积分。
pub fn integrate_wavelet_complex(
  wavelet : CWavelet,
  precision~ : Int32 = 8,
) -> (Array[Complex], Array[Double]) {
  let (psi, x) = wavelet.wavefun(precision~)
  let step = x[1] - x[0]
  let mut acc = cplx_zero()
  let int_psi = Array::makei(psi.length(), i => {
    acc = acc.add(psi[i])
    acc.scale(step)
  })
  (int_psi, x)
}

///|
/// 复小波中心频率。
pub fn central_frequency_complex(
  wavelet : CWavelet,
  precision~ : Int32 = 8,
) -> Double {
  let (psi, x) = wavelet.wavefun(precision~)
  let domain = x[x.length() - 1] - x[0]
  let f = fft_rec(psi, false)
  let n = psi.length()
  let mut best = 0
  let mut best_mag = -1.0
  for k = 1; k < n; k = k + 1 {
    let mag = f[k].abs2()
    if mag > best_mag {
      best_mag = mag
      best = k
    }
  }
  let mut index = best + 1
  if index > n / 2 {
    index = n - index + 2
  }
  (index - 1).to_double() / domain
}

///|
/// 复系数 CWT。algo ∈ {"conv", "fft"}（默认 fft，与上游一致）。
pub fn cwt_complex(
  data : Array[Double],
  scales : Array[Double],
  wavelet : CWavelet,
  algo~ : String = "fft",
  sampling_period~ : Double = 1.0,
  precision~ : Int32 = 12,
) -> (CMatrix, Array[Double]) raise WaveletError {
  if data.length() == 0 || scales.length() == 0 {
    raise WaveletError::InvalidArgument(
      "cwt requires non-empty data and scales",
    )
  }
  if algo != "conv" && algo != "fft" {
    raise WaveletError::InvalidArgument("algo must be conv or fft")
  }
  let (int_psi0, x) = integrate_wavelet_complex(wavelet, precision~)
  // 上游对复小波取共轭（pywt/_cwt.py: int_psi = conj(int_psi) if complex_cwt）。
  let int_psi = Array::makei(int_psi0.length(), i => int_psi0[i].conj())
  let step = x[1] - x[0]
  let span = x[x.length() - 1] - x[0]
  let n = data.length()
  let data_c = Array::makei(n, i => Complex::new(data[i], 0.0))
  let re_rows : Array[Array[Double]] = []
  let im_rows : Array[Array[Double]] = []
  for scale in scales {
    let count = @math.ceil(scale * span + 1.0).to_int()
    let denom = scale * step
    let selected : Array[Complex] = []
    for k = 0; k < count; k = k + 1 {
      let j = (k.to_double() / denom).to_int()
      if j < int_psi.length() {
        selected.push(int_psi[j])
      }
    }
    let m = selected.length()
    let kernel = Array::makei(m, i => selected[m - 1 - i])
    let conv = if algo == "fft" {
      conv_fft(data_c, kernel)
    } else {
      conv_full_complex(data_c, kernel)
    }
    let coef_len = conv.length() - 1
    let coef = Array::makei(coef_len, i => {
      conv[i + 1].sub(conv[i]).scale(-scale.sqrt())
    })
    let d = (coef_len - n).to_double() / 2.0
    let row = if d > 0.0 {
      let start = @math.floor(d).to_int()
      let end = coef_len - @math.ceil(d).to_int()
      Array::makei(end - start, i => coef[start + i])
    } else if d < 0.0 {
      raise WaveletError::InvalidArgument("scale too small")
    } else {
      coef
    }
    re_rows.push(Array::makei(row.length(), i => row[i].re))
    im_rows.push(Array::makei(row.length(), i => row[i].im))
  }
  let cf = central_frequency_complex(wavelet, precision~)
  let freqs = Array::makei(scales.length(), i => {
    cf / scales[i] / sampling_period
  })
  ({ re: Matrix::from_rows(re_rows), im: Matrix::from_rows(im_rows), }, freqs)
}
