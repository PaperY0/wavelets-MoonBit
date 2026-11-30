// 最小可运行示例：平稳小波（SWT / à-trous）软阈值去噪（1D）。
// 运行：moon run examples/swt_denoise
//
// SWT 不做下采样，系数与信号等长、具有平移不变性，去噪通常比抽取式 DWT 更平滑。
// 构造含噪信号 -> swt 多层分解 -> 对各层细节软阈值 -> iswt 重构，打印 MSE 对比。

///|
fn main {
  let n = 128
  let pi = 3.141592653589793
  let clean = Array::makei(n, i => {
    let t = i.to_double() / n.to_double()
    @math.sin(2.0 * pi * 3.0 * t) + (if i == 60 { 1.5 } else { 0.0 })
  })
  let noisy = Array::makei(n, i => {
    clean[i] +
    0.35 *
    @math.sin(i.to_double() * 12.9898) *
    @math.cos(i.to_double() * 78.233)
  })
  let w = @lib.Wavelet::new("db4")
  let coeffs = @lib.swt(noisy, w, 3)
  // 保留各层近似支，仅对细节支软阈值
  let shrunk = Array::makei(coeffs.length(), i => {
    let (a, d) = coeffs[i]
    (a, @lib.threshold(d, 0.3, mode=@lib.Soft))
  })
  let rec = @lib.iswt(shrunk, w)
  let before = mse(noisy, clean, n)
  let after = mse(rec, clean, n)
  println("noisy       MSE = \{before}")
  println("swt-denoise MSE = \{after}")
  println("improved        = \{after < before}")
}

///|
fn mse(a : Array[Double], b : Array[Double], n : Int32) -> Double {
  let mut acc = 0.0
  for i in 0..<n {
    let d = a[i] - b[i]
    acc += d * d
  }
  acc / n.to_double()
}
