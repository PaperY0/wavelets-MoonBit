// 最小可运行示例：复连续小波（复 Morlet）CWT 时频分析（fft 法）。
// 运行：moon run examples/cwt_complex
//
// chirp 信号 -> cwt_complex(cmor1.5-1.0, scales, algo="fft") -> 打印各尺度
// 中心频率与系数幅值峰值，验证复小波时频脊线。

///|
fn main {
  let n = 128
  let pi = 3.141592653589793
  let x = Array::makei(n, i => {
    let t = i.to_double() / n.to_double()
    @math.sin(2.0 * pi * (2.0 + 12.0 * t) * t)
  })
  let cw = @lib.CWavelet::new("cmor1.5-1.0")
  let scales = [2.0, 4.0, 8.0, 16.0]
  let (cm, freqs) = @lib.cwt_complex(x, scales, cw, algo="fft")
  let re = cm.re.to_rows()
  let im = cm.im.to_rows()
  for s in 0..<scales.length() {
    let mut peak = 0.0
    for j in 0..<re[s].length() {
      let mag = (re[s][j] * re[s][j] + im[s][j] * im[s][j]).sqrt()
      if mag > peak {
        peak = mag
      }
    }
    println("scale \{scales[s]}  freq \{freqs[s]}  peak \{peak}")
  }
}
