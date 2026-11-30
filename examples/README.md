# 可运行示例

四个最小使用样例，均只依赖本库公共 API，纯计算、可直接运行：

```bash
moon run examples/denoise        # 1D 小波软阈值去噪，打印去噪前后 MSE
moon run examples/cwt_timefreq   # CWT 时频分析，打印各尺度频率与最大幅值
moon run examples/swt_denoise    # SWT 平稳小波去噪（平移不变），打印 MSE
moon run examples/cwt_complex    # 复 Morlet CWT 时频分析（fft 法），打印幅值峰值
```

另有 JSON CLI（`cmd/main`）覆盖全部变换，见根 README「使用场景」。

- `denoise/`：含噪信号 → `wavedec` → 细节支 `threshold(Soft)` → `waverec`，
  验证 MSE 下降。对应申报书场景 1（信号去噪）。
- `cwt_timefreq/`：chirp 信号 → `cwt(mexh, scales)` → 读取系数矩阵与频率向量。
  对应申报书场景 3（时频分析）。
- `swt_denoise/`：含噪信号 → `swt` → 细节支 `threshold(Soft)` → `iswt`，
  利用平移不变性获得比抽取式更平滑的去噪（MSE 0.0040 < 0.0056）。
- `cwt_complex/`：chirp → `cwt_complex(cmor1.5-1.0, scales, algo="fft")` →
  打印各尺度中心频率与复系数幅值峰值（复小波时频脊线）。