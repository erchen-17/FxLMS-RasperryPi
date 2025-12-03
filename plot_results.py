#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
FxNLMS 结果可视化脚本（仅包络线）

读取 eall_avg.txt 文件并绘制误差曲线的包络
"""

import numpy as np
import matplotlib.pyplot as plt


def moving_envelope(x, window=120):
    """
    适度平滑的包络线（滑动平均）
    window 选得不要太大，否则会过度平滑
    """
    x = np.asarray(x)
    if window <= 1:
        return x

    kernel = np.ones(window) / window
    y = np.convolve(x, kernel, mode='same')
    return y

def remove_leading_zeros(arr):
    """去掉开头连续的 0 值"""
    idx = np.argmax(arr != 0)   # 第一个非零点
    return arr[idx:] if idx > 0 else arr


def compute_nr(e, front=100, back=100):
    """计算降噪量 (Noise Reduction)"""
    e = np.abs(e)

    L = len(e)
    front = min(front, L // 2)
    back = min(back, L // 2)

    front_mean = np.mean(e[:front])
    back_mean = np.mean(e[-back:])

    NR = 10 * np.log10(front_mean / back_mean)
    return NR


def plot_fxnlms_results(filename='eall_avg.txt', save_fig=True):
    """
    绘制 FxNLMS 的收敛曲线（仅包络线，线性尺度）
    自动去除前导 0，并计算降噪量 NR（单位：dB）
    """

    mus = [0.00001, 0.0001, 0.001, 0.01, 0.02, 0.03]
    K = len(mus)
    N = 16000

    print(f"读取文件: {filename}")
    data = np.loadtxt(filename)

    plt.figure(figsize=(12, 8))
    colors = plt.cm.viridis(np.linspace(0, 0.9, K))

    print("\n===== Noise Reduction Results =====")
    for i, mu in enumerate(mus):
        y = data[i, :]

        # ---- 1. 去掉前面的连续零 ----
        y = remove_leading_zeros(y)

        # ---- 2. 计算包络线 ----
        env = moving_envelope(y, window=20)

        # ---- 3. 线性绘图（不使用 dB） ----
        plt.plot(env,
                 linewidth=2.0,
                 linestyle='-',
                 color=colors[i],
                 label=f'μ = {mu}')

        # ---- 4. NR 计算仍用 dB ----
        NR = compute_nr(env)
        print(f"μ = {mu:<8}  NR = {NR:>6.2f} dB")

    print("===================================")

    plt.xlabel('Sample Index (n)', fontsize=14, fontweight='bold')
    plt.ylabel('Envelope of |e(n)|', fontsize=14, fontweight='bold')
    plt.title('FxNLMS Convergence Envelopes (Linear Scale)', fontsize=16, fontweight='bold')
    plt.legend(fontsize=12)
    plt.grid(True, linestyle='--', alpha=0.3)
    plt.xlim([0, N])
    plt.tight_layout()

    if save_fig:
        out = 'fxnlms_envelope_only_linear.png'
        plt.savefig(out, dpi=300, bbox_inches='tight')
        print(f"图已保存: {out}")

    plt.show()

if __name__ == "__main__":
    print("=" * 60)
    print("FxNLMS 结果可视化（仅包络线）")
    print("=" * 60)

    import os
    if not os.path.exists('eall_avg.txt'):
        print("找不到 eall_avg.txt，请先生成数据文件！")
    else:
        print("\n1. 绘制主包络线...")
        plot_fxnlms_results()

        print("\n绘图完成！")
