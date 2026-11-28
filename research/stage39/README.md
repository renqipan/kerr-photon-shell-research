# 第39轮：源与传播时间联合极限、负侧屏幕剖面

证明了源位置与缩放方位、传播时间的乘积极限，以及移动负侧带符号竖直屏幕坐标的高斯极限。
在第37轮的代表性负侧窗口，给出有限端点截距、精确事件宽度反演和边缘 Laplace 积分的分项误差，完成全壳面积和两项有限屏幕概率的外向认证。

- [英文联合极限与高斯推导](joint_observables.md)
- [有限全壳误差证明](finite_error.md)
- [英文结果、失败与适用域](numerical_results.md) · [图](results/joint_diagnostics.png) · [核验报告](results/audit.json)

## 复现

在仓库根目录使用项目虚拟环境。外向计算使用 python-flint 0.9.0。

    OPENBLAS_NUM_THREADS=1 .venv/bin/python research/stage39/diagnostics.py --workers 3
    .venv/bin/python research/stage39/clock_check.py
    .venv/bin/python research/stage39/certificate.py --depth 2048 --window
    .venv/bin/python research/stage39/plot_diagnostics.py

临界源时间的有限数值对照限于声明的折叠紧域。负侧严格区间覆盖声明自旋、阶数和倾角窗口下的完整参考散射带。
