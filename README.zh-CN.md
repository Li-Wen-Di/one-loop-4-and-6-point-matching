# 附录 A · 单圈四点与六点 EFT 匹配

[English](README.md)

本程序计算同一 UV/EFT 模型的离壳单圈四点和六点振幅，在维六截断下给出 UV 软区、UV 硬区和 EFT 单圈的解析结果。模型定义见 [UV 拉氏量](models/UV.fr) 和 [EFT 拉氏量](models/EFT.fr)。

## 环境与快速开始

先准备 **Julia、Python 和 SymPy、FORM、QGRAF、WolframScript**。解压 OPITeR 表使用系统的 `tar`。已在 macOS ARM64 上用 Julia 1.10.12、Python 3.12.13、SymPy 1.14.0、FORM 5.0.0、QGRAF 4.0.5 和 Mathematica 14.3 验证。

[config.toml](config.toml) 中可以填写可执行文件的绝对路径。留空时，程序先查相应的环境变量，再从 `PATH` 查找。Julia 由终端选择，可用 `julia --version` 检查。

| 工具 | 配置键 | 环境变量 | PATH 命令 |
| --- | --- | --- | --- |
| FORM | `form` | `FORM` | `form` |
| QGRAF | `qgraf` | `QGRAF` | `qgraf` |
| WolframScript | `wolframscript` | `WOLFRAMSCRIPT` | `wolframscript` |
| Python | `python` | `APPENDIXA_PYTHON` | `python3` |

在程序包根目录依次运行下面两条命令。

```sh
julia --startup-file=no check_environment.jl &&
  julia --startup-file=no run.jl --channel all
```

环境检查自动创建 `work/`，安装或复用注册版 **FeAmGen 1.1.5**，并配置 PyCall 使用所选 Python。首次补装 Julia 依赖可能需要联网。只跑一个通道时用 `--channel 4` 或 `--channel 6`。也可将本机路径写入 Git 忽略的 `config.local.toml`，在两个命令中都传入 `--config config.local.toml`。切换 Julia 或 Python 后重新运行环境检查。

## 读取解析结果

`results/4pt/` 和 `results/6pt/` 各有四份 Wolfram Language 文件。`results/run-summary.toml` 记录本次运行的通道和软区检验状态。

| 文件 | 内容 |
| --- | --- |
| `uvsoft.wl` | UV 单圈软区振幅 |
| `uvhard.wl` | UV 单圈硬区振幅 |
| `eft_one_loop.wl` | EFT 单圈振幅，保留符号化的树级 Wilson 系数 |
| `soft_equality.wl` | 代入树级匹配后的软区比较，记录极点、有限项残差和状态 |

前三份振幅统一使用 $d=4-2\epsilon$ 和 $\mathcal M=h(\texttt{pole}/\epsilon+\texttt{finite})$，其中 $h=1/(16\pi^2)$。`lam1` 和 `kaph` 分别表示 $\lambda_1/M$ 和 $\kappa_H/M$。泡图和三角图用 Package-X 的符号函数表示。

```wolfram
Get["packages/PackageX/X/Kernel/init.m"];
amp = Get["results/6pt/uvsoft.wl"];
{amp["pole"], amp["finite"]}
```

## 计算与验收

计算链为 **FeAmGen 生成图和被积式 → FORM 做区域展开 → OPITeR 做张量约化 → Package-X 求积分**。项目内的适配器保留离壳外腿及动量守恒。

程序在代入树级匹配关系后，分别检验 $M_{\mathrm{UV,soft}}-M_{\mathrm{EFT}}^{(1)}$ 的极点和有限项。通过时两项均精确为零。发布前的独立验收用 Matchmakereft 对照两通道的 UV 硬区，极点和有限项残差均为精确零。

## 目录与依赖

- `models/` 保存 UV 和 EFT 的 FeynRules 与 UFO 模型。
- `src/` 保存离壳适配器、区域展开、积分、导出、验收和绘图源码。
- `packages/` 提供 Package-X 和 OPITeR，OPITeR 的压缩表在运行时解压。
- `results/` 保存解析振幅和软区等式检验。

| 依赖 | 版本或源码 | 引用 |
| --- | --- | --- |
| FeAmGen | 1.1.5，注册源码树 `7fa9a9075428f27174b90a2d81f1b91026519b62` | [上游](https://code.ihep.ac.cn/IHEP-Multiloop/FeAmGen.jl) · [arXiv:2310.07634v2](https://arxiv.org/abs/2310.07634v2) |
| OPITeR | `192084f30b87fc3c5c50ee20cfad0334c6661889` | [上游](https://bitbucket.org/jaegoode/opiter/src/main/) · [arXiv:2411.02233v2](https://arxiv.org/abs/2411.02233v2) |
| Package-X | 2.1.1 补丁版，镜像 `067d1bf4eba474d964b6acf75cc2cdab457e9bae` | [上游镜像](https://gitlab.com/mule-tools/package-x) · [arXiv:1612.00009](https://arxiv.org/abs/1612.00009) |

随包第三方源码保留其许可证和作者声明。
