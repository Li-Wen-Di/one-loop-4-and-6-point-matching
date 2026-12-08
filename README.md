# Appendix A · One-loop four- and six-point EFT matching

[简体中文](README.zh-CN.md)

This package computes off-shell one-loop four- and six-point amplitudes in the same UV and EFT models. It supplies analytic UV soft-region, UV hard-region, and EFT one-loop amplitudes through dimension six. The model definitions are in the [UV Lagrangian](models/UV.fr) and the [EFT Lagrangian](models/EFT.fr).

## Requirements and quick start

Install **Julia, Python with SymPy, FORM, QGRAF, and WolframScript**. The package uses `tar` to unpack the OPITeR tables. It was tested on macOS ARM64 with Julia 1.10.12, Python 3.12.13, SymPy 1.14.0, FORM 5.0.0, QGRAF 4.0.5, and Mathematica 14.3.

Use [config.toml](config.toml) to select executables by absolute path. For empty fields, the launcher checks the corresponding environment variable and then searches `PATH`. The shell selects Julia. Run `julia --version` to check it.

| Tool | Configuration key | Environment variable | Command on PATH |
| --- | --- | --- | --- |
| FORM | `form` | `FORM` | `form` |
| QGRAF | `qgraf` | `QGRAF` | `qgraf` |
| WolframScript | `wolframscript` | `WOLFRAMSCRIPT` | `wolframscript` |
| Python | `python` | `APPENDIXA_PYTHON` | `python3` |

Run these commands from the package root.

```sh
julia --startup-file=no check_environment.jl &&
  julia --startup-file=no run.jl --channel all
```

The environment check creates `work/`, installs or reuses registered **FeAmGen 1.1.5**, and configures PyCall to use the selected Python. Installing missing Julia dependencies may require network access on the first run. Use `--channel 4` or `--channel 6` for a single channel. To keep machine-specific paths in a Git-ignored file, put them in `config.local.toml` and pass `--config config.local.toml` to both commands. Repeat the environment check after changing Julia or Python.

## Reading the analytic results

`results/4pt/` and `results/6pt/` each contain four Wolfram Language files. `results/run-summary.toml` records the channels run and the soft-equality check status.

| File | Contents |
| --- | --- |
| `uvsoft.wl` | UV one-loop soft-region amplitude |
| `uvhard.wl` | UV one-loop hard-region amplitude |
| `eft_one_loop.wl` | EFT one-loop amplitude with symbolic tree-level Wilson coefficients |
| `soft_equality.wl` | Soft-region comparison after tree-level matching, with pole and finite residuals and check status |

The three amplitudes use $d=4-2\epsilon$ and $\mathcal M=h(\texttt{pole}/\epsilon+\texttt{finite})$, where $h=1/(16\pi^2)$. The symbols `lam1` and `kaph` represent $\lambda_1/M$ and $\kappa_H/M$. Package-X symbolic functions represent the bubble and triangle integrals.

```wolfram
Get["packages/PackageX/X/Kernel/init.m"];
amp = Get["results/6pt/uvsoft.wl"];
{amp["pole"], amp["finite"]}
```

## Calculation and verification

FeAmGen generates diagrams and integrands. FORM expands the integrands by regions, OPITeR reduces loop tensors, and Package-X evaluates the integrals. The project adapter keeps the external legs off shell and enforces momentum conservation.

After substituting the tree-level matching relations, the program checks the pole and finite terms of $M_{\mathrm{UV,soft}}-M_{\mathrm{EFT}}^{(1)}$. Both residuals must be exactly zero. An independent pre-release comparison with Matchmakereft also gave exact zero pole and finite residuals for the UV hard-region amplitudes in both channels.

## Layout and dependencies

- `models/` contains the UV and EFT FeynRules and UFO models.
- `src/` contains the off-shell adapter, region expansion, integration, export, verification, and drawing code.
- `packages/` contains Package-X and OPITeR. The launcher unpacks the compressed OPITeR tables at runtime.
- `results/` contains the analytic amplitudes and soft-equality checks.

| Dependency | Version or source | Reference |
| --- | --- | --- |
| FeAmGen | 1.1.5, registered source tree `7fa9a9075428f27174b90a2d81f1b91026519b62` | [Upstream](https://code.ihep.ac.cn/IHEP-Multiloop/FeAmGen.jl) · [arXiv:2310.07634v2](https://arxiv.org/abs/2310.07634v2) |
| OPITeR | `192084f30b87fc3c5c50ee20cfad0334c6661889` | [Upstream](https://bitbucket.org/jaegoode/opiter/src/main/) · [arXiv:2411.02233v2](https://arxiv.org/abs/2411.02233v2) |
| Package-X | Patched 2.1.1, mirror commit `067d1bf4eba474d964b6acf75cc2cdab457e9bae` | [Source mirror](https://gitlab.com/mule-tools/package-x) · [arXiv:1612.00009](https://arxiv.org/abs/1612.00009) |

The bundled third-party source files retain their licenses and author notices.
