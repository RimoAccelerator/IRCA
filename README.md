# IRCA

[English](#english) | [中文](#chinese)

**Version 2026Dec** · **Author: Yumiao Ma**

---

<a id="english"></a>
## English

**IRCA** is a Python tool for analyzing ORCA intrinsic reaction coordinate (IRC) trajectories. It automates Distortion/Interaction Activation Strain analysis (DIAS), per-frame population analysis, geometry tracking, and Mayer bond-order analysis, and writes a single plain-text report.

### Features

- **DIAS**: fragment single-point energies along the IRC, giving `Distorsion_fragN` and `E_Interaction`.
- **Population analysis**: Mulliken, Hirshfeld, CM5, ADCH, RESP charges, and Mulliken spin populations.
- **Geometry and bond orders**: bond lengths, angles, dihedral angles, and Mayer bond orders.
- **Input templates**: arbitrary ORCA input templates with `{charge}`, `{mult}`, and `{coord}` placeholders.
- **Error tolerance**: a failed individual job is marked `[ERROR]`; the remaining jobs continue.
- **Tidy output**: ORCA input/output files are stored in `JOBS/`; successful-job scratch files are removed automatically.

IRCA itself uses only the Python standard library. ORCA is required for the calculations; Multiwfn is additionally required for CM5/ADCH/RESP charges and Mayer bond orders.

### Requirements

- Python 3.8 or newer
- ORCA 5/6 (compatible with ORCA 6.0)
- Multiwfn (only for CM5/ADCH/RESP charges and Mayer bond orders)
- Linux is recommended; Windows works as long as ORCA/Multiwfn can be invoked

### Installation

```bash
pip install .
# Or run directly from the source directory:
python -m irca --help
```

### Quick start

```bash
python -m irca input.inp
```

IRCA automatically looks for the structure files in the current directory and next to the input file:

- ORCA IRC output: `*_IRC.out`, `*IRC*.out`, `*.out`
- Full IRC trajectory: `*_IRC_Full_trj.xyz`, `*trj*.xyz`, `*.xyz`

If several candidates exist, specify the files explicitly:

```bash
python -m irca input.inp TS_DA_exo_2_IRC.out TS_DA_exo_2_IRC_IRC_Full_trj.xyz
```

Alternatively, put them in the input file:

```text
irc_output TS_DA_exo_2_IRC.out
traj_xyz   TS_DA_exo_2_IRC_IRC_Full_trj.xyz
```

The report is written to `<task_name>_IRCA.out` in the current working directory. Useful options:

```bash
python -m irca input.inp --report my_report.out
python -m irca input.inp --keep-intermediates   # keep ORCA scratch files
python -m irca input.inp --jobs-dir MY_JOBS     # custom job directory
```

#### `JOBS` directory policy

- If `JOBS/` does not exist, it is created.
- If `JOBS/` exists and is **not empty**, IRCA exits immediately with:

  ```text
  I don't know whether I should overwrite the existing JOBS, therefore I quit.
  ```

### Input file format

- Keywords are **case-insensitive** and may appear in any order.
- Everything after `#` is a comment, except inside the `template` block (where `#` is preserved for ORCA).
- Repeated keywords: the last non-empty value wins.
- Atom numbering is **1-based** (ORCA output uses 0-based indexing internally).

#### Basic fields

```text
task_name  my_job          # optional; defaults to the IRC output file stem
dias       true            # true / false
```

#### Fragments

```text
frag1      1,4,5-10        # atom list; commas and ranges are accepted
charge1    0               # fragment charge
mult1      1               # fragment spin multiplicity
e1         -630.067622235733   # reference energy; required when dias=true

frag2      rest            # 'rest': all atoms not assigned to earlier fragments
charge2    0
mult2      1
e2         -784.794543256907
```

- `fragN` must be numbered contiguously from `frag1`.
- `rest` may appear only once and cannot be used for `frag1`.
- Explicit fragments must not overlap.
- With `dias=true`:
  - at least two fragments are required;
  - all atoms must be covered by the fragments;
  - the sum of fragment charges must equal the total complex charge;
  - every fragment must have a reference energy `eN`.

#### Output requests

One request per `output` line:

```text
output B 1 24              # bond length, Angstrom
output A 1 2 3             # bond angle, degree
output D 1 2 3 4           # dihedral angle, degree
output bo 1 24             # Mayer bond order (requires Multiwfn)

output pop mulliken  on 5       # Mulliken charge on atom 5
output pop hirshfeld on frag1   # sum of Hirshfeld charges on frag1
output pop cm5       on 5       # CM5 charge (requires Multiwfn)
output pop adch      on frag2   # ADCH charge (requires Multiwfn)
output pop resp      on 1       # RESP charge (requires Multiwfn)

output spin on 5                # Mulliken spin population on atom 5
output spin on frag1            # sum of Mulliken spin populations on frag1
```

- `mulliken` and `hirshfeld` are read directly from the ORCA output.
- `cm5`, `adch`, `resp`, and `bo` are calculated by Multiwfn.
- `output bo N1 N2` uses Multiwfn's Mayer bond-order matrix and works for any two distinct atoms, including non-bonded or weak pairs with bond order below 0.05.
- Report column names:
  - `B_1_24`, `A_1_2_3`, `D_1_2_3_4`, `BO_1_24`
  - `Mulliken_1`, `Mulliken_Frag1`, `Hirshfeld_1`, `Hirshfeld_Frag1`, `CM5_1`, `ADCH_Frag1`, `RESP_1`
  - `Spin_1`, `Spin_Frag1`

#### External program paths

```text
orca_path      /opt/orca6
Multiwfn_path  /home/user/Multiwfn_2026.12.11_bin_Linux_noGUI
```

`orca_path` may be:

- an ORCA installation directory (IRCA finds `orca` inside it);
- the `orca` executable;
- a command string, e.g. `mpirun -np 8 /opt/orca6/orca`.

`Multiwfn_path` may be a directory or the Multiwfn executable. `orca_2mkl` is normally found next to ORCA; if not, set it explicitly:

```text
orca_2mkl_path /path/to/orca_2mkl
```

#### ORCA input template

The template is copied verbatim; only three placeholders are replaced:

- `{charge}`: total/fragment charge
- `{mult}`: total/fragment multiplicity
- `{coord}`: coordinate block (element symbol and xyz in Angstrom)

```text
template
%pal nprocs 16 end
%maxcore 1000
! m062x def2-sv(p) rijcosx def2/j def2/jk smd(dcm)
*xyz {charge} {mult}
{coord}
*
end template
```

The template may use any ORCA syntax as long as it contains `{coord}`.

If Hirshfeld charges are requested and the template does not already enable them, IRCA adds `Print[P_Hirshfeld] 1` to an existing `%output` block (or creates one). It similarly ensures `Print[P_Mulliken]` is enabled for Mulliken charges/spins. Existing `%output` settings are preserved and merged.

### Example input

```text
task_name TS_DA_exo_2_IRC
dias true

frag1 23-29
charge1 0
mult1 1
e1 -630.067622235733

frag2 rest
charge2 0
mult2 1
e2 -784.794543256907

output B 1 24
output B 4 23
output bo 1 24
output bo 4 23
output pop hirshfeld on frag1
output pop hirshfeld on frag2

orca_path /opt/orca6
# Mayer bond orders (and cm5/adch/resp) require Multiwfn:
Multiwfn_path /home/rita/Multiwfn_2026.12.11_bin_Linux_noGUI

template
%pal nprocs 16 end
%maxcore 1000
! m062x def2-sv(p) rijcosx def2/j def2/jk smd(dcm)
*xyz {charge} {mult}
{coord}
*
end template
```

> `frag2 rest` is resolved to all atoms not listed in earlier fragments. If the earlier fragments already cover every atom, `rest` is empty and IRCA reports an error. The reference energies `eN` must correspond to the respective `fragN`.

A fully commented example input is available at [`examples/example.inp`](examples/example.inp).

### Workflow

1. Parse and validate the input file, template, fragments, and output requests.
2. Read total charge/multiplicity and the `IRC PATH SUMMARY` from the ORCA IRC output.
3. Read the XYZ trajectory and match each frame to an IRC step (by order, or by frame energy for a subset trajectory).
4. For every frame:
   - write `<task>_complex_N.inp` and run ORCA to `<task>_complex_N.out`;
   - read the energy and Mulliken/Hirshfeld data;
   - run Multiwfn for CM5/ADCH/RESP and/or Mayer bond order when requested;
   - append a row to the `Property` table.
5. If `dias=true`, for every frame and fragment:
   - write `<task>_Frag1_N.inp`, etc., and run ORCA;
   - compute `Distorsion_fragN` and `E_Interaction`;
   - append a row to the `DIAS` table.
6. Write the final report.

### Report format

The report is `<task_name>_IRCA.out` and contains, in order:

1. program and file metadata;
2. verbatim copy of the IRCA input file;
3. fragment summary and warnings (if any);
4. the `Property` table;
5. the `DIAS` table (only when `dias=true`).

Example:

```text
  Step |            IRC |           B_1_24 |          BO_1_24 |    Hirshfeld_Frag1
-------+----------------+------------------+------------------+-------------------
     1 |      -3.128725 |         2.918146 |         0.039521 |          -0.080605
```

Units and definitions:

- `IRC`: mass-weighted cumulative path coordinate, zero at the TS frame, negative on the backward side and positive on the forward side; unit `bohr * sqrt(amu)`. ORCA does not print this coordinate, so IRCA computes it from the trajectory geometry.
- `Step`: step number from the ORCA `IRC PATH SUMMARY`; `N` in input/output file names is the 1-based geometry frame index. They usually coincide for a full trajectory.
- `B`: Angstrom; `A`/`D`: degree.
- `BO`: Mayer bond order, dimensionless.
- Charges and spin populations: e.
- `E(complex)`, `E_fragN`: Eh.
- `Distorsion_fragN`, `E_Interaction`: kcal/mol.

```text
Distorsion_fragN = (E_fragN(current frame) - eN) * 627.5094740631
E_Interaction    = (E_complex - sum(E_fragN)) * 627.5094740631
```

### Multiwfn details

For `cm5`, `adch`, `resp`, and `bo`, IRCA:

1. runs `orca_2mkl <job> -molden` in `JOBS/`;
2. converts the ORCA `[Atoms] AU` Molden coordinates to Angstrom and writes `JOBS/multiwfn/<job>.molden`;
3. runs Multiwfn in text mode:
   - CM5: `7 -> 16`
   - ADCH: `7 -> 11`
   - RESP: `7 -> 18 -> 1` (standard two-stage RESP)
   - Mayer bond order: `9 -> 1`, with the full `bndmat.txt` matrix requested;
4. parses charges from the log or the Mayer matrix from `bndmat.txt`.

The full matrix is used for Mayer bond orders because Multiwfn's screen list prints only bonds with absolute value >= 0.05. The matrix is saved as `JOBS/multiwfn/<job>_mayer_bndmat.txt`. Multiwfn logs and Molden files are kept in `JOBS/multiwfn/`.

The explicit AU-to-Angstrom Molden conversion is necessary because some Multiwfn versions mishandle ORCA's `[Atoms] AU` header and obtain a zero real-space density.

### Error handling

- Input/configuration errors (missing files, overlapping fragments, charge mismatch, empty `rest`, etc.) print `ERROR: ...` and exit with code 1 without starting calculations.
- A non-empty `JOBS/` directory exits with code 1 and the message shown above.
- A failed individual ORCA/Multiwfn job is written as `[ERROR]` in the affected cells; IRCA continues with the remaining jobs and normally exits with code 0.
- Successfully completed jobs keep their `.inp` and `.out` files; ORCA scratch files (`.gbw`, `.tmp`, `.cpcm`, etc.) are removed. Use `--keep-intermediates` to keep them. Failed jobs retain scratch files for debugging.

### Citation

**Use of IRCA in any published work requires citing this GitHub repository:**

> Yumiao Ma. *IRCA: IRC Distortion/Interaction and Population Analysis for ORCA*. GitHub repository: <https://github.com/RimoAccelerator/IRCA>

```bibtex
@misc{Ma2026IRCA,
  author       = {Ma, Yumiao},
  title        = {{IRCA}: {IRC} Distortion/Interaction and Population Analysis for {ORCA}},
  year         = {2026},
  howpublished = {\url{https://github.com/RimoAccelerator/IRCA}}
}
```

[Back to top](#irca)

---

<a id="chinese"></a>
## 中文

**IRCA** 是一个用于分析 ORCA 内禀反应坐标（IRC）轨迹的 Python 工具，可自动完成
Distortion/Interaction Activation Strain 分析（DIAS）、逐帧电荷/自旋布居分析、
几何参数跟踪和 Mayer 键级分析，并输出一份纯文本报告。

### 功能

- **DIAS**：沿 IRC 逐帧计算片段单点能，得到 `Distorsion_fragN` 与 `E_Interaction`。
- **布居分析**：Mulliken、Hirshfeld、CM5、ADCH、RESP 电荷，以及 Mulliken 自旋布居。
- **几何与键级**：键长、键角、二面角和 Mayer 键级。
- **输入模板**：支持任意 ORCA 输入模板，只需使用 `{charge}`、`{mult}`、`{coord}` 占位符。
- **错误容错**：单个任务失败时对应单元格标记 `[ERROR]`，其余任务继续运行。
- **目录整洁**：ORCA 输入/输出文件放在 `JOBS/`；成功任务的临时文件会自动清理。

IRCA 本身只依赖 Python 标准库；实际计算需要 ORCA，CM5/ADCH/RESP 电荷和 Mayer
键级额外需要 Multiwfn。

### 环境要求

- Python 3.8 或更高版本
- ORCA 5/6（兼容 ORCA 6.0）
- Multiwfn（仅用于 CM5/ADCH/RESP 电荷和 Mayer 键级）
- 建议 Linux；Windows 下只要可调用 ORCA/Multiwfn 也可运行

### 安装

```bash
pip install .
# 或直接从源码目录运行：
python -m irca --help
```

### 快速开始

```bash
python -m irca input.inp
```

IRCA 会在当前目录和输入文件所在目录自动查找：

- ORCA IRC 输出：`*_IRC.out`、`*IRC*.out`、`*.out`
- IRC 全轨迹：`*_IRC_Full_trj.xyz`、`*trj*.xyz`、`*.xyz`

有多个候选文件时，建议显式指定：

```bash
python -m irca input.inp TS_DA_exo_2_IRC.out TS_DA_exo_2_IRC_IRC_Full_trj.xyz
```

也可以在输入文件中写：

```text
irc_output TS_DA_exo_2_IRC.out
traj_xyz   TS_DA_exo_2_IRC_IRC_Full_trj.xyz
```

报告写入当前目录的 `<task_name>_IRCA.out`。常用选项：

```bash
python -m irca input.inp --report my_report.out
python -m irca input.inp --keep-intermediates   # 保留 ORCA 临时文件
python -m irca input.inp --jobs-dir MY_JOBS     # 自定义任务目录
```

#### `JOBS` 目录规则

- 如果 `JOBS/` 不存在，自动创建。
- 如果 `JOBS/` 已存在且**非空**，程序立即退出并提示：

  ```text
  I don't know whether I should overwrite the existing JOBS, therefore I quit.
  ```

### 输入文件格式

- 关键字**不区分大小写**，出现顺序任意。
- `#` 之后是注释；`template` 块内部的 `#` 会原样保留给 ORCA。
- 同一个关键字重复出现时，后面的非空值生效。
- 原子编号从 **1** 开始（ORCA 输出内部从 0 开始）。

#### 基本字段

```text
task_name  my_job          # 可选；留空则使用 IRC 输出文件名（去掉 .out）
dias       true            # true / false
```

#### 片段定义

```text
frag1      1,4,5-10        # 原子列表，支持逗号和范围
charge1    0               # 片段电荷
mult1      1               # 片段自旋多重度
e1         -630.067622235733   # 参考能量；dias=true 时必需

frag2      rest            # rest：所有尚未分配给前面片段的原子
charge2    0
mult2      1
e2         -784.794543256907
```

- `fragN` 必须从 `frag1` 开始连续编号。
- `rest` 只能出现一次，且不能用于 `frag1`。
- 显式片段之间不能有重叠原子。
- `dias=true` 时：
  - 至少需要两个片段；
  - 所有原子必须被片段覆盖；
  - 各片段电荷之和必须等于体系总电荷；
  - 每个片段都必须给出参考能量 `eN`。

#### 输出请求

每条 `output` 一行：

```text
output B 1 24              # 键长，单位 Angstrom
output A 1 2 3             # 键角，单位 degree
output D 1 2 3 4           # 二面角，单位 degree
output bo 1 24             # Mayer 键级（需要 Multiwfn）

output pop mulliken  on 5       # 原子 5 的 Mulliken 电荷
output pop hirshfeld on frag1   # frag1 所有原子的 Hirshfeld 电荷之和
output pop cm5       on 5       # CM5 电荷（需要 Multiwfn）
output pop adch      on frag2   # ADCH 电荷（需要 Multiwfn）
output pop resp      on 1       # RESP 电荷（需要 Multiwfn）

output spin on 5                # 原子 5 的 Mulliken 自旋布居
output spin on frag1            # frag1 的 Mulliken 自旋布居之和
```

- `mulliken` / `hirshfeld` 直接从 ORCA 输出读取。
- `cm5` / `adch` / `resp` / `bo` 由 Multiwfn 计算。
- `output bo N1 N2` 使用 Multiwfn 的 Mayer 键级矩阵，支持任意两个不同原子，
  包括键级小于 0.05 的非键/弱相互作用原子对。
- 表头命名：
  - `B_1_24`、`A_1_2_3`、`D_1_2_3_4`、`BO_1_24`
  - `Mulliken_1`、`Mulliken_Frag1`、`Hirshfeld_1`、`Hirshfeld_Frag1`、`CM5_1`、`ADCH_Frag1`、`RESP_1`
  - `Spin_1`、`Spin_Frag1`

#### 外部程序路径

```text
orca_path      /opt/orca6
Multiwfn_path  /home/user/Multiwfn_2026.12.11_bin_Linux_noGUI
```

`orca_path` 可以写：

- ORCA 安装目录（自动寻找其中的 `orca`）；
- `orca` 可执行文件；
- 命令字符串，例如 `mpirun -np 8 /opt/orca6/orca`。

`Multiwfn_path` 可以写目录或可执行文件。`orca_2mkl` 默认从 ORCA 可执行文件旁边
自动寻找；若不在旁边，可显式指定：

```text
orca_2mkl_path /path/to/orca_2mkl
```

#### ORCA 输入模板

模板块内容原样使用，只替换三个占位符：

- `{charge}`：体系/片段电荷
- `{mult}`：体系/片段自旋多重度
- `{coord}`：坐标块（元素符号 + xyz，单位 Angstrom）

```text
template
%pal nprocs 16 end
%maxcore 1000
! m062x def2-sv(p) rijcosx def2/j def2/jk smd(dcm)
*xyz {charge} {mult}
{coord}
*
end template
```

模板可以是任意 ORCA 输入格式，只要包含 `{coord}`。

如果请求了 Hirshfeld 电荷而模板尚未启用，IRCA 会在已有的 `%output` 块中添加
`Print[P_Hirshfeld] 1`（没有 `%output` 块则新建）。请求 Mulliken 电荷/自旋时也会
确保 `Print[P_Mulliken]` 已启用。模板中已有的 `%output` 设置会被保留并合并。

### 输入示例

```text
task_name TS_DA_exo_2_IRC
dias true

frag1 23-29
charge1 0
mult1 1
e1 -630.067622235733

frag2 rest
charge2 0
mult2 1
e2 -784.794543256907

output B 1 24
output B 4 23
output bo 1 24
output bo 4 23
output pop hirshfeld on frag1
output pop hirshfeld on frag2

orca_path /opt/orca6
# Mayer 键级（以及 cm5/adch/resp）需要 Multiwfn：
Multiwfn_path /home/rita/Multiwfn_2026.12.11_bin_Linux_noGUI

template
%pal nprocs 16 end
%maxcore 1000
! m062x def2-sv(p) rijcosx def2/j def2/jk smd(dcm)
*xyz {charge} {mult}
{coord}
*
end template
```

> `frag2 rest` 会被解析为所有未在前面片段中出现的原子。如果前面的片段已经覆盖全部
> 原子，`rest` 为空，IRCA 会明确报错。参考能量 `eN` 必须与对应的 `fragN` 匹配。

带完整注释的示例输入文件见 [`examples/example.inp`](examples/example.inp)。

### 工作流程

1. 解析并校验输入文件、模板、片段和输出请求。
2. 从 ORCA IRC 输出读取总电荷/多重度和 `IRC PATH SUMMARY`。
3. 读取 XYZ 轨迹，并将每一帧与 IRC step 对应（按顺序，或对子集轨迹按帧能量匹配）。
4. 对每一帧：
   - 写出 `<task>_complex_N.inp`，运行 ORCA 得到 `<task>_complex_N.out`；
   - 读取能量和 Mulliken/Hirshfeld 数据；
   - 如需要，调用 Multiwfn 计算 CM5/ADCH/RESP 和/或 Mayer 键级；
   - 向 `Property` 表追加一行。
5. 若 `dias=true`，对每一帧的每个片段：
   - 写出 `<task>_Frag1_N.inp` 等并运行 ORCA；
   - 计算 `Distorsion_fragN` 和 `E_Interaction`；
   - 向 `DIAS` 表追加一行。
6. 写出最终报告。

### 报告格式

报告文件为 `<task_name>_IRCA.out`，依次包含：

1. 程序与文件元信息；
2. IRCA 输入文件原文；
3. 片段摘要与警告（如果有）；
4. `Property` 性质表；
5. `DIAS` 表（仅 `dias=true` 时）。

示例：

```text
  Step |            IRC |           B_1_24 |          BO_1_24 |    Hirshfeld_Frag1
-------+----------------+------------------+------------------+-------------------
     1 |      -3.128725 |         2.918146 |         0.039521 |          -0.080605
```

单位与定义：

- `IRC`：质量加权累积路径坐标，TS 帧为 0，向后为负、向前为正；单位
  `bohr * sqrt(amu)`。ORCA 输出本身不打印该坐标，由 IRCA 从轨迹几何计算。
- `Step`：ORCA `IRC PATH SUMMARY` 中的步号；输入/输出文件名中的 `N` 是
  1-based 轨迹帧序号。完整轨迹中两者通常相同。
- `B`：Angstrom；`A`/`D`：degree。
- `BO`：Mayer 键级，无量纲。
- 电荷与自旋布居：e。
- `E(complex)`、`E_fragN`：Eh。
- `Distorsion_fragN`、`E_Interaction`：kcal/mol。

```text
Distorsion_fragN = (E_fragN(当前帧) - eN) * 627.5094740631
E_Interaction    = (E_complex - sum(E_fragN)) * 627.5094740631
```

### Multiwfn 细节

请求 `cm5` / `adch` / `resp` / `bo` 时，IRCA 会：

1. 在 `JOBS/` 中运行 `orca_2mkl <job> -molden`；
2. 把 ORCA `[Atoms] AU` 的 Molden 坐标转换为 Angstrom，写入 `JOBS/multiwfn/<job>.molden`；
3. 以文本模式调用 Multiwfn：
   - CM5：`7 -> 16`
   - ADCH：`7 -> 11`
   - RESP：`7 -> 18 -> 1`（标准两阶段 RESP）
   - Mayer 键级：`9 -> 1`，并请求完整 `bndmat.txt` 矩阵；
4. 从日志解析电荷，或从 `bndmat.txt` 解析 Mayer 矩阵。

Multiwfn 屏幕列表默认只显示绝对值 >= 0.05 的键，因此 Mayer 键级使用完整矩阵；
矩阵保存为 `JOBS/multiwfn/<job>_mayer_bndmat.txt`。Multiwfn 日志和 Molden 文件
保存在 `JOBS/multiwfn/`。

显式进行 AU 到 Angstrom 的 Molden 转换是必要的：部分 Multiwfn 版本会错误处理
ORCA 的 `[Atoms] AU` 头，导致实空间密度为 0。

### 错误处理

- 输入/配置错误（文件缺失、片段重叠、电荷不守恒、`rest` 为空等）会打印
  `ERROR: ...` 并以退出码 1 结束，不会启动计算。
- `JOBS/` 非空时以退出码 1 结束，并给出上述英文提示。
- 单个 ORCA/Multiwfn 任务失败时，对应单元格写为 `[ERROR]`；IRCA 继续运行其余
  任务，通常以退出码 0 结束。
- 成功任务的 `.inp`/`.out` 会保留，ORCA 临时文件（`.gbw`、`.tmp`、`.cpcm` 等）
  会自动删除；失败任务保留临时文件便于排查。使用 `--keep-intermediates` 可保留
  所有成功任务的临时文件。

### 引用要求

**使用 IRCA 发表的任何工作，必须引用本 GitHub 页面：**

> Yumiao Ma. *IRCA: IRC Distortion/Interaction and Population Analysis for ORCA*. GitHub repository: <https://github.com/RimoAccelerator/IRCA>

```bibtex
@misc{Ma2026IRCA,
  author       = {Ma, Yumiao},
  title        = {{IRCA}: {IRC} Distortion/Interaction and Population Analysis for {ORCA}},
  year         = {2026},
  howpublished = {\url{https://github.com/RimoAccelerator/IRCA}}
}
```

[返回顶部](#irca)
