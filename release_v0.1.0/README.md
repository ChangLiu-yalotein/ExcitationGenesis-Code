# ExcitationGenesis 0.1.0

独立、离线的单连接位点 D/A 单体研究工程。建议先读 docs/report.html 第 3 页，再打开 results/pilot12.csv。内部研究快照含用户输入和原版解析器，未评估公开再分发许可。未修改上游。

## 复现

在解压后的项目根目录用 Linux 与 Python 3.12 运行。依赖首次安装需软件源，已有同版本环境时可完全离线。全量运行不需要 GPU 或模型，不会执行外部计算。

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
sha256sum -c SHA256SUMS
python -m unittest discover -s tests -v
python run.py --out replay
diff -rq results replay
```

输出目录必须是新路径。再次运行用不同目录名。不同平台换行、包和 Python 版本可能改变哈希，优先在 results/manifest.json 的同版本复现。测试读取随包 results，最后一个命令逐文件核验重建产物。读写均发生在独立目录。未提供训练权重或预装依赖。

## 入口

| 路径 | 用法 |
|---|---|
| eg/v531.py | 按原始字节复制的连接语义，保留上游可选光学检查，本项目没有调用其窗口评分 |
| results/parents.jsonl | 原文、母体、零基 anchor_idx、映射、端口身份与 hold；D:13 仅指本次 D 文本第 13 行 |
| results/fragments.jsonl | occurrence ID 格式为库、行、零基键序号与片段角色；fragment_key 为规范含端口结构 SHA256 前 24 位 |
| results/roundtrip.jsonl | 按 cut 关联两片段，核对映射母体以及保留位点的规范异构 SMILES。whole 单独做序列化回读 |
| results/cut_decisions.jsonl | 被否决的非环断点，可有多个原因；进入登记表的切口不在该文件 |
| results/mmp.jsonl、crem.jsonl | 单侧共同核心配对与环境索引。前者由 before_cut 和 after_cut 回查来源，后者只收录分支类型至少两种的组 |
| contracts/ | 端口兼容表、六类编辑语法、标签及结构对 JSON Schema、历史映射空表 |
| results/candidates.jsonl、rejections.jsonl | 组装前后的可追溯动作。before 和 after 是完整分子，edited_side 单独保留端口 new_map。old_map 和 new_map 都是单侧局部映射 |
| results/test_only.json | 枚举、随机、受限图 GA 的固定预算调用 ID。哈希仅用于测试选择分支，不编码物性 |
| eg/oracle.py、link.py、contrast.py | 学生适配器、预算、回流配对、历史图查重、四格分析 |
| docs/ | 验收日志、研究报告与科学契约。可直接浏览 HTML，打印 A4 时开启背景图形并关闭浏览器页眉页脚 |

## 历史查重

在独立目录准备冻结的三列 CSV，列名见 contracts/archive_mapping.csv。molecule_id 必须来自历史清单，archived_product_smiles 必须从对应历史组装图核验，mapping_status 必须由外部复核为 VERIFIED。运行时提供经审核文件的 SHA256。禁止按当前行号拼接历史 ID。

```bash
python -m eg.link verified.csv ACTUAL_SHA256 hits.jsonl
```

图命中只做查重，不自动授权标签。多重命中需核实协议和构象。映射不全时未命中返回 UNKNOWN。没有历史映射时只执行默认流程。

## 真实数据回流

对 12 个图分别准备一个经核验的端点 JSON，每行一个。格式见 contracts/qerm.schema.json 的 properties.left。product_id 对应 pilot12.csv，原始证据文件以内容 SHA256 为文件名放在 raw_dir。一次仅比较相同协议、相同态约定、对齐约定、保真度和划分的一个完整面板。先独立审查并标记 VERIFIED，再运行下列命令。

```bash
python -m eg.contrast returns.jsonl raw_dir contrasts.json
```

脚本核验文件哈希与端点身份，不能替代对量化计算结果本身的科学审查。只对每组四格共同具有的标量计算差分，无零填充。opposite_sign_raw 仅表示数值异号。对构象重复分别运行再做误差估计。禁止把测试夹具作为回流文件。

单独的 eg.oracle.make_pair 在外部已确认同一搭档与编辑映射后组装训练行。它检查身份、分割及协议，调用者仍须验证共同核心和搭档的化学对应关系。测试见 tests/test_release.py，均为软件夹具。
