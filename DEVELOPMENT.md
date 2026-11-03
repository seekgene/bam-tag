# BAM read name 解析与 tag 化工具开发文档

> 工具:`add_bc` | 语言:C + htslib | 目标:从 BAM 的 read name 中解析 cell barcode / UMI,写入标准 tag,并缩短 read name。

---

## 1. 需求背景

输入是一个单细胞(seekgene arc)paired-end BAM,read name 中编码了 cell barcode、UMI 及纠错信息。需求:

1. 把 read name 中携带的 barcode / UMI **解析成标准 tag** 写入 BAM;
2. **效率高、内存少**(文件约 47.6 GB / 10.5 亿条记录);
3. 参考 10x 的 BAM 结构,同时记录**原始 barcode 与纠错后 barcode**;
4. 信息写入 tag 后,**缩短 read name**(删除已用过的前缀)。

---

## 2. Read name 结构

```
<CB>_<UB>_<corr>:<instrument-run>:<lane>:<flowcell>:<tile>:<x>:<y>
```

| 段 | 含义 | 说明 |
|---|---|---|
| `<CB>` | 纠错后 cell barcode | 典型 17bp,**可变长,≤128** |
| `<UB>` | UMI | 典型 12bp,**可变长,≤128,不纠错** |
| `<corr>` | 纠错标记 | `M` 或 `位置+碱基` 拼接(见下) |
| `:<...>` | flowcell / tile / 坐标 / 索引 | **唯一标识**,保持 paired-end 配对 |

### 纠错标记 `<corr>` 的语义

- `M` → barcode **无纠错**,原始 barcode == 纠错后 barcode;
- `16A` → **原始** barcode 在第 **16 位(0-based)** 是 `A`(纠错把该位置从 `A` 改成了现在的碱基);
- 多处纠错 → 位置+碱基连续拼接,如 `16A3G`。

示例(read name,两条真实记录):

```
GCAGGCTCGACAACGTT_CGACGTATGTCA_M:AE01-250401012:9:...:R002C022:0030:9240
CATTGCCATGATAACGT_CGACTACATTGA_16A:AE01-250401012:9:...:R011C009:0320:9991
```

---

## 3. 方案选型

| 方案 | 吞吐 | 内存 | 复杂度 |
|---|---|---|---|
| pysam(Python) | ~几十万条/s | 低 | 低 |
| **C + htslib(选用)** | **~200 万条/s** | **2–6 MB** | 中 |

结论:纯流式任务(读一条、改 tag、写一条),内存天然恒定。选 **C + htslib**,既满足极致性能,又避免了 Python 每记录循环的开销。

### 3.1 编译环境与库要求

**工具链**:系统 gcc(`/usr/bin/gcc`)。

**htslib 来源**:必须用 htslib **1.24**(seekark 环境 `/PROJ2/FLOAT/luoyunchao/software/micromamba/envs/seekark`)。系统自带的 htslib 1.9(`/PROJ/software/htslib-1.9`)**无法链接**——其 `libhts.so` 依赖已废弃的 `libcrypto.so.10`(OpenSSL 1.0),系统无此库。

**动态链接依赖**(`libhts.so` 的运行时依赖,均位于 seekark env 的 `lib/`,由 `-rpath` 定位):

| 库 | 用途 |
|---|---|
| libhts | BAM 读写 |
| libdeflate | 快速 deflate 压缩 |
| liblzma | CRAM/LZMA |
| libbz2 | BZ2 压缩 |
| libz | zlib |
| glibc / libm / libpthread / libdl | 系统运行时 |

**编译命令**:

```bash
ENV=/PROJ2/FLOAT/luoyunchao/software/micromamba/envs/seekark
gcc -O3 -o add_bc add_bc.c \
  -I$ENV/include -L$ENV/lib -lhts -lpthread -lz -lm \
  -Wl,-rpath,$ENV/lib
```

- `-I$ENV/include`:htslib 头文件;
- `-L$ENV/lib -lhts`:链接 libhts;
- `-Wl,-rpath,$ENV/lib`:运行时让 loader 从 seekark env 定位 libhts 及其依赖。

**静态编译(已解决,见 `build_static.sh`)**:完全静态链接需所有依赖的 `.a`。seekark env 的 `libhts.a` 依赖 `libdeflate`/`liblzma`/`libz`/`libbz2`,而其中 `libdeflate.a` 与 `liblzma.a` 缺失。破解办法(均从源码编译):

1. **libdeflate.a**:`git clone https://github.com/ebiggers/libdeflate.git` + `cmake`;
2. **liblzma.a**:`xz` 源码 `./configure --disable-shared` + `make install`(CRAM 的 lzma codec 需要);
3. **libbz2**:保持 `--disable-bz2`(CRAM 3.x 基本不用 bz2;如需可补 `libbz2.a`)。

产物 `add_bc_static` 约 5.4 MB、`statically linked`、输出与动态版逐字节一致、`-t 16` 约 500 万条/s(与动态版持平)。支持 BAM 与 CRAM 输入。一键复现:`./build_static.sh`。

---

## 4. 核心设计

### 4.1 数据流

```
sam_read1 读一条 record
   │
   ├─ parse_qname  解析出 cb / umi / corr(拷到栈 buffer)
   ├─ rebuild_cr   由 cb + corr 重建原始 barcode cr
   ├─ bam_aux_update_str 写 CB / UB / UR / CR 四个 tag
   ├─ trim_qname   缩短 QNAME(删 <CB>_<UB>_<corr>: 前缀)
   └─ sam_write1  写一条 record
```

### 4.2 10x 式 tag 映射

| tag | 类型 | 含义 | 来源 |
|---|---|---|---|
| `CB:Z:` | 字符串 | corrected cell barcode | 第一段(纠错后) |
| `CR:Z:` | 字符串 | raw cell barcode | 由第一段 + 纠错标记**重建** |
| `UB:Z:` | 字符串 | corrected UMI | 第二段(不纠错) |
| `UR:Z:` | 字符串 | raw UMI | 第二段(UMI 不纠错,UR == UB) |

### 4.3 CR 重建算法

```
CR = CB
若 corr == "M": 返回 CR
否则: 逐对解析 <位置, 碱基>, CR[位置] = 碱基
```

```c
static int rebuild_cr(const char *cb, const char *corr, char *cr, size_t cap) {
    size_t n = strlen(cb);
    memcpy(cr, cb, n + 1);
    if (strcmp(corr, "M") == 0) return 0;
    const char *p = corr;
    while (*p) {
        long pos = 0;
        while (*p >= '0' && *p <= '9') { pos = pos * 10 + (*p - '0'); p++; }
        char base = *p++;                       // A/C/G/T/N
        if (pos < 0 || pos >= (long)n) continue; // barcode 变长时忽略越界位置
        cr[pos] = base;
    }
    return 0;
}
```

### 4.4 QNAME 缩短

删除 `<CB>_<UB>_<corr>:` 前缀,保留 `flowcell:...:tile:x:y` 唯一标识。

> **为什么不彻底删除 QNAME?** paired-end 的 read1/read2 靠相同 QNAME 配对;若删掉唯一标识,同一 cell 的多个 read 会重名,破坏 `samtools markdup` / `sort -n` 等下游逻辑。

---

## 5. 关键技术难点(踩过的坑)

### 5.1 用 `bam_aux_update_str` 而非 `bam_aux_append`

- `bam_aux_append` **不查重**:若 record 里已有同名 tag,会产生重复 tag,`bam_aux_get` 只返回第一个(旧值),新值读不到。
- `bam_aux_update_str` 自动"存在则覆盖、不存在则追加",且不改变 tag 顺序。

### 5.2 realloc 导致指针失效

`bam_aux_update_str` 追加数据时会 `realloc` 扩展 `b->data`,使之前 `bam_get_qname()` 返回的指针失效。

**对策**:
- 先解析到栈 buffer(`cb[256] / umi[256] / corr[256] / cr[256]`),再写 tag;
- 缩短 QNAME 前**重新调用** `bam_get_qname(b)` 定位。

### 5.3 关键坑:`l_extranul` 字段(导致 QNAME 尾部丢字符)

htslib 1.24 引入 `bam1_core_t.l_extranul`(uint8_t,0–3),用于记录 QNAME 末尾的 4 字节对齐 padding:

- **内存布局**:为了让 CIGAR 数据 32-bit 对齐,QNAME 被 pad 到 4 字节边界;
  - `core.l_qname` **包含**这些 padding NUL;
  - `core.l_extranul` 记录**多余的** NUL 数(0–3)。
- **写盘**:`bam_write1` 写的是 `l_qname - l_extranul`(即只保留 1 个终止 NUL)。

**对齐规则**(两步):
1. 强制加 1 个 `\0`(终止符);
2. 补齐 `\0` 直到总长度是 4 的倍数。

**初版 bug**:`trim_qname` 只更新了 `l_qname` 和 `l_data`,**漏改 `l_extranul`**。结果写盘时减掉了旧的 padding 数,导致 16A 那条读的 QNAME 尾部丢失 2 字符(`9991` → `99`)。修正后:

```c
size_t base     = new_len + 1;              // 规则①:1 个强制 \0
size_t extranul = (4 - (base & 3)) & 3;     // 规则②:补齐到 4 的倍数
size_t new_lq   = base + extranul;

memcpy(tmp, new_qname, base);               // qname + 强制 \0
memset(tmp + base, 0, extranul);            // padding \0

memmove(b->data + new_lq, b->data + old_lq, b->l_data - old_lq);
memcpy(b->data, tmp, new_lq);
b->l_data          -= (old_lq - new_lq);
b->core.l_qname     = (uint16_t)new_lq;      // 含 padding 的总长
b->core.l_extranul  = (uint8_t)extranul;      // 多余 NUL 数
```

---

## 6. 性能优化:多线程

任务瓶颈不在"解析+改 tag"(微秒级),而在 **BGZF 压缩/解压**。因此多线程只并行压缩,不碰解析逻辑:

```c
hts_set_threads(in,  min(n_threads, 4));  // 读端:BAM 实际单线程解压,设了无害
hts_set_threads(out, n_threads);          // 写端:BGZF 多线程压缩(收益最大)
```

**甜点分析**:压缩并行度有限,读端单线程解压 + 主线程序列化是串行瓶颈(Amdahl 定律)。超过甜点后,线程只增加锁竞争、调度、缓存/内存带宽争抢,吞吐反降。

---

## 7. 性能测试结果

数据:47.6 GB / 10.5 亿条,256 核共享机器。

### 吞吐(500 万条,写真实文件)

| 线程 | 吞吐 |
|---|---|
| `-t 1` | 35.4 万/s |
| `-t 8` | 166 万/s |
| **`-t 16`** | **199 万/s**(甜点) |
| `-t 32` | 183 万/s(下降) |

### 内存峰值

| 线程 | 内存 |
|---|---|
| `-t 1` | 2 MB |
| `-t 16` | 6 MB |

内存恒定(流式 + 单条 record 复用 + 每线程一个压缩 buffer),与文件大小无关。

**全文件估算**:`10.5 亿 / 199 万/s ≈ 530 s ≈ 9 分钟`。

---

## 8. 正确性验证

| 验证项 | 方法 | 结果 |
|---|---|---|
| CR 重建 | 单元测试(`M` / `16A` / `0G16A` / 变长 10bp/30bp / 越界 `20A`) | 全部通过 |
| 端到端 | 真实 BAM 抓两条 read(M 与 16A),检查 CB/CR/UB/UR | 正确 |
| QNAME 缩短 | 缩短后 QNAME == 原 QNAME 去掉前缀,`cat -A` 核对无丢字符 | 正确 |
| 大样本 | 500 万条 | **0 skipped**,格式全部符合 |

### 补充结论:缩短 QNAME 后的"重复"

缩短后 QNAME 出现 `>2` 次的 608 条(0.03%),经 flag 分析全部是 **supplementary alignment**(`0x800`,chimeric/split read 的额外比对,同分子 read1+read2+supplementary),**0 条光学重复**。属 paired-end 正常现象,不影响配对/去重。

---

## 9. 使用说明

```bash
cd /PROJ2/FLOAT/luoyunchao/dev/bam-tag
./add_bc_static -o /path/out.tagged.bam -t 16 \
  /path/in.bam
# CRAM 输入需带参考(或设 REF_PATH):
./add_bc_static -T /path/genome.fa -o out.bam -t 16 in.cram
```

| 参数 | 说明 |
|---|---|
| `-o out.bam` | 输出文件(必填,勿与输入同名) |
| `-t N` | 压缩线程数(默认 16,建议 16) |
| `-n N` | 只处理前 N 条(0 = 全部,测试用) |
| `-r N` | 每 N 条打印吞吐 |
| `-k` | 保留完整 QNAME(默认缩短) |
| `-T ref.fa` | CRAM 输入时的参考基因组(带 `.fai`) |

输入可为 BAM 或 CRAM;输出始终 BAM。CRAM 若不内嵌参考,需 `-T` 或 `REF_PATH`。

---

## 10. 结论

- 用 **C + htslib 流式**实现,单条 record 进出,内存 2–6 MB 恒定;
- 正确实现 10x 式 `CB`/`CR`/`UB`/`UR`,CR 由纠错标记重建,支持变长 barcode;
- 缩短 QNAME 保留 flowcell 唯一标识,不破坏 paired-end 配对;
- 关键坑是 htslib 1.24 的 `l_extranul` 字段——改 QNAME 长度必须同时维护 `l_qname` 与 `l_extranul`;
- 性能甜点 `-t 16` ≈ 199 万条/s(§7 高负载测量),低负载复测 ~500 万条/s;静态版与动态版持平,全文件约 4–9 分钟。

