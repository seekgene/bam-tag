# add_bc

从 BAM 的 read name 解析 cell barcode / UMI,写入 10x 标准 tag(`CB`/`CR`/`UB`/`UR`),并缩短 read name。

## 快速上手

```bash
cd /PROJ2/FLOAT/luoyunchao/dev/bam-tag

# 静态单文件版(推荐,无依赖)或动态版均可,-t 16 约 4 分钟 / 10.5 亿条
./add_bc_static -o /path/out.tagged.bam -t 16 /path/in.bam
# 或动态版:./add_bc -o /path/out.tagged.bam -t 16 /path/in.bam
```

## 重新编译(如改了源码)

### C 版本(需 htslib 1.24)

```bash
ENV=/PROJ2/FLOAT/luoyunchao/software/micromamba/envs/seekark
gcc -O3 -o add_bc add_bc.c \
  -I$ENV/include -L$ENV/lib -lhts -lpthread -lz -lm \
  -Wl,-rpath,$ENV/lib
```

### C 版本(静态单文件,推荐分发)

```bash
./build_static.sh        # 产出 add_bc_static,约 4.7 MB,无动态库依赖
# 内部:编译 libdeflate.a + 重编 htslib(--disable-lzma --disable-bz2)+ 静态链接
```

## 参数

| 参数 | 说明 |
|---|---|
| `-o out.bam` | 输出文件(必填,勿与输入同名) |
| `-t N` | 压缩线程数(默认 16,甜点 16) |
| `-n N` | 只处理前 N 条(0 = 全部,测试用) |
| `-r N` | 每 N 条打印吞吐 |
| `-k` | 保留完整 QNAME(默认缩短) |

## 输出 tag

| tag | 含义 |
|---|---|
| `CB:Z:` | 纠错后 cell barcode |
| `CR:Z:` | 原始 cell barcode(由纠错标记重建) |
| `UB:Z:` | UMI |
| `UR:Z:` | UMI(不纠错,与 UB 相同) |

## 限制与注意事项

- **QNAME 格式**:必须为 `<barcode>_<umi>_<corr>:<...>`(三段 `_` 分隔),否则该条跳过、不写 tag。
- **长度**:barcode / UMI ≤ 128(内部缓冲 256,覆盖 QNAME 上限 254)。
- **纠错标记**:`M`(无纠错)或 `位置+碱基` 拼接(0-based,如 `16A`);barcode 变长时越界位置忽略。
- **QNAME 缩短**:删除 barcode/UMI/纠错前缀,保留 flowcell 唯一标识;当前数据已验证无光学重复(重复均为 supplementary alignment)。
- **线程**:甜点 `-t 16`,`-t 32` 反而下降。
- **空间**:输出约 47.6 GB,勿与输入同名。

完整设计文档见 [`DEVELOPMENT.md`](DEVELOPMENT.md)。
