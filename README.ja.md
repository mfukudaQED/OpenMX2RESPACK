# OpenMX2RESPACK

**局在基底DFTと平面波RPA/cRPAを接続する並列変換コード**

[English](README.md) · [導入](docs/install.md) · [計算例](examples/README.md) · [日本語利用ガイド](docs/user-guide.ja.md) · [計算実績](docs/benchmarks.md)

![計算フロー](docs/images/workflow.svg)

OpenMX2RESPACKは、OpenMXの擬原子軌道（PAO）基底で得たKohn–Sham状態とClosest Wannier Functions（CWF）を再構成・平面波射影し、RESPACKのネイティブ入力を生成するC11/MPI/OpenMPコード。別のDFTコードで電子状態を再計算せずにRPA/cRPAへ接続する。誘電行列・遮蔽相互作用は別途導入したRESPACKが計算する。

## 主な機能

| 機能 | 内容 |
|---|---|
| 波動関数 | PAOからPWへ射影、PW cutoffを指定 |
| 固有値計算 | LAPACK、オプションの互換ELPA2 |
| CWF | AO/Poly、サイト参照中心・Berry中心 |
| 対称性 | auto、time_reversal_only、電子状態保存部分群covariant |
| 並列化 | MPI/OpenMP |
| 出力 | dir-wfn・dir-wanの12ファイル、COMPLETE |

## 導入

Linux x86-64、C11、MPI、OpenMP、LP64 oneMKL/LAPACKE/CBLAS、互換spglib C共有ライブラリを準備する。OpenMX 4.0＋公式patch4.0.1とRESPACKは別途導入する。標準MakefileはoneMKLを前提とする。[導入ガイド](docs/install.md)を参照。

```bash
: "${MKLROOT:?Set MKLROOT to your oneMKL installation}"
make -j4 MPICC=mpicc
./omx2respack --help
```

標準LAPACK版に外部ELPAオブジェクトは不要。ELPA2版の手順は導入ガイドに記載。

## 通常実行

[GaAs・La₂CuO₄の計算例](examples/README.md)のOpenMX入力でSCF/CWFデータを生成する。同一実行の入力、out、stdout、SCFOUT、PAO、AMN/EIG/WIN、Berry中心用MMNを保持する。JSONのパスを実際の環境に合わせ、LAPACK版ではks_solverをlapackとする。covariantには実SCF格子寸法を含むoutが必要。

例えば一般的な8コアのMPI環境では次のように起動する（未実測の移植用例）。

```bash
export OMP_NUM_THREADS=2 MKL_NUM_THREADS=1
export OMP_PROC_BIND=close OMP_PLACES=cores OMP_DYNAMIC=FALSE
export TMPDIR="$PWD"
mpiexec -n 4 /path/to/omx2respack converter.covariant.json
```

終了コード0とCOMPLETEを確認し、公式calc_chiqw、calc_w3d、calc_j3dへ接続する。手順は[計算例](examples/README.md)と[利用ガイド](docs/user-guide.ja.md)。古いdir-epsを混用しない。Slurmでは環境に合わせて起動し、ISSP ohtakaでは[専用SKILL.md](skills/openmx2respack-ohtaka/SKILL.md)を参照する。

## 計算実績

| 物質 | 空間操作 | 既約k/q | ELPA2変換秒 | W最大差(meV) | 公式静的cRPA/W/J |
|---|---:|---:|---:|---:|---|
| SrVO₃ |48|84|30|0.143|成功|
| GaAs |24|10|4|1.084|成功|
| La₂CuO₄ |2|39|13|4.938|成功|

SrVO₃/GaAsはS1〜S5版、La₂CuO₄はS8版。全63,292複素要素の比較で裸相互作用の最大差は2.59e-8 eV。遮蔽差・軌道対称性・性能は[計算実績](docs/benchmarks.md)参照。MPI配置も異なるので対称性単独の高速化ではない。SrVO₃では静的cRPAの性能低下があった。正式固定参照の受入判定や収束性評価とは区別する。

## 対応範囲

非磁性、SOCなし、非シフト一様kメッシュ、互換AOガイド。一般AO線形結合の実材料、動的covariant、非共型操作全般、磁性/SOC、HO/MOなどは未確認または対象外。SrVO₃の特殊t2g producerとmetadataは同梱しない。標準GaAs/La₂CuO₄例では不要。S8両版ビルド成功、S8による実材料確認はLa₂CuO₄のみ。新しい移植用例・本候補自体の再ビルド・実行は未実施。

## 著者・ライセンス

Masahiro Fukuda。[CITATION.cff](CITATION.cff)を参照し、OpenMXとRESPACKもそれぞれ引用する。OpenMX2RESPACKの独自実装はGPL-3.0-or-later。[LICENSE](LICENSE)、[THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)参照。第三者公式ソース、外部objects、PAO/VPS、ライブラリ、ELFは同梱しない。

リポジトリ：[mfukudaQED/OpenMX2RESPACK](https://github.com/mfukudaQED/OpenMX2RESPACK)。[配布条件・外部依存関係](docs/distribution-status.ja.md)を参照。
